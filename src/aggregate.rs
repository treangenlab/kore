//Last step of kore build: combines the species cores into the db used by kore estimate (species.tsv, masks, cores.sketch).
//Details: docs/code.md
use crate::consts::*;
use crate::util::*;

use log::*;
use rand::SeedableRng;
use rand::rngs::StdRng;
use rand::seq::SliceRandom;

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use minimap2::{Aligner, Built, Strand};

pub struct DbSpecies {
    pub name: String,
    pub group: String,
    pub lcbs: usize,
    pub core_bp: usize,
    pub genome_size: f64, //median length of the species' build genomes
    pub genome_size_min: f64, //shortest build genome (NaN in dbs without the column)
    pub genome_size_max: f64, //longest build genome (NaN in dbs without the column)
    pub genus: String, //GTDB genus (empty in dbs without the column)
}

//core of a species in a db (older dbs: cores/<sp>.fasta)
pub fn core_path(db: &Path, species: &str) -> PathBuf {
    let p = db.join(DB_CORES_DIR).join(species).join(CORE_FASTA);
    if p.exists() { p } else { db.join(DB_CORES_DIR).join(format!("{}.fasta", species)) }
}

//<db>/species.tsv, by column name
pub fn read_species(db: &Path) -> Vec<DbSpecies> {
    let path = db.join(DB_SPECIES);
    let file = File::open(&path).unwrap_or_else(|e| {
        error!("Unable to open {} (not a kore db?): {}", path.display(), e);
        std::process::exit(1);
    });
    let mut lines = BufReader::new(file).lines().map_while(Result::ok);
    let header: Vec<String> = lines.next().unwrap_or_default().split('\t').map(String::from).collect();
    let col = |n: &str| header.iter().position(|h| h == n).unwrap_or_else(|| {
        error!("{} has no '{}' column", path.display(), n);
        std::process::exit(1);
    });
    let (cs, cg, cl, cb, cz) = (col("species"), col("group"), col("lcbs"), col("core_bp"), col("genome_size"));
    let cgen = header.iter().position(|h| h == "genus");
    let cmin = header.iter().position(|h| h == "genome_size_min");
    let cmax = header.iter().position(|h| h == "genome_size_max");
    lines.filter(|l| !l.is_empty()).map(|l| {
        let f: Vec<&str> = l.split('\t').collect();
        DbSpecies { name: f[cs].to_string(), group: f[cg].to_string(), lcbs: f[cl].parse().unwrap(),
                    core_bp: f[cb].parse().unwrap(), genome_size: f[cz].parse().unwrap(),
                    genome_size_min: cmin.and_then(|i| f.get(i)).and_then(|v| v.parse().ok()).unwrap_or(f64::NAN),
                    genome_size_max: cmax.and_then(|i| f.get(i)).and_then(|v| v.parse().ok()).unwrap_or(f64::NAN),
                    genus: cgen.and_then(|i| f.get(i)).map_or(String::new(), |g| g.to_string()) }
    }).collect()
}

//masks/<species>.tsv -> merged intervals per relative LCB
pub fn read_mask(db: &Path, species: &str) -> HashMap<String, Vec<(usize, usize)>> {
    let path = db.join(DB_MASKS_DIR).join(format!("{}.tsv", species));
    let mut mask: HashMap<String, Vec<(usize, usize)>> = HashMap::new();
    if let Ok(file) = File::open(&path) {
        for l in BufReader::new(file).lines().map_while(Result::ok).skip(1) {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() == 3 {
                mask.entry(f[0].to_string()).or_default().push((f[1].parse().unwrap(), f[2].parse().unwrap()));
            }
        }
    }
    mask
}

//key -> value from <species>/info.tsv
pub fn read_info(dir: &Path) -> HashMap<String, String> {
    fs::read_to_string(dir.join(SPECIES_INFO)).unwrap_or_default().lines()
        .filter_map(|l| l.split_once('\t').map(|(k, v)| (k.to_string(), v.to_string()))).collect()
}

//FNV-1a of a file: detects a changed core or genome list between aggregate runs
pub fn checksum(path: &Path) -> String {
    let mut h: u64 = 0xcbf29ce484222325;
    for b in fs::read(path).unwrap_or_default() {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    format!("{:016x}", h)
}

//genomes sampled into the core, cluster-diverse first (round-robin over the parsnp replicates of sampled_genomes.tsv);
//genomes.txt when there is no sampled_genomes.tsv
pub fn sampled_order(dir: &Path) -> Vec<String> {
    let mut reps: Vec<(String, Vec<String>)> = Vec::new();
    for l in fs::read_to_string(dir.join(SAMPLED_GENOMES)).unwrap_or_default().lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 2 { continue; }
        match reps.iter_mut().find(|(r, _)| r == f[0]) {
            Some((_, g)) => g.push(f[1].to_string()),
            None => reps.push((f[0].to_string(), vec![f[1].to_string()])),
        }
    }
    if reps.is_empty() {
        return read_file_list(dir.join(SPECIES_GENOMES).to_str().unwrap());
    }
    let mut out: Vec<String> = Vec::new();
    for k in 0..reps.iter().map(|(_, g)| g.len()).max().unwrap_or(0) {
        for (_, g) in &reps {
            if let Some(x) = g.get(k) && !out.contains(x) {
                out.push(x.clone());
            }
        }
    }
    out
}

//cores built by older kore or copied in: add what the aggregate and estimate need but is missing from <species>/
//(GTDB lineage in info.tsv, genome size, calibration), several species at a time
fn fill_missing(sps: &mut [Sp], threads: usize) {
    let need_lineage = sps.iter().any(|s| !s.info.contains_key("domain") && !s.info.contains_key("unlisted"));
    let tax = need_lineage.then(crate::taxonomy::Taxonomy::load);
    let need_calib: Vec<usize> = (0..sps.len()).filter(|&i| !sps[i].dir.join(CALIBRATION_LCBS).exists()).collect();
    let need_size: Vec<usize> = (0..sps.len()).filter(|&i| !sps[i].info.contains_key("genome_size")).collect();
    fill_size_range(sps, threads);
    if tax.is_none() && need_calib.is_empty() && need_size.is_empty() {
        return;
    }
    info!("Completing species folders: {} without lineage, {} without genome size, {} without calibration",
          sps.iter().filter(|s| !s.info.contains_key("domain")).count(), need_size.len(), need_calib.len());
    for s in sps.iter_mut() {
        if let Some(t) = &tax && !s.info.contains_key("domain") {
            let mut add = String::new();
            match t.resolve(&s.name) {
                Ok(l) => for (k, v) in [("gtdb_species", &l.name), ("domain", &l.domain), ("phylum", &l.phylum), ("class", &l.class),
                                        ("order", &l.order), ("family", &l.family), ("genus", &l.genus)] {
                    add.push_str(&format!("{}\t{}\n", k, v));
                    s.info.insert(k.to_string(), v.clone());
                },
                Err(e) => {
                    warn!("{}: {}; no relatives (no masks)", s.name, e);
                    add.push_str("unlisted\ttrue\n");
                    s.info.insert("unlisted".into(), "true".into());
                }
            }
            let mut info = fs::read_to_string(s.dir.join(SPECIES_INFO)).unwrap_or_default();
            if !info.contains("species\t") { info.push_str(&format!("species\t{}\n", s.name)); }
            fs::write(s.dir.join(SPECIES_INFO), info + &add).unwrap();
        }
    }
    let work: Vec<usize> = (0..sps.len()).filter(|i| need_calib.contains(i) || need_size.contains(i)).collect();
    let per = CALIBRATION_N.min(threads).max(1);
    let at_once = (threads / per).max(1).min(work.len().max(1));
    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    let sizes: Mutex<Vec<(usize, f64)>> = Mutex::new(Vec::new());
    let sps_ref: &[Sp] = sps;
    thread::scope(|sc| {
        for _ in 0..at_once {
            sc.spawn(|| loop {
                let k = next.fetch_add(1, Ordering::SeqCst);
                if k >= work.len() { break; }
                let i = work[k];
                let s = &sps_ref[i];
                let sampled = sampled_order(&s.dir);
                if need_size.contains(&i) {
                    let g: Vec<String> = sampled.iter().take(DEFAULT_MASK_GENOMES).cloned().collect();
                    sizes.lock().unwrap().push((i, crate::build::genome_size(&g)));
                }
                if need_calib.contains(&i) {
                    let g: Vec<String> = sampled.iter().take(CALIBRATION_N).cloned().collect();
                    crate::build::calibrate(&s.core, &g, &s.dir, per);
                }
                let d = done.fetch_add(1, Ordering::SeqCst) + 1;
                if d % 20 == 0 || d == work.len() {
                    info!("Completing species folders: {}/{}", d, work.len());
                }
            });
        }
    });
    for (i, size) in sizes.into_inner().unwrap() {
        let mut info = fs::read_to_string(sps[i].dir.join(SPECIES_INFO)).unwrap_or_default();
        info.push_str(&format!("genome_size\t{:.0}\n", size));
        fs::write(sps[i].dir.join(SPECIES_INFO), info).unwrap();
        sps[i].info.insert("genome_size".into(), format!("{:.0}", size));
    }
}

//length range of every build genome (genome_size_min/max in info.tsv) for species built before kore recorded it
fn fill_size_range(sps: &mut [Sp], threads: usize) {
    let need: Vec<usize> = (0..sps.len()).filter(|&i| !sps[i].info.contains_key("genome_size_max")).collect();
    if need.is_empty() {
        return;
    }
    info!("Recording the genome length range of {} species (all build genomes)", need.len());
    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    let out: Mutex<Vec<(usize, f64, f64)>> = Mutex::new(Vec::new());
    let sps_ref: &[Sp] = sps;
    thread::scope(|sc| {
        for _ in 0..threads.max(1).min(need.len()) {
            sc.spawn(|| loop {
                let k = next.fetch_add(1, Ordering::SeqCst);
                if k >= need.len() { break; }
                let i = need[k];
                let (a, b) = crate::build::genome_size_range(&sps_ref[i].genomes);
                out.lock().unwrap().push((i, a, b));
                let d = done.fetch_add(1, Ordering::SeqCst) + 1;
                if d % 100 == 0 || d == need.len() {
                    info!("Genome length range: {}/{} species", d, need.len());
                }
            });
        }
    });
    for (i, a, b) in out.into_inner().unwrap() {
        let mut info = fs::read_to_string(sps[i].dir.join(SPECIES_INFO)).unwrap_or_default();
        info.push_str(&format!("genome_size_min\t{:.0}\ngenome_size_max\t{:.0}\n", a, b));
        fs::write(sps[i].dir.join(SPECIES_INFO), info).unwrap();
        sps[i].info.insert("genome_size_min".into(), format!("{:.0}", a));
        sps[i].info.insert("genome_size_max".into(), format!("{:.0}", b));
    }
}

//parts of an LCB (1-based, inclusive) in a window of MASK_WINDOW bp of the LCB that matches the genome at >= identity:
//matches / (window + bases deleted within it). An alignment shorter than the window is judged as a whole.
//cs: the alignment's minimap2 cs string (runs backwards along the LCB when rev); start..end: 0-based half-open on the LCB
fn identical_windows(cs: &str, start: usize, end: usize, rev: bool, identity: f64) -> Vec<(usize, usize)> {
    let b = cs.as_bytes();
    //running totals per LCB base: matches, and bases of the genome missing from the LCB before it
    let (mut matches, mut deleted) = (vec![0usize], vec![0usize]);
    let mut pending = 0;
    let mut k = 0;
    while k < b.len() {
        let mut e = k + 1;
        while e < b.len() && b[e].is_ascii_alphanumeric() {
            e += 1;
        }
        let (bases, ok) = match b[k] {
            b':' => (cs[k + 1..e].parse().unwrap(), 1), //identical run
            b'*' => (1, 0), //substitution
            b'+' => (e - k - 1, 0), //bases only in the LCB
            b'-' => { pending += e - k - 1; (0, 0) } //bases only in the genome
            op => panic!("unexpected operation {} in cs string", op as char),
        };
        for _ in 0..bases {
            matches.push(matches[matches.len() - 1] + ok);
            deleted.push(deleted[deleted.len() - 1] + pending);
            pending = 0;
        }
        k = e;
    }
    let n = matches.len() - 1;
    assert_eq!(n, end - start, "cs string does not span the alignment");
    let w = MASK_WINDOW.min(n);
    let mut out: Vec<(usize, usize)> = Vec::new(); //0-based half-open along the cs string
    for i in 0..=n - w {
        let (m, d) = (matches[i + w] - matches[i], deleted[i + w] - deleted[i]);
        if w > 0 && 100.0 * m as f64 >= identity * (w + d) as f64 {
            match out.last_mut() {
                Some(l) if i <= l.1 => l.1 = i + w,
                _ => out.push((i, i + w)),
            }
        }
    }
    out.into_iter().map(|(a, b)| if rev { (end - b + 1, end - a) } else { (start + a + 1, start + b) }).collect()
}

//the parts of a relative's LCB that a genome carries at >= identity, the LCB aligned as in kore estimate
fn carried(aligner: &Aligner<Built>, lcb: &FastaRecord, identity: f64) -> Vec<(usize, usize)> {
    let mappings = aligner.map(&lcb.seq, true, false, None, None, None).unwrap_or_else(|e| {
        error!("minimap2 failed to map {}: {}", lcb.id(), e);
        std::process::exit(1);
    });
    mappings.iter()
        .filter(|m| m.block_len >= MIN_ALN_LEN && 100.0 * m.match_len as f64 / m.block_len as f64 >= MIN_ALN_IDENTITY)
        .flat_map(|m| {
            let cs = m.alignment.as_ref().and_then(|a| a.cs.as_ref()).expect("minimap2 returned no cs string");
            identical_windows(cs, m.query_start as usize, m.query_end as usize, m.strand == Strand::Reverse, identity)
        }).collect()
}

fn mask_genomes(genomes: &[String], max: usize, seed: u64) -> Vec<String> {
    let mut g: Vec<String> = genomes.to_vec();
    g.sort();
    if g.len() > max {
        g.shuffle(&mut StdRng::seed_from_u64(seed));
        g.truncate(max);
        g.sort();
    }
    g
}

struct Sp {
    name: String,
    dir: PathBuf,
    info: HashMap<String, String>,
    genomes: Vec<String>,
    core: Vec<FastaRecord>,
    core_sum: String,
}

//what a species' mask depends on besides its relatives' cores: a change means mapping all of them again
fn mask_settings(s: &Sp, n_mask_genomes: usize, mask_identity: f64) -> String {
    format!("{}:{}:{}:core{}", checksum(&s.dir.join(SPECIES_GENOMES)), n_mask_genomes, mask_identity, MASK_WINDOW)
}

pub fn aggregate(db: &Path, threads: usize, n_mask_genomes: usize, mask_identity: f64, seed: u64) {
    let cores_dir = db.join(DB_CORES_DIR);
    let mut names: Vec<String> = fs::read_dir(&cores_dir).map(|rd| rd.filter_map(|e| e.ok())
        .filter(|e| e.path().join(CORE_FASTA).exists()).map(|e| e.file_name().to_string_lossy().into_owned()).collect())
        .unwrap_or_default();
    names.sort();
    if names.is_empty() {
        error!("No species cores in {} to aggregate", cores_dir.display());
        std::process::exit(1);
    }
    let mut sps: Vec<Sp> = names.iter().map(|n| {
        let dir = cores_dir.join(n);
        Sp { name: n.clone(), info: read_info(&dir), genomes: read_file_list(dir.join(SPECIES_GENOMES).to_str().unwrap()),
             core: read_fasta(&dir.join(CORE_FASTA)), core_sum: checksum(&dir.join(CORE_FASTA)), dir }
    }).collect();
    fill_missing(&mut sps, threads);
    let group = |s: &Sp| s.info.get("family").filter(|f| !f.is_empty()).cloned()
        .unwrap_or_else(|| format!("{}:{}", UNLISTED_GROUP, s.name));
    info!("Aggregating {} species cores into {}", sps.len(), db.display());
    fs::create_dir_all(db.join(DB_MASKS_DIR)).unwrap();

    //masks: which relatives each species needs mapped (new, or core changed); the rest is kept from the last run
    let relatives: Vec<Vec<usize>> = (0..sps.len()).map(|i| (0..sps.len())
        .filter(|&o| o != i && group(&sps[o]) == group(&sps[i])).collect()).collect();
    let mut kept: Vec<HashMap<String, Vec<(usize, usize)>>> = Vec::new();
    let mut todo: Vec<Vec<usize>> = Vec::new();
    for (i, s) in sps.iter().enumerate() {
        let rel_file = db.join(DB_MASKS_DIR).join(format!("{}{}", s.name, MASK_RELATIVES_SUFFIX));
        let previous: HashMap<String, String> = fs::read_to_string(&rel_file).unwrap_or_default().lines()
            .filter_map(|l| l.split_once('\t').map(|(a, b)| (a.to_string(), b.to_string()))).collect();
        let own = mask_settings(s, n_mask_genomes, mask_identity);
        let same_self = previous.get("self") == Some(&own);
        //relatives whose mask rows are still valid: same own genomes and settings, same relative core
        let valid: HashSet<&str> = relatives[i].iter()
            .filter(|&&r| same_self && previous.get(&sps[r].name) == Some(&sps[r].core_sum))
            .map(|&r| sps[r].name.as_str()).collect();
        let old = if same_self { read_mask(db, &s.name) } else { HashMap::new() };
        kept.push(old.into_iter().filter(|(lcb, _)| lcb.split(DB_SEP).next().is_some_and(|r| valid.contains(r))).collect());
        todo.push(relatives[i].iter().copied().filter(|&r| !valid.contains(sps[r].name.as_str())).collect());
    }
    //one genome of every species, then a second of every species, ...: LCBs the first genomes mask in full are then skipped
    let mut ranked: Vec<(usize, usize, String)> = (0..sps.len()).filter(|&i| !todo[i].is_empty())
        .flat_map(|i| mask_genomes(&sps[i].genomes, n_mask_genomes, seed).into_iter().enumerate().map(move |(k, g)| (k, i, g))).collect();
    ranked.sort();
    let jobs: Vec<(usize, String)> = ranked.into_iter().map(|(_, i, g)| (i, g)).collect();
    info!("Masks: {} species with relatives, {} need (re)mapping: {} genome x relative-set jobs",
          relatives.iter().filter(|r| !r.is_empty()).count(), todo.iter().filter(|t| !t.is_empty()).count(), jobs.len());

    let masks: Mutex<Vec<HashMap<String, Vec<(usize, usize)>>>> = Mutex::new(kept);
    let next = AtomicUsize::new(0);
    let done = AtomicUsize::new(0);
    thread::scope(|s| {
        for _ in 0..threads.max(1).min(jobs.len().max(1)) {
            s.spawn(|| loop {
                let j = next.fetch_add(1, Ordering::SeqCst);
                if j >= jobs.len() {
                    break;
                }
                let (i, genome) = &jobs[j];
                let aligner = crate::estimate::build_aligner(genome, 1);
                let mut local: Vec<(String, Vec<(usize, usize)>)> = Vec::new();
                for &r in &todo[*i] {
                    let names: Vec<String> = sps[r].core.iter().map(|l| format!("{}{}{}", sps[r].name, DB_SEP, l.id())).collect();
                    let full: Vec<bool> = {
                        let m = masks.lock().unwrap();
                        sps[r].core.iter().zip(&names).map(|(l, n)| m[*i].get(n).is_some_and(|iv| iv[..] == [(1, l.seq.len())])).collect()
                    };
                    for ((lcb, name), full) in sps[r].core.iter().zip(names).zip(full) {
                        if !full {
                            local.push((name, carried(&aligner, lcb, mask_identity)));
                        }
                    }
                }
                let mut m = masks.lock().unwrap();
                for (lcb, iv) in local.into_iter().filter(|(_, iv)| !iv.is_empty()) {
                    let all = m[*i].entry(lcb).or_default();
                    all.extend(iv);
                    *all = merge_intervals(all);
                }
                drop(m);
                let d = done.fetch_add(1, Ordering::SeqCst) + 1;
                if d % 200 == 0 || d == jobs.len() {
                    info!("Masks: {}/{} genomes", d, jobs.len());
                }
            });
        }
    });

    //masks/, species.tsv
    let masks = masks.into_inner().unwrap();
    let mut table = BufWriter::new(File::create(db.join(DB_SPECIES)).unwrap());
    let lineage = ["gtdb_species", "domain", "phylum", "class", "order", "family", "genus"];
    let ckeys: Vec<String> = REPORT_CLUSTER_ANI.iter().map(|&a| crate::build::clusters_key(a)).collect();
    writeln!(table, "species\t{}\tgroup\tlcbs\tcore_bp\tgenome_size\tgenome_size_min\tgenome_size_max\tbuild_genomes\t{}\tmask_genomes\trelatives\tmasked_bp", lineage.join("\t"),
             ckeys.join("\t")).unwrap();
    for (i, s) in sps.iter().enumerate() {
        let mut w = BufWriter::new(File::create(db.join(DB_MASKS_DIR).join(format!("{}.tsv", s.name))).unwrap());
        writeln!(w, "lcb\tstart\tend").unwrap();
        let mut lcbs: Vec<&String> = masks[i].keys().collect();
        lcbs.sort();
        let mut masked = 0;
        for lcb in lcbs {
            for (a, b) in merge_intervals(&masks[i][lcb]) {
                writeln!(w, "{}\t{}\t{}", lcb, a, b).unwrap();
                masked += b - a + 1;
            }
        }
        w.flush().unwrap();
        let mut rel = format!("self\t{}\n", mask_settings(s, n_mask_genomes, mask_identity));
        for &r in &relatives[i] {
            rel.push_str(&format!("{}\t{}\n", sps[r].name, sps[r].core_sum));
        }
        fs::write(db.join(DB_MASKS_DIR).join(format!("{}{}", s.name, MASK_RELATIVES_SUFFIX)), rel).unwrap();
        let lin: Vec<String> = lineage.iter().map(|k| s.info.get(*k).cloned().unwrap_or_default()).collect();
        //cluster counts: NA for cores built without clustering or by older kore
        let clusters: Vec<&str> = ckeys.iter().map(|k| s.info.get(k).map_or("NA", |v| v.as_str())).collect();
        writeln!(table, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", s.name, lin.join("\t"), group(s), s.core.len(),
                 s.core.iter().map(|l| l.seq.len()).sum::<usize>(), s.info.get("genome_size").map_or("0", |v| v),
                 s.info.get("genome_size_min").map_or("NA", |v| v), s.info.get("genome_size_max").map_or("NA", |v| v),
                 s.genomes.len(), clusters.join("\t"), s.genomes.len().min(n_mask_genomes), relatives[i].len(), masked).unwrap();
    }
    table.flush().unwrap();
    //masks of species no longer in the db
    let present: HashSet<&str> = sps.iter().map(|s| s.name.as_str()).collect();
    for e in fs::read_dir(db.join(DB_MASKS_DIR)).unwrap().filter_map(|e| e.ok()) {
        let f = e.file_name().to_string_lossy().into_owned();
        let sp = f.trim_end_matches(MASK_RELATIVES_SUFFIX).trim_end_matches(".tsv");
        if !present.contains(sp) {
            let _ = fs::remove_file(e.path());
        }
    }
    info!("Wrote {}, {}/ to {}", DB_SPECIES, DB_MASKS_DIR, db.display());

    //the sketch kore estimate screens assemblies with (in species.tsv order, so after it)
    let species = read_species(db);
    let sketch = crate::sketch::Sketch::build(db, &species, threads);
    sketch.write(&db.join(SKETCH_FILE), &species).unwrap_or_else(|e| {
        error!("Unable to write {}: {}", db.join(SKETCH_FILE).display(), e);
        std::process::exit(1);
    });
    info!("Wrote {} ({} hashes)", SKETCH_FILE, sketch.hashes.len());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn windows_find_identical_stretch_in_divergent_alignment() {
        //500 identical bases, then 500 at 90 %: 95 % overall, masked only up to where a window falls below 95 %
        let cs = format!(":500{}", "*ag:9".repeat(50));
        assert_eq!(identical_windows(&cs, 0, 1000, false, 95.0), vec![(1, 620)]);
        assert_eq!(identical_windows(&cs, 0, 1000, true, 95.0), vec![(381, 1000)]);
        assert_eq!(identical_windows(&cs, 100, 1100, false, 95.0), vec![(101, 720)]);
    }

    #[test]
    fn windows_count_gaps() {
        assert_eq!(identical_windows(":200", 0, 200, false, 95.0), vec![(1, 200)]); //shorter than the window
        assert!(identical_windows(&format!(":100-{}:100", "a".repeat(20)), 0, 200, false, 95.0).is_empty());
        assert!(identical_windows(&format!(":100+{}:100", "a".repeat(20)), 0, 220, false, 95.0).is_empty());
    }
}
