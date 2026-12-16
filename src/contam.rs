//kore estimate: species choice, completeness, contamination and the reports. The steps and their numbers: docs/code.md
use crate::cli::*;
use crate::consts::*;
use crate::estimate::{Hit, SpeciesMatch, best_lcb_identities, build_aligner, create_tsv, genome_name, map_genome, map_lcb, map_lcb_full,
                      nucleotide_completeness, species_match, calibration, divergence_reference};
use crate::aggregate::*;
use crate::util::*;

use log::*;

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use minimap2::{Aligner, Built};

pub struct Foreign {
    pub species: String,
    pub breadth: f64,
    pub lcbs: usize,
    pub estimate: f64,
    pub regions: usize,
    pub region_bp: usize,
    pub called: bool,
}

pub struct Result {
    pub genome: String,
    pub species: String,
    pub species_source: &'static str,
    pub species_coverage: f64,
    pub species_match: SpeciesMatch,
    pub foreign_assessed: bool, //false for --species / --core: other species are not looked for
    pub completeness: f64,
    pub redundancy: f64,
    pub second_copy_identity: Option<f64>,
    pub foreign: Vec<Foreign>,
    pub lcbs_found: usize, //core LCBs whose best alignment (>= MIN_ALN_IDENTITY) covers >= SPECIES_MATCH_MIN_COVERAGE of the LCB
    pub divergence: Option<(f64, f64)>, //(median, sd) over found core LCBs of 100 - identity of the LCB's best alignment
    pub assembly_bp: usize,
    pub genome_size: f64, //median genome size of the species' build genomes (NaN when unknown)
    pub genome_size_min: f64, //shortest build genome of the species (NaN when unknown)
    pub divergence_ref: Option<f64>, //species divergence reference (estimate::divergence_reference), None without calibration
    pub genome_size_max: f64, //longest build genome of the species (NaN when unknown)
    pub core: Arc<Vec<FastaRecord>>,
    pub hits: Vec<Vec<Hit>>,
}

impl Result {
    pub fn foreign_contamination(&self) -> f64 {
        self.foreign.iter().filter(|f| f.called).map(|f| f.estimate).sum::<f64>() + 0.0 //+0.0: no "-0" when empty
    }
    pub fn contamination(&self) -> f64 {
        self.redundancy + self.foreign_contamination()
    }
}

//core bp at depth >= 1 and >= 2 (1-based inclusive hits on LCB coordinates), and the median (bp-weighted) identity
//of the lower copy where depth >= 2
//how far the assembly is from the core: per found LCB (best alignment covering >= SPECIES_MATCH_MIN_COVERAGE), 100 - identity of
//its best alignment; (median, population sd) over found LCBs. Small for a typical member of the species; a higher median for a
//divergent lineage, a higher sd for a mosaic (recombinant or mixed) assembly.
fn found_count(core: &[FastaRecord], hits: &[Vec<Hit>]) -> usize {
    best_lcb_identities(core, hits).iter().filter(|x| x.is_some()).count()
}

fn core_divergence(core: &[FastaRecord], hits: &[Vec<Hit>]) -> Option<(f64, f64)> {
    let mut d: Vec<f64> = best_lcb_identities(core, hits).into_iter().flatten().map(|id| 100.0 - id).collect();
    if d.is_empty() {
        return None;
    }
    let mean = d.iter().sum::<f64>() / d.len() as f64;
    let sd = (d.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / d.len() as f64).sqrt();
    Some((percentile(&mut d, 50.0), sd))
}

pub fn depth_stats(hits: &[Vec<Hit>]) -> (usize, usize, Option<f64>) {
    let (mut cov1, mut cov2) = (0usize, 0usize);
    let mut second: Vec<(usize, f64)> = Vec::new();
    for lcb_hits in hits {
        let mut ev: Vec<(usize, i32, f64)> = Vec::new(); //(position, +1 start / -1 end, identity), half-open
        for h in lcb_hits {
            ev.push((h.lcb_start - 1, 1, h.identity));
            ev.push((h.lcb_end, -1, h.identity));
        }
        ev.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut active: Vec<f64> = Vec::new();
        let mut last = 0usize;
        for (pos, kind, id) in ev {
            if pos > last && !active.is_empty() {
                cov1 += pos - last;
                if active.len() >= 2 {
                    cov2 += pos - last;
                    let mut a = active.clone();
                    a.sort_by(|x, y| y.total_cmp(x));
                    second.push((pos - last, a[1]));
                }
            }
            if kind == 1 {
                active.push(id);
            } else if let Some(i) = active.iter().position(|&x| x == id) {
                active.remove(i);
            }
            last = pos;
        }
    }
    let median = if second.is_empty() {
        None
    } else {
        second.sort_by(|a, b| a.1.total_cmp(&b.1));
        let half = second.iter().map(|s| s.0).sum::<usize>() as f64 / 2.0;
        let mut acc = 0.0;
        second.iter().find(|s| { acc += s.0 as f64; acc >= half }).map(|s| s.1)
    };
    (cov1, cov2, median)
}

fn subtract(iv: &[(usize, usize)], mask: &[(usize, usize)]) -> usize {
    //bp of merged 1-based inclusive intervals iv not covered by merged mask
    let mut total = 0;
    for &(a, b) in iv {
        let mut covered = 0;
        for &(ma, mb) in mask {
            let (s, e) = (a.max(ma), b.min(mb));
            if s <= e {
                covered += e - s + 1;
            }
        }
        total += (b - a + 1).saturating_sub(covered);
    }
    total
}

//an alignment of a candidate species' core to the assembly; coordinates 1-based, inclusive
struct CoreHit {
    contig: usize, //index of the contig in the assembly
    start: usize, //on the contig
    end: usize,
    rev: bool,
    species: usize, //index in the db species list
    lcb: String, //<species>|<lcb>, as in the masks
    lcb_start: usize, //on the LCB
    lcb_end: usize,
    block: usize,
    matches: usize,
}

impl CoreHit {
    fn identity(&self) -> f64 {
        100.0 * self.matches as f64 / self.block as f64
    }
    //the part of the alignment within a region, bases and matches in proportion
    fn within(&self, r: &Region) -> Option<CoreHit> {
        let (start, end) = (r.start.max(self.start), r.end.min(self.end));
        if r.contig != self.contig || end < start {
            return None;
        }
        let len = (self.end - self.start + 1) as f64;
        let (from, to) = ((start - self.start) as f64 / len, (end - self.start + 1) as f64 / len);
        let (from, to) = if self.rev { (1.0 - to, 1.0 - from) } else { (from, to) };
        let lcb_len = (self.lcb_end - self.lcb_start + 1) as f64;
        let lcb_start = self.lcb_start + (from * lcb_len).round() as usize;
        let lcb_end = (self.lcb_start + (to * lcb_len).round() as usize - 1).min(self.lcb_end);
        (lcb_end >= lcb_start).then(|| CoreHit {
            start, end, lcb_start, lcb_end, lcb: self.lcb.clone(), contig: self.contig, rev: self.rev, species: self.species,
            block: (self.block as f64 * (to - from)).round().max(1.0) as usize,
            matches: (self.matches as f64 * (to - from)).round() as usize,
        })
    }
}

//part of a contig, 1-based, inclusive
#[derive(Debug, PartialEq)]
struct Region {
    contig: usize,
    start: usize,
    end: usize,
}

const CORE_CACHE: usize = 600; //cores kept in memory (~2.5 MB each)

struct Db {
    dir: PathBuf,
    species: Vec<DbSpecies>,
    index: HashMap<String, usize>,
    sketch: crate::sketch::Sketch,
    cores: Mutex<HashMap<usize, Arc<Vec<FastaRecord>>>>,
    cal: Mutex<HashMap<usize, Arc<(Vec<f64>, Vec<Option<f64>>)>>>,
    divref: Mutex<HashMap<usize, Option<f64>>>,
    masks: Mutex<HashMap<usize, Arc<HashMap<String, Vec<(usize, usize)>>>>>,
}

impl Db {
    fn core(&self, sp: usize) -> Arc<Vec<FastaRecord>> {
        let mut c = self.cores.lock().unwrap();
        if c.len() >= CORE_CACHE && !c.contains_key(&sp) {
            c.clear(); //bounded memory over many species (sketch screen: ~25 candidate cores per assembly)
        }
        c.entry(sp).or_insert_with(|| Arc::new(read_fasta(
            &core_path(&self.dir, &self.species[sp].name)))).clone()
    }
    //(species-match bars, own-genome median identity) per LCB
    fn cal(&self, sp: usize) -> Arc<(Vec<f64>, Vec<Option<f64>>)> {
        let core = self.core(sp);
        let mut c = self.cal.lock().unwrap();
        c.entry(sp).or_insert_with(|| Arc::new(calibration(&core_path(&self.dir, &self.species[sp].name), &core))).clone()
    }
    fn div_ref(&self, sp: usize) -> Option<f64> {
        let mut c = self.divref.lock().unwrap();
        *c.entry(sp).or_insert_with(|| divergence_reference(&core_path(&self.dir, &self.species[sp].name)))
    }
    fn mask(&self, sp: usize) -> Arc<HashMap<String, Vec<(usize, usize)>>> {
        let mut m = self.masks.lock().unwrap();
        m.entry(sp).or_insert_with(|| {
            let raw = read_mask(&self.dir, &self.species[sp].name);
            Arc::new(raw.into_iter().map(|(k, v)| (k, merge_intervals(&v))).collect())
        }).clone()
    }
}

//candidate cores mapped onto the assembly: all hits of every mapped species (species scan, foreign regions) and the
//per-LCB hits of the species candidates (verification, completeness)
struct Scan {
    hits: Vec<CoreHit>,
    core_hits: HashMap<usize, Vec<Vec<Hit>>>,
}

impl Scan {
    //map each species' core; keep: its per-LCB hits are kept too (the species may be chosen)
    fn add(&mut self, db: &Db, species: &[usize], aligner: &Aligner<Built>, contig_idx: &HashMap<&str, usize>, threads: usize, keep: bool) {
        for &c in species {
            let core_c = db.core(c);
            let full = par_map(&core_c, threads, |l| map_lcb_full(aligner, l));
            for (l, lh) in core_c.iter().zip(&full) {
                for (h, block, matches, rev) in lh {
                    if let Some(&ci) = contig_idx.get(h.contig.as_str()) {
                        self.hits.push(CoreHit { contig: ci, start: h.start, end: h.end, rev: *rev, species: c, lcb: format!("{}{}{}", db.species[c].name, DB_SEP, l.id()),
                            lcb_start: h.lcb_start, lcb_end: h.lcb_end, block: *block, matches: *matches });
                    }
                }
            }
            if keep {
                self.core_hits.insert(c, full.into_iter().map(|lh| lh.into_iter().map(|x| x.0).collect()).collect());
            }
        }
    }

    //map species only onto the stretches of the assembly the target's core does not cover (>= FOREIGN_MIN_REGION bp, cut out of
    //the contigs): a foreign region can be nowhere else. Hits are kept at their position on the contig
    fn add_uncovered(&mut self, db: &Db, species: &[usize], contigs: &[FastaRecord], target: usize, genome: &str, threads: usize) {
        if species.is_empty() {
            return;
        }
        let mut own: Vec<Vec<(usize, usize)>> = vec![Vec::new(); contigs.len()];
        for h in self.hits.iter().filter(|h| h.species == target) {
            own[h.contig].push((h.start, h.end));
        }
        let pieces = uncovered(&own, contigs);
        debug!("{}: contaminant candidates onto {} uncovered stretches, {} of {} bp", genome_name(genome), pieces.len(),
               pieces.iter().map(|p| p.end - p.start + 1).sum::<usize>(), contigs.iter().map(|c| c.seq.len()).sum::<usize>());
        if pieces.is_empty() {
            return;
        }
        let names: Vec<String> = (0..pieces.len()).map(|i| i.to_string()).collect();
        let idx: HashMap<&str, usize> = names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
        let first = self.hits.len();
        self.add(db, species, &pieces_aligner(contigs, &pieces, genome, threads), &idx, threads, false);
        for h in &mut self.hits[first..] {
            let p = &pieces[h.contig];
            h.contig = p.contig;
            h.start += p.start - 1;
            h.end += p.start - 1;
        }
    }
}

//stretches of the contigs outside the target's alignments, >= FOREIGN_MIN_REGION bp
fn uncovered(own: &[Vec<(usize, usize)>], contigs: &[FastaRecord]) -> Vec<Region> {
    let mut out = Vec::new();
    for (contig, c) in contigs.iter().enumerate() {
        let mut from = 1;
        for (a, b) in merge_intervals(&own[contig]) {
            if a > from {
                out.push(Region { contig, start: from, end: a - 1 });
            }
            from = from.max(b + 1);
        }
        out.push(Region { contig, start: from, end: c.seq.len() });
    }
    out.retain(|r| r.end + 1 >= r.start + FOREIGN_MIN_REGION);
    out
}

//minimap2 index of stretches of the contigs, named by their index (through a temporary FASTA: the minimap2 crate cannot index
//several sequences from memory)
fn pieces_aligner(contigs: &[FastaRecord], pieces: &[Region], genome: &str, threads: usize) -> Aligner<Built> {
    static N: AtomicUsize = AtomicUsize::new(0);
    let tmp = std::env::temp_dir().join(format!("kore_{}_{}_{}.fa", std::process::id(), N.fetch_add(1, Ordering::Relaxed), genome_name(genome)));
    let written = (|| -> std::io::Result<()> {
        let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp)?);
        for (i, p) in pieces.iter().enumerate() {
            writeln!(w, ">{}", i)?;
            w.write_all(&contigs[p.contig].seq[p.start - 1..p.end])?;
            writeln!(w)?;
        }
        w.flush()
    })();
    if let Err(e) = written {
        error!("Unable to write {}: {}", tmp.display(), e);
        std::process::exit(1);
    }
    let aligner = build_aligner(tmp.to_str().unwrap(), threads);
    let _ = std::fs::remove_file(&tmp);
    aligner
}

//the species call from the scan: None when no core aligns at >= SPECIES_IDENTITY (and no species is given)
struct Pick {
    target: usize,
    target_match: SpeciesMatch,
    coverage: f64,
    hits: Vec<Vec<Hit>>,
}

//(species candidates, contaminant candidates) from the sketch (docs/code.md, step 1)
fn candidates(db: &Db, contigs: &[FastaRecord], given: Option<usize>, genome: &str) -> (Vec<usize>, Vec<usize>) {
    let matches = db.sketch.matches(contigs);
    let screened = db.sketch.screen(&matches, SKETCH_SPECIES_CANDIDATES);
    let mut species: Vec<usize> = screened.iter().map(|c| c.0).collect();
    if let Some(g) = given {
        if !species.contains(&g) {
            species.push(g);
        }
    }
    let reassigned = db.sketch.reassigned(&matches);
    let contaminants: Vec<usize> = reassigned.iter().filter(|c| c.1 >= SKETCH_CONTAMINANT_CONTAINMENT && !species.contains(&c.0))
        .map(|c| c.0).take(SKETCH_CANDIDATES.saturating_sub(species.len())).collect();
    debug!("{}: species candidates {} | contaminant candidates {}", genome_name(genome),
           screened.iter().map(|c| format!("{}={:.4}", db.species[c.0].name, c.2)).collect::<Vec<_>>().join(","),
           reassigned.iter().filter(|c| contaminants.contains(&c.0)).map(|c| format!("{}={:.4}", db.species[c.0].name, c.1))
               .collect::<Vec<_>>().join(","));
    (species, contaminants)
}

//species choice from the scan (docs/code.md, step 2)
fn pick_species(db: &Db, genome: &str, threads: usize, given: Option<usize>, scan: &Scan, aligner: &Aligner<Built>) -> Option<Pick> {
    //species coverage at >= SPECIES_IDENTITY
    let mut by_lcb: HashMap<(usize, &str), Vec<(usize, usize)>> = HashMap::new();
    for h in scan.hits.iter().filter(|h| h.identity() >= SPECIES_IDENTITY) {
        by_lcb.entry((h.species, h.lcb.as_str())).or_default().push((h.lcb_start, h.lcb_end));
    }
    let mut covered = vec![0usize; db.species.len()];
    for ((sp, _), iv) in &by_lcb {
        covered[*sp] += covered_bp(iv);
    }
    let coverage = |sp: usize| 100.0 * covered[sp] as f64 / db.species[sp].core_bp.max(1) as f64;
    let mut order: Vec<usize> = (0..db.species.len()).filter(|&s| covered[s] > 0).collect();
    order.sort_by(|&a, &b| coverage(b).total_cmp(&coverage(a)));
    if order.is_empty() && given.is_none() {
        return None;
    }
    //(candidates, sister species of the best-covered one verified only without a confident match among the candidates)
    let (candidates, extra): (Vec<usize>, Vec<usize>) = match given {
        Some(sp) => (vec![sp], Vec::new()),
        None => {
            let top = coverage(order[0]);
            let c: Vec<usize> = order.iter().copied().enumerate()
                .take_while(|(i, s)| *i < SPECIES_CANDIDATES || (*i < 2 * SPECIES_CANDIDATES && coverage(*s) >= SPECIES_CANDIDATE_FRACTION * top))
                .map(|(_, s)| s).collect();
            //same genus as any candidate, most scan coverage first, then those the scan missed (a GTDB split can put the
            //best-covered sister in another genus, e.g. ECMA0423 sp047199055 for E. coli)
            let genera: HashSet<&str> = c.iter().map(|&s| db.species[s].genus.as_str()).filter(|g| !g.is_empty()).collect();
            let in_scan: HashSet<usize> = order.iter().copied().collect();
            let extra: Vec<usize> = order.iter().copied().chain((0..db.species.len()).filter(|s| !in_scan.contains(s)))
                .filter(|&s| genera.contains(db.species[s].genus.as_str()) && !c.contains(&s))
                .take(SPECIES_GENUS_CANDIDATES).collect();
            (c, extra)
        }
    };
    //verify candidates core -> assembly. The candidates competing for the species are those whose alignments fall on the
    //same assembly bases as the best-covered candidate's (SPECIES_SHARED_SEQUENCE: sister species do, a contaminant does
    //not). Among them, the species is the one passing the species check with the highest match percent (share of found
    //LCBs passing their calibrated bars), then the most identical found LCBs: identity of each LCB's best hit, weighted by
    //LCB length (an ANI over the core). Measured on found LCBs only, so incompleteness does not matter. Identity alone
    //favoured sisters whose core is the conserved backbone of the genus (e.g. S. enterica over S. diarizonae); identity
    //relative to each species' own median identity favoured diverse species.
    struct Cand { sp: usize, identity: f64, covered: f64, m: SpeciesMatch, hits: Vec<Vec<Hit>>, on: HashMap<String, Vec<(usize, usize)>> }
    let verify = |c: usize| -> Cand {
        let core_c = db.core(c);
        let cal = db.cal(c);
        let hits_c: Vec<Vec<Hit>> = match scan.core_hits.get(&c) {
            Some(h) => h.iter().map(|lh| lh.iter().map(|x| Hit { contig: x.contig.clone(), start: x.start, end: x.end,
                lcb_start: x.lcb_start, lcb_end: x.lcb_end, identity: x.identity }).collect()).collect(),
            None => par_map(&core_c, threads, |l| map_lcb(aligner, l)),
        };
        let (mut num, mut den) = (0.0, 0.0);
        for (lcb, id) in core_c.iter().zip(best_lcb_identities(&core_c, &hits_c)) {
            if let Some(id) = id {
                num += lcb.seq.len() as f64 * id;
                den += lcb.seq.len() as f64;
            }
        }
        let identity = if den > 0.0 { num / den } else { f64::NEG_INFINITY };
        let mut on: HashMap<String, Vec<(usize, usize)>> = HashMap::new();
        for h in hits_c.iter().flatten() {
            on.entry(h.contig.clone()).or_default().push((h.start, h.end));
        }
        for iv in on.values_mut() {
            *iv = merge_intervals(iv);
        }
        let covered = nucleotide_completeness(&core_c, &hits_c);
        let m = species_match(&core_c, &hits_c, &cal.0);
        debug!("{}: candidate {} scan {:.2}% covered {:.2}% identity {:.3} over {} LCBs, match {:.1}% ({})", genome_name(genome),
               db.species[c].name, coverage(c), covered, identity, m.found, m.percent, m.matched());
        Cand { sp: c, identity, covered, m, hits: hits_c, on }
    };
    let mut cands: Vec<Cand> = candidates.iter().map(|&c| verify(c)).collect();
    let confident = cands.iter().any(|c| c.m.matched() && c.m.percent >= SPECIES_CONFIDENT_MATCH);
    if !confident && !extra.is_empty() {
        debug!("{}: no candidate matched at >= {}%, verifying {} more of the genus", genome_name(genome), SPECIES_CONFIDENT_MATCH, extra.len());
        cands.extend(extra.iter().map(|&c| verify(c)));
    }
    let top = cands.iter().enumerate().max_by(|a, b| a.1.covered.total_cmp(&b.1.covered)).map(|(i, _)| i)?;
    let shared = |c: &Cand| -> f64 {
        let own: usize = c.on.values().map(|iv| covered_bp(iv)).sum();
        let both: usize = c.on.iter().map(|(ctg, iv)| cands[top].on.get(ctg)
            .map_or(0, |t| covered_bp(&intersect_intervals(iv, t)))).sum();
        let top_own: usize = cands[top].on.values().map(|iv| covered_bp(iv)).sum();
        both as f64 / own.min(top_own).max(1) as f64 //relative to the smaller footprint: a small core is a subset of a large one
    };
    let keep: Vec<bool> = cands.iter().enumerate().map(|(i, c)| i == top || shared(c) >= SPECIES_SHARED_SEQUENCE).collect();
    let mut cands: Vec<Cand> = cands.into_iter().zip(keep).filter(|(_, k)| *k).map(|(c, _)| c).collect();
    //species passing the check: the one whose LCBs pass their calibrated bars most often, then the most identical. Identity
    //alone (over each one's own found LCBs) favours a sister whose core is only the conserved backbone of the genus.
    cands.sort_by(|a, b| b.m.matched().cmp(&a.m.matched()).then(b.m.percent.total_cmp(&a.m.percent))
        .then(b.identity.total_cmp(&a.identity)));
    let best = cands.into_iter().next()?;
    Some(Pick { target: best.sp, target_match: best.m, coverage: coverage(best.sp), hits: best.hits })
}

//parts of an alignment outside the mask, on the contig (1-based, inclusive)
fn unmasked(h: &CoreHit, mask: &[(usize, usize)]) -> Vec<(usize, usize)> {
    let scale = (h.end - h.start + 1) as f64 / (h.lcb_end - h.lcb_start + 1) as f64;
    let mut out = Vec::new();
    let mut part = |from: usize, to: usize| { //LCB positions
        if to < from {
            return;
        }
        let (a, b) = (((from - h.lcb_start) as f64 * scale) as usize, ((to - h.lcb_start + 1) as f64 * scale) as usize);
        if b > a {
            out.push(if h.rev { (h.end + 1 - b, h.end - a) } else { (h.start + a, h.start + b - 1) });
        }
    };
    let mut from = h.lcb_start;
    for &(a, b) in mask.iter().filter(|m| m.1 >= h.lcb_start && m.0 <= h.lcb_end) {
        part(from, a.saturating_sub(1));
        from = from.max(b + 1);
    }
    part(from, h.lcb_end);
    out
}

//foreign regions (docs/code.md, step 4), in contig order: where a foreign core aligns at >= FOREIGN_IDENTITY outside the mask and
//the target's core does not align. mask: the target's, per relative LCB
fn foreign_regions(hits: &[CoreHit], target: usize, n_contigs: usize, mask: &HashMap<String, Vec<(usize, usize)>>) -> Vec<Region> {
    let mut own: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n_contigs];
    let mut other: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n_contigs];
    for h in hits {
        if h.species == target {
            own[h.contig].push((h.start, h.end));
        } else if h.identity() >= FOREIGN_IDENTITY {
            other[h.contig].extend(unmasked(h, mask.get(&h.lcb).map_or(&[], |m| m.as_slice())));
        }
    }
    let mut regions = Vec::new();
    for contig in 0..n_contigs {
        let own = merge_intervals(&own[contig]);
        for (start, end) in merge_intervals(&other[contig]) {
            let mut from = start;
            for &(a, b) in own.iter().filter(|o| o.1 >= start && o.0 <= end) {
                if a > from {
                    regions.push(Region { contig, start: from, end: a - 1 });
                }
                from = from.max(b + 1);
            }
            if from <= end {
                regions.push(Region { contig, start: from, end });
            }
        }
    }
    regions.retain(|r| r.end - r.start + 1 >= FOREIGN_MIN_REGION);
    regions
}

//given: the species (--species), the only candidate; otherwise the species is detected
fn analyse(db: &Db, genome: &str, threads: usize, args: &EstimateArgs, given: Option<usize>) -> Option<Result> {
    let contigs = read_fasta(Path::new(genome));
    let assembly_bp: usize = contigs.iter().map(|c| c.seq.len()).sum();
    let genome_aligner = build_aligner(genome, threads);
    let contig_idx: HashMap<&str, usize> = contigs.iter().enumerate().map(|(i, c)| (c.id(), i)).collect();
    //species candidates onto the whole assembly and the species chosen among them; without a species match, the
    //contaminant candidates onto the whole assembly too and the species chosen among all (docs/code.md, step 1)
    let (species_cands, mut contaminant_cands) = candidates(db, &contigs, given, genome);
    let mut scan = Scan { hits: Vec::new(), core_hits: HashMap::new() };
    scan.add(db, &species_cands, &genome_aligner, &contig_idx, threads, true);
    let mut pick = pick_species(db, genome, threads, given, &scan, &genome_aligner);
    if !contaminant_cands.is_empty() && !pick.as_ref().is_some_and(|p| p.target_match.matched()) {
        debug!("{}: no species match among the species candidates: contaminant candidates mapped onto the whole assembly", genome_name(genome));
        scan.add(db, &contaminant_cands, &genome_aligner, &contig_idx, threads, true);
        contaminant_cands.clear();
        pick = pick_species(db, genome, threads, given, &scan, &genome_aligner);
    }
    let source = if given.is_some() { "given" } else { "detected" };
    let Some(Pick { target, target_match, coverage: species_coverage, hits: all_hits }) = pick else {
        warn!("{}: does not match any species in the kore db (no core aligned at >= {}% identity); estimates reported as {}",
              genome_name(genome), SPECIES_IDENTITY, NO_MATCH);
        return Some(Result {
            genome: genome_name(genome), species: "none".into(), species_source: "detected", species_coverage: 0.0,
            species_match: SpeciesMatch { found: 0, percent: 0.0 }, foreign_assessed: true, completeness: 0.0,
            redundancy: 0.0, second_copy_identity: None, foreign: Vec::new(), lcbs_found: 0, divergence: None,
            assembly_bp, genome_size: f64::NAN, genome_size_min: f64::NAN, divergence_ref: None, genome_size_max: f64::NAN, core: Arc::new(Vec::new()), hits: Vec::new(),
        });
    };
    if !target_match.matched() {
        let what = if given.is_some() { format!("the species {}", db.species[target].name) }
                   else { format!("any species in the kore db (closest: {})", db.species[target].name) };
        warn_no_match(genome, &what, &target_match);
    }
    drop(genome_aligner);
    scan.add_uncovered(db, &contaminant_cands, &contigs, target, genome, threads);

    //foreign regions (docs/code.md, step 4), each with the species matching it at the highest bp-weighted identity
    let mask = db.mask(target);
    let regions = foreign_regions(&scan.hits, target, contigs.len(), &mask);
    let mut foreign_hits: Vec<Vec<&CoreHit>> = vec![Vec::new(); contigs.len()];
    for h in scan.hits.iter().filter(|h| h.species != target) {
        foreign_hits[h.contig].push(h);
    }
    let mut of_species: HashMap<usize, (Vec<&Region>, HashMap<String, Vec<(usize, usize)>>)> = HashMap::new(); //regions, covered LCB parts
    for r in &regions {
        let hits: Vec<CoreHit> = foreign_hits[r.contig].iter().filter_map(|h| h.within(r)).collect();
        let mut sums: BTreeMap<usize, (usize, usize)> = BTreeMap::new(); //species -> aligned bp, matches
        for h in &hits {
            let e = sums.entry(h.species).or_insert((0, 0));
            e.0 += h.block;
            e.1 += h.matches;
        }
        //ties (sister species with identical core segments): the longer alignment, then the lower species index
        let mut best: Option<(usize, f64, usize)> = None;
        for (sp, (bp, matches)) in sums.into_iter().filter(|(_, (bp, _))| *bp >= FOREIGN_MIN_REGION) {
            let identity = 100.0 * matches as f64 / bp as f64;
            if best.is_none_or(|(_, i, b)| identity > i || (identity == i && bp > b)) {
                best = Some((sp, identity, bp));
            }
        }
        let Some((sp, ..)) = best else { continue };
        let e = of_species.entry(sp).or_default();
        e.0.push(r);
        for h in hits.into_iter().filter(|h| h.species == sp && h.identity() >= FOREIGN_IDENTITY) {
            e.1.entry(h.lcb).or_default().push((h.lcb_start, h.lcb_end));
        }
    }

    //foreign species on their diagnostic core
    let mut masked_bp = vec![0usize; db.species.len()];
    for (lcb, iv) in mask.iter() {
        if let Some(sp) = lcb.split(DB_SEP).next().and_then(|s| db.index.get(s)) {
            masked_bp[*sp] += iv.iter().map(|(a, b)| b - a + 1).sum::<usize>();
        }
    }
    let g_target = db.species[target].genome_size.max(1.0);
    let mut foreign: Vec<Foreign> = Vec::new();
    for (sp, (won, lcbs)) in &of_species {
        let diagnostic = db.species[*sp].core_bp.saturating_sub(masked_bp[*sp]);
        if diagnostic < MIN_DIAGNOSTIC_BP {
            continue; //(almost) all of this core is carried by the target's genomes: cannot be told apart
        }
        let empty = Vec::new();
        let mut cov = 0;
        let mut n_lcbs = 0;
        for (lcb, iv) in lcbs {
            let d = subtract(&merge_intervals(iv), mask.get(lcb).unwrap_or(&empty));
            cov += d;
            n_lcbs += (d >= CALL_LCB_BP) as usize;
        }
        if cov == 0 {
            continue;
        }
        let breadth = 100.0 * cov as f64 / diagnostic as f64;
        foreign.push(Foreign {
            species: db.species[*sp].name.clone(), breadth, lcbs: n_lcbs,
            estimate: 100.0 * cov as f64 / db.species[*sp].core_bp as f64 * db.species[*sp].genome_size / g_target,
            regions: won.len(), region_bp: won.iter().map(|r| r.end - r.start + 1).sum(),
            called: breadth >= args.call_breadth && n_lcbs >= args.call_lcbs,
        });
    }
    foreign.sort_by(|a, b| b.breadth.total_cmp(&a.breadth));

    //completeness and redundancy: every alignment of the target core
    let core = db.core(target);
    let core_bp: usize = core.iter().map(|l| l.seq.len()).sum();
    let (_, cov2, second) = depth_stats(&all_hits);

    Some(Result {
        genome: genome_name(genome), species: db.species[target].name.clone(), species_source: source,
        species_coverage, species_match: target_match, foreign_assessed: true, completeness: nucleotide_completeness(&core, &all_hits),
        redundancy: 100.0 * cov2 as f64 / core_bp.max(1) as f64,
        second_copy_identity: second, foreign, lcbs_found: found_count(&core, &all_hits), divergence: core_divergence(&core, &all_hits), assembly_bp,
        genome_size: db.species[target].genome_size, divergence_ref: db.div_ref(target), genome_size_min: db.species[target].genome_size_min, genome_size_max: db.species[target].genome_size_max, core, hits: all_hits,
    })
}

fn warn_no_match(genome: &str, what: &str, m: &SpeciesMatch) {
    warn!("{}: does not match {} ({:.1}% of {} found LCBs as identical as in the species' own genomes; {}% needed); \
           estimates reported as {}", genome_name(genome), what, m.percent, m.found,
           if m.found < SPECIES_MATCH_FEW_LCBS { SPECIES_MATCH_FEW_FRACTION } else { SPECIES_MATCH_FRACTION }, NO_MATCH);
}

//--species / --core: one core only. Completeness and same-species redundancy; no species detection and no search for
//other species (foreign contamination is not assessed). sizes: the species' (median, shortest, longest) genome length, if known.
pub fn analyse_single(core: &Arc<Vec<FastaRecord>>, bars: &[f64], species: &str, source: &'static str, sizes: (f64, f64, f64), div_ref: Option<f64>, genome: &str,
                      threads: usize) -> Result {
    let assembly_bp: usize = read_fasta(Path::new(genome)).iter().map(|c| c.seq.len()).sum();
    let hits = map_genome(genome, core, threads);
    let m = species_match(core, &hits, bars);
    if !m.matched() {
        warn_no_match(genome, &format!("the species {}", species), &m);
    }
    let core_bp: usize = core.iter().map(|l| l.seq.len()).sum();
    let (cov1, cov2, second) = depth_stats(&hits);
    Result {
        genome: genome_name(genome), species: species.to_string(), species_source: source,
        species_coverage: 100.0 * cov1 as f64 / core_bp.max(1) as f64, species_match: m, foreign_assessed: false,
        completeness: nucleotide_completeness(core, &hits),
        redundancy: 100.0 * cov2 as f64 / core_bp.max(1) as f64, second_copy_identity: second, foreign: Vec::new(),
        lcbs_found: found_count(core, &hits), divergence: core_divergence(core, &hits), assembly_bp, genome_size: sizes.0, divergence_ref: div_ref, genome_size_min: sizes.1, genome_size_max: sizes.2, core: core.clone(), hits,
    }
}

//runs f on every genome, n at a time with the threads split between them, keeping input order
//genomes in parallel: --parallel (default: one per thread), each with threads / parallel threads
pub fn run_all<F>(genomes: &[String], threads: usize, parallel: Option<usize>, f: F) -> Vec<Result>
where F: Fn(&str, usize) -> Option<Result> + Sync {
    let n_parallel = genomes.len().min(parallel.unwrap_or(threads).min(threads)).max(1);
    let threads_per = (threads / n_parallel).max(1);
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<Result>>> = Mutex::new((0..genomes.len()).map(|_| None).collect());
    thread::scope(|s| {
        for _ in 0..n_parallel {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::SeqCst);
                if i >= genomes.len() {
                    break;
                }
                if let Some(r) = f(&genomes[i], threads_per) {
                    if r.species_match.matched() {
                        let other = if r.foreign_assessed {
                            format!(", foreign {:.2}%{}", r.foreign_contamination(),
                                    r.foreign.iter().filter(|x| x.called).map(|x| format!(" {}", x.species)).collect::<String>())
                        } else { String::new() };
                        info!("{}: {} ({}), {:.2}% complete, {:.2}% contamination (redundancy {:.2}%{})",
                              r.genome, r.species, r.species_source, r.completeness, r.contamination(), r.redundancy, other);
                    }
                    results.lock().unwrap()[i] = Some(r);
                }
            });
        }
    });
    results.into_inner().unwrap().into_iter().flatten().collect()
}

//report.tsv (one row per assembly), contaminants.tsv (whole db only) and, with alignments, alignments.tsv
pub fn write_report(results: &[Result], out: &Path, alignments: bool) {
    let na = NO_MATCH;
    let f4 = |x: f64| format!("{:.4}", x); //fractions and ratios
    let f2 = |x: f64| format!("{:.2}", x); //percentages
    let mut r_out = create_tsv(&out.join(REPORT_TSV));
    writeln!(r_out, "genome\tspecies\tspecies_source\tkore_species_match_percent\tclosest_species\tkore_completeness\tkore_lcbs_found\t\
                     kore_contamination\tkore_contamination_redundant\tkore_contamination_redundant_identity\tkore_contamination_foreign\t\
                     kore_contamination_foreign_species\tkore_divergence_median\tkore_divergence_sd\tkore_divergence_flag\tassembly_bp\tkore_length_ratio\t\
                     kore_length_flag\tcore_bp\tkore_core_fraction\tkore_core_fraction_expected\tkore_core_fraction_flag").unwrap();
    let whole_db = results.iter().any(|r| r.foreign_assessed);
    let mut f = whole_db.then(|| {
        let mut f = create_tsv(&out.join(CONTAMINANTS_TSV));
        writeln!(f, "genome\ttarget_species\tspecies\tdiagnostic_breadth\tlcbs\testimate\tregions\tregion_bp\tcalled").unwrap();
        f
    });
    let mut a = alignments.then(|| {
        let mut a = create_tsv(&out.join(ALIGNMENTS_TSV));
        writeln!(a, "genome\tlcb\tcontig\tstart\tend\tcoverage\tidentity").unwrap();
        a
    });
    for r in results {
        let pct = r.species_match.percent;
        if !r.species_match.matched() {
            //not the given species / no species in the db: no estimates; closest_species = the best candidate
            writeln!(r_out, "{}\t{na}\t{}\t{:.2}\t{}\t{na}\t{na}\t{na}\t{na}\t{na}\t{na}\t{na}\t{na}\t{na}\t{na}\t{}\t{na}\t{na}\t{na}\t{na}\t{na}\t{na}", r.genome,
                     r.species_source, pct, r.species, r.assembly_bp).unwrap();
            continue;
        }
        let red_id = r.second_copy_identity.filter(|_| r.redundancy >= REDUNDANT_IDENTITY_MIN).map_or(na.to_string(), f2);
        let (foreign, named) = if r.foreign_assessed {
            let named: Vec<String> = r.foreign.iter().filter(|x| x.called).map(|x| format!("{}:{:.2}", x.species, x.estimate)).collect();
            (f2(r.foreign_contamination()), if named.is_empty() { na.to_string() } else { named.join(";") })
        } else {
            (na.into(), na.into())
        };
        let (div_med, div_sd) = r.divergence.map_or((na.to_string(), na.to_string()), |(m, s)| (f2(m), f2(s)));
        //'high': far from the species core (a clade the build genomes did not sample), completeness may read low
        let div_bar = r.divergence_ref.map_or(DIVERGENCE_FLAG_FALLBACK, |d| d + DIVERGENCE_FLAG_MARGIN);
        let div_flag = r.divergence.map_or(na, |(m, _)| if m > div_bar { "high" } else { "ok" });
        let known = |x: f64| x.is_finite() && x > 0.0;
        let core_bp: usize = r.core.iter().map(|l| l.seq.len()).sum();
        //share of the assembly that is the species' core (core bp found / assembly bp), and the same for the species'
        //typical genome (core bp / median genome size): extra sequence (contamination the estimate cannot see, plasmids)
        //lowers the first below the second; lost non-core sequence raises it
        let core_found_bp = r.completeness / 100.0 * core_bp as f64;
        let core_fraction = if r.assembly_bp > 0 { f4(core_found_bp / r.assembly_bp as f64) } else { na.to_string() };
        //expected value 'median [min-max]': core bp over the median, longest and shortest build genome
        let core_fraction_expected = if !known(r.genome_size) { na.to_string() }
            else if known(r.genome_size_min) && known(r.genome_size_max) {
                format!("{} [{}-{}]", f4(core_bp as f64 / r.genome_size), f4(core_bp as f64 / r.genome_size_max), f4(core_bp as f64 / r.genome_size_min))
            } else { f4(core_bp as f64 / r.genome_size) };
        //'low' below the shortest expected fraction, with the length flag's slack: core bp / (longest build genome +
        //LENGTH_FLAG_SLACK x median); a complete assembly is 'low' about when it is 'long', but extra sequence still shows
        //in an incomplete one
        let core_fraction_flag = if known(r.genome_size) && known(r.genome_size_max) && r.assembly_bp > 0
                                    && r.completeness >= CORE_FRACTION_FLAG_MIN_COMPLETENESS {
            let lowest = core_bp as f64 / (r.genome_size_max + LENGTH_FLAG_SLACK * r.genome_size);
            if core_found_bp / (r.assembly_bp as f64) < lowest { "low" } else { "ok" }
        } else { na };
        let length_ratio = if known(r.genome_size) { f4(r.assembly_bp as f64 / r.genome_size) } else { na.to_string() };
        let length_flag = if known(r.genome_size) && known(r.genome_size_max) {
            if r.assembly_bp as f64 > r.genome_size_max + LENGTH_FLAG_SLACK * r.genome_size { "long" } else { "ok" }
        } else { na };
        writeln!(r_out, "{}\t{}\t{}\t{:.2}\t{na}\t{:.2}\t{}/{}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", r.genome, r.species,
                 r.species_source, pct, r.completeness, r.lcbs_found, r.core.len(), r.contamination(), r.redundancy, red_id, foreign, named, div_med, div_sd, div_flag,
                 r.assembly_bp, length_ratio, length_flag, core_bp, core_fraction, core_fraction_expected, core_fraction_flag).unwrap();
        if let Some(f) = f.as_mut() {
            for x in &r.foreign {
                writeln!(f, "{}\t{}\t{}\t{:.4}\t{}\t{:.4}\t{}\t{}\t{}", r.genome, r.species, x.species, x.breadth, x.lcbs, x.estimate,
                         x.regions, x.region_bp, x.called).unwrap();
            }
        }
        if let Some(a) = a.as_mut() {
            for (lcb, lh) in r.core.iter().zip(&r.hits) {
                for h in lh {
                    let cov = 100.0 * (h.lcb_end - h.lcb_start + 1) as f64 / lcb.seq.len() as f64;
                    writeln!(a, "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}", r.genome, lcb.id(), h.contig, h.start, h.end, cov, h.identity).unwrap();
                }
            }
        }
    }
    r_out.flush().unwrap();
    if let Some(mut a) = a {
        a.flush().unwrap();
    }
    if let Some(mut f) = f {
        f.flush().unwrap();
    }
    let mut files = vec![REPORT_TSV];
    if whole_db { files.push(CONTAMINANTS_TSV); }
    if alignments { files.push(ALIGNMENTS_TSV); }
    info!("Wrote {} to {}", files.join(", "), out.display());
}

//whole db: species detection (unless given) and contamination against every core.
//given: one species per genome, in genome order (--species or --species-table)
pub fn estimate_db(args: &EstimateArgs, genomes: &[String], db: &Path, given: Option<&[String]>) {
    let species = read_species(db);
    let index: HashMap<String, usize> = species.iter().enumerate().map(|(i, s)| (s.name.clone(), i)).collect();
    info!("kore v{} estimating completeness and contamination for {} genome(s) with the kore db ({} species)",
          KORE_VERSION, genomes.len(), species.len());
    let sketch = crate::sketch::Sketch::load_or_build(&db.join(SKETCH_FILE), db, &species, args.threads);
    //genome path -> given species index (a path listed twice must name the same species)
    let mut given_of: HashMap<&str, usize> = HashMap::new();
    if let Some(given) = given {
        for (g, sp) in genomes.iter().zip(given) {
            let i = *index.get(sp).unwrap_or_else(|| {
                error!("Species {} is not in {}", sp, db.join(DB_SPECIES).display());
                std::process::exit(1);
            });
            if given_of.insert(g.as_str(), i).is_some_and(|prev| prev != i) {
                error!("{} is listed with more than one species", g);
                std::process::exit(1);
            }
        }
        let mut names: Vec<&str> = given_of.values().map(|&i| species[i].name.as_str()).collect();
        names.sort();
        names.dedup();
        if names.len() == 1 {
            info!("Species given: {} (no species detection)", names[0]);
        } else {
            info!("Species given for every genome: {} species (no species detection)", names.len());
        }
    }
    let kdb = Db { dir: db.to_path_buf(), species, index, sketch, cores: Mutex::new(HashMap::new()), cal: Mutex::new(HashMap::new()), divref: Mutex::new(HashMap::new()), masks: Mutex::new(HashMap::new()) };
    let results = run_all(genomes, args.threads, args.parallel, |g, t| analyse(&kdb, g, t, args, given_of.get(g).copied()));
    write_report(&results, Path::new(&args.output), args.alignments);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hit(s: usize, e: usize, id: f64) -> Hit {
        Hit { contig: String::new(), start: 0, end: 0, lcb_start: s, lcb_end: e, identity: id }
    }

    #[test]
    fn depth_counts_second_copies() {
        //LCB covered 1-100 once, 51-100 twice (second copy at 98.5 %)
        let (c1, c2, sec) = depth_stats(&[vec![hit(1, 100, 100.0), hit(51, 100, 98.5)]]);
        assert_eq!((c1, c2), (100, 50));
        assert_eq!(sec, Some(98.5));
    }

    fn lcb(len: usize) -> FastaRecord {
        FastaRecord { header: "x".into(), seq: vec![b'A'; len] }
    }

    #[test]
    fn species_match_rule() {
        //60 LCBs of 1 kb (>= SPECIES_MATCH_FEW_LCBS found): 60 % at 99 %, the rest at 90 % -> match; 50 % -> no match
        let n = 60;
        let core: Vec<FastaRecord> = (0..n).map(|_| lcb(1000)).collect();
        let at = |n_same: usize| -> Vec<Vec<Hit>> {
            (0..n).map(|i| vec![hit(1, 1000, if i < n_same { 99.0 } else { 90.0 })]).collect()
        };
        let fixed = vec![SPECIES_MATCH_IDENTITY; n];
        assert!(species_match(&core, &at(36), &fixed).matched());
        assert!(!species_match(&core, &at(30), &fixed).matched());
        //calibrated: LCBs whose own genomes reach only 90 % get a lower bar, so 90 % hits pass there
        let mut cal = fixed.clone();
        for b in cal.iter_mut().skip(30) { *b = 90.0 - SPECIES_MATCH_MARGIN; }
        assert!(species_match(&core, &at(30), &cal).matched());
        //few found LCBs (< SPECIES_MATCH_FEW_LCBS): SPECIES_MATCH_FEW_FRACTION of them must pass (another species aligns
        //only its conserved LCBs): 10 found, 8 pass -> no match; 9 pass -> match
        let few_at = |n_found: usize, n_same: usize| -> Vec<Vec<Hit>> {
            (0..n).map(|i| if i < n_found { vec![hit(1, 1000, if i < n_same { 99.0 } else { 90.0 })] } else { vec![] }).collect()
        };
        assert!(!species_match(&core, &few_at(10, 8), &fixed).matched());
        assert!(species_match(&core, &few_at(10, 9), &fixed).matched());
        //a short 100 % hit on a conserved stretch (< 50 % of the LCB) does not make an LCB found
        let short: Vec<Vec<Hit>> = (0..n).map(|_| vec![hit(1, 300, 100.0)]).collect();
        assert_eq!(species_match(&core, &short, &fixed).found, 0);
        //fewer than SPECIES_MATCH_MIN_LCBS found LCBs: no match even if all are identical
        assert!(!species_match(&core, &few_at(5, 5), &fixed).matched());
    }

    #[test]
    fn subtract_mask() {
        assert_eq!(subtract(&[(1, 100)], &[(11, 20), (91, 200)]), 80);
        assert_eq!(subtract(&[(1, 100)], &[]), 100);
    }
}

#[cfg(test)]
mod region_tests {
    use super::*;

    //alignment of LCB "l" of a species (0 = target) to contig 0; same length on the LCB and the contig
    fn hit(species: usize, start: usize, end: usize, identity: f64) -> CoreHit {
        let block = end - start + 1;
        CoreHit { contig: 0, start, end, rev: false, species, lcb: format!("s{}|l", species), lcb_start: 1, lcb_end: block,
                  block, matches: (block as f64 * identity / 100.0).round() as usize }
    }

    fn regions(hits: &[CoreHit], mask: &[(usize, usize)]) -> Vec<(usize, usize)> {
        let mask = HashMap::from([("s1|l".to_string(), mask.to_vec())]);
        foreign_regions(hits, 0, 1, &mask).iter().map(|r| (r.start, r.end)).collect()
    }

    #[test]
    fn foreign_is_what_the_target_leaves() {
        //a contaminant joined to the target's own sequence in one contig
        assert_eq!(regions(&[hit(0, 1, 5000, 99.0), hit(1, 4001, 8000, 99.0)], &[]), vec![(5001, 8000)]);
        assert_eq!(regions(&[hit(0, 1001, 2000, 99.0), hit(1, 1, 3000, 99.0)], &[]), vec![(1, 1000), (2001, 3000)]);
    }

    #[test]
    fn uncovered_stretches() {
        let contigs: Vec<FastaRecord> = [1000, 5000, 249].iter().enumerate()
            .map(|(i, &n)| FastaRecord { header: i.to_string(), seq: vec![b'A'; n] }).collect();
        let own = vec![vec![(1, 1000)], vec![(3000, 4000), (250, 2000), (1500, 2500), (4250, 4400)], vec![]];
        //covered contig; before (249 bp, too short), between and after the alignments; contig below the minimum
        let got: Vec<_> = uncovered(&own, &contigs).iter().map(|r| (r.contig, r.start, r.end)).collect();
        assert_eq!(got, vec![(1, 2501, 2999), (1, 4401, 5000)]);
        assert_eq!(uncovered(&vec![vec![(251, 1000)], vec![(1, 5000)], vec![]], &contigs).len(), 1);
    }

    #[test]
    fn target_claims_its_place_at_any_identity() {
        assert!(regions(&[hit(0, 1, 3000, 85.0), hit(1, 1, 3000, 100.0)], &[]).is_empty());
    }

    #[test]
    fn short_or_dissimilar_is_not_foreign() {
        assert!(regions(&[hit(1, 1, 249, 100.0)], &[]).is_empty());
        assert!(regions(&[hit(1, 1, 5000, 94.0)], &[]).is_empty());
    }

    #[test]
    fn masked_sequence_is_not_foreign() {
        assert_eq!(regions(&[hit(1, 1, 3000, 99.0)], &[(1, 2000)]), vec![(2001, 3000)]);
        assert!(regions(&[hit(1, 1, 3000, 99.0)], &[(1, 3000)]).is_empty());
    }

    #[test]
    fn part_of_an_alignment_within_a_region() {
        let mut h = hit(1, 1001, 2000, 98.0);
        let r = Region { contig: 0, start: 1001, end: 1250 };
        let p = h.within(&r).unwrap();
        assert_eq!((p.lcb_start, p.lcb_end, p.block, p.matches), (1, 250, 250, 245));
        h.rev = true;
        let p = h.within(&r).unwrap();
        assert_eq!((p.lcb_start, p.lcb_end), (751, 1000));
        assert!(h.within(&Region { contig: 1, start: 1001, end: 1250 }).is_none());
    }
}
