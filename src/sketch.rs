//FracMinHash screen of the kore db cores (kore estimate with a db; consts::SCREEN_SKETCH).
//
//Each core is sketched once (canonical k-mers of length SKETCH_K whose 64-bit hash is below 2^64 / SKETCH_SCALE, i.e.
//~1 in SKETCH_SCALE k-mers); an assembly is sketched the same way. Species candidates: the SKETCH_SPECIES_CANDIDATES
//species whose cores share the largest fraction of their sketch with it (containment). Contaminant candidates: the
//other species by reassigned containment (each hash kept only by the species of highest containment having it, as
//sylph), >= SKETCH_CONTAMINANT_CONTAINMENT. Their cores are then mapped onto the assembly (contam::analyse), so no
//index of all cores is loaded; every rule after the alignments (species choice, contig assignment, masks, breadth,
//completeness) is the same as with the aggregate.
//
//  <db>/cores.sketch  binary: magic, k, scale, species count, per species (name, sketch size), then (hash, species)
//                     pairs sorted by hash. Written by kore build; built on first use when missing.
use crate::aggregate::{DbSpecies, core_path};
use crate::consts::*;
use crate::util::read_fasta;

use log::*;

use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

const MAGIC: &[u8; 8] = b"KORESK01";

pub struct Sketch {
    pub hashes: Vec<u64>,
    pub species: Vec<u32>,
    pub size: Vec<u32>, //sketch size of each species' core
}

//murmur3 64-bit finaliser
#[inline]
fn mix(mut h: u64) -> u64 {
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51afd7ed558ccd);
    h ^= h >> 33;
    h = h.wrapping_mul(0xc4ceb9fe1a85ec53);
    h ^= h >> 33;
    h
}

//hashes of the canonical k-mers of seq kept by the scale (k-mers with a non-ACGT base are skipped)
pub fn sketch_seq(seq: &[u8], out: &mut Vec<u64>) {
    let k = SKETCH_K;
    let mask: u64 = (1u64 << (2 * k)) - 1;
    let shift = 2 * (k - 1);
    let max = u64::MAX / SKETCH_SCALE;
    let (mut fwd, mut rev, mut len) = (0u64, 0u64, 0usize);
    for &b in seq {
        let c = match b {
            b'A' | b'a' => 0u64,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => {
                len = 0;
                continue;
            }
        };
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | ((3 - c) << shift);
        len += 1;
        if len >= k {
            let h = mix(fwd.min(rev));
            if h <= max {
                out.push(h);
            }
        }
    }
}

fn sketch_records(recs: &[crate::util::FastaRecord]) -> Vec<u64> {
    let mut h = Vec::new();
    for r in recs {
        sketch_seq(&r.seq, &mut h);
    }
    h.sort_unstable();
    h.dedup();
    h
}

impl Sketch {
    //every core of the db, threads in parallel
    pub fn build(db: &Path, species: &[DbSpecies], threads: usize) -> Sketch {
        let next = AtomicUsize::new(0);
        let parts: Mutex<Vec<(usize, Vec<u64>)>> = Mutex::new(Vec::new());
        thread::scope(|s| {
            for _ in 0..threads.max(1) {
                s.spawn(|| loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= species.len() {
                        break;
                    }
                    let h = sketch_records(&read_fasta(&core_path(db, &species[i].name)));
                    parts.lock().unwrap().push((i, h));
                });
            }
        });
        let parts = parts.into_inner().unwrap();
        let mut size = vec![0u32; species.len()];
        let mut pairs: Vec<(u64, u32)> = Vec::with_capacity(parts.iter().map(|p| p.1.len()).sum());
        for (i, h) in parts {
            size[i] = h.len() as u32;
            pairs.extend(h.into_iter().map(|x| (x, i as u32)));
        }
        pairs.sort_unstable();
        let (hashes, species): (Vec<u64>, Vec<u32>) = pairs.into_iter().unzip();
        Sketch { hashes, species, size }
    }

    pub fn write(&self, path: &Path, species: &[DbSpecies]) -> std::io::Result<()> {
        let tmp = path.with_extension("sketch.tmp");
        let mut w = BufWriter::new(File::create(&tmp)?);
        w.write_all(MAGIC)?;
        for v in [SKETCH_K as u64, SKETCH_SCALE, species.len() as u64, self.hashes.len() as u64] {
            w.write_all(&v.to_le_bytes())?;
        }
        for (s, n) in species.iter().zip(&self.size) {
            w.write_all(&(s.name.len() as u32).to_le_bytes())?;
            w.write_all(s.name.as_bytes())?;
            w.write_all(&n.to_le_bytes())?;
        }
        for h in &self.hashes {
            w.write_all(&h.to_le_bytes())?;
        }
        for s in &self.species {
            w.write_all(&s.to_le_bytes())?;
        }
        w.flush()?;
        drop(w);
        std::fs::rename(&tmp, path)
    }

    //None when the file is missing, from other settings or for another species list (it is then rebuilt)
    pub fn read(path: &Path, species: &[DbSpecies]) -> Option<Sketch> {
        let mut r = BufReader::new(File::open(path).ok()?);
        let mut b8 = [0u8; 8];
        r.read_exact(&mut b8).ok()?;
        if &b8 != MAGIC {
            return None;
        }
        let mut u64s = [0u64; 4];
        for v in u64s.iter_mut() {
            r.read_exact(&mut b8).ok()?;
            *v = u64::from_le_bytes(b8);
        }
        let [k, scale, n_sp, n] = u64s;
        if k != SKETCH_K as u64 || scale != SKETCH_SCALE || n_sp != species.len() as u64 {
            return None;
        }
        let mut b4 = [0u8; 4];
        let mut size = Vec::with_capacity(species.len());
        for s in species {
            r.read_exact(&mut b4).ok()?;
            let mut name = vec![0u8; u32::from_le_bytes(b4) as usize];
            r.read_exact(&mut name).ok()?;
            if name != s.name.as_bytes() {
                return None;
            }
            r.read_exact(&mut b4).ok()?;
            size.push(u32::from_le_bytes(b4));
        }
        let mut buf = vec![0u8; 8 * n as usize];
        r.read_exact(&mut buf).ok()?;
        let hashes = buf.chunks_exact(8).map(|c| u64::from_le_bytes(c.try_into().unwrap())).collect();
        let mut buf = vec![0u8; 4 * n as usize];
        r.read_exact(&mut buf).ok()?;
        let sp = buf.chunks_exact(4).map(|c| u32::from_le_bytes(c.try_into().unwrap())).collect();
        Some(Sketch { hashes, species: sp, size })
    }

    pub fn load_or_build(path: &Path, db: &Path, species: &[DbSpecies], threads: usize) -> Sketch {
        if let Some(s) = Self::read(path, species) {
            info!("Loaded sketch {} ({} hashes, k={}, scale={})", path.display(), s.hashes.len(), SKETCH_K, SKETCH_SCALE);
            return s;
        }
        info!("Sketching {} cores (k={}, scale={}; once per db)", species.len(), SKETCH_K, SKETCH_SCALE);
        let s = Self::build(db, species, threads);
        match s.write(path, species) {
            Ok(()) => info!("Wrote sketch {} ({} hashes)", path.display(), s.hashes.len()),
            Err(e) => warn!("Unable to save the sketch to {} ({}): kept in memory for this run", path.display(), e),
        }
        s
    }

    //per assembly hash found in the db, its range in hashes / species (the species whose cores have it)
    pub fn matches(&self, contigs: &[crate::util::FastaRecord]) -> Vec<std::ops::Range<usize>> {
        sketch_records(contigs).into_iter().filter_map(|h| {
            let lo = self.hashes.partition_point(|&x| x < h);
            let hi = lo + self.hashes[lo..].partition_point(|&x| x == h);
            (hi > lo).then_some(lo..hi)
        }).collect()
    }

    //(species, shared hashes, containment of the species' core sketch), best containment first, at most `top`
    pub fn screen(&self, matches: &[std::ops::Range<usize>], top: usize) -> Vec<(usize, u32, f64)> {
        let mut shared = vec![0u32; self.size.len()];
        for r in matches {
            for &s in &self.species[r.clone()] {
                shared[s as usize] += 1;
            }
        }
        let mut out: Vec<(usize, u32, f64)> = shared.iter().enumerate()
            .filter(|(_, n)| **n >= SKETCH_MIN_SHARED)
            .map(|(i, &n)| (i, n, n as f64 / self.size[i].max(1) as f64)).collect();
        out.sort_by(|a, b| b.2.total_cmp(&a.2).then(b.1.cmp(&a.1)));
        out.truncate(top);
        out
    }

    //reassigned containment (as sylph): each assembly hash goes to the species of highest containment whose core has it
    //(ties: lower index), and a species' containment is then counted over the hashes it keeps; (species, reassigned
    //containment), highest first. The target's relatives share its hashes and lose them to it, so a small contaminant
    //(low containment, but hashes of its own) ranks above them.
    pub fn reassigned(&self, matches: &[std::ops::Range<usize>]) -> Vec<(usize, f64)> {
        let mut shared = vec![0u32; self.size.len()];
        for r in matches {
            for &s in &self.species[r.clone()] {
                shared[s as usize] += 1;
            }
        }
        let containment = |s: u32| shared[s as usize] as f64 / self.size[s as usize].max(1) as f64;
        let mut kept = vec![0u32; self.size.len()];
        for r in matches {
            let w = self.species[r.clone()].iter().copied()
                .max_by(|a, b| containment(*a).total_cmp(&containment(*b)).then(b.cmp(a))).unwrap();
            kept[w as usize] += 1;
        }
        let mut out: Vec<(usize, f64)> = kept.iter().enumerate().filter(|(_, n)| **n >= SKETCH_MIN_SHARED)
            .map(|(i, &n)| (i, n as f64 / self.size[i].max(1) as f64)).collect();
        out.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical() {
        //a sequence and its reverse complement give the same sketch
        let s: Vec<u8> = (0..5000u64).map(|i| b"ACGT"[(mix(i) % 4) as usize]).collect();
        let rc: Vec<u8> = s.iter().rev().map(|b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect();
        let (mut a, mut b) = (Vec::new(), Vec::new());
        sketch_seq(&s, &mut a);
        sketch_seq(&rc, &mut b);
        a.sort_unstable();
        b.sort_unstable();
        assert_eq!(a, b);
        assert!(!a.is_empty());
    }

    #[test]
    fn screen_and_reassigned() {
        //species 0 (target) and 1 (relative) share hashes 1-8; species 2 (contaminant) has 9-11 only; species 3 has 1-2
        let mut pairs: Vec<(u64, u32)> = Vec::new();
        for h in 1..=8 { pairs.push((h, 0)); pairs.push((h, 1)); }
        for h in 9..=11 { pairs.push((h, 2)); }
        for h in 1..=2 { pairs.push((h, 3)); }
        pairs.push((20, 1));
        pairs.sort();
        let sk = Sketch { hashes: pairs.iter().map(|p| p.0).collect(), species: pairs.iter().map(|p| p.1).collect(), size: vec![8, 9, 100, 2] };
        //assembly hashes 1-8 (target) and 9-11 (contaminant); hash 99 matches nothing
        let m: Vec<std::ops::Range<usize>> = [1u64, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 99].iter().filter_map(|&h| {
            let lo = sk.hashes.partition_point(|&x| x < h);
            let hi = lo + sk.hashes[lo..].partition_point(|&x| x == h);
            (hi > lo).then_some(lo..hi)
        }).collect();
        assert_eq!(m.len(), 11);
        let s = sk.screen(&m, 2);
        assert_eq!(s.iter().map(|x| x.0).collect::<Vec<_>>(), vec![0, 3]); //containment 1.0, 1.0 (0 has more shared)
        //reassigned: hashes 1-8 go to the target (containment 1.0 vs 8/9 and, for 1-2, a tie with species 3 broken by
        //index); the contaminant keeps its own 3 (3/100); the relative (1) and species 3 are left with nothing
        assert_eq!(sk.reassigned(&m), vec![(0, 1.0), (2, 0.03)]);
    }
}
