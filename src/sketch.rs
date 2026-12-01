//FracMinHash screen of the kore db cores (kore estimate with a db; consts::SCREEN_SKETCH).
//
//Each core is sketched once (canonical k-mers of length SKETCH_K whose 64-bit hash is below 2^64 / SKETCH_SCALE, i.e.
//~1 in SKETCH_SCALE k-mers); an assembly is sketched the same way, and the species whose cores share the largest
//fraction of their sketch with it (containment) are its candidates. The cores of the top SKETCH_CANDIDATES are then
//mapped onto the assembly's own minimap2 index (contam::analyse), so no index of all cores is loaded; every rule after
//the alignments (species choice, contig assignment, masks, breadth, completeness) is the same as with the aggregate.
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

    //(species, shared hashes, containment of the species' core sketch), best containment first, at most `top`
    pub fn screen(&self, contigs: &[crate::util::FastaRecord], top: usize) -> Vec<(usize, u32, f64)> {
        let q = sketch_records(contigs);
        let mut shared = vec![0u32; self.size.len()];
        for h in q {
            let lo = self.hashes.partition_point(|&x| x < h);
            let mut i = lo;
            while i < self.hashes.len() && self.hashes[i] == h {
                shared[self.species[i] as usize] += 1;
                i += 1;
            }
        }
        let mut out: Vec<(usize, u32, f64)> = shared.iter().enumerate()
            .filter(|(_, n)| **n >= SKETCH_MIN_SHARED)
            .map(|(i, &n)| (i, n, n as f64 / self.size[i].max(1) as f64)).collect();
        out.sort_by(|a, b| b.2.total_cmp(&a.2).then(b.1.cmp(&a.1)));
        out.truncate(top);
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
}
