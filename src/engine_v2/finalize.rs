//! Phase S2 finalization (`FASTBACT_V2_SPEC_V1_1` §6).
//!
//! Computes exact `u64`-summed mean `k=31` depth per final contig **before**
//! releasing `PackedPePool`, explicitly drops it, builds the fresh `CdbgGraph`
//! (`k=31`, dense canonical IDs, symmetric equal-support `0M` circle
//! self-loops), optionally polishes from the validated corrected-PE spill, and
//! invokes the existing `curate_contigs` / `write_outputs` implementation.

use crate::common::bitseq::reverse_complement_ascii;
use crate::engine_v2::local_index::{PackedPePool, SeedSeq};
use crate::engine_v2::seed_extract::minimal_rotation;
use crate::engine_v2::spill::{SpillReader, TempSpillFile};
use crate::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge, UnitigNode};
use crate::polish::consensus::{polish_contigs, PolishStats};
use crate::polish::output::{curate_contigs, write_outputs, AssembledContig};
use anyhow::{bail, Context, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use std::cell::RefCell;
use std::path::Path;
use std::rc::Rc;
use tracing::info;

const K_FINAL: usize = 31;

/// Canonical linear sequence (`min(seq, reverse_complement(seq))`).
pub fn canonicalize_linear(seq: &[u8]) -> Vec<u8> {
    let rc = reverse_complement_ascii(seq);
    if rc < seq.to_vec() {
        rc
    } else {
        seq.to_vec()
    }
}

/// Canonical circular sequence (minimum rotation across both strands).
pub fn canonicalize_circular(seq: &[u8]) -> Vec<u8> {
    let rc = reverse_complement_ascii(seq);
    let a = minimal_rotation(seq);
    let b = minimal_rotation(&rc);
    if a <= b {
        a
    } else {
        b
    }
}

fn scan_canonical_31_u64_record_packed<F>(pool: &PackedPePool, ord: u32, len: usize, mut emit: F)
where
    F: FnMut(u64),
{
    if len < K_FINAL {
        return;
    }
    let mask = (1u64 << 62) - 1;
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut run = 0usize;
    for pos in 0..len {
        match pool.base_fwd(ord, pos) {
            Some(c) => {
                let c = c as u64;
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((c ^ 3) << 60);
                run += 1;
                if run >= K_FINAL {
                    let key = fwd.min(rev);
                    emit(key);
                }
            }
            None => {
                fwd = 0;
                rev = 0;
                run = 0;
            }
        }
    }
}

fn scan_canonical_31_ascii<F>(seq: &[u8], circular: bool, mut emit: F)
where
    F: FnMut(usize, u64),
{
    if seq.is_empty() {
        return;
    }
    let mask = (1u64 << 62) - 1;
    let iter_len = if circular {
        seq.len() + K_FINAL - 1
    } else {
        seq.len()
    };
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut run = 0usize;
    for pos in 0..iter_len {
        let b = if circular {
            seq[pos % seq.len()]
        } else {
            seq[pos]
        };
        if !matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't') {
            fwd = 0;
            rev = 0;
            run = 0;
            continue;
        }
        let c = match b {
            b'A' | b'a' => 0u64,
            b'C' | b'c' => 1u64,
            b'G' | b'g' => 2u64,
            _ => 3u64,
        };
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | ((c ^ 3) << 60);
        run += 1;
        if run >= K_FINAL {
            let start = pos + 1 - K_FINAL;
            if circular {
                if start < seq.len() {
                    emit(start, fwd.min(rev));
                }
            } else {
                emit(start, fwd.min(rev));
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct FinalDepthMeasurement {
    pub sums: Vec<u64>,
    pub counts: Vec<u64>,
    pub means: Vec<f64>,
    pub coverages: Vec<f32>,
}

/// Exact `u64`-summed mean final `k=31` depth from corrected PE mates only.
/// Must be called while `PackedPePool` is resident.
pub fn measure_final_k31_depth(
    pe_pool: &PackedPePool,
    seeds: &[SeedSeq],
) -> Result<FinalDepthMeasurement> {
    let mut dict: FxHashMap<u64, usize> = FxHashMap::default();
    for seed in seeds {
        if seed.seq.len() < K_FINAL {
            continue;
        }
        scan_canonical_31_ascii(&seed.seq, seed.is_circular, |_, key| {
            if !dict.contains_key(&key) {
                let idx = dict.len();
                dict.insert(key, idx);
            }
        });
    }
    let mut counts: Vec<u64> = vec![0u64; dict.len()];
    let mut pair_keys: FxHashSet<u64> = FxHashSet::default();
    for pair_idx in 0..pe_pool.pair_count() {
        let ord0 = (pair_idx as u32).saturating_mul(2);
        let ord1 = ord0.saturating_add(1);
        if (ord1 as usize) >= pe_pool.mate_count() {
            break;
        }
        pair_keys.clear();
        let l0 = pe_pool.mate_len(ord0);
        scan_canonical_31_u64_record_packed(pe_pool, ord0, l0, |key| {
            if dict.contains_key(&key) {
                pair_keys.insert(key);
            }
        });
        let l1 = pe_pool.mate_len(ord1);
        scan_canonical_31_u64_record_packed(pe_pool, ord1, l1, |key| {
            if dict.contains_key(&key) {
                pair_keys.insert(key);
            }
        });
        for &key in &pair_keys {
            if let Some(&idx) = dict.get(&key) {
                counts[idx] = counts[idx]
                    .checked_add(1)
                    .context("final k31 depth u64 accumulation overflow")?;
            }
        }
    }
    let mut sums: Vec<u64> = Vec::with_capacity(seeds.len());
    let mut n31s: Vec<u64> = Vec::with_capacity(seeds.len());
    let mut means: Vec<f64> = Vec::with_capacity(seeds.len());
    let mut coverages: Vec<f32> = Vec::with_capacity(seeds.len());
    for seed in seeds {
        let len = seed.seq.len();
        let n31: u64 = if seed.is_circular {
            len as u64
        } else if len >= K_FINAL {
            (len - K_FINAL + 1) as u64
        } else {
            0
        };
        let mut sum: u64 = 0;
        let mut sum_overflow = false;
        if n31 > 0 {
            scan_canonical_31_ascii(&seed.seq, seed.is_circular, |_start, key| {
                if let Some(&idx) = dict.get(&key) {
                    match sum.checked_add(counts[idx]) {
                        Some(v) => sum = v,
                        None => sum_overflow = true,
                    }
                }
            });
        }
        if sum_overflow {
            bail!("final k31 depth u64 sum overflow for seed {}", seed.id);
        }
        let mean = if n31 > 0 {
            sum as f64 / n31 as f64
        } else {
            0.0
        };
        if !mean.is_finite() || mean < 0.0 {
            bail!("nonfinite final k31 mean depth {mean}");
        }
        let cov = mean as f32;
        if !cov.is_finite() || cov < 0.0 {
            bail!("final k31 coverage is not a finite nonnegative f32: {cov}");
        }
        sums.push(sum);
        n31s.push(n31);
        means.push(mean);
        coverages.push(cov);
    }
    Ok(FinalDepthMeasurement {
        sums,
        counts: n31s,
        means,
        coverages,
    })
}

#[derive(Clone, Debug)]
pub struct FinalContigSpec {
    pub seq: Vec<u8>,
    pub is_circular: bool,
    pub closure_support: u32,
    pub coverage: f32,
    pub provenance_id: u32,
}

/// Builds the fresh `CdbgGraph::new(31)` with dense IDs, canonical sequence
/// ordering (descending length then ascending canonical sequence), no
/// inter-node edges, and symmetric equal-support `0M` circular self-loops.
pub fn build_final_graph(contigs: &[FinalContigSpec]) -> Result<CdbgGraph> {
    let mut canonical: Vec<(Vec<u8>, bool, u32, f32, u32)> = Vec::with_capacity(contigs.len());
    for c in contigs {
        let seq = if c.is_circular {
            canonicalize_circular(&c.seq)
        } else {
            canonicalize_linear(&c.seq)
        };
        canonical.push((
            seq,
            c.is_circular,
            c.closure_support,
            c.coverage,
            c.provenance_id,
        ));
    }
    canonical.sort_by(|a, b| {
        (std::cmp::Reverse(a.0.len()), a.0.clone(), a.4, a.1).cmp(&(
            std::cmp::Reverse(b.0.len()),
            b.0.clone(),
            b.4,
            b.1,
        ))
    });
    let total_bases: usize = canonical.iter().map(|c| c.0.len()).sum();
    let mut graph = CdbgGraph::new(K_FINAL);
    graph.arena = crate::common::bitseq::BitSeqArena::with_capacity(canonical.len(), total_bases);
    graph.nodes.reserve(canonical.len());
    for (idx, (seq, is_circular, closure_support, cov, _prov)) in canonical.into_iter().enumerate()
    {
        let id = idx as u32;
        let seq_id = graph.arena.push_seq(&seq);
        let mut node = UnitigNode::new(id, seq_id, seq.len() as u32, cov);
        node.is_deleted = false;
        node.is_prior_contig = false;
        if is_circular {
            node.is_circular = true;
            let support = closure_support.max(1);
            node.edges_fwd.push(GraphEdge::with_support(
                DirUnitigId::new(id, false),
                0,
                support,
            ));
            node.edges_rev.push(GraphEdge::with_support(
                DirUnitigId::new(id, true),
                0,
                support,
            ));
        } else {
            node.is_circular = false;
        }
        graph.nodes.push(node);
    }
    Ok(graph)
}

struct SpillMateIter<'a> {
    reader: SpillReader<'a>,
    pending: Option<Vec<u8>>,
    done: bool,
    error: Rc<RefCell<Option<String>>>,
}

impl<'a> Iterator for SpillMateIter<'a> {
    type Item = Vec<u8>;
    fn next(&mut self) -> Option<Vec<u8>> {
        if let Some(v) = self.pending.take() {
            return Some(v);
        }
        if self.done {
            return None;
        }
        let mut a = Vec::new();
        let mut b = Vec::new();
        match self.reader.next_pair_into(&mut a, &mut b) {
            Ok(true) => {
                self.pending = Some(b);
                Some(a)
            }
            Ok(false) => {
                self.done = true;
                None
            }
            Err(e) => {
                *self.error.borrow_mut() = Some(format!("{e:#}"));
                self.done = true;
                None
            }
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct FinalizeOutcome {
    pub contigs: usize,
    pub contigs_bp: usize,
    pub polish_stats: Option<PolishStats>,
    pub mean_coverage: f64,
    pub circular_contigs: usize,
}

/// Measures exact k31 depth while `pe_pool` is resident, drops it, builds the
/// fresh graph, optionally polishes from the corrected-PE spill, then runs
/// `curate_contigs` and `write_outputs`.
pub fn finalize_and_write(
    seeds: Vec<SeedSeq>,
    pe_pool: PackedPePool,
    pe_spill: &mut TempSpillFile,
    min_len: usize,
    min_cov: f32,
    no_polish: bool,
    outdir: &Path,
) -> Result<FinalizeOutcome> {
    // 1. Exact k31 measurement before any evidence pool is released.
    let depths = measure_final_k31_depth(&pe_pool, &seeds)?;
    let mut specs: Vec<FinalContigSpec> = Vec::with_capacity(seeds.len());
    for (idx, seed) in seeds.into_iter().enumerate() {
        specs.push(FinalContigSpec {
            seq: seed.seq,
            is_circular: seed.is_circular,
            closure_support: seed.closure_support,
            coverage: depths.coverages[idx],
            provenance_id: seed.id,
        });
    }
    // 2. Explicit release of the packed PE evidence pool before graph build.
    drop(pe_pool);
    drop(depths);

    // 3. Fresh graph construction.
    let mut graph = build_final_graph(&specs)?;
    drop(specs);

    // 4. Polishing from the retained validated PE spill unless --no-polish.
    let mut polish_stats: Option<PolishStats> = None;
    if !no_polish {
        pe_spill
            .rewind()
            .context("failed to rewind corrected PE spill for polishing")?;
        let reader = SpillReader::open(pe_spill.file_mut())
            .context("failed to open validated corrected PE spill for polishing")?;
        let error = Rc::new(RefCell::new(None));
        let iter = SpillMateIter {
            reader,
            pending: None,
            done: false,
            error: Rc::clone(&error),
        };
        let stats = polish_contigs(&mut graph, iter, min_len);
        if let Some(msg) = error.borrow().clone() {
            bail!("fatal corrected PE spill read failure during polishing: {msg}");
        }
        polish_stats = Some(stats);
    }

    // 5. Existing curation and output writer.
    let contigs: Vec<AssembledContig> = curate_contigs(&graph, min_len, min_cov);
    write_outputs(&graph, &contigs, outdir)?;
    let contigs_bp: usize = contigs.iter().map(|c| c.len).sum();
    let circular_contigs = contigs.iter().filter(|c| c.is_circular).count();
    let mean_coverage = if contigs.is_empty() {
        0.0
    } else {
        contigs.iter().map(|c| c.cov as f64).sum::<f64>() / contigs.len() as f64
    };
    let outcome = FinalizeOutcome {
        contigs: contigs.len(),
        contigs_bp,
        polish_stats,
        mean_coverage,
        circular_contigs,
    };
    info!(
        "[FASTBACT_V2_FINALIZE] final_contigs={} final_bp={} circular={} mean_cov={:.3} polished={}",
        outcome.contigs,
        outcome.contigs_bp,
        outcome.circular_contigs,
        outcome.mean_coverage,
        !no_polish
    );
    Ok(outcome)
}
