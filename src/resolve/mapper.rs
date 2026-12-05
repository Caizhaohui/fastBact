//! Paired-end read mapping and empirical insert size distribution estimation.

use crate::common::bitseq::{is_acgt_ascii, ReadBank, ASCII_TO_2BIT};
use crate::common::kmer::KmerInt;
use crate::graph::cdbg::{CdbgGraph, DirUnitigId};
use hashbrown::hash_map::Entry;
use hashbrown::HashMap;
use rustc_hash::FxHasher;
use smallvec::SmallVec;
use std::cmp::Reverse;
use std::hash::BuildHasherDefault;

type FxHashMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

/// Sentinel position marking a non-unique (repeated) k-mer in the single-map index.
const DUPLICATE_KMER_POS: u32 = u32::MAX;

/// Hard upper bound on indexed k-mers in `map_paired_reads`.
///
/// With a single `FxHashMap<u64, (DirUnitigId, u32)>` (17 bytes/slot in hashbrown),
/// 3,000,000 entries fit within `4,194,304` buckets (`<= 68 MiB` peak map allocation),
/// keeping Stage-5 RSS growth well below the `100 MiB` budget even on large bacterial
/// genomes (`>= 6.5 Mb`) while fully indexing every unitig on genomes `<= 3.0 Mb`.
const MAX_TOTAL_INDEXED_KMERS: usize = 3_000_000;

/// Target terminal flank (in k-mers per end) guaranteed on every active unitig
/// whenever total graph k-mers exceed `MAX_TOTAL_INDEXED_KMERS`.
const DEFAULT_TERMINAL_FLANK_KMERS: usize = 2_500;

/// Minimum contiguous indexed span (bp) qualifying an intra-unitig pair for the
/// primary unbiased interior insert-size sample pool.
const LONG_INTERIOR_MIN_BP: u32 = 5_000;

/// Base stride (bp) between read probe offsets for standard short-read lengths.
const BASE_PROBE_STRIDE: usize = 20;

/// Hard upper bound on probe count per read (deterministic, stack-allocated).
const MAX_READ_PROBES: usize = 16;

/// Minimum number of concordant intra-unitig pairs required to estimate the empirical
/// insert-size distribution rather than falling back to `InsertSizeDist::default()`.
const MIN_INSERT_SAMPLES: usize = 20;

/// Minimum adaptive span cap (bp), preserving historical 1,500 bp behavior for
/// standard short-insert libraries while expanding for longer libraries.
const MIN_ADAPTIVE_SPAN_CAP: usize = 1_500;

/// Broad physical sanity bound (bp) for preliminary intra-unitig / inter-unitig
/// collection prior to computing `max(1500, median + 6 * MAD)`.
const RAW_SPAN_SANITY_CAP: i64 = 20_000;

/// Empirical insert size distribution parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InsertSizeDist {
    pub median: f64,
    pub mad: f64,
    pub min_insert: usize,
    pub max_insert: usize,
}

impl Default for InsertSizeDist {
    fn default() -> Self {
        Self {
            median: 450.0,
            mad: 50.0,
            min_insert: 250,
            max_insert: 700,
        }
    }
}

/// Compact, coordinate-faithful evidence of an authentic paired-end read fragment.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub struct ReadPairEvidence {
    /// 32-bit unique read pair index in ReadBank (enables strict deduplication)
    pub pair_id: u32,
    /// Distance in bp from R1 5' start to u1 3' exit: len(u1) - s1
    pub dist_u1_exit: u32,
    /// Distance in bp from u2 5' entry to R2 3' end: e2
    pub dist_u2_entry: u32,
    /// Read 1 physical length in bp (u16)
    pub r1_len: u16,
    /// Read 2 physical length in bp (u16)
    pub r2_len: u16,
}

/// Sparse matrix recording observed paired-end links and coordinate evidence between unitigs.
#[derive(Clone, Debug, Default)]
pub struct PairLinkMatrix {
    /// Directed unitig pair links with exact coordinate evidence
    pub links: FxHashMap<(DirUnitigId, DirUnitigId), Vec<ReadPairEvidence>>,
}

impl PairLinkMatrix {
    pub fn new() -> Self {
        Self::default()
    }

    /// Adds a synthetic link with default coordinates for testing.
    pub fn add_link(&mut self, u1: DirUnitigId, u2: DirUnitigId) {
        let pair_id = self.links.get(&(u1, u2)).map_or(0, |v| v.len() as u32);
        self.add_evidence(
            u1,
            u2,
            ReadPairEvidence {
                pair_id,
                dist_u1_exit: 120,
                dist_u2_entry: 120,
                r1_len: 150,
                r2_len: 150,
            },
        );
    }

    pub fn add_evidence(&mut self, u1: DirUnitigId, u2: DirUnitigId, ev: ReadPairEvidence) {
        self.links.entry((u1, u2)).or_default().push(ev);
    }

    pub fn get_support(&self, u1: DirUnitigId, u2: DirUnitigId) -> u32 {
        self.links.get(&(u1, u2)).map_or(0, |v| v.len() as u32)
    }

    pub fn get_evidence(&self, u1: DirUnitigId, u2: DirUnitigId) -> Option<&Vec<ReadPairEvidence>> {
        self.links.get(&(u1, u2))
    }
}

/// Per-node indexing coverage metadata produced by `index_mapper_kmers`.
#[derive(Clone, Copy, Debug, Default)]
struct NodeIndexMeta {
    /// End k-mer start index (exclusive) of the contiguous `[0..contiguous_prefix_end)` block.
    contiguous_prefix_end: u32,
    /// Contiguous basepair span covered by `[0..contiguous_prefix_end)`.
    contiguous_prefix_bp: u32,
    /// True if every k-mer `0..total_kmers` of this unitig was indexed.
    fully_indexed: bool,
}

/// Indexes all valid ACGT k-mers in k-mer-start range `start..end` of `seq` into `kmer_pos`,
/// marking repeated canonical k-mers with `DUPLICATE_KMER_POS`.
#[inline]
fn index_seq_range<K: KmerInt>(
    id: u32,
    seq: &[u8],
    k: usize,
    start: usize,
    end: usize,
    kmer_pos: &mut FxHashMap<u64, (DirUnitigId, u32)>,
) {
    if k == 0 || start >= end || end + k - 1 > seq.len() {
        return;
    }

    let mut fwd = K::zero();
    let mut rev = K::zero();
    let mut valid_run = 0usize;

    for (pos, &b) in seq.iter().enumerate().take(end + k - 1).skip(start) {
        if !is_acgt_ascii(b) {
            valid_run = 0;
            fwd = K::zero();
            rev = K::zero();
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        let (nf, nr) = K::roll_next(fwd, rev, code, k);
        fwd = nf;
        rev = nr;
        valid_run += 1;

        if valid_run >= k {
            let kmer_start = pos + 1 - k;
            let (can, is_rc) = if rev < fwd { (rev, true) } else { (fwd, false) };
            let h = can.to_u64();
            match kmer_pos.entry(h) {
                Entry::Vacant(e) => {
                    e.insert((DirUnitigId::new(id, is_rc), kmer_start as u32));
                }
                Entry::Occupied(mut e) => {
                    e.get_mut().1 = DUPLICATE_KMER_POS;
                }
            }
        }
    }
}

/// Indexes unique terminal k-mers (first/last 1000 bp) of all active unitigs.
pub fn index_terminal_kmers<K: KmerInt>(
    graph: &CdbgGraph,
    k: usize,
) -> FxHashMap<u64, (DirUnitigId, u32)> {
    if k == 0 {
        return FxHashMap::default();
    }

    let n_active = graph.nodes.iter().filter(|n| !n.is_deleted).count();
    let est_kmers = (n_active * 2000).max(1024);
    let mut kmer_pos: FxHashMap<u64, (DirUnitigId, u32)> =
        FxHashMap::with_capacity_and_hasher(est_kmers, Default::default());

    for id in 0..graph.nodes.len() as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted {
            continue;
        }

        let seq = graph.get_unitig_seq(id);
        let len = seq.len();
        if len < k {
            continue;
        }

        let total_kmers = len - k + 1;
        if total_kmers <= 2000 {
            index_seq_range::<K>(id, &seq, k, 0, total_kmers, &mut kmer_pos);
        } else {
            index_seq_range::<K>(id, &seq, k, 0, 1000, &mut kmer_pos);
            index_seq_range::<K>(id, &seq, k, total_kmers - 1000, total_kmers, &mut kmer_pos);
        }
    }

    kmer_pos.retain(|_, &mut (_, pos)| pos != DUPLICATE_KMER_POS);
    kmer_pos
}

/// Plans deterministic full-unitig / interior k-mer intervals bounded by `max_total_kmers`.
///
/// - Whenever the total active graph fits within `max_total_kmers`, every active unitig is
///   100% indexed (zero interior truncation).
/// - Otherwise, every active unitig gets guaranteed terminal flanks (up to
///   `DEFAULT_TERMINAL_FLANK_KMERS` per end) for inter-unitig linking, and the remaining
///   budget fills contiguous interiors on the longest unitigs (sorted deterministically by
///   `(total_kmers DESC, id ASC)`) so interior insert-size estimation remains unbiased while
///   keeping peak index memory strictly bounded.
fn plan_mapper_index(
    graph: &CdbgGraph,
    k: usize,
    max_total_kmers: usize,
) -> (Vec<(usize, usize, bool)>, usize) {
    let n = graph.nodes.len();
    // Per-node plan: (prefix_end_kmers, suffix_start_kmers, fully_indexed).
    // When fully_indexed is true, we index [0..prefix_end_kmers) only (prefix_end == total_kmers).
    // When false and prefix_end > 0, we index [0..prefix_end) and [suffix_start..total_kmers).
    let mut plan = vec![(0usize, 0usize, false); n];
    if k == 0 || max_total_kmers == 0 {
        return (plan, 0);
    }

    let mut active_kmers: Vec<(u32, usize)> = Vec::new();
    let mut sum_all = 0usize;
    for id in 0..n as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted {
            continue;
        }
        let len = node.seq_len as usize;
        if len < k {
            continue;
        }
        let total = len - k + 1;
        sum_all = sum_all.saturating_add(total);
        active_kmers.push((id, total));
    }

    if active_kmers.is_empty() {
        return (plan, 0);
    }

    if sum_all <= max_total_kmers {
        for &(id, total) in &active_kmers {
            plan[id as usize] = (total, total, true);
        }
        return (plan, sum_all);
    }

    // Reserve at least 20% of the budget for contiguous interior windows on the longest unitigs.
    let terminal_budget = (max_total_kmers * 4) / 5;
    let mut flank = 0usize;
    for &cand in &[DEFAULT_TERMINAL_FLANK_KMERS, 1_500, 1_000, 500, 250] {
        let cost: usize = active_kmers
            .iter()
            .map(|&(_, total)| total.min(2 * cand))
            .sum();
        if cost <= terminal_budget {
            flank = cand;
            break;
        }
    }
    if flank == 0 {
        flank = (terminal_budget / (2 * active_kmers.len())).max(1);
    }

    let mut used = 0usize;
    let mut partial_nodes: Vec<(u32, usize)> = Vec::new();
    for &(id, total) in &active_kmers {
        if total <= 2 * flank {
            plan[id as usize] = (total, total, true);
            used += total;
        } else {
            plan[id as usize] = (flank, total - flank, false);
            used += 2 * flank;
            partial_nodes.push((id, total));
        }
    }

    let mut remaining = max_total_kmers.saturating_sub(used);
    if remaining > 0 && !partial_nodes.is_empty() {
        // Deterministic longest-first ordering so interior insert-size sampling gets
        // multi-tens-of-kb contiguous spans without edge truncation.
        partial_nodes.sort_unstable_by_key(|&(id, total)| (Reverse(total), id));
        for (id, total) in partial_nodes {
            if remaining == 0 {
                break;
            }
            let (prefix_end, suffix_start, _) = plan[id as usize];
            let gap = suffix_start.saturating_sub(prefix_end);
            if gap == 0 {
                plan[id as usize] = (total, total, true);
            } else if gap <= remaining {
                plan[id as usize] = (total, total, true);
                used += gap;
                remaining -= gap;
            } else {
                plan[id as usize] = (prefix_end + remaining, suffix_start, false);
                used += remaining;
                remaining = 0;
            }
        }
    }

    (plan, used)
}

/// Builds the bounded full-unitig / interior unique k-mer index used by `map_paired_reads`.
fn index_mapper_kmers<K: KmerInt>(
    graph: &CdbgGraph,
    k: usize,
    max_total_kmers: usize,
) -> (FxHashMap<u64, (DirUnitigId, u32)>, Vec<NodeIndexMeta>) {
    let n = graph.nodes.len();
    let mut metas = vec![NodeIndexMeta::default(); n];
    if k == 0 {
        return (FxHashMap::default(), metas);
    }

    let (plan, planned_kmers) = plan_mapper_index(graph, k, max_total_kmers);
    let cap = planned_kmers.max(1024);
    let mut kmer_pos: FxHashMap<u64, (DirUnitigId, u32)> =
        FxHashMap::with_capacity_and_hasher(cap, Default::default());

    for id in 0..n as u32 {
        let (prefix_end, suffix_start, fully_indexed) = plan[id as usize];
        if prefix_end == 0 {
            continue;
        }
        let seq = graph.get_unitig_seq(id);
        let len = seq.len();
        if len < k {
            continue;
        }
        let total_kmers = len - k + 1;

        if fully_indexed {
            index_seq_range::<K>(id, &seq, k, 0, total_kmers, &mut kmer_pos);
            metas[id as usize] = NodeIndexMeta {
                contiguous_prefix_end: total_kmers as u32,
                contiguous_prefix_bp: len as u32,
                fully_indexed: true,
            };
        } else {
            let p_end = prefix_end.min(total_kmers);
            let s_start = suffix_start.min(total_kmers).max(p_end);
            index_seq_range::<K>(id, &seq, k, 0, p_end, &mut kmer_pos);
            if s_start < total_kmers {
                index_seq_range::<K>(id, &seq, k, s_start, total_kmers, &mut kmer_pos);
            }
            let prefix_bp = if p_end > 0 { p_end + k - 1 } else { 0 };
            metas[id as usize] = NodeIndexMeta {
                contiguous_prefix_end: p_end as u32,
                contiguous_prefix_bp: prefix_bp as u32,
                fully_indexed: s_start == p_end && p_end == total_kmers,
            };
        }
    }

    kmer_pos.retain(|_, &mut (_, pos)| pos != DUPLICATE_KMER_POS);
    (kmer_pos, metas)
}

/// Computes deterministic, bounded read probe offsets covering the full range `0..=L-k`.
///
/// - For standard short reads (e.g. `L <= 330` at `k = 31`), probes step every 20 bp
///   across `0..=L-k` and always include the terminal `L - k` offset (at most 16 probes).
/// - For longer reads (`L > 330`), 16 offsets are distributed deterministically and
///   monotonically across `0..=L-k`, guaranteeing coverage of both endpoints and interior.
pub(crate) fn compute_probe_offsets(
    read_len: usize,
    k: usize,
) -> SmallVec<[usize; MAX_READ_PROBES]> {
    let mut offsets = SmallVec::new();
    if k == 0 || read_len < k {
        return offsets;
    }

    let max_off = read_len - k;
    if max_off == 0 {
        offsets.push(0);
        return offsets;
    }

    let stride_count =
        max_off / BASE_PROBE_STRIDE + 1 + usize::from(max_off % BASE_PROBE_STRIDE != 0);
    if stride_count <= MAX_READ_PROBES {
        let mut off = 0usize;
        while off < max_off {
            offsets.push(off);
            off += BASE_PROBE_STRIDE;
        }
        offsets.push(max_off);
    } else {
        let denom = MAX_READ_PROBES - 1;
        for idx in 0..MAX_READ_PROBES {
            offsets.push((idx * max_off) / denom);
        }
    }

    offsets
}

/// Computes the deterministic adaptive span cap `max(1500, ceil(median + 6 * MAD))`.
pub(crate) fn compute_adaptive_span_cap(median: f64, mad: f64) -> usize {
    let raw = (median + 6.0 * mad).ceil();
    let adaptive = if raw.is_finite() && raw > 0.0 {
        raw as usize
    } else {
        0
    };
    adaptive.max(MIN_ADAPTIVE_SPAN_CAP)
}

/// Computes `(median, mad)` with the standing `20.0` MAD floor on a non-empty sorted slice.
fn median_and_mad(sorted_samples: &[u32]) -> (f64, f64) {
    debug_assert!(!sorted_samples.is_empty());
    let med_u32 = sorted_samples[sorted_samples.len() / 2];
    let med = med_u32 as f64;
    let mut diffs: Vec<u32> = sorted_samples
        .iter()
        .map(|&x| x.abs_diff(med_u32))
        .collect();
    diffs.sort_unstable();
    let mad = (diffs[diffs.len() / 2] as f64).max(20.0);
    (med, mad)
}

/// Estimates `InsertSizeDist` and the adaptive span cap `max(1500, median + 6 * MAD)`
/// from raw concordant intra-unitig fragment spans using a deterministic two-stage
/// robust outlier filter.
pub(crate) fn estimate_insert_size_dist(mut raw_samples: Vec<u32>) -> (InsertSizeDist, usize) {
    if raw_samples.len() < MIN_INSERT_SAMPLES {
        return (InsertSizeDist::default(), MIN_ADAPTIVE_SPAN_CAP);
    }

    raw_samples.sort_unstable();
    let (raw_med, raw_mad) = median_and_mad(&raw_samples);
    let preliminary_cap = compute_adaptive_span_cap(raw_med, raw_mad);

    let keep_len = raw_samples.partition_point(|&x| (x as usize) <= preliminary_cap);
    let filtered = &raw_samples[..keep_len];
    if filtered.len() < MIN_INSERT_SAMPLES {
        return (InsertSizeDist::default(), preliminary_cap);
    }

    let (med, mad) = median_and_mad(filtered);
    let final_cap = compute_adaptive_span_cap(med, mad);
    let min_ins = (med - 3.5 * mad).max(50.0) as usize;
    let max_ins = (med + 3.5 * mad) as usize;

    (
        InsertSizeDist {
            median: med,
            mad,
            min_insert: min_ins,
            max_insert: max_ins,
        },
        final_cap,
    )
}

/// Maps paired-end reads to unitigs and populates `PairLinkMatrix` and `InsertSizeDist`.
pub fn map_paired_reads<K: KmerInt>(
    graph: &CdbgGraph,
    bank: &ReadBank,
    k: usize,
) -> (PairLinkMatrix, InsertSizeDist) {
    if k == 0 {
        return (PairLinkMatrix::new(), InsertSizeDist::default());
    }

    let (index, index_meta) = index_mapper_kmers::<K>(graph, k, MAX_TOTAL_INDEXED_KMERS);
    let mut matrix = PairLinkMatrix::new();
    let mut long_interior_samples: Vec<u32> = Vec::new();
    let mut short_full_samples: Vec<u32> = Vec::new();
    let mut flank_samples: Vec<u32> = Vec::new();

    let num_pairs = bank.pe_forward.len().min(bank.pe_reverse.len());

    let map_read = |r: &[u8]| -> Option<(DirUnitigId, u32, usize)> {
        let offsets = compute_probe_offsets(r.len(), k);
        for step in offsets {
            if let Some(km) = K::from_ascii_checked(&r[step..step + k]) {
                let (can, is_rc) = km.canonical(k);
                if let Some(&(uid, pos)) = index.get(&can.to_u64()) {
                    let dir = if is_rc { uid.twin() } else { uid };
                    return Some((dir, pos, step));
                }
            }
        }
        None
    };

    let mut r1 = Vec::with_capacity(300);
    let mut r2 = Vec::with_capacity(300);

    for i in 0..num_pairs as u32 {
        bank.pe_forward.extract_ascii_into(i, &mut r1);
        bank.pe_reverse.extract_ascii_into(i, &mut r2);

        if r1.len() < k || r2.len() < k {
            continue;
        }

        let map1 = map_read(&r1);
        let map2 = map_read(&r2);

        if let (Some((u1, pos1, step1)), Some((u2, pos2, step2))) = (map1, map2) {
            let u2_forward = u2.twin();

            if u1.id() == u2.id() {
                // Intra-unitig pair: estimate insert size
                let node_len = graph.nodes[u1.id() as usize].seq_len;
                if node_len >= 1500 {
                    // Paired-end Illumina reads are inward-facing (FR orientation).
                    // Subcase A: R1 forward, R2 reverse (u1.is_rc() == false, u2.is_rc() == true)
                    // Subcase B: R1 reverse, R2 forward (u1.is_rc() == true, u2.is_rc() == false)
                    // Same-strand pairs (FF / RR) are non-concordant and rejected.
                    let span: i64 = match (u1.is_rc(), u2.is_rc()) {
                        (false, true) => {
                            let s1 = pos1 as i64 - step1 as i64;
                            let e2 = pos2 as i64 + k as i64 + step2 as i64;
                            e2 - s1
                        }
                        (true, false) => {
                            let s2 = pos2 as i64 - step2 as i64;
                            let e1 = pos1 as i64 + k as i64 + step1 as i64;
                            e1 - s2
                        }
                        _ => -1,
                    };

                    let min_len = (r1.len().max(r2.len()) as i64).max(100);
                    if span >= min_len && span <= RAW_SPAN_SANITY_CAP {
                        let span_u32 = span as u32;
                        let meta = index_meta[u1.id() as usize];
                        if meta.contiguous_prefix_bp >= LONG_INTERIOR_MIN_BP
                            && pos1 < meta.contiguous_prefix_end
                            && pos2 < meta.contiguous_prefix_end
                        {
                            long_interior_samples.push(span_u32);
                        } else if meta.fully_indexed {
                            short_full_samples.push(span_u32);
                        } else {
                            flank_samples.push(span_u32);
                        }
                    }
                }
            } else {
                // Inter-unitig pair: record links with coordinate evidence
                let node1_len = graph.nodes[u1.id() as usize].seq_len as i64;
                let node2_len = graph.nodes[u2.id() as usize].seq_len as i64;

                let d1: i64 = if u1.is_rc() {
                    pos1 as i64 + k as i64 + step1 as i64
                } else {
                    node1_len - (pos1 as i64 - step1 as i64)
                };

                let d2: i64 = if u2_forward.is_rc() {
                    node2_len - (pos2 as i64 - step2 as i64)
                } else {
                    pos2 as i64 + k as i64 + step2 as i64
                };

                if d1 > RAW_SPAN_SANITY_CAP || d2 > RAW_SPAN_SANITY_CAP {
                    continue;
                }

                if let (Ok(d1_u32), Ok(d2_u32), Ok(r1_len_u16), Ok(r2_len_u16)) = (
                    u32::try_from(d1.max(0)),
                    u32::try_from(d2.max(0)),
                    u16::try_from(r1.len()),
                    u16::try_from(r2.len()),
                ) {
                    matrix.add_evidence(
                        u1,
                        u2_forward,
                        ReadPairEvidence {
                            pair_id: i,
                            dist_u1_exit: d1_u32,
                            dist_u2_entry: d2_u32,
                            r1_len: r1_len_u16,
                            r2_len: r2_len_u16,
                        },
                    );
                    matrix.add_evidence(
                        u2_forward.twin(),
                        u1.twin(),
                        ReadPairEvidence {
                            pair_id: i,
                            dist_u1_exit: d2_u32,
                            dist_u2_entry: d1_u32,
                            r1_len: r2_len_u16,
                            r2_len: r1_len_u16,
                        },
                    );
                }
            }
        }
    }

    // Release k-mer index before sorting insert-size samples to minimize peak RSS.
    drop(index);
    drop(index_meta);

    let chosen_samples = if long_interior_samples.len() >= MIN_INSERT_SAMPLES {
        long_interior_samples
    } else {
        long_interior_samples.extend_from_slice(&short_full_samples);
        if long_interior_samples.len() >= MIN_INSERT_SAMPLES {
            long_interior_samples
        } else {
            long_interior_samples.extend_from_slice(&flank_samples);
            long_interior_samples
        }
    };

    let (dist, adaptive_span_cap) = estimate_insert_size_dist(chosen_samples);

    // Prune distant chimeric inter-unitig pairs that cannot possibly satisfy `dist.max_insert`
    // even under maximum adjacent-unitig overlap (`sep >= -graph.k`).
    let inter_pair_cap = adaptive_span_cap
        .saturating_add(graph.k.max(k))
        .saturating_add(128) as u64;
    matrix.links.retain(|_, evs| {
        evs.retain(|ev| (ev.dist_u1_exit as u64) + (ev.dist_u2_entry as u64) <= inter_pair_cap);
        !evs.is_empty()
    });

    (matrix, dist)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::sketch::splitmix64;
    use crate::graph::cdbg::UnitigNode;

    fn make_dna(seed: u64, len: usize) -> Vec<u8> {
        (0..len)
            .map(|i| b"ACGT"[(splitmix64(seed.wrapping_add(i as u64)) % 4) as usize])
            .collect()
    }

    #[test]
    fn probe_offsets_cover_full_read_and_stay_bounded() {
        let k = 31;
        assert!(compute_probe_offsets(30, k).is_empty());
        assert_eq!(compute_probe_offsets(31, k).as_slice(), &[0]);

        for &len in &[75usize, 100, 150, 250, 251, 300, 500, 1_000] {
            let offs = compute_probe_offsets(len, k);
            assert!(!offs.is_empty());
            assert!(offs.len() <= MAX_READ_PROBES, "len={len} exceeded cap");
            assert_eq!(offs[0], 0, "len={len} must start at 0");
            assert_eq!(*offs.last().unwrap(), len - k, "len={len} must reach L-k");
            assert!(
                offs.windows(2).all(|w| w[0] < w[1]),
                "len={len} offsets must be strictly increasing: {:?}",
                offs
            );
        }

        let offs_250 = compute_probe_offsets(250, k);
        assert!(
            offs_250.iter().any(|&o| o >= 100 && o <= 250 - k),
            "250 bp reads must probe [100..250-k]: {:?}",
            offs_250
        );
        assert!(
            offs_250.iter().filter(|&&o| o > 100).count() >= 5,
            "250 bp reads should have multiple probes beyond 100: {:?}",
            offs_250
        );
    }

    #[test]
    fn adaptive_span_cap_floors_at_1500_and_scales_with_median_plus_6_mad() {
        assert_eq!(compute_adaptive_span_cap(450.0, 50.0), 1_500);
        assert_eq!(compute_adaptive_span_cap(800.0, 80.0), 1_500);
        assert_eq!(compute_adaptive_span_cap(1_200.0, 100.0), 1_800);
        assert_eq!(compute_adaptive_span_cap(1_200.0, 150.0), 2_100);
    }

    #[test]
    fn estimate_insert_size_dist_retains_valid_1200bp_tail_and_rejects_chimeras() {
        // Symmetric 1,200 bp library with MAD = 100 bp and valid pairs > 1,500 bp (up to 1,750 bp),
        // plus chimeric outliers at 6,000 bp (> median + 6 * MAD = 1,800 bp).
        let mut samples = Vec::new();
        for _ in 0..10 {
            samples
                .extend_from_slice(&[950, 1_050, 1_100, 1_150, 1_200, 1_250, 1_300, 1_450, 1_650]);
        }
        // Add valid pairs in (1500, 1800] and chimeric outliers beyond 1800
        samples.extend_from_slice(&[1_550, 1_600, 1_700, 1_750, 6_000, 6_500, 7_000]);

        let (dist, cap) = estimate_insert_size_dist(samples);
        assert!(
            (dist.median - 1_200.0).abs() <= 50.0,
            "expected median near 1200, got {}",
            dist.median
        );
        assert!(
            cap > 1_500 && cap >= (dist.median + 6.0 * dist.mad).ceil() as usize,
            "adaptive span cap {} must exceed 1500 and match median+6*MAD",
            cap
        );
        assert!(
            dist.max_insert > 1_500,
            "1,200 bp library max_insert ({}) must exceed 1,500 bp",
            dist.max_insert
        );
    }

    #[test]
    fn index_mapper_kmers_respects_budget_and_extends_longest_unitig_interior() {
        let k = 31;
        let mut graph = CdbgGraph::new(k);
        // Create 3 unitigs: 6,000 bp, 4,000 bp, 1,200 bp (total ~11,110 k-mers).
        for (idx, len) in [6_000usize, 4_000, 1_200].into_iter().enumerate() {
            let seq = make_dna(0x1234_0000 + (idx as u64) * 100_000, len);
            let sid = graph.arena.push_seq(&seq);
            graph
                .nodes
                .push(UnitigNode::new(idx as u32, sid, len as u32, 30.0));
        }

        // Budget smaller than total (~11.1k):
        // (1) At budget = 10,200, longest unitig (id=0, 6,000 bp) gets its full interior indexed
        //     while all unitigs retain 1,500-kmer terminal flanks.
        let budget_full = 10_200;
        let (index, metas) = index_mapper_kmers::<u64>(&graph, k, budget_full);
        assert!(
            index.len() <= budget_full,
            "indexed k-mers {} must respect budget {}",
            index.len(),
            budget_full
        );
        assert!(
            metas[0].fully_indexed && metas[0].contiguous_prefix_bp == 6_000,
            "longest unitig must be prioritized for full contiguous interior indexing: {:?}",
            metas[0]
        );
        assert!(metas[2].fully_indexed);

        // (2) At tighter budget = 8,000, longest unitig still gets contiguous prefix extension
        //     beyond its 1,000 bp terminal flank while strictly respecting the budget ceiling.
        let budget_tight = 8_000;
        let (index_tight, metas_tight) = index_mapper_kmers::<u64>(&graph, k, budget_tight);
        assert!(
            index_tight.len() <= budget_tight,
            "indexed k-mers {} must respect tight budget {}",
            index_tight.len(),
            budget_tight
        );
        assert!(
            metas_tight[0].contiguous_prefix_bp > 3_500,
            "longest unitig must receive contiguous interior extension under tight budget: {:?}",
            metas_tight[0]
        );
        assert!(metas_tight[2].fully_indexed);
    }
}
