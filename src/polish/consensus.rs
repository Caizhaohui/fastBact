//! In-memory pileup consensus polishing.
//!
//! Replaces BWA + Pilon by anchoring reads with exact 31-mer seeds on a coprime
//! `(15, 2)` contig/read probe grid, gating candidate placements with a read-level
//! ungapped mismatch and localized indel-shift burst filter, accumulating `u32`
//! per-position nucleotide base counts, and substituting reference alleles with
//! `> 75%` support.

use crate::common::bitseq::{
    is_acgt_ascii, ReadBank, ASCII_TO_2BIT, COMPLEMENT_2BIT, TWO_BIT_TO_ASCII,
};
use crate::common::kmer::{nthash_canonical, RollingNtHash};
use crate::graph::cdbg::{CdbgGraph, UnitigNode};
use hashbrown::HashMap;
use rustc_hash::FxHasher;
use std::hash::BuildHasherDefault;

type FxHashMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

/// Seed k-mer length used for anchoring reads onto assembled contigs.
const SEED_K: usize = 31;

/// Contig seed stride (`S_c = 15`). Coprime with `READ_PROBE_STEP = 2` (`gcd(15, 2) = 1`).
/// Any error-free read of length `L >= SEED_K + (CONTIG_SEED_STEP - 1) * READ_PROBE_STEP = 59` bp
/// (covering `L in {75, 100, 150, 250}` bp) spans a complete residue system modulo 15 on both
/// strands, guaranteeing 100% phase reachability (M1D-01, `FB-AUD-006.2`).
const CONTIG_SEED_STEP: usize = 15;

/// Read probe stride (`S_r = 2`), coprime with `CONTIG_SEED_STEP = 15`.
const READ_PROBE_STEP: usize = 2;

/// Sliding window size (in compared ACGT bases) for localized indel-shift burst detection
/// (M1D-01, `FB-AUD-006.3`).
const INDEL_BURST_WINDOW: usize = 12;

/// Maximum mismatches tolerated within any `INDEL_BURST_WINDOW` consecutive compared ACGT bases.
/// Four or more mismatches in 12 bases (`>= 33.3%` local divergence) rejects off-frame
/// indel-shifted and chimeric tails before any vote is cast.
const INDEL_BURST_MAX_MISMATCHES: u32 = 3;

/// Bitmask retaining the latest `INDEL_BURST_WINDOW` mismatch bits.
const INDEL_BURST_MASK: u16 = (1u16 << INDEL_BURST_WINDOW) - 1;

/// Minimum pileup depth required to substitute a contig base.
const MIN_POLISH_COV: u64 = 5;

fn output_eligible(node: &UnitigNode, min_output_len: usize) -> bool {
    !node.is_deleted && node.seq_len as usize >= min_output_len
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum AnchorOrientation {
    Forward,
    Reverse,
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum AlignmentDecision {
    Accept,
    RejectMismatch,
    RejectIndelBurst,
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum FilterRejection {
    Mismatch,
    IndelBurst,
}

#[inline]
fn is_reverse_complement_exact(anchor: &[u8], read_kmer: &[u8]) -> bool {
    if anchor.len() != read_kmer.len() {
        return false;
    }
    let k = anchor.len();
    for j in 0..k {
        let b_anc = anchor[j];
        let b_read = read_kmer[k - 1 - j];
        let comp = match b_read {
            b'A' | b'a' => b'T',
            b'T' | b't' => b'A',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            _ => return false,
        };
        if !b_anc.eq_ignore_ascii_case(&comp) {
            return false;
        }
    }
    true
}

/// Validates a candidate ungapped read-to-contig placement prior to casting pileup votes
/// (M1D-01, `FB-AUD-006.3`).
///
/// Non-ACGT read bases are skipped (preserving M1B-01 `FB-AUD-003.3`). Rejects the
/// alignment if either:
/// - a localized indel-shift / chimeric mismatch burst occurs (`> 3` mismatches in any
///   12 consecutive compared ACGT bases), or
/// - the global mismatch fraction exceeds `4%` (`mismatches * 25 > compared`).
#[inline]
fn validate_ungapped_alignment(
    read: &[u8],
    contig: &[u8],
    coord: i64,
    orientation: AnchorOrientation,
) -> AlignmentDecision {
    let contig_len = contig.len() as i64;
    let mut compared: usize = 0;
    let mut mismatches: usize = 0;
    let mut burst_bits: u16 = 0;

    match orientation {
        AnchorOrientation::Forward => {
            for (idx, &b) in read.iter().enumerate() {
                if !is_acgt_ascii(b) {
                    continue;
                }
                let target_pos = coord + idx as i64;
                if (0..contig_len).contains(&target_pos) {
                    let read_code = ASCII_TO_2BIT[b as usize];
                    let ref_code = ASCII_TO_2BIT[contig[target_pos as usize] as usize];
                    let is_mm = (read_code != ref_code) as u16;
                    compared += 1;
                    mismatches += is_mm as usize;
                    burst_bits = ((burst_bits << 1) | is_mm) & INDEL_BURST_MASK;
                    if burst_bits.count_ones() > INDEL_BURST_MAX_MISMATCHES {
                        return AlignmentDecision::RejectIndelBurst;
                    }
                }
            }
        }
        AnchorOrientation::Reverse => {
            for (idx, &b) in read.iter().enumerate() {
                if !is_acgt_ascii(b) {
                    continue;
                }
                let target_pos = coord - idx as i64;
                if (0..contig_len).contains(&target_pos) {
                    let raw_code = ASCII_TO_2BIT[b as usize] as usize;
                    let read_code = COMPLEMENT_2BIT[raw_code];
                    let ref_code = ASCII_TO_2BIT[contig[target_pos as usize] as usize];
                    let is_mm = (read_code != ref_code) as u16;
                    compared += 1;
                    mismatches += is_mm as usize;
                    burst_bits = ((burst_bits << 1) | is_mm) & INDEL_BURST_MASK;
                    if burst_bits.count_ones() > INDEL_BURST_MAX_MISMATCHES {
                        return AlignmentDecision::RejectIndelBurst;
                    }
                }
            }
        }
    }

    if compared == 0 || mismatches * 25 > compared {
        AlignmentDecision::RejectMismatch
    } else {
        AlignmentDecision::Accept
    }
}

/// Evaluates whether a single pileup site should substitute `current_base`.
///
/// Uses `u64` summation over `[u32; 4]` base counts and exact integer comparison
/// (`max_cnt * 4 > total_cov * 3`) for strict `> 75%` allele support, eliminating
/// `u16` saturation and overflow panics/wraps at depths `>= 65,536` (M1D-01, `FB-AUD-006.4`).
#[inline]
fn resolve_consensus_base(current_base: u8, counts: [u32; 4]) -> Option<u8> {
    let total_cov: u64 = counts.iter().map(|&c| c as u64).sum();
    if total_cov < MIN_POLISH_COV {
        return None;
    }

    let mut max_idx = 0usize;
    let mut max_cnt = counts[0];
    for (idx, &cnt) in counts.iter().enumerate().skip(1) {
        if cnt > max_cnt {
            max_cnt = cnt;
            max_idx = idx;
        }
    }

    if (max_cnt as u64) * 4 > total_cov * 3 {
        let polished_base = TWO_BIT_TO_ASCII[max_idx];
        if !current_base.eq_ignore_ascii_case(&polished_base) {
            return Some(polished_base);
        }
    }
    None
}

/// Statistics collected during consensus polishing.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PolishStats {
    pub bases_modified: usize,
    pub reads_seen: usize,
    pub fwd_mapped_reads: usize,
    pub rev_mapped_reads: usize,
    pub fwd_pileup_bases: usize,
    pub rev_pileup_bases: usize,
    pub rejected_anchors: usize,
    pub rejected_short_reads: usize,
    pub unanchored_reads: usize,
    pub rejected_mismatch_reads: usize,
    pub rejected_indel_reads: usize,
}

impl PolishStats {
    /// Fraction of observed reads that anchored, passed alignment gating, and cast votes.
    pub fn mapped_fraction(&self) -> f64 {
        if self.reads_seen == 0 {
            0.0
        } else {
            (self.fwd_mapped_reads + self.rev_mapped_reads) as f64 / self.reads_seen as f64
        }
    }
}

struct PolisherState {
    seed_index: FxHashMap<u64, (u32, usize)>,
    contig_seqs: Vec<Vec<u8>>,
    pileups: Vec<Vec<[u32; 4]>>,
}

impl PolisherState {
    fn build(graph: &CdbgGraph, min_output_len: usize) -> Self {
        let k = SEED_K;
        let n = graph.nodes.len();

        let mut contig_seqs: Vec<Vec<u8>> = Vec::with_capacity(n);
        let mut total_active_len: usize = 0;

        for (id, node) in graph.nodes.iter().enumerate() {
            if !output_eligible(node, min_output_len) {
                contig_seqs.push(Vec::new());
            } else {
                let seq = graph.get_unitig_seq(id as u32);
                total_active_len += seq.len();
                contig_seqs.push(seq);
            }
        }

        let est_seeds = (total_active_len / CONTIG_SEED_STEP).max(1024);
        let mut seed_index: FxHashMap<u64, (u32, usize)> =
            FxHashMap::with_capacity_and_hasher(est_seeds, Default::default());
        let mut seed_counts: FxHashMap<u64, u32> =
            FxHashMap::with_capacity_and_hasher(est_seeds, Default::default());

        // Pass 1: sample candidate seeds on the coprime contig grid (step = 15 bp).
        for (id, seq) in contig_seqs.iter().enumerate() {
            if seq.len() < k {
                continue;
            }
            let mut i = 0;
            while i + k <= seq.len() {
                let h = nthash_canonical(&seq[i..i + k]);
                seed_index.insert(h, (id as u32, i));
                seed_counts.insert(h, 0);
                i += CONTIG_SEED_STEP;
            }
        }

        // Pass 2: count occurrences of candidate seeds across ALL sliding k-mers in active
        // contigs using O(1) rolling ntHash to strictly filter multi-copy repeat seeds.
        if !seed_counts.is_empty() {
            for seq in &contig_seqs {
                if seq.len() < k {
                    continue;
                }
                let mut rolling = RollingNtHash::new(&seq[..k]);
                if let Some(c) = seed_counts.get_mut(&rolling.canonical()) {
                    *c = c.saturating_add(1);
                }
                for i in 1..=(seq.len() - k) {
                    let h = rolling.roll(seq[i - 1], seq[i + k - 1]);
                    if let Some(c) = seed_counts.get_mut(&h) {
                        *c = c.saturating_add(1);
                    }
                }
            }
        }

        // Keep truly unique seeds (exact count == 1 across the full active contig set).
        seed_index.retain(|h, _| *seed_counts.get(h).unwrap_or(&0) == 1);
        drop(seed_counts);

        // Allocate `u32` pileup tables for output-eligible contigs (M1D-01, `FB-AUD-006.4`).
        let mut pileups: Vec<Vec<[u32; 4]>> = Vec::with_capacity(n);
        for seq in &contig_seqs {
            if seq.is_empty() {
                pileups.push(Vec::new());
            } else {
                pileups.push(vec![[0u32; 4]; seq.len()]);
            }
        }

        Self {
            seed_index,
            contig_seqs,
            pileups,
        }
    }

    fn process_read(&mut self, read: &[u8], stats: &mut PolishStats) {
        let k = SEED_K;
        stats.reads_seen += 1;

        if read.len() < k {
            stats.rejected_short_reads += 1;
            return;
        }
        if self.seed_index.is_empty() {
            stats.unanchored_reads += 1;
            return;
        }

        let mut accepted: Option<(u32, i64, AnchorOrientation)> = None;
        let mut had_hash_hit = false;
        let mut filter_rejection: Option<FilterRejection> = None;
        let mut last_rejected_placement: Option<(u32, i64, AnchorOrientation)> = None;

        let mut rolling = RollingNtHash::new(&read[..k]);
        let mut r_pos = 0usize;

        loop {
            let h = rolling.canonical();
            if let Some(&(contig_id, contig_pos)) = self.seed_index.get(&h) {
                let c_seq = &self.contig_seqs[contig_id as usize];
                let anchor_kmer = &c_seq[contig_pos..contig_pos + k];
                let read_kmer = &read[r_pos..r_pos + k];

                let orientation = if anchor_kmer.eq_ignore_ascii_case(read_kmer) {
                    Some(AnchorOrientation::Forward)
                } else if is_reverse_complement_exact(anchor_kmer, read_kmer) {
                    Some(AnchorOrientation::Reverse)
                } else {
                    if read_kmer.iter().all(|&b| is_acgt_ascii(b)) {
                        had_hash_hit = true;
                    }
                    None
                };

                if let Some(orient) = orientation {
                    let coord = match orient {
                        AnchorOrientation::Forward => (contig_pos as i64) - (r_pos as i64),
                        AnchorOrientation::Reverse => {
                            (contig_pos as i64) + (k as i64) - 1 + (r_pos as i64)
                        }
                    };
                    let placement = (contig_id, coord, orient);
                    if last_rejected_placement != Some(placement) {
                        match validate_ungapped_alignment(read, c_seq, coord, orient) {
                            AlignmentDecision::Accept => {
                                accepted = Some(placement);
                                break;
                            }
                            AlignmentDecision::RejectIndelBurst => {
                                last_rejected_placement = Some(placement);
                                filter_rejection = Some(FilterRejection::IndelBurst);
                            }
                            AlignmentDecision::RejectMismatch => {
                                last_rejected_placement = Some(placement);
                                if filter_rejection.is_none() {
                                    filter_rejection = Some(FilterRejection::Mismatch);
                                }
                            }
                        }
                    }
                }
            }

            let next_r = r_pos + READ_PROBE_STEP;
            if next_r + k > read.len() {
                break;
            }
            for step in 0..READ_PROBE_STEP {
                let pos = r_pos + step;
                rolling.roll(read[pos], read[pos + k]);
            }
            r_pos = next_r;
        }

        match accepted {
            Some((contig_id, coord, orientation)) => {
                let pileup = &mut self.pileups[contig_id as usize];
                match orientation {
                    AnchorOrientation::Forward => {
                        let mut voted = false;
                        for (idx, &b) in read.iter().enumerate() {
                            // M1B-01 (FB-AUD-003.3): ambiguous bases never vote.
                            if !is_acgt_ascii(b) {
                                continue;
                            }
                            let target_pos = coord + idx as i64;
                            if target_pos >= 0 && (target_pos as usize) < pileup.len() {
                                let code = ASCII_TO_2BIT[b as usize] as usize;
                                pileup[target_pos as usize][code] =
                                    pileup[target_pos as usize][code].saturating_add(1);
                                stats.fwd_pileup_bases += 1;
                                voted = true;
                            }
                        }
                        if voted {
                            stats.fwd_mapped_reads += 1;
                        }
                    }
                    AnchorOrientation::Reverse => {
                        let mut voted = false;
                        // Formula: p(i) = c + k - 1 + r - i
                        for (idx, &b) in read.iter().enumerate() {
                            // M1B-01 (FB-AUD-003.3): ambiguous bases never vote.
                            if !is_acgt_ascii(b) {
                                continue;
                            }
                            let target_pos = coord - idx as i64;
                            if target_pos >= 0 && (target_pos as usize) < pileup.len() {
                                let raw_code = ASCII_TO_2BIT[b as usize] as usize;
                                let code = COMPLEMENT_2BIT[raw_code] as usize;
                                pileup[target_pos as usize][code] =
                                    pileup[target_pos as usize][code].saturating_add(1);
                                stats.rev_pileup_bases += 1;
                                voted = true;
                            }
                        }
                        if voted {
                            stats.rev_mapped_reads += 1;
                        }
                    }
                }
            }
            None => match filter_rejection {
                Some(FilterRejection::IndelBurst) => {
                    stats.rejected_indel_reads += 1;
                }
                Some(FilterRejection::Mismatch) => {
                    stats.rejected_mismatch_reads += 1;
                }
                None => {
                    if had_hash_hit {
                        stats.rejected_anchors += 1;
                    }
                    stats.unanchored_reads += 1;
                }
            },
        }
    }

    fn apply_consensus(self, graph: &mut CdbgGraph, stats: &mut PolishStats) {
        for (id, (mut seq, pileup)) in self.contig_seqs.into_iter().zip(self.pileups).enumerate() {
            if seq.is_empty() {
                continue;
            }
            // M1R (post-polish FASTA/GFA overlap-byte disagreement): linked
            // unitigs share exact `overlap_k`-byte suffix/prefix overlaps.
            // Consensus edits inside those regions would make the two sides
            // disagree, so each node freezes the first
            // `max(edges_rev.overlap_k)` bases (its prefix overlaps: edges
            // outgoing from the reverse strand leave the 3' end of RC(seq),
            // i.e. the 5' end of the forward sequence) and the last
            // `max(edges_fwd.overlap_k)` bases (its suffix overlaps: edges
            // outgoing from the forward strand leave the 3' end of the
            // forward sequence). Edits apply only strictly interior to
            // `[max_overlap_left, len - max_overlap_right]`.
            let node = &graph.nodes[id];
            let max_overlap_left: usize = node
                .edges_rev
                .iter()
                .map(|e| e.overlap_k as usize)
                .max()
                .unwrap_or(0);
            let max_overlap_right: usize = node
                .edges_fwd
                .iter()
                .map(|e| e.overlap_k as usize)
                .max()
                .unwrap_or(0);
            let interior_end = seq.len().saturating_sub(max_overlap_right);
            let mut modified = false;
            for pos in max_overlap_left..interior_end {
                if let Some(polished_base) = resolve_consensus_base(seq[pos], pileup[pos]) {
                    seq[pos] = polished_base;
                    modified = true;
                    stats.bases_modified += 1;
                }
            }
            if modified {
                let new_arena_id = graph.arena.push_seq(&seq);
                graph.nodes[id].seq_id = new_arena_id;
            }
        }
    }
}

/// Shared Stage-6 consensus polishing entry point (M1D-01, `FB-AUD-006.1`).
///
/// Streams all three `ReadBank` pools (`merged_reads`, `pe_forward`, AND `pe_reverse`)
/// in deterministic order with zero per-read heap allocations into the in-memory
/// consensus polisher.
pub fn polish_stage(graph: &mut CdbgGraph, bank: &ReadBank, min_output_len: usize) -> PolishStats {
    let mut stats = PolishStats::default();
    let mut state = PolisherState::build(graph, min_output_len);

    bank.for_each_read(0, |read| {
        state.process_read(read, &mut stats);
    });

    state.apply_consensus(graph, &mut stats);
    stats
}

/// Anchors reads from the read pool onto assembled contigs and performs fast in-memory
/// pileup error correction.
///
/// `min_output_len` is the FASTA retention threshold. Shorter residual nodes are kept in
/// the graph for connectivity accounting, but they are not consensus targets. Indexing
/// them lets a repeat copy capture the first read seed and drop coverage on the contig
/// that will actually be emitted.
pub fn polish_contigs(
    graph: &mut CdbgGraph,
    reads: impl Iterator<Item = Vec<u8>>,
    min_output_len: usize,
) -> PolishStats {
    let mut stats = PolishStats::default();
    let mut state = PolisherState::build(graph, min_output_len);

    for read in reads {
        state.process_read(&read, &mut stats);
    }

    state.apply_consensus(graph, &mut stats);
    stats
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::bitseq::reverse_complement_ascii;

    #[test]
    fn test_is_reverse_complement_exact() {
        let a = b"ATGCATGCATGCATGCATGCATGCATGCATG";
        let rc_a = reverse_complement_ascii(a);
        assert!(is_reverse_complement_exact(a, &rc_a));
        assert!(!is_reverse_complement_exact(a, a)); // Forward is not reverse complement (asymmetric)

        // Mutate one base
        let mut mutated = rc_a.clone();
        mutated[0] = if mutated[0] == b'A' { b'T' } else { b'A' };
        assert!(!is_reverse_complement_exact(a, &mutated));

        // Ambiguous base N must be rejected
        let mut with_n = rc_a.clone();
        with_n[5] = b'N';
        assert!(!is_reverse_complement_exact(a, &with_n));
    }

    #[test]
    fn test_reverse_coordinate_formula() {
        // c = 100, k = 31, r = 30
        let c = 100i64;
        let k = 31i64;
        let r = 30i64;
        let base_coord = c + k - 1 + r; // 100 + 31 - 1 + 30 = 160

        // At index i = r = 30, coordinate must be c + k - 1 = 130
        let p_at_r = base_coord - r;
        assert_eq!(p_at_r, c + k - 1);

        // At index i = r + k - 1 = 60, coordinate must be c = 100
        let p_at_end_of_seed = base_coord - (r + k - 1);
        assert_eq!(p_at_end_of_seed, c);

        // At index i = 0, coordinate is 160
        assert_eq!(base_coord - 0, 160);
    }

    // --- M1B-01 (FB-AUD-003.3): non-ACGT bases never vote in the pileup ---

    fn make_deterministic_dna(seed: u64, len: usize) -> Vec<u8> {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut buf = Vec::with_capacity(len);
        for i in 0..len {
            let r = crate::common::sketch::splitmix64(seed + i as u64);
            buf.push(alphabet[(r % 4) as usize]);
        }
        buf
    }

    fn mutate_base(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    fn create_test_graph(contig_seq: &[u8]) -> CdbgGraph {
        let mut graph = CdbgGraph::new(31);
        let seq_id = graph.arena.push_seq(contig_seq);
        graph
            .nodes
            .push(UnitigNode::new(0, seq_id, contig_seq.len() as u32, 20.0));
        graph
    }

    fn assert_stats_partition(stats: &PolishStats) {
        let accounted = stats.fwd_mapped_reads
            + stats.rev_mapped_reads
            + stats.rejected_short_reads
            + stats.unanchored_reads
            + stats.rejected_mismatch_reads
            + stats.rejected_indel_reads;
        assert_eq!(
            stats.reads_seen, accounted,
            "PolishStats partition invariant violated: {:?}",
            stats
        );
    }

    #[test]
    fn test_n_votes_excluded_from_forward_pileup() {
        // Contig base `C` at position 200 with 4x real forward coverage plus
        // 10 `N`-bearing reads: the `N`s must neither vote nor enter
        // `total_cov`. Position 150 has NO real coverage and is covered only
        // by `N`s — under the old `N -> A` aliasing it was flipped to `A`
        // unanimously (bases_modified = 1); with the guard it receives zero
        // votes. `fwd_pileup_bases` counts the 1,720 clean votes exactly
        // (aliasing would count 1,740).
        let mut contig = make_deterministic_dna(0x0033_0001, 500);
        contig[150] = b'G';
        contig[200] = b'C';
        let mut graph = create_test_graph(&contig);

        // 4 real forward reads over contig[200..260] (C at 4x).
        let real = contig[200..260].to_vec();
        // 10 N-bearing forward reads over contig[100..250].
        let n_bearing = {
            let mut read = contig[100..250].to_vec();
            read[50] = b'N'; // contig position 150 (no real coverage)
            read[100] = b'N'; // contig position 200 (C at 4x)
            read
        };

        let mut reads = vec![real; 4];
        reads.extend(vec![n_bearing; 10]);
        let stats = polish_contigs(&mut graph, reads.into_iter(), 0);

        assert_eq!(stats.bases_modified, 0);
        assert_eq!(graph.get_unitig_seq(0), contig);
        // 4 * 60 real votes + 10 * (150 - 2) clean votes from N-bearing reads.
        assert_eq!(stats.fwd_pileup_bases, 1720);
        assert_eq!(stats.fwd_mapped_reads, 14);
        assert_eq!(stats.rev_mapped_reads, 0);
        assert_stats_partition(&stats);
    }

    #[test]
    fn test_n_votes_excluded_from_reverse_pileup() {
        // Reverse-strand mirror of the forward case: `N` votes entering the
        // reverse loop would alias to `T` (ASCII_TO_2BIT -> COMPLEMENT_2BIT)
        // and flip the N-only position 150 (`G`) to `T`.
        let mut contig = make_deterministic_dna(0x0033_0002, 500);
        contig[150] = b'G';
        contig[200] = b'C';
        let mut graph = create_test_graph(&contig);

        // 4 real reverse reads over contig[171..231].
        let real = reverse_complement_ascii(&contig[171..231]);
        // 10 N-bearing reverse reads = RC(contig[100..256]) with `N` at the
        // offsets voting for contig positions 150 and 200.
        let n_bearing = {
            let mut read = reverse_complement_ascii(&contig[100..256]);
            read[105] = b'N'; // contig position 150 (no real coverage)
            read[55] = b'N'; // contig position 200 (C at 4x)
            read
        };

        let mut reads = vec![real; 4];
        reads.extend(vec![n_bearing; 10]);
        let stats = polish_contigs(&mut graph, reads.into_iter(), 0);

        assert_eq!(stats.bases_modified, 0);
        assert_eq!(graph.get_unitig_seq(0), contig);
        // 4 * 60 real votes + 10 * (156 - 2) clean votes from N-bearing reads.
        assert_eq!(stats.rev_pileup_bases, 1780);
        assert_eq!(stats.rev_mapped_reads, 14);
        assert_eq!(stats.fwd_mapped_reads, 0);
        assert_stats_partition(&stats);
    }

    // ------------------------------------------------------------------
    // M1D-01 Regression Suite (T1–T7 from M1_IMPLEMENTATION_CONTRACT.md)
    // ------------------------------------------------------------------

    /// T1 (`FB-AUD-006.1`): 500 bp contig with SNV at pos 200 + 10 reads supplied
    /// exclusively via `bank.pe_reverse` through `polish_stage` -> SNV corrected
    /// & `rev_mapped_reads > 0`. Also verifies all three `ReadBank` pools are consumed.
    #[test]
    fn test_m1d01_t1_polish_stage_consumes_pe_reverse_and_all_pools() {
        let truth = make_deterministic_dna(0xD101_0001, 500);
        let mut contig = truth.clone();
        contig[200] = mutate_base(truth[200]);

        let mut graph = create_test_graph(&contig);
        let mut bank = ReadBank::new();

        // Supply 10 reverse-complemented 150 bp reads exclusively via `bank.pe_reverse`.
        let rev_read = reverse_complement_ascii(&truth[130..280]);
        for _ in 0..10 {
            bank.pe_reverse.push_seq(&rev_read);
        }
        assert_eq!(bank.merged_reads.len(), 0);
        assert_eq!(bank.pe_forward.len(), 0);
        assert_eq!(bank.pe_reverse.len(), 10);

        let stats = polish_stage(&mut graph, &bank, 0);
        assert_eq!(
            graph.get_unitig_seq(0),
            truth,
            "T1: SNV at pos 200 must be corrected exclusively from bank.pe_reverse"
        );
        assert_eq!(stats.bases_modified, 1);
        assert_eq!(stats.reads_seen, 10);
        assert_eq!(stats.fwd_mapped_reads, 0);
        assert_eq!(stats.rev_mapped_reads, 10);
        assert_stats_partition(&stats);

        // Companion check: all three pools (merged_reads, pe_forward, pe_reverse)
        // contribute equally and independently correct separate SNVs.
        let truth3 = make_deterministic_dna(0xD101_0002, 900);
        let mut contig3 = truth3.clone();
        contig3[150] = mutate_base(truth3[150]); // covered only by merged_reads
        contig3[450] = mutate_base(truth3[450]); // covered only by pe_forward
        contig3[750] = mutate_base(truth3[750]); // covered only by pe_reverse

        let mut graph3 = create_test_graph(&contig3);
        let mut bank3 = ReadBank::new();
        for _ in 0..6 {
            bank3.merged_reads.push_seq(&truth3[80..260]);
            bank3.pe_forward.push_seq(&truth3[380..530]);
            bank3
                .pe_reverse
                .push_seq(&reverse_complement_ascii(&truth3[680..830]));
        }

        let stats3 = polish_stage(&mut graph3, &bank3, 0);
        assert_eq!(graph3.get_unitig_seq(0), truth3);
        assert_eq!(stats3.bases_modified, 3);
        assert_eq!(stats3.reads_seen, 18);
        assert_eq!(stats3.fwd_mapped_reads, 12);
        assert_eq!(stats3.rev_mapped_reads, 6);
        assert_stats_partition(&stats3);
    }

    /// T2 (`FB-AUD-006.2`): Sweep all 25 start phases `x == p (mod 25)` at
    /// `L in {75, 100, 150, 250}` bp -> assert 25/25 phases anchor (`mapped >= 10` each)
    /// on both strands; plus 1% per-base error variant asserting
    /// `mapped_fraction >= 0.6 * error_free`.
    #[test]
    fn test_m1d01_t2_coprime_phase_sweep_and_error_utilization() {
        let contig = make_deterministic_dna(0xD101_0002, 1_000);

        for &read_len in &[75usize, 100, 150, 250] {
            for phase in 0..25usize {
                let start = 100 + phase; // 100 == 0 (mod 25) => start == phase (mod 25)
                let slice = &contig[start..start + read_len];

                // Forward strand phase check
                let mut g_fwd = create_test_graph(&contig);
                let s_fwd = polish_contigs(&mut g_fwd, vec![slice.to_vec(); 10].into_iter(), 0);
                assert!(
                    s_fwd.fwd_mapped_reads >= 10,
                    "T2 fwd phase {} at L={} failed to anchor: {:?}",
                    phase,
                    read_len,
                    s_fwd
                );
                assert_eq!(s_fwd.fwd_pileup_bases, 10 * read_len);
                assert_eq!(s_fwd.bases_modified, 0);
                assert_stats_partition(&s_fwd);

                // Reverse strand phase check
                let mut g_rev = create_test_graph(&contig);
                let rev = reverse_complement_ascii(slice);
                let s_rev = polish_contigs(&mut g_rev, vec![rev; 10].into_iter(), 0);
                assert!(
                    s_rev.rev_mapped_reads >= 10,
                    "T2 rev phase {} at L={} failed to anchor: {:?}",
                    phase,
                    read_len,
                    s_rev
                );
                assert_eq!(s_rev.rev_pileup_bases, 10 * read_len);
                assert_eq!(s_rev.bases_modified, 0);
                assert_stats_partition(&s_rev);
            }
        }

        // 1% per-base error variant across L in {100, 150, 250} bp
        let long_contig = make_deterministic_dna(0xD101_0202, 2_000);
        for &read_len in &[100usize, 150, 250] {
            let n_reads = 400usize;
            let mut clean_reads = Vec::with_capacity(n_reads);
            let mut noisy_reads = Vec::with_capacity(n_reads);

            for i in 0..n_reads {
                let r = crate::common::sketch::splitmix64(
                    0xD101_E000 ^ ((read_len as u64) << 32) ^ (i as u64),
                );
                let start = (r as usize) % (long_contig.len() - read_len);
                let is_rev = (r >> 63) == 1;
                let clean = if is_rev {
                    reverse_complement_ascii(&long_contig[start..start + read_len])
                } else {
                    long_contig[start..start + read_len].to_vec()
                };
                let mut noisy = clean.clone();
                for (j, b) in noisy.iter_mut().enumerate() {
                    let e = crate::common::sketch::splitmix64(
                        0xD101_E111 ^ ((read_len as u64) << 32) ^ ((i as u64) * 997 + j as u64),
                    );
                    if e % 100 == 0 {
                        *b = mutate_base(*b);
                    }
                }
                clean_reads.push(clean);
                noisy_reads.push(noisy);
            }

            let mut g_clean = create_test_graph(&long_contig);
            let s_clean = polish_contigs(&mut g_clean, clean_reads.into_iter(), 0);
            let mut g_noisy = create_test_graph(&long_contig);
            let s_noisy = polish_contigs(&mut g_noisy, noisy_reads.into_iter(), 0);

            assert!(
                s_clean.mapped_fraction() >= 0.99,
                "T2 error-free mapped_fraction too low at L={}: {:.4}",
                read_len,
                s_clean.mapped_fraction()
            );
            assert!(
                s_noisy.mapped_fraction() >= 0.6 * s_clean.mapped_fraction(),
                "T2 1%-error mapped_fraction ({:.4}) < 0.6 * error-free ({:.4}) at L={}",
                s_noisy.mapped_fraction(),
                s_clean.mapped_fraction(),
                read_len
            );
            assert_eq!(s_noisy.bases_modified, 0);
            assert_stats_partition(&s_clean);
            assert_stats_partition(&s_noisy);
        }
    }

    /// T3/T4/T5 (`FB-AUD-006.3`): 1-bp deletion reads (all-shifted, near-end burst, and
    /// 13:3 majority), 6 identical chimeric `[31-mer + 69 bp garbage]` reads, uniform
    /// `> 4%` noisy reads, 10 `N`-bearing reads, and 2-copy repeat-flank fixtures ->
    /// assert `false_edit_rate == 0`.
    #[test]
    fn test_m1d01_t3_t4_t5_indel_chimera_n_and_repeat_flank_rejection() {
        let truth = make_deterministic_dna(0xD101_0003, 600);

        // T3a (C3 all-shifted): 10 reads with 1-bp deletion at offset 40 (fwd + rev).
        {
            let mut del_fwd = Vec::with_capacity(150);
            del_fwd.extend_from_slice(&truth[100..140]);
            del_fwd.extend_from_slice(&truth[141..251]);
            assert_eq!(del_fwd.len(), 150);

            let mut g = create_test_graph(&truth);
            let stats = polish_contigs(&mut g, vec![del_fwd.clone(); 10].into_iter(), 0);
            assert_eq!(stats.bases_modified, 0, "T3a fwd: 1-bp del must not edit");
            assert_eq!(g.get_unitig_seq(0), truth);
            assert_eq!(stats.fwd_mapped_reads, 0);
            assert_eq!(stats.rejected_indel_reads, 10);
            assert_stats_partition(&stats);

            let del_rev = reverse_complement_ascii(&del_fwd);
            let mut g_rev = create_test_graph(&truth);
            let s_rev = polish_contigs(&mut g_rev, vec![del_rev; 10].into_iter(), 0);
            assert_eq!(s_rev.bases_modified, 0, "T3a rev: 1-bp del must not edit");
            assert_eq!(g_rev.get_unitig_seq(0), truth);
            assert_eq!(s_rev.rev_mapped_reads, 0);
            assert_eq!(s_rev.rejected_indel_reads, 10);
            assert_stats_partition(&s_rev);
        }

        // T3b (near-end 1-bp deletion burst on a 250 bp read: only 10 bp shifted at 3' tail,
        // global mismatch ~3% <= 4%, caught specifically by localized burst detector).
        {
            let mut tail_del = Vec::with_capacity(250);
            tail_del.extend_from_slice(&truth[100..340]);
            tail_del.extend_from_slice(&truth[341..351]);
            assert_eq!(tail_del.len(), 250);

            let mut g = create_test_graph(&truth);
            let stats = polish_contigs(&mut g, vec![tail_del; 10].into_iter(), 0);
            assert_eq!(
                stats.bases_modified, 0,
                "T3b: near-end 1-bp del burst must not cause false edits"
            );
            assert_eq!(g.get_unitig_seq(0), truth);
            assert_eq!(stats.rejected_indel_reads, 10);
            assert_stats_partition(&stats);
        }

        // T3c (13:3 majority variant): 13 shifted 1-bp-deletion reads + 3 clean truth reads.
        {
            let mut del_fwd = Vec::with_capacity(150);
            del_fwd.extend_from_slice(&truth[100..140]);
            del_fwd.extend_from_slice(&truth[141..251]);
            let clean = truth[100..250].to_vec();

            let mut reads = vec![del_fwd; 13];
            reads.extend(vec![clean; 3]);

            let mut g = create_test_graph(&truth);
            let stats = polish_contigs(&mut g, reads.into_iter(), 0);
            assert_eq!(stats.bases_modified, 0);
            assert_eq!(g.get_unitig_seq(0), truth);
            assert_eq!(stats.fwd_mapped_reads, 3);
            assert_eq!(stats.rejected_indel_reads, 13);
            assert_stats_partition(&stats);
        }

        // T4a (C4 chimera): 6 identical chimeric `[31-mer + 69 bp garbage]` reads (fwd + rev).
        {
            let garbage = make_deterministic_dna(0xBAD0_C400, 69);
            let mut chimera = Vec::with_capacity(100);
            chimera.extend_from_slice(&truth[150..181]);
            chimera.extend_from_slice(&garbage);
            assert_eq!(chimera.len(), 100);

            let mut g = create_test_graph(&truth);
            let stats = polish_contigs(&mut g, vec![chimera.clone(); 6].into_iter(), 0);
            assert_eq!(stats.bases_modified, 0, "T4a fwd: chimera must not edit");
            assert_eq!(g.get_unitig_seq(0), truth);
            assert_eq!(stats.fwd_mapped_reads, 0);
            assert_eq!(
                stats.rejected_indel_reads + stats.rejected_mismatch_reads,
                6
            );
            assert_stats_partition(&stats);

            let mut chimera_rev = Vec::with_capacity(100);
            chimera_rev.extend_from_slice(&reverse_complement_ascii(&truth[150..181]));
            chimera_rev.extend_from_slice(&garbage);
            let mut g_rev = create_test_graph(&truth);
            let s_rev = polish_contigs(&mut g_rev, vec![chimera_rev; 6].into_iter(), 0);
            assert_eq!(s_rev.bases_modified, 0, "T4a rev: chimera must not edit");
            assert_eq!(g_rev.get_unitig_seq(0), truth);
            assert_eq!(s_rev.rev_mapped_reads, 0);
            assert_eq!(
                s_rev.rejected_indel_reads + s_rev.rejected_mismatch_reads,
                6
            );
            assert_stats_partition(&s_rev);
        }

        // T4b (uniform > 4% mismatch read without any 4-in-12 burst): 150 bp read starting
        // at c=105 (multiple of 15, anchored at r=0) with 8 evenly spaced mismatches
        // (5.33% > 4%, max 1 mismatch per 12 bp window).
        {
            let mut noisy = truth[105..255].to_vec();
            for &pos in &[45usize, 60, 75, 90, 105, 120, 135, 149] {
                noisy[pos] = mutate_base(noisy[pos]);
            }

            let mut g = create_test_graph(&truth);
            let stats = polish_contigs(&mut g, vec![noisy; 10].into_iter(), 0);
            assert_eq!(stats.bases_modified, 0);
            assert_eq!(g.get_unitig_seq(0), truth);
            assert_eq!(stats.fwd_mapped_reads, 0);
            assert_eq!(stats.rejected_mismatch_reads, 10);
            assert_eq!(stats.rejected_indel_reads, 0);
            assert_stats_partition(&stats);
        }

        // T5a (C5 N-bearing reads): 10 reads with `N` at concrete C/G/T sites.
        {
            let mut contig = truth.clone();
            contig[200] = b'C';
            contig[210] = b'G';
            contig[220] = b'T';

            let mut n_read = contig[150..300].to_vec();
            n_read[50] = b'N';
            n_read[60] = b'N';
            n_read[70] = b'N';

            let mut g = create_test_graph(&contig);
            let stats = polish_contigs(&mut g, vec![n_read; 10].into_iter(), 0);
            assert_eq!(stats.bases_modified, 0, "T5a: N bases must never edit");
            assert_eq!(g.get_unitig_seq(0), contig);
            assert_stats_partition(&stats);
        }

        // T5b (2-copy repeat-flank fixture):
        // (i) Collapsed repeat represented once (`FlankA + Repeat + FlankA2`); Copy-B reads
        // spanning `FlankB + Repeat` must NOT poison `FlankA` with `FlankB` bases.
        {
            let flank_a = make_deterministic_dna(0xD101_A001, 200);
            let repeat = make_deterministic_dna(0xD101_AE01, 120);
            let flank_a2 = make_deterministic_dna(0xD101_A002, 200);
            let flank_b = make_deterministic_dna(0xD101_B001, 200);

            let mut contig_a = Vec::with_capacity(520);
            contig_a.extend_from_slice(&flank_a);
            contig_a.extend_from_slice(&repeat);
            contig_a.extend_from_slice(&flank_a2);

            let mut copy_b_read = Vec::with_capacity(150);
            copy_b_read.extend_from_slice(&flank_b[140..200]); // 60 bp unique Copy-B flank
            copy_b_read.extend_from_slice(&repeat[..90]); // 90 bp shared repeat

            let mut g = create_test_graph(&contig_a);
            let stats = polish_contigs(&mut g, vec![copy_b_read; 10].into_iter(), 0);
            assert_eq!(
                stats.bases_modified, 0,
                "T5b(i): Copy-B flank read anchored in collapsed repeat must not poison Copy-A flank"
            );
            assert_eq!(g.get_unitig_seq(0), contig_a);
            assert_eq!(stats.fwd_mapped_reads, 0);
            assert_stats_partition(&stats);

            // (ii) Two-contig graph with Copy A and Copy B sharing identical `repeat`
            // (so Pass-2 dedup removes all repeat seeds) plus Copy-B reads spanning
            // `FlankB + Repeat`: Copy A stays completely untouched and Copy B matches itself.
            let flank_b2 = make_deterministic_dna(0xD101_B002, 200);
            let mut contig_b = Vec::with_capacity(520);
            contig_b.extend_from_slice(&flank_b);
            contig_b.extend_from_slice(&repeat);
            contig_b.extend_from_slice(&flank_b2);

            let mut g2 = CdbgGraph::new(31);
            let id_a = g2.arena.push_seq(&contig_a);
            g2.nodes
                .push(UnitigNode::new(0, id_a, contig_a.len() as u32, 20.0));
            let id_b = g2.arena.push_seq(&contig_b);
            g2.nodes
                .push(UnitigNode::new(1, id_b, contig_b.len() as u32, 20.0));

            let reads_b = vec![contig_b[120..270].to_vec(); 10];
            let stats2 = polish_contigs(&mut g2, reads_b.into_iter(), 0);
            assert_eq!(stats2.bases_modified, 0);
            assert_eq!(g2.get_unitig_seq(0), contig_a);
            assert_eq!(g2.get_unitig_seq(1), contig_b);
            assert_eq!(stats2.fwd_mapped_reads, 10);
            assert_stats_partition(&stats2);
        }
    }

    /// T6 (`FB-AUD-006.4`): 40,000 A + 30,000 C votes at one site -> zero panic and
    /// zero edit (`57.14% < 75%`); plus 65,536 same-base saturation check (proving
    /// `u32` counters do not saturate at `u16::MAX = 65,535`).
    #[test]
    fn test_m1d01_t6_u32_pileup_no_overflow_or_saturation() {
        let mut contig = make_deterministic_dna(0xD101_0006, 300);
        let target_pos = 185usize; // outside 31-mer seed at c_pos=150 ([150..181])
        contig[target_pos] = b'G';

        // 40,000 reads voting `A` + 30,000 reads voting `C` at target_pos (57.14% < 75%).
        let mut read_a = contig[150..210].to_vec();
        read_a[target_pos - 150] = b'A';
        let mut read_c = contig[150..210].to_vec();
        read_c[target_pos - 150] = b'C';

        let mut g_mixed = create_test_graph(&contig);
        let mixed_iter =
            std::iter::repeat_n(read_a.clone(), 40_000).chain(std::iter::repeat_n(read_c, 30_000));
        let s_mixed = polish_contigs(&mut g_mixed, mixed_iter, 0);

        assert_eq!(
            s_mixed.bases_modified, 0,
            "T6: 40k A + 30k C (57.1%) must NOT wrap u16 or trigger a false edit"
        );
        assert_eq!(g_mixed.get_unitig_seq(0)[target_pos], b'G');
        assert_eq!(s_mixed.fwd_mapped_reads, 70_000);
        assert_stats_partition(&s_mixed);

        // 65,536 same-base votes (exceeds u16::MAX = 65,535): clean edit without saturation.
        let mut g_sat = create_test_graph(&contig);
        let sat_iter = std::iter::repeat_n(read_a, 65_536);
        let s_sat = polish_contigs(&mut g_sat, sat_iter, 0);

        assert_eq!(s_sat.bases_modified, 1);
        assert_eq!(g_sat.get_unitig_seq(0)[target_pos], b'A');
        assert_eq!(s_sat.fwd_mapped_reads, 65_536);
        assert_stats_partition(&s_sat);

        // Exact boundary checks on `resolve_consensus_base` beyond u16::MAX and u32::MAX sum.
        assert_eq!(resolve_consensus_base(b'G', [40_000, 30_000, 0, 0]), None);
        // 65,536 / (65,536 + 22,000) = 74.87% <= 75% (would be distorted if A capped at 65,535)
        assert_eq!(resolve_consensus_base(b'G', [65_536, 22_000, 0, 0]), None);
        // 65,536 / (65,536 + 21,845) = 75.0003% > 75% -> edits to A
        assert_eq!(
            resolve_consensus_base(b'G', [65_536, 21_845, 0, 0]),
            Some(b'A')
        );
        // Sum of four u32::MAX values must not overflow u64.
        assert_eq!(
            resolve_consensus_base(b'G', [u32::MAX, u32::MAX, 0, 0]),
            None
        );
    }

    /// T7 (`M0-T05` Metrics Gate): 5 kb truth with 10 SNVs (interior, near-end, and
    /// repeat-adjacent), 150 bp reads at 30x and 100x (error-free and 1%-error variants).
    /// Gates: `recall >= 0.90` (100x error-free), `false_edit_rate == 0`,
    /// `mapped_fraction >= 0.95` (error-free), and positive recall at 30x.
    #[test]
    fn test_m1d01_t7_5kb_10snv_depth_and_accuracy_gate() {
        let mut truth = make_deterministic_dna(0xD101_0007, 5_000);
        // Embed a 100 bp 2-copy repeat at [2000..2100] and [3500..3600] so repeat-adjacent
        // SNV polishing is exercised directly.
        let rep = truth[2000..2100].to_vec();
        truth[3500..3600].copy_from_slice(&rep);

        // 10 SNVs spread across near-5'-end, interior, repeat-adjacent, and near-3'-end sites.
        let snv_positions = [
            40usize, 320, 777, 1450, 1990, // 1990 is 10 bp left of repeat copy 1
            2110, // 10 bp right of repeat copy 1
            2800, 3610, // 10 bp right of repeat copy 2
            4300, 4960, // near 3' end
        ];
        assert_eq!(snv_positions.len(), 10);

        let mut mutated_contig = truth.clone();
        for &pos in &snv_positions {
            mutated_contig[pos] = mutate_base(truth[pos]);
        }

        let simulate_reads = |depth: usize, error_pct: u64, seed: u64| -> Vec<Vec<u8>> {
            let read_len = 150usize;
            let n_reads = (truth.len() * depth) / read_len;
            let mut out = Vec::with_capacity(n_reads);
            for i in 0..n_reads {
                let r = crate::common::sketch::splitmix64(seed ^ (i as u64).wrapping_mul(0x9E37));
                // Deterministic uniform placement across [0 ..= truth.len() - read_len]
                let start = (r as usize) % (truth.len() - read_len + 1);
                let is_rev = (r >> 63) == 1;
                let mut read = if is_rev {
                    reverse_complement_ascii(&truth[start..start + read_len])
                } else {
                    truth[start..start + read_len].to_vec()
                };
                if error_pct > 0 {
                    for (j, b) in read.iter_mut().enumerate() {
                        let e = crate::common::sketch::splitmix64(
                            seed ^ 0x55AA_55AA ^ ((i as u64) * 1009 + j as u64),
                        );
                        if e % 100 < error_pct {
                            *b = mutate_base(*b);
                        }
                    }
                }
                out.push(read);
            }
            out
        };

        let eval = |depth: usize, error_pct: u64, seed: u64| -> (f64, f64, f64, PolishStats) {
            let mut g = create_test_graph(&mutated_contig);
            let reads = simulate_reads(depth, error_pct, seed);
            let stats = polish_contigs(&mut g, reads.into_iter(), 0);
            let polished = g.get_unitig_seq(0);

            let mut corrected_true = 0usize;
            for &pos in &snv_positions {
                if polished[pos] == truth[pos] {
                    corrected_true += 1;
                }
            }
            let mut false_edits = 0usize;
            for pos in 0..truth.len() {
                if polished[pos] != mutated_contig[pos] && polished[pos] != truth[pos] {
                    false_edits += 1;
                }
            }
            let recall = corrected_true as f64 / snv_positions.len() as f64;
            let false_edit_rate = (false_edits as f64 / truth.len() as f64) * 100_000.0;
            let mapped_fraction = stats.mapped_fraction();
            assert_stats_partition(&stats);
            (recall, false_edit_rate, mapped_fraction, stats)
        };

        // 100x error-free
        let (recall_100_ef, fer_100_ef, mf_100_ef, stats_100_ef) = eval(100, 0, 0x7001_0100);
        assert!(
            recall_100_ef >= 0.90,
            "T7 100x error-free recall {:.2} < 0.90 ({:?})",
            recall_100_ef,
            stats_100_ef
        );
        assert_eq!(fer_100_ef, 0.0, "T7 100x error-free false_edit_rate != 0");
        assert!(
            mf_100_ef >= 0.95,
            "T7 100x error-free mapped_fraction {:.4} < 0.95 ({:?})",
            mf_100_ef,
            stats_100_ef
        );

        // 30x error-free (pre-fix recall was ~0 due to ~8-16% utilization)
        let (recall_30_ef, fer_30_ef, mf_30_ef, stats_30_ef) = eval(30, 0, 0x7001_0030);
        assert!(
            recall_30_ef > 0.0,
            "T7 30x error-free must achieve positive recall ({:?})",
            stats_30_ef
        );
        assert_eq!(fer_30_ef, 0.0, "T7 30x error-free false_edit_rate != 0");
        assert!(
            mf_30_ef >= 0.95,
            "T7 30x error-free mapped_fraction {:.4} < 0.95 ({:?})",
            mf_30_ef,
            stats_30_ef
        );

        // 100x 1%-error variant
        let (recall_100_err, fer_100_err, mf_100_err, stats_100_err) = eval(100, 1, 0x7002_0100);
        assert!(
            recall_100_err >= 0.90,
            "T7 100x 1%-error recall {:.2} < 0.90 ({:?})",
            recall_100_err,
            stats_100_err
        );
        assert_eq!(fer_100_err, 0.0, "T7 100x 1%-error false_edit_rate != 0");
        assert!(
            mf_100_err >= 0.60 * mf_100_ef,
            "T7 100x 1%-error mapped_fraction {:.4} < 0.60 * {:.4} ({:?})",
            mf_100_err,
            mf_100_ef,
            stats_100_err
        );

        // 30x 1%-error variant
        let (recall_30_err, fer_30_err, _mf_30_err, stats_30_err) = eval(30, 1, 0x7002_0030);
        assert!(
            recall_30_err > 0.0,
            "T7 30x 1%-error must achieve positive recall ({:?})",
            stats_30_err
        );
        assert_eq!(fer_30_err, 0.0, "T7 30x 1%-error false_edit_rate != 0");
    }
}
