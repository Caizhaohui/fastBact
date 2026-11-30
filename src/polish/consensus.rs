//! In-memory pileup consensus polishing.
//!
//! Replaces BWA + Pilon by anchoring reads with exact 31-mer seeds and accumulating
//! per-position nucleotide base counts, substituting reference alleles with >75% support.

use crate::common::bitseq::{is_acgt_ascii, ASCII_TO_2BIT, TWO_BIT_TO_ASCII};
use crate::common::kmer::nthash_canonical;
use crate::graph::cdbg::{CdbgGraph, UnitigNode};
use hashbrown::HashMap;
use rustc_hash::FxHasher;
use std::hash::BuildHasherDefault;

type FxHashMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

fn output_eligible(node: &UnitigNode, min_output_len: usize) -> bool {
    !node.is_deleted && node.seq_len as usize >= min_output_len
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum AnchorOrientation {
    Forward,
    Reverse,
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

/// Statistics collected during consensus polishing.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PolishStats {
    pub bases_modified: usize,
    pub fwd_mapped_reads: usize,
    pub rev_mapped_reads: usize,
    pub fwd_pileup_bases: usize,
    pub rev_pileup_bases: usize,
    pub rejected_anchors: usize,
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
    let k = 31;
    let n = graph.nodes.len();
    let mut stats = PolishStats::default();

    let total_active_len: usize = graph
        .nodes
        .iter()
        .filter(|node| output_eligible(node, min_output_len))
        .map(|node| node.seq_len as usize)
        .sum();
    let est_seeds = (total_active_len / 25).max(1024);
    let mut seed_index: FxHashMap<u64, (u32, usize)> =
        FxHashMap::with_capacity_and_hasher(est_seeds, Default::default());
    let mut seed_counts: FxHashMap<u64, u32> =
        FxHashMap::with_capacity_and_hasher(est_seeds, Default::default());

    for id in 0..n as u32 {
        if !output_eligible(&graph.nodes[id as usize], min_output_len) {
            continue;
        }
        let seq = graph.get_unitig_seq(id);
        if seq.len() < k {
            continue;
        }

        // Sample candidate seeds every 25 bp
        let mut i = 0;
        while i + k <= seq.len() {
            let h = nthash_canonical(&seq[i..i + k]);
            seed_index.insert(h, (id, i));
            seed_counts.insert(h, 0);
            i += 25;
        }
    }

    // Pass 2: count occurrences of candidate seeds across ALL sliding k-mers in active contigs
    // to strictly filter out multi-copy repeat seeds (e.g. tRNA/rRNA clusters) that happen to be
    // sampled in only one copy due to grid phase alignment.
    for id in 0..n as u32 {
        if !output_eligible(&graph.nodes[id as usize], min_output_len) {
            continue;
        }
        let seq = graph.get_unitig_seq(id);
        if seq.len() < k {
            continue;
        }
        for w in seq.windows(k) {
            let h = nthash_canonical(w);
            if let Some(c) = seed_counts.get_mut(&h) {
                *c = c.saturating_add(1);
            }
        }
    }

    // Keep truly unique seeds (exact count == 1 across the full contig set)
    seed_index.retain(|h, _| *seed_counts.get(h).unwrap_or(&0) == 1);

    // 2. Pre-extract active contig sequences and initialize pileups
    let mut pileups: Vec<Vec<[u16; 4]>> = Vec::with_capacity(n);
    let mut contig_seqs: Vec<Vec<u8>> = Vec::with_capacity(n);

    for id in 0..n {
        let node = &graph.nodes[id];
        if !output_eligible(node, min_output_len) {
            pileups.push(Vec::new());
            contig_seqs.push(Vec::new());
        } else {
            let seq = graph.get_unitig_seq(id as u32);
            let len = seq.len();
            pileups.push(vec![[0u16; 4]; len]);
            contig_seqs.push(seq);
        }
    }

    // 3. Align reads against seeded contig windows (zero-allocation per read)
    for read in reads {
        if read.len() < k {
            continue;
        }

        // Look for anchor seed in read
        let mut best_anchor: Option<(u32, usize, usize, AnchorOrientation)> = None; // (contig_id, contig_pos, read_pos, orientation)
        let mut had_hash_hit = false;

        let mut r_pos = 0;
        while r_pos + k <= read.len() {
            let h = nthash_canonical(&read[r_pos..r_pos + k]);
            if let Some(&(contig_id, contig_pos)) = seed_index.get(&h) {
                had_hash_hit = true;
                let c_seq = &contig_seqs[contig_id as usize];
                let anchor_kmer = &c_seq[contig_pos..contig_pos + k];
                let read_kmer = &read[r_pos..r_pos + k];

                if anchor_kmer.eq_ignore_ascii_case(read_kmer) {
                    best_anchor = Some((contig_id, contig_pos, r_pos, AnchorOrientation::Forward));
                    break;
                } else if is_reverse_complement_exact(anchor_kmer, read_kmer) {
                    best_anchor = Some((contig_id, contig_pos, r_pos, AnchorOrientation::Reverse));
                    break;
                }
            }
            r_pos += 30;
        }

        if best_anchor.is_none() && had_hash_hit {
            stats.rejected_anchors += 1;
        }

        if let Some((contig_id, c_pos, r_pos, orientation)) = best_anchor {
            let pileup = &mut pileups[contig_id as usize];

            match orientation {
                AnchorOrientation::Forward => {
                    let mut voted = false;
                    let read_start_in_contig = (c_pos as i64) - (r_pos as i64);
                    for (idx, &b) in read.iter().enumerate() {
                        // M1B-01 (FB-AUD-003.3): ambiguous bases never vote.
                        // `ASCII_TO_2BIT` maps non-ACGT to 0, so an unguarded
                        // `N` would alias to `A`, inflating `total_cov` with
                        // spurious evidence for a concrete allele.
                        if !is_acgt_ascii(b) {
                            continue;
                        }
                        let target_pos = read_start_in_contig + idx as i64;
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
                    let base_coord = (c_pos as i64) + (k as i64) - 1 + (r_pos as i64);
                    for (idx, &b) in read.iter().enumerate() {
                        // M1B-01 (FB-AUD-003.3): ambiguous bases never vote.
                        // `ASCII_TO_2BIT` + `COMPLEMENT_2BIT` would alias an
                        // unguarded `N` to `T` on the reverse strand.
                        if !is_acgt_ascii(b) {
                            continue;
                        }
                        let target_pos = base_coord - idx as i64;
                        if target_pos >= 0 && (target_pos as usize) < pileup.len() {
                            let raw_code = ASCII_TO_2BIT[b as usize] as usize;
                            let code = crate::common::bitseq::COMPLEMENT_2BIT[raw_code] as usize;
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
    }

    // 4. Polish contig sequences based on pileup counts
    for id in 0..n as u32 {
        if !output_eligible(&graph.nodes[id as usize], min_output_len) {
            continue;
        }

        let mut seq = graph.get_unitig_seq(id);
        let pileup = &pileups[id as usize];
        let mut modified = false;

        for (pos, base) in seq.iter_mut().enumerate() {
            let counts = pileup[pos];
            let total_cov: u16 = counts.iter().sum();

            if total_cov >= 5 {
                // Find dominant allele
                let mut max_idx = 0;
                let mut max_cnt = counts[0];
                for idx in 1..4 {
                    if counts[idx] > max_cnt {
                        max_cnt = counts[idx];
                        max_idx = idx;
                    }
                }

                // If dominant allele has > 75% support and differs from current base
                if (max_cnt as f64) / (total_cov as f64) > 0.75 {
                    let polished_base = TWO_BIT_TO_ASCII[max_idx];
                    if !base.eq_ignore_ascii_case(&polished_base) {
                        *base = polished_base;
                        modified = true;
                        stats.bases_modified += 1;
                    }
                }
            }
        }

        if modified {
            let new_arena_id = graph.arena.push_seq(&seq);
            graph.nodes[id as usize].seq_id = new_arena_id;
        }
    }

    stats
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_is_reverse_complement_exact() {
        let a = b"ATGCATGCATGCATGCATGCATGCATGCATG";
        let rc_a = crate::common::bitseq::reverse_complement_ascii(a);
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

    fn create_test_graph(contig_seq: &[u8]) -> CdbgGraph {
        let mut graph = CdbgGraph::new(31);
        let seq_id = graph.arena.push_seq(contig_seq);
        graph
            .nodes
            .push(UnitigNode::new(0, seq_id, contig_seq.len() as u32, 20.0));
        graph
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
        // 10 N-bearing forward reads over contig[100..250]; the read anchors
        // on its clean first window (seed at contig position 100).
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

        // 4 real reverse reads over contig[171..231]; the read seed at
        // contig position 200 anchors at read offset 0.
        let real = crate::common::bitseq::reverse_complement_ascii(&contig[171..231]);
        // 10 N-bearing reverse reads = RC(contig[100..256]) with `N` at the
        // offsets voting for contig positions 150 and 200. The first scan
        // window (read[0..31] = RC(contig[225..256])) hits the sampled seed
        // at contig position 225, so the read anchors despite its Ns.
        let n_bearing = {
            let mut read = crate::common::bitseq::reverse_complement_ascii(&contig[100..256]);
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
    }
}
