//! Post-assembly curation and FASTA/GFA writer.
//!
//! - Flags strictly isolated graph cycles (`node.is_circular` with zero
//!   external edges) as circular contigs; bare cycles are never truncated
//!   (M1B-05, `FB-AUD-002.1`/`002.2`/`002.3`), and formats FASTA headers.
//! - Filters contigs by minimum length and coverage, and discards homopolymer artifacts.
//! - Deduplicates circular contigs strictly by canonical rotated/RC sequence
//!   equivalence (M1B-03, `FB-AUD-001.1`), never by length proximity.
//! - Writes `contigs.fa` and GFA v1.0 `assembly_graph.gfa`.

use crate::graph::cdbg::{CdbgGraph, UnitigNode};
use anyhow::{Context, Result};
use std::fs::{create_dir_all, File};
use std::io::{BufWriter, Write};
use std::path::Path;

/// Minimum rotated-sequence identity for circular contig deduplication
/// (M1B-03, `FB-AUD-001.1`): distinct co-occurring plasmids of similar
/// length must survive; rotated/RC re-emissions of one replicon must not.
const CIRCULAR_DEDUP_IDENTITY: f64 = 0.99;

/// Final assembled and curated contig record.
#[derive(Clone, Debug, PartialEq)]
pub struct AssembledContig {
    pub id: usize,
    pub node_id: u32,
    pub name: String,
    pub seq: Vec<u8>,
    pub len: usize,
    pub cov: f32,
    pub is_circular: bool,
}

/// `true` when `node` is an isolated graph cycle: marked circular and every
/// incident edge (both strands) is a self-loop, i.e. the replicon has zero
/// external neighbors.
///
/// M1B-05 (`FB-AUD-002.1`): circularity derives strictly from this isolated
/// cycle topology. The former heuristic 25–130 bp terminal-overlap flag and
/// its truncation are removed — a terminal direct repeat (e.g. the
/// `NC_003923.1:434,819–435,991` 1,173 bp `R(53)+X(1,067)+R'(53)` contig)
/// is not a circle, and a bare periodic cycle (`10 × 100 bp`) must emit its
/// exact period with no double truncation.
fn is_isolated_cycle(node: &UnitigNode) -> bool {
    node.is_circular
        && node.edges_fwd.iter().all(|e| e.target.id() == node.id)
        && node.edges_rev.iter().all(|e| e.target.id() == node.id)
}

/// Curates contigs from the cDBG graph and returns filtered contigs.
pub fn curate_contigs(graph: &CdbgGraph, min_len: usize, min_cov: f32) -> Vec<AssembledContig> {
    let _k = graph.k;
    let mut contigs = Vec::new();

    for id in 0..graph.nodes.len() as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted {
            continue;
        }

        let seq = graph.get_unitig_seq(id);

        // 1. Circularity is the isolated graph cycle topology itself; the
        //    bare period is emitted verbatim (no terminal trimming).
        let is_circular = is_isolated_cycle(node);

        let len = seq.len();

        // 2. Length filter
        if len < min_len {
            continue;
        }

        // 3. Coverage filter
        if node.kmer_cov < min_cov {
            continue;
        }

        // 4. Homopolymer filter: discard contigs consisting of a single repeated nucleotide
        if len > 1 && seq.iter().all(|&b| b == seq[0]) {
            continue;
        }

        contigs.push(AssembledContig {
            id: contigs.len() + 1,
            node_id: id,
            name: format!("contig_{}", contigs.len() + 1),
            seq,
            len,
            cov: node.kmer_cov,
            is_circular,
        });
    }

    // Sort contigs by length descending
    contigs.sort_by_key(|c| std::cmp::Reverse(c.len));

    // Deduplicate: remove contigs that are exact substrings of longer contigs or duplicate circular plasmids
    let mut kept_contigs: Vec<AssembledContig> = Vec::new();
    for cand in contigs {
        let cand_rc = crate::common::bitseq::reverse_complement_ascii(&cand.seq);
        let mut is_sub = false;

        for kept in &kept_contigs {
            // Check if cand is a circular duplicate: verified canonical
            // rotated/RC sequence equivalence (exact canonical match, or
            // >= 99% rotated sequence identity over max(len_a, len_b) with
            // at most 1% length drift), never length proximity or raw
            // substring containment alone (M1B-03, FB-AUD-001.1).
            if cand.is_circular && kept.is_circular {
                if crate::common::circular::circular_equivalent_drift(
                    &kept.seq,
                    &cand.seq,
                    CIRCULAR_DEDUP_IDENTITY,
                ) {
                    is_sub = true;
                    break;
                }
                continue;
            }

            if kept.len >= cand.len {
                let haystack = if kept.is_circular {
                    let mut d = kept.seq.clone();
                    d.extend_from_slice(&kept.seq);
                    d
                } else {
                    kept.seq.clone()
                };

                let probe_len = 31.min(cand.len);
                let probe = &cand.seq[..probe_len];
                let probe_rc = &cand_rc[..probe_len];

                let probe_match = haystack
                    .windows(probe_len)
                    .any(|w| w == probe || w == probe_rc);
                if probe_match
                    && (haystack.windows(cand.len).any(|w| w == cand.seq)
                        || haystack.windows(cand.len).any(|w| w == cand_rc))
                {
                    is_sub = true;
                    break;
                }
            }
        }

        if !is_sub {
            kept_contigs.push(cand);
        }
    }

    // Re-index contig names by length rank
    for (idx, c) in kept_contigs.iter_mut().enumerate() {
        c.id = idx + 1;
        c.name = format!("contig_{}", idx + 1);
    }

    kept_contigs
}

/// Writes final contigs to `<outdir>/contigs.fa` and `<outdir>/assembly_graph.gfa`.
pub fn write_outputs<P: AsRef<Path>>(
    graph: &CdbgGraph,
    contigs: &[AssembledContig],
    outdir: P,
) -> Result<()> {
    create_dir_all(outdir.as_ref())
        .with_context(|| format!("Failed to create output directory {:?}", outdir.as_ref()))?;

    // 1. Write contigs.fa
    let fa_path = outdir.as_ref().join("contigs.fa");
    let fa_file = File::create(&fa_path)
        .with_context(|| format!("Failed to create FASTA output {:?}", fa_path))?;
    let mut fa_writer = BufWriter::new(fa_file);

    for c in contigs {
        writeln!(
            fa_writer,
            ">{} len={} cov={:.1} circular={}",
            c.name, c.len, c.cov, c.is_circular
        )?;
        // Write sequence wrapped at 80 bp
        for chunk in c.seq.chunks(80) {
            fa_writer.write_all(chunk)?;
            fa_writer.write_all(b"\n")?;
        }
    }
    fa_writer.flush()?;

    // 2. Write assembly_graph.gfa
    let gfa_path = outdir.as_ref().join("assembly_graph.gfa");
    let gfa_file = File::create(&gfa_path)
        .with_context(|| format!("Failed to create GFA output {:?}", gfa_path))?;
    let mut gfa_writer = BufWriter::new(gfa_file);

    writeln!(gfa_writer, "H\tVN:Z:1.0")?;
    for c in contigs {
        writeln!(
            gfa_writer,
            "S\t{}\t{}\tLN:i:{}\tKC:i:{}",
            c.name,
            String::from_utf8_lossy(&c.seq),
            c.len,
            c.cov as u32
        )?;
    }

    // Map active contig nodes to their contig names
    let mut node_to_name = hashbrown::HashMap::new();
    for c in contigs {
        node_to_name.insert(c.node_id, c.name.clone());
    }

    // Write links from graph
    for id in 0..graph.nodes.len() as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted {
            continue;
        }
        let Some(source_name) = node_to_name.get(&id) else {
            continue;
        };

        for edge in &node.edges_fwd {
            let target_id = edge.target.id();
            if (target_id as usize) < graph.nodes.len()
                && !graph.nodes[target_id as usize].is_deleted
            {
                if let Some(target_name) = node_to_name.get(&target_id) {
                    let target_strand = if edge.target.is_rc() { "-" } else { "+" };
                    writeln!(
                        gfa_writer,
                        "L\t{}\t+\t{}\t{}\t{}M",
                        source_name, target_name, target_strand, edge.overlap_k
                    )?;
                }
            }
        }
    }
    gfa_writer.flush()?;

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::sketch::splitmix64;
    use crate::graph::cdbg::{DirUnitigId, GraphEdge};

    fn gen_seq(seed: u64, len: usize) -> Vec<u8> {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut buf = Vec::with_capacity(len);
        for i in 0..len {
            let r = splitmix64(seed.wrapping_add(i as u64));
            buf.push(alphabet[(r % 4) as usize]);
        }
        buf
    }

    fn rotate(seq: &[u8], by: usize) -> Vec<u8> {
        let n = seq.len();
        let by = by % n;
        let mut out = Vec::with_capacity(n);
        out.extend_from_slice(&seq[by..]);
        out.extend_from_slice(&seq[..by]);
        out
    }

    /// Pushes a plain linear unitig with no edges.
    fn push_linear(graph: &mut CdbgGraph, seq: &[u8]) -> u32 {
        let id = graph.nodes.len() as u32;
        let seq_id = graph.arena.push_seq(seq);
        graph
            .nodes
            .push(UnitigNode::new(id, seq_id, seq.len() as u32, 40.0));
        id
    }

    /// Pushes an isolated-cycle node (`is_circular = true`, self-loop edge
    /// only), mirroring the graph builder's bare-cycle emission.
    fn push_circular(graph: &mut CdbgGraph, seq: &[u8]) -> u32 {
        let id = push_linear(graph, seq);
        let overlap = graph.k.saturating_sub(1).min(255) as u8;
        let node = &mut graph.nodes[id as usize];
        node.is_circular = true;
        node.add_edge(
            false,
            GraphEdge::new(DirUnitigId::new(id, false), overlap, 10),
        );
        id
    }

    #[test]
    fn test_circular_dedup_requires_sequence_equivalence() {
        // (a) M1B-03 (FB-AUD-001.1, P0): two DISTINCT circular contigs of
        // 4,000 bp and 4,080 bp (0% sequence identity) must BOTH survive —
        // length proximity alone must never deduplicate. The seeds are far
        // apart: adjacent splitmix64 seeds produce streams shifted by one
        // base (~99.98% identical), which the equivalence check would
        // legitimately accept as one replicon.
        let a = gen_seq(0x0001_1001, 4_000);
        let b = gen_seq(0x0AA2_2002, 4_080);
        let mut graph = CdbgGraph::new(31);
        push_circular(&mut graph, &a);
        push_circular(&mut graph, &b);
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(
            contigs.len(),
            2,
            "distinct similar-length circular contigs must both survive"
        );
        assert!(contigs.iter().all(|c| c.is_circular));
        assert!(contigs.iter().any(|c| c.seq == a));
        assert!(contigs.iter().any(|c| c.seq == b));

        // (b) A 4,000 bp circular contig plus an arbitrary cyclic rotation
        // of itself: exactly ONE survives.
        let mut graph = CdbgGraph::new(31);
        push_circular(&mut graph, &a);
        push_circular(&mut graph, &rotate(&a, 1_237));
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(contigs.len(), 1, "rotated duplicate must be deduplicated");
        assert!(contigs[0].is_circular);

        // (c) The same contig plus the reverse complement of a rotation:
        // exactly ONE survives.
        let rc_rot = rotate(&crate::common::bitseq::reverse_complement_ascii(&a), 991);
        let mut graph = CdbgGraph::new(31);
        push_circular(&mut graph, &a);
        push_circular(&mut graph, &rc_rot);
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(
            contigs.len(),
            1,
            "rotated RC duplicate must be deduplicated"
        );
    }

    #[test]
    fn test_m1b03_4000_and_5000_containing_circle_both_survive_curate_contigs() {
        // M1B-03 P0 regression: a 4,000 bp circular replicon and a 5,000 bp
        // circular replicon containing that exact 4,000 bp sequence plus a
        // 1,000 bp distinct internal segment share at most 80% identity over
        // max(len_a, len_b). BOTH circular replicons must survive curation
        // regardless of rotation (both contiguous and internal-split layouts).
        let c4k = gen_seq(0x0001_4000, 4_000);
        let distinct_1k = gen_seq(0x0AA9_1000, 1_000);

        // Layout 1: 1,000 bp distinct segment inserted internally into c4k.
        let mut c5k_internal = Vec::with_capacity(5_000);
        c5k_internal.extend_from_slice(&c4k[..2_000]);
        c5k_internal.extend_from_slice(&distinct_1k);
        c5k_internal.extend_from_slice(&c4k[2_000..]);
        assert_eq!(c5k_internal.len(), 5_000);

        let mut graph = CdbgGraph::new(31);
        push_circular(&mut graph, &c4k);
        push_circular(&mut graph, &c5k_internal);
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(
            contigs.len(),
            2,
            "both 4,000 bp and 5,000 bp (internal 1 kb insert) circles must survive curation"
        );
        assert!(contigs.iter().all(|c| c.is_circular));
        assert!(contigs.iter().any(|c| c.len == 4_000 && c.seq == c4k));
        assert!(contigs
            .iter()
            .any(|c| c.len == 5_000 && c.seq == c5k_internal));

        // Layout 2: c4k rotated so it appears as a contiguous 4,000 bp substring
        // of the doubled 5,000 bp circle (would also be dropped if circular vs
        // circular fell through to linear substring dedup).
        let c4k_rot = rotate(&c4k, 2_000);
        let mut graph_rot = CdbgGraph::new(31);
        push_circular(&mut graph_rot, &c4k_rot);
        push_circular(&mut graph_rot, &c5k_internal);
        let contigs_rot = curate_contigs(&graph_rot, 500, 2.0);
        assert_eq!(
            contigs_rot.len(),
            2,
            "rotated 4,000 bp circle contained in 5,000 bp circle must still survive curation"
        );
        assert!(contigs_rot.iter().all(|c| c.is_circular));
    }

    #[test]
    fn test_terminal_overlap_repeat_is_not_circularized() {
        // M1B-05 (FB-AUD-002.2) replay of the reconstructed
        // NC_003923.1:434,819–435,991 CS-SA01 `contig_189`:
        // R(53) + X(1,067) + R'(53), 1,173 bp pre-trim. The old heuristic
        // matched the 53 bp terminal direct repeat, flagged the contig
        // circular, and truncated 53 bp. It must stay linear at full
        // length: circular == false, len == 1,173.
        let r = gen_seq(0x0002_1001, 53);
        let x = gen_seq(0x0002_1002, 1_067);
        let mut seq = r.clone();
        seq.extend_from_slice(&x);
        seq.extend_from_slice(&r); // terminal direct repeat of R
        assert_eq!(seq.len(), 1_173);

        let mut graph = CdbgGraph::new(31);
        push_linear(&mut graph, &seq);
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(contigs.len(), 1);
        assert!(
            !contigs[0].is_circular,
            "terminal direct repeat is not a circle"
        );
        assert_eq!(contigs[0].len, 1_173, "0 bp deleted");
        assert_eq!(contigs[0].seq, seq);
    }

    #[test]
    fn test_periodic_bare_circle_is_never_truncated() {
        // M1B-05 (FB-AUD-002.3): a synthetic 10 x 100 bp periodic circle
        // (L = 1,000, k = 31, node.is_circular = true) must emit its exact
        // bare period. The old heuristic matched the 100 bp terminal
        // overlap and double-truncated to 900 bp.
        let unit = gen_seq(0x0003_1001, 100);
        let mut circle = Vec::with_capacity(1_000);
        for _ in 0..10 {
            circle.extend_from_slice(&unit);
        }
        assert_eq!(circle.len(), 1_000);

        let mut graph = CdbgGraph::new(31);
        push_circular(&mut graph, &circle);
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(contigs.len(), 1);
        assert!(contigs[0].is_circular);
        assert_eq!(contigs[0].len, 1_000, "bare period must not be truncated");
        assert_eq!(contigs[0].seq, circle);
    }

    #[test]
    fn test_circular_flag_requires_isolated_cycle_topology() {
        // M1B-05 (FB-AUD-002.1): a circular-marked node with an external
        // edge is not an isolated replicon and must be emitted linear.
        let a = gen_seq(0x0004_1001, 2_000);
        let b = gen_seq(0x0AA5_0502, 1_000);
        let mut graph = CdbgGraph::new(31);
        let a_id = push_circular(&mut graph, &a);
        let b_id = push_linear(&mut graph, &b);

        let overlap = 30u8;
        graph.nodes[a_id as usize].add_edge(
            false,
            GraphEdge::new(DirUnitigId::new(b_id, false), overlap, 10),
        );
        graph.nodes[b_id as usize].add_edge(
            true,
            GraphEdge::new(DirUnitigId::new(a_id, true), overlap, 10),
        );

        let contigs = curate_contigs(&graph, 500, 2.0);
        let a_contig = contigs.iter().find(|c| c.node_id == a_id).unwrap();
        assert!(
            !a_contig.is_circular,
            "externally connected node is not an isolated cycle"
        );
        assert_eq!(a_contig.len, 2_000);
    }

    #[test]
    fn test_exact_nc_003923_1_434819_435991_replay_is_linear_and_untruncated() {
        // M1B-05 (FB-AUD-002.1 / FB-AUD-002.2) exact replay of the authentic
        // Staphylococcus aureus MW2 chromosomal interval
        // NC_003923.1:434,819-435,991 (1-based inclusive, 1,173 bp) that
        // formed CS-SA01 pre-trim `contig_189`. Its 53 bp terminal direct
        // repeat (prefix 434,819-434,871 vs suffix 435,939-435,991) matches
        // with 0 mismatches over 51 bp and 2 mismatches over 53 bp (3.77%),
        // which caused the legacy heuristic to flag it circular and silently
        // truncate the 53 bp tail to 1,120 bp.
        const NC_003923_1_434819_435991: &str = concat!(
            "ACAATGTGGAAAACATAATTAAATTGAGGGAAAGTGTGAATAGTTAAAAAAGCTGCGTTAAGTTTAAAAA",
            "ATAGATTAACGCTGTTAGGATTCTATTAATTAGCTTAACATTGGTTCAAAAATAGTTAAAAAGAGGTTAA",
            "TTCATAGCTTAGTATTCCGCTTATATAATGATAGTAGATTGTTCGTATTACGTAATTGAAATAATCATAT",
            "AAAAATATATTAAGACAAAATTTATAAATAGATTGGGAGAATAGTACTATGAAATTAAAAGCGTTAGCTA",
            "AAGCAACATTAGTATTGGGATTGTTAGCTACTGGTGTAATAACAACAGAAAGTCAAACAGTAAAAGCGGC",
            "AGAATCAACTCAAGGTCAACACAATTATAAATCATTAAAATACTACTATAGCAAGCCAAGTATAGAGTTA",
            "ATAAATGTAGATGGTCTGTATAGACAACATTTAACTGATAAAGGTGCATATGTATGGAAAAATCTTAAAG",
            "ATTATTATATTGGGCTACTAGGTGAAGATAGTAAGAAATTCAAATCAGATGTATACGGGGACCTAGATGC",
            "ATTTTTAGTCATAGAAGAAGAACCTGTTAAAGGAAGACAATATTCAATTGGCGGTATAAGTAAGACAAAT",
            "AGTAAAGAATTTAAAGAAAGAGAAGTCGATGTTAAAGTAACAAGAAAAGCAGACAGAGATACTACATCAA",
            "CTAAAGATAGTAAATTTAAAATTACAAAAGAAGAAATCTCGTTAAAAGAGTTAGATTTTAAATTAAGACA",
            "AAAATTGATGAAAGAAGAGAATTTATACGATGCAATTAACCATAGAAAAGGTAAAATTGTAGTTAAAATG",
            "GAAGATGATAAGTTTTATACTTTCGAACTTACAAAAAAATTACAACCGCATCGCATGGGTGACACGATAG",
            "ATGGTACCAAAATCAAAGAAATTAATGTTGAGCTAGAATATAAATAATCTTTGGACAAGCAGACTAGTAA",
            "TTGTAGGGAAGTTAAGCGATAACATATTGCTTAGCTTCTTTTTTGTTTTGTTATGATGAAAAAAGGAGCG",
            "GGTTTATGATCAAGTTTTTGGAAAAACGGTTGATACTTATAGTCGCGCGTTGTCCTTTTCGTGACATGAA",
            "ACAATGTGGAAAACATAATTAAATTGAGGGAAAGTGTGAATAGTTAAAAAATT",
        );

        let seq = NC_003923_1_434819_435991.as_bytes();
        assert_eq!(seq.len(), 1_173);
        let ov53_mm = seq[..53]
            .iter()
            .zip(&seq[seq.len() - 53..])
            .filter(|(a, b)| a != b)
            .count();
        assert_eq!(
            ov53_mm, 2,
            "fixture must carry the authentic 2-mismatch ov=53 terminal repeat"
        );

        let mut graph = CdbgGraph::new(31);
        push_linear(&mut graph, seq);

        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(contigs.len(), 1);
        assert!(
            !contigs[0].is_circular,
            "NC_003923.1:434,819-435,991 is linear chromosomal sequence, not a circle"
        );
        assert_eq!(
            contigs[0].len, 1_173,
            "53 bp terminal repeat tail 435,939-435,991 must not be truncated"
        );
        assert_eq!(
            contigs[0].seq.as_slice(),
            seq,
            "NC_003923.1:434,819-435,991 sequence must be preserved byte-for-byte"
        );
    }

    #[test]
    fn test_periodic_circle_through_build_cdbg_and_curate_contigs() {
        // M1B-05 (FB-AUD-002.3) end-to-end build_cdbg -> curate_contigs test.
        //
        // Part A: 10 x 100 bp quasi-periodic circle (L = 1,000, k = 31).
        // In a k=31 De Bruijn graph, 10 exact identical copies of a 100 bp
        // unit collapse to 100 distinct 31-mers (primitive period 100 bp;
        // exercised in Part B below). To preserve a full L = 1,000 bp isolated
        // cycle through `build_cdbg` while still exposing a <=2-mismatch
        // terminal direct overlap inside the legacy 25..=130 bp heuristic
        // window (ov = 90, 2 mismatches = 2.22% <= 10%), we build 10 x 100 bp
        // copies of a non-degenerate 100 bp motif:
        //   - copy 0 starts with the unique minimal anchor `AAAAAAAAC` so
        //     `canonicalize_circular_seq` keeps rotation 0;
        //   - copies 1..=8 carry minimal 2-bp copy-disambiguating tags every
        //     15 bp so every 31-mer around the circle is globally unique;
        //   - copy 9 ends with a 90 bp near-exact repeat of copy 0's prefix
        //     with 2 mismatches at offsets 29 and 59 (zero shared 31-mers,
        //     so `build_cdbg` emits a single 1,000 bp circular unitig whose
        //     ends would have triggered legacy double truncation to 910 bp).
        use crate::common::ReadBank;
        use crate::graph::build::build_cdbg;

        let alpha = [b'A', b'C', b'G', b'T'];
        let base_idx = |b: u8| -> usize {
            match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => unreachable!(),
            }
        };

        let mut c0 = gen_seq(0x0005_1001, 100);
        for b in &mut c0[..8] {
            *b = b'A';
        }
        c0[8] = b'C';
        c0[29] = b'A';
        c0[59] = b'A';
        c0[90] = b'C'; // differs from c0[0] == b'A' to avoid a wrap 31-mer collision

        let mut circle = Vec::with_capacity(1_000);
        circle.extend_from_slice(&c0);

        let tag_positions = [0usize, 15, 30, 45, 60, 75, 90];
        for copy_idx in 1..9usize {
            let mut c = c0.clone();
            c[4] = b'G';
            let s0 = (copy_idx >> 2) & 3;
            let s1 = copy_idx & 3;
            for &pos in &tag_positions {
                let shift0 = if pos > 0 { s0 } else { 1 + (copy_idx % 3) };
                c[pos] = alpha[(base_idx(c0[pos]) + shift0) % 4];
                c[pos + 1] = alpha[(base_idx(c0[pos + 1]) + s1) % 4];
            }
            circle.extend_from_slice(&c);
        }

        let mut c9 = Vec::with_capacity(100);
        c9.extend_from_slice(b"CGTCAGTCGT");
        c9.extend_from_slice(&c0[..90]);
        c9[10 + 29] = b'C';
        c9[10 + 59] = b'G';
        circle.extend_from_slice(&c9);
        assert_eq!(circle.len(), 1_000);

        // Tile 120 bp solid reads every 10 bp across the full circle junction
        // (12x uniform coverage everywhere around the loop).
        let mut doubled = Vec::with_capacity(2_000);
        doubled.extend_from_slice(&circle);
        doubled.extend_from_slice(&circle);

        let mut bank = ReadBank::new();
        for start in (0..circle.len()).step_by(10) {
            bank.merged_reads.push_seq(&doubled[start..start + 120]);
        }

        let graph = build_cdbg::<u64>(&bank, 31, Some(3));
        assert_eq!(
            graph.num_active_nodes(),
            1,
            "1,000 bp quasi-periodic circle must compact to one isolated circular unitig"
        );
        assert!(graph.nodes[0].is_circular);
        let built_seq = graph.get_unitig_seq(0);
        assert_eq!(built_seq.len(), 1_000);
        assert_eq!(built_seq, circle);
        let ov90_mm = built_seq[..90]
            .iter()
            .zip(&built_seq[built_seq.len() - 90..])
            .filter(|(a, b)| a != b)
            .count();
        assert_eq!(
            ov90_mm, 2,
            "built bare circle must expose a 2-mismatch ov=90 terminal overlap that legacy curation would double-truncate"
        );

        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(contigs.len(), 1);
        assert!(
            contigs[0].is_circular,
            "isolated circular unitig from build_cdbg must remain circular=true after curation"
        );
        assert_eq!(
            contigs[0].len, 1_000,
            "emitted circular contig length must be exact bare period 1,000 bp (zero double truncation)"
        );
        assert_eq!(contigs[0].seq, circle);

        // Part B: exact 10 x 100 bp identical-copy periodic circle through
        // build_cdbg (k=31) -> curate_contigs. Every 31-mer repeats with
        // period 100, so the DBG compacts to the exact 100 bp primitive cycle
        // and curation preserves all 100 bp with is_circular == true.
        let unit = gen_seq(0x0003_1001, 100);
        let mut exact_periodic = Vec::with_capacity(1_000);
        for _ in 0..10 {
            exact_periodic.extend_from_slice(&unit);
        }
        let mut exact_doubled = Vec::with_capacity(2_000);
        exact_doubled.extend_from_slice(&exact_periodic);
        exact_doubled.extend_from_slice(&exact_periodic);

        let mut exact_bank = ReadBank::new();
        for start in (0..exact_periodic.len()).step_by(10) {
            exact_bank
                .merged_reads
                .push_seq(&exact_doubled[start..start + 120]);
        }

        let exact_graph = build_cdbg::<u64>(&exact_bank, 31, Some(3));
        assert_eq!(exact_graph.num_active_nodes(), 1);
        assert!(exact_graph.nodes[0].is_circular);
        assert_eq!(exact_graph.nodes[0].seq_len, 100);

        let exact_contigs = curate_contigs(&exact_graph, 50, 2.0);
        assert_eq!(exact_contigs.len(), 1);
        assert!(exact_contigs[0].is_circular);
        assert_eq!(
            exact_contigs[0].len, 100,
            "primitive 100 bp periodic cycle must not be truncated"
        );
        assert!(crate::common::circular::circular_equivalent(
            &exact_contigs[0].seq,
            &unit,
            1.0
        ));
    }
}
