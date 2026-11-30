//! Local multi-k graph upgrade: iteratively bridges branching regions using higher k-mer sizes.

use crate::common::bitseq::ReadBank;
use crate::common::kmer::KmerInt;
use crate::common::sketch::CountMinSketch;
use crate::diag::inspect_graph;
use crate::graph::build::build_cdbg_with_contigs_ext;
use crate::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge, UnitigNode};
use crate::graph::simplify::{simplify_graph, simplify_graph_with, SimplifyParams};

/// Detailed telemetry result for a local multi-k upgrade attempt.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MultiKUpgradeResult {
    pub executed: bool,
    pub early_stop_reason: Option<&'static str>,
    pub genome_size_source: &'static str,
    pub genome_size_used: u64,
    pub cms_width: usize,
    pub cms_allocated_bytes: usize,
    pub active_unitigs_before: usize,
    pub active_edges_before: usize,
    pub active_unitigs_after: usize,
    pub active_edges_after: usize,
}

/// Upgrades an existing cDBG graph from k1 to k2 (where k2 > k1, e.g. 31 -> 79).
///
/// Uses documented fallback if no explicit genome size is passed.
pub fn upgrade_multik<K2: KmerInt>(prev_graph: &mut CdbgGraph, bank: &ReadBank, k2: usize) {
    upgrade_multik_ext::<K2>(prev_graph, bank, k2, None, None);
}

/// Apply the caller's simplification policy, or the legacy wrapper when unset.
///
/// Relative dead-end filtering is forced off. In an intermediate multi-k graph
/// repeat extensions are still incomplete, so a long genuine unitig legitimately
/// ends at an unresolved junction and k-mer coverage is not a calibrated depth
/// signal. That judgment belongs at k1, where the graph is built from all reads.
fn simplify_upgraded_graph(graph: &mut CdbgGraph, params: Option<&SimplifyParams>) {
    if let Some(params) = params {
        let mut params = params.clone();
        params.enable_relative_dead_ends = false;
        simplify_graph_with(graph, &params);
    } else {
        simplify_graph(graph);
    }
}

/// Rescue gate + transfer for circular replicons across a multi-k rebuild.
///
/// M1B-04 (`FB-AUD-001.2`): a prev-graph circular replicon counts as
/// present in the rebuilt graph only when a new-graph circular node is
/// canonically rotated/RC equivalent to it (exact canonical match, or the
/// high-identity fallback that tolerates one contiguous length drift) —
/// never on `|len_new - len_old| <= k2 + 10` length proximity alone.
/// Missing distinct replicons are transferred with a bare-cycle self-loop;
/// transferred sequences are appended to the live presence set so duplicate
/// prev-graph copies of one replicon never transfer twice.
fn rescue_circular_replicons(prev_graph: &CdbgGraph, new_graph: &mut CdbgGraph, k2: usize) {
    let mut present: Vec<Vec<u8>> = new_graph
        .nodes
        .iter()
        .filter(|n| !n.is_deleted && n.is_circular)
        .map(|n| new_graph.get_unitig_seq(n.id))
        .collect();

    for old_node in &prev_graph.nodes {
        if old_node.is_deleted || !old_node.is_circular {
            continue;
        }
        let old_seq = prev_graph.get_unitig_seq(old_node.id);
        let exists_in_new = present
            .iter()
            .any(|seq| crate::common::circular::circular_equivalent_drift(seq, &old_seq, 0.99));

        if !exists_in_new {
            // Transfer circular node to new_graph
            let seq_id = new_graph.arena.push_seq(&old_seq);
            let node_id = new_graph.nodes.len() as u32;
            let mut node =
                UnitigNode::new(node_id, seq_id, old_seq.len() as u32, old_node.kmer_cov);
            node.is_circular = true;
            let self_dir = DirUnitigId::new(node_id, false);
            node.add_edge(false, GraphEdge::new(self_dir, (k2 - 1) as u8, 10));
            new_graph.nodes.push(node);
            present.push(old_seq);
        }
    }
}

/// Upgrades an existing cDBG graph from k1 to k2 with explicit genome size propagation.
///
/// `simplify_params` is applied to the rebuilt graph. `None` keeps `simplify_graph`.
pub fn upgrade_multik_ext<K2: KmerInt>(
    prev_graph: &mut CdbgGraph,
    bank: &ReadBank,
    k2: usize,
    genome_size: Option<u64>,
    simplify_params: Option<&SimplifyParams>,
) -> MultiKUpgradeResult {
    let (u_before, e_before, _, _) = inspect_graph(prev_graph);
    if k2 <= prev_graph.k {
        return MultiKUpgradeResult {
            executed: false,
            early_stop_reason: Some("K2_LE_PREV_K"),
            genome_size_source: "SKIPPED",
            genome_size_used: 0,
            cms_width: 0,
            cms_allocated_bytes: 0,
            active_unitigs_before: u_before,
            active_edges_before: e_before,
            active_unitigs_after: u_before,
            active_edges_after: e_before,
        };
    }

    // 1. Identify branching nodes in prev_graph
    let mut has_branching = false;
    for node in &prev_graph.nodes {
        if !node.is_deleted
            && !node.is_circular
            && (node.edges_fwd.len() > 1 || node.edges_rev.len() > 1)
        {
            has_branching = true;
            break;
        }
    }

    if !has_branching {
        return MultiKUpgradeResult {
            executed: false,
            early_stop_reason: Some("NO_BRANCHING_REGIONS"),
            genome_size_source: "SKIPPED",
            genome_size_used: 0,
            cms_width: 0,
            cms_allocated_bytes: 0,
            active_unitigs_before: u_before,
            active_edges_before: e_before,
            active_unitigs_after: u_before,
            active_edges_after: e_before,
        };
    }

    // Freeze long linear regions: collect all active NON-CIRCULAR unitig sequences from prev_graph
    let prior_contigs: Vec<Vec<u8>> = prev_graph
        .nodes
        .iter()
        .filter(|n| !n.is_deleted && !n.is_circular)
        .map(|n| prev_graph.get_unitig_seq(n.id))
        .collect();

    // 2. Filter active reads: drop interior reads of long resolved unitigs
    let active_bank = filter_active_reads(bank, prev_graph);

    // 3. Build cDBG at k2, incorporating prior contigs with active boundary reads
    let (est_g, source) = if let Some(g) = genome_size {
        (g.max(50_000), "EXPLICIT_PASSED")
    } else {
        (
            (bank.total_bases() as u64 / 60).max(50_000),
            "FALLBACK_READ_BASES_DIV_60",
        )
    };
    let cms_width = CountMinSketch::width_for_genome_size(est_g);
    let cms_allocated_bytes = CountMinSketch::allocated_bytes_for_genome_size(est_g);

    let mut new_graph =
        build_cdbg_with_contigs_ext::<K2>(&active_bank, &prior_contigs, k2, Some(4), Some(est_g));
    simplify_upgraded_graph(&mut new_graph, simplify_params);

    // 4. Preserve isolated circular plasmids from prev_graph if not present in new_graph
    //    (M1B-04, FB-AUD-001.2: canonical rotated/RC sequence equivalence,
    //    not length proximity).
    rescue_circular_replicons(prev_graph, &mut new_graph, k2);

    simplify_upgraded_graph(&mut new_graph, simplify_params);
    let (u_after, e_after, _, _) = inspect_graph(&new_graph);
    *prev_graph = new_graph;

    MultiKUpgradeResult {
        executed: true,
        early_stop_reason: None,
        genome_size_source: source,
        genome_size_used: est_g,
        cms_width,
        cms_allocated_bytes,
        active_unitigs_before: u_before,
        active_edges_before: e_before,
        active_unitigs_after: u_after,
        active_edges_after: e_after,
    }
}

/// Upgrades an existing cDBG graph from k1 to k2 using the legacy Var 1 capacity sizing (prior contigs length sum).
///
/// `simplify_params` is applied to the rebuilt graph. `None` keeps `simplify_graph`.
pub fn upgrade_multik_legacy<K2: KmerInt>(
    prev_graph: &mut CdbgGraph,
    bank: &ReadBank,
    k2: usize,
    simplify_params: Option<&SimplifyParams>,
) -> MultiKUpgradeResult {
    let (u_before, e_before, _, _) = inspect_graph(prev_graph);
    if k2 <= prev_graph.k {
        return MultiKUpgradeResult {
            executed: false,
            early_stop_reason: Some("K2_LE_PREV_K"),
            genome_size_source: "SKIPPED",
            genome_size_used: 0,
            cms_width: 0,
            cms_allocated_bytes: 0,
            active_unitigs_before: u_before,
            active_edges_before: e_before,
            active_unitigs_after: u_before,
            active_edges_after: e_before,
        };
    }

    let mut has_branching = false;
    for node in &prev_graph.nodes {
        if !node.is_deleted
            && !node.is_circular
            && (node.edges_fwd.len() > 1 || node.edges_rev.len() > 1)
        {
            has_branching = true;
            break;
        }
    }

    if !has_branching {
        return MultiKUpgradeResult {
            executed: false,
            early_stop_reason: Some("NO_BRANCHING_REGIONS"),
            genome_size_source: "SKIPPED",
            genome_size_used: 0,
            cms_width: 0,
            cms_allocated_bytes: 0,
            active_unitigs_before: u_before,
            active_edges_before: e_before,
            active_unitigs_after: u_before,
            active_edges_after: e_before,
        };
    }

    let prior_contigs: Vec<Vec<u8>> = prev_graph
        .nodes
        .iter()
        .filter(|n| !n.is_deleted && !n.is_circular)
        .map(|n| prev_graph.get_unitig_seq(n.id))
        .collect();

    let active_bank = filter_active_reads(bank, prev_graph);

    // Legacy formula from Var 1 / dac6a57: sum of prior contigs lengths
    let legacy_est_g = if !prior_contigs.is_empty() {
        prior_contigs
            .iter()
            .map(|c| c.len() as u64)
            .sum::<u64>()
            .max(50_000)
    } else {
        (bank.total_bases() as u64 / 60).max(50_000)
    };
    let cms_width = CountMinSketch::width_for_genome_size(legacy_est_g);
    let cms_allocated_bytes = CountMinSketch::allocated_bytes_for_genome_size(legacy_est_g);

    let mut new_graph = build_cdbg_with_contigs_ext::<K2>(
        &active_bank,
        &prior_contigs,
        k2,
        Some(4),
        Some(legacy_est_g),
    );
    simplify_upgraded_graph(&mut new_graph, simplify_params);

    // Preserve isolated circular plasmids from prev_graph if not present in
    // new_graph (M1B-04, FB-AUD-001.2: canonical rotated/RC sequence
    // equivalence, not length proximity).
    rescue_circular_replicons(prev_graph, &mut new_graph, k2);

    simplify_upgraded_graph(&mut new_graph, simplify_params);
    let (u_after, e_after, _, _) = inspect_graph(&new_graph);
    *prev_graph = new_graph;

    MultiKUpgradeResult {
        executed: true,
        early_stop_reason: None,
        genome_size_source: "LEGACY_PRIOR_CONTIGS_SUM",
        genome_size_used: legacy_est_g,
        cms_width,
        cms_allocated_bytes,
        active_unitigs_before: u_before,
        active_edges_before: e_before,
        active_unitigs_after: u_after,
        active_edges_after: e_after,
    }
}

/// Filters active reads for multi-k upgrades.
///
/// Discards reads that fall entirely within the safe interior (> 350 bp from ends)
/// of long resolved unitigs (>= 2000 bp), keeping only reads near boundaries,
/// branching junctions, and unresolved regions.
pub fn filter_active_reads(bank: &ReadBank, graph: &CdbgGraph) -> ReadBank {
    let mut boundary_kmers: rustc_hash::FxHashSet<u64> = rustc_hash::FxHashSet::default();
    let k = graph.k.min(31);
    let boundary_window = 350usize;

    for node in &graph.nodes {
        if node.is_deleted {
            continue;
        }
        let seq = graph.get_unitig_seq(node.id);
        if seq.len() < k {
            continue;
        }

        if node.seq_len < 2000
            || node.is_circular
            || node.edges_fwd.len() > 1
            || node.edges_rev.len() > 1
        {
            // Keep all k-mers for short, circular, or branching unitigs
            for i in 0..=seq.len() - k {
                let h = crate::common::kmer::RollingNtHash::new(&seq[i..i + k]).canonical();
                boundary_kmers.insert(h);
            }
        } else {
            // Long unitig: only index boundary windows at 5' and 3' ends
            let left_end = boundary_window.min(seq.len() - k + 1);
            for i in 0..left_end {
                let h = crate::common::kmer::RollingNtHash::new(&seq[i..i + k]).canonical();
                boundary_kmers.insert(h);
            }

            let right_start = (seq.len().saturating_sub(boundary_window)).min(seq.len() - k);
            for i in right_start..=seq.len() - k {
                let h = crate::common::kmer::RollingNtHash::new(&seq[i..i + k]).canonical();
                boundary_kmers.insert(h);
            }
        }
    }

    let mut filtered_bank = ReadBank::new();
    let mut buf = Vec::with_capacity(300);

    let is_active = |seq: &[u8], boundary_kmers: &rustc_hash::FxHashSet<u64>| -> bool {
        if seq.len() < k {
            return false;
        }
        let check_offsets = [0, (seq.len() - k) / 2, seq.len() - k];
        for &offset in &check_offsets {
            let h = crate::common::kmer::RollingNtHash::new(&seq[offset..offset + k]).canonical();
            if boundary_kmers.contains(&h) {
                return true;
            }
        }
        false
    };

    // Filter merged reads
    for id in 0..bank.merged_reads.len() as u32 {
        bank.merged_reads.extract_ascii_into(id, &mut buf);
        if is_active(&buf, &boundary_kmers) {
            filtered_bank.merged_reads.push_seq(&buf);
        }
    }

    // Filter PE pairs
    let mut buf_r2 = Vec::with_capacity(300);
    let pe_len = bank.pe_forward.len().min(bank.pe_reverse.len()) as u32;
    for id in 0..pe_len {
        bank.pe_forward.extract_ascii_into(id, &mut buf);
        bank.pe_reverse.extract_ascii_into(id, &mut buf_r2);
        if is_active(&buf, &boundary_kmers) || is_active(&buf_r2, &boundary_kmers) {
            filtered_bank.pe_forward.push_seq(&buf);
            filtered_bank.pe_reverse.push_seq(&buf_r2);
        }
    }

    filtered_bank
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::bitseq::ReadBank;
    use crate::common::sketch::splitmix64;
    use crate::graph::build::{build_cdbg, build_cdbg_with_contigs_ext};
    use crate::graph::simplify::filter_relative_dead_ends;

    #[test]
    fn test_verification_gate_multik_resolution_and_plasmid() {
        // Verification Gate for Phase 4 (M1A-06 / FB-AUD-022.1):
        // Synthetic ~20 kb chromosome carrying a GENUINE 2-copy branching
        // repeat (L1-rep65-R1 and L2-rep65-R2; the 65 bp repeat occurs twice
        // in distinct flanking contexts, so it is unresolvable at k=31 and
        // resolvable at k=79) plus a 5 kb high-copy circular plasmid (25x
        // relative coverage).
        //
        // The pre-M1A fixture used a single-copy rep65, which produces NO
        // branching at k=31: upgrade_multik early-stopped with
        // NO_BRANCHING_REGIONS and every assertion passed vacuously. This
        // test fails if upgrade_multik early-stops, drops either repeat
        // copy, loses the plasmid, or scrambles the flank pairing
        // (L1-rep65-R1 / L2-rep65-R2 must be resolved as paired traversals
        // of the repeat, not as presence of four independent markers).

        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen_seq = |seed: u64, len: usize| -> Vec<u8> {
            let mut buf = Vec::with_capacity(len);
            for i in 0..len {
                let r = splitmix64(seed + i as u64);
                buf.push(alphabet[(r % 4) as usize]);
            }
            buf
        };

        // Genuine 2-copy repeat: the same 65 bp repeat flanked by two
        // distinct contexts (L1/R1 and L2/R2).
        let rep65 = gen_seq(0x1234_5678, 65);
        let l1 = gen_seq(0xAAAA_1111, 9_000);
        let r1 = gen_seq(0xBBBB_2222, 1_500);
        let l2 = gen_seq(0xCCCC_3333, 1_500);
        let r2 = gen_seq(0xDDDD_4444, 8_770);

        // ~20 kb chromosome: L1 - rep65 - R1 - L2 - rep65 - R2
        let mut chrom = Vec::with_capacity(19_900);
        chrom.extend_from_slice(&l1);
        chrom.extend_from_slice(&rep65);
        chrom.extend_from_slice(&r1);
        chrom.extend_from_slice(&l2);
        chrom.extend_from_slice(&rep65);
        chrom.extend_from_slice(&r2);
        assert_eq!(chrom.len(), 9_000 + 65 + 1_500 + 1_500 + 65 + 8_770);

        // 5 kb circular plasmid
        let plasmid = gen_seq(0xEEEE_5555, 5_000);

        // Simulate reads:
        // Chromosome: 40x depth of 150bp reads
        // Plasmid: 100x depth (25x relative to chromosome)
        let mut bank = ReadBank::new();

        // Simulate chromosome reads
        let chrom_reads = (chrom.len() * 40) / 150;
        let mut rng = 0x9999;
        for i in 0..chrom_reads {
            rng = splitmix64(rng + i as u64);
            let start = (rng as usize) % (chrom.len() - 150);
            bank.merged_reads.push_seq(&chrom[start..start + 150]);
        }

        // Simulate plasmid reads (circular)
        let plasmid_reads = (plasmid.len() * 100) / 150;
        for i in 0..plasmid_reads {
            rng = splitmix64(rng + i as u64);
            let start = (rng as usize) % plasmid.len();
            let mut read = Vec::with_capacity(150);
            for j in 0..150 {
                read.push(plasmid[(start + j) % plasmid.len()]);
            }
            bank.merged_reads.push_seq(&read);
        }

        // 1. Build initial graph at k=31 and simplify.
        let mut graph = build_cdbg::<u64>(&bank, 31, Some(5));
        simplify_graph(&mut graph);

        // (a) The k=31 graph must exhibit genuine branching at the 2-copy
        //     repeat (the gate precondition upgrade_multik checks).
        let has_branching = graph.nodes.iter().any(|n| {
            !n.is_deleted && !n.is_circular && (n.edges_fwd.len() > 1 || n.edges_rev.len() > 1)
        });
        assert!(
            has_branching,
            "k=31 graph must exhibit branching at the 2-copy rep65 repeat!"
        );

        // (b) The repeat must actually fragment the chromosome at k=31
        //     (otherwise the multi-k assertions below would be vacuous).
        let max_k31 = graph
            .nodes
            .iter()
            .filter(|n| !n.is_deleted)
            .map(|n| n.seq_len)
            .max()
            .unwrap_or(0);
        assert!(
            (max_k31 as usize) < chrom.len() - 500,
            "k=31 must not already resolve the full ~20 kb chromosome (max contig {} bp)",
            max_k31
        );

        // 2. Upgrade to k=79 must execute a real rebuild: no
        //    NO_BRANCHING_REGIONS early-stop.
        let upgrade = upgrade_multik_ext::<[u64; 4]>(&mut graph, &bank, 79, None, None);
        assert!(
            upgrade.executed,
            "upgrade_multik must rebuild at k=79 (early_stop={:?})",
            upgrade.early_stop_reason
        );
        assert_ne!(
            upgrade.early_stop_reason,
            Some("NO_BRANCHING_REGIONS"),
            "the 2-copy repeat must prevent the NO_BRANCHING_REGIONS early stop"
        );
        assert!(upgrade.early_stop_reason.is_none());
        simplify_graph(&mut graph);

        // 3. Both repeat copies resolve: the full ~20 kb chromosome appears
        //    as a single contig containing all four unique flanks and BOTH
        //    copies of the repeat.
        let chrom_node = graph
            .nodes
            .iter()
            .find(|n| !n.is_deleted && !n.is_circular && n.seq_len + 500 >= chrom.len() as u32);
        assert!(
            chrom_node.is_some(),
            "~20 kb chromosome must resolve into a single contig at k=79! Contig lengths: {:?}",
            graph
                .nodes
                .iter()
                .filter(|n| !n.is_deleted)
                .map(|n| n.seq_len)
                .collect::<Vec<_>>()
        );
        let node = chrom_node.unwrap();
        let seq = graph.get_unitig_seq(node.id);
        let seq_rc = revcomp(&seq);
        let mid_marker = |flank: &[u8]| -> Vec<u8> {
            let mid = flank.len() / 2;
            flank[mid - 40..mid + 40].to_vec()
        };
        let (l1m, r1m, l2m, r2m) = (
            mid_marker(&l1),
            mid_marker(&r1),
            mid_marker(&l2),
            mid_marker(&r2),
        );
        let contains = |marker: &[u8]| -> bool {
            seq.windows(marker.len()).any(|w| w == marker)
                || seq_rc.windows(marker.len()).any(|w| w == marker)
        };
        for (name, marker) in [("L1", &l1m), ("R1", &r1m), ("L2", &l2m), ("R2", &r2m)] {
            assert!(
                contains(marker),
                "{name} flank missing from resolved contig"
            );
        }
        let rep_copies = seq
            .windows(rep65.len())
            .filter(|w| *w == rep65.as_slice())
            .count();
        let rep_copies_rc = seq_rc
            .windows(rep65.len())
            .filter(|w| *w == rep65.as_slice())
            .count();
        assert!(
            rep_copies.max(rep_copies_rc) >= 2,
            "both rep65 copies must be present in the resolved contig (fwd={}, rc={})",
            rep_copies,
            rep_copies_rc
        );

        // (c) Flank PAIRING (Repair 2, M1A-REV M1A-06): the four markers
        //     above prove only PRESENCE, and the rep65 count above proves
        //     only copy number — a scrambled resolution (chimeric contigs
        //     such as L1-rep65-L2 and R1-rep65-R2) would still pass both.
        //     L1 must be paired with R1 across one rep65 copy and L2 with
        //     R2 across the other, in chromosome order.
        let forward_orient = seq.windows(l1m.len()).any(|w| w == l1m.as_slice());
        let orient: &[u8] = if forward_orient { &seq } else { &seq_rc };
        let find_marker = |needle: &[u8]| -> Option<usize> {
            orient.windows(needle.len()).position(|w| w == needle)
        };
        let find_all = |needle: &[u8]| -> Vec<usize> {
            orient
                .windows(needle.len())
                .enumerate()
                .filter(|(_, w)| *w == needle)
                .map(|(i, _)| i)
                .collect()
        };
        let rep_pos = find_all(&rep65);
        assert_eq!(
            rep_pos.len(),
            2,
            "resolved contig must carry exactly 2 rep65 copies in the \
             L1→R2 orientation (found {})",
            rep_pos.len()
        );
        let (l1p, r1p) = (
            find_marker(&l1m).expect("L1 marker in oriented contig"),
            find_marker(&r1m).expect("R1 marker in oriented contig"),
        );
        let (l2p, r2p) = (
            find_marker(&l2m).expect("L2 marker in oriented contig"),
            find_marker(&r2m).expect("R2 marker in oriented contig"),
        );
        assert!(
            l1p < r1p && r1p < l2p && l2p < r2p,
            "flanks must appear in chromosome order L1 < R1 < L2 < R2 \
             (found L1@{} R1@{} L2@{} R2@{})",
            l1p,
            r1p,
            l2p,
            r2p
        );
        assert!(
            l1p + l1m.len() <= rep_pos[0] && rep_pos[0] + rep65.len() <= r1p,
            "L1 must pair with R1 across the FIRST rep65 copy \
             (L1 marker ends @{}, rep65 spans {}..{}, R1 marker starts @{})",
            l1p + l1m.len(),
            rep_pos[0],
            rep_pos[0] + rep65.len(),
            r1p
        );
        assert!(
            l2p + l2m.len() <= rep_pos[1] && rep_pos[1] + rep65.len() <= r2p,
            "L2 must pair with R2 across the SECOND rep65 copy \
             (L2 marker ends @{}, rep65 spans {}..{}, R2 marker starts @{})",
            l2p + l2m.len(),
            rep_pos[1],
            rep_pos[1] + rep65.len(),
            r2p
        );

        // 4. The 5 kb plasmid is preserved intact with circular=true.
        let plasmid_node = graph.nodes.iter().find(|n| !n.is_deleted && n.is_circular);
        assert!(
            plasmid_node.is_some(),
            "5 kb circular plasmid must be preserved intact!"
        );
        let p_node = plasmid_node.unwrap();
        assert!(
            p_node.seq_len >= 4900 && p_node.seq_len <= 5100,
            "Plasmid length should be ~5000 bp, got {}",
            p_node.seq_len
        );
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => *other,
            })
            .collect()
    }

    fn graph_contains(graph: &CdbgGraph, needle: &[u8]) -> bool {
        if needle.is_empty() {
            return false;
        }
        let rc = revcomp(needle);
        graph.nodes.iter().any(|node| {
            if node.is_deleted || node.seq_len < needle.len() as u32 {
                return false;
            }
            let seq = graph.get_unitig_seq(node.id);
            seq.windows(needle.len())
                .any(|window| window == needle || window == rc.as_slice())
        })
    }

    fn push_node(graph: &mut CdbgGraph, seq: &[u8]) -> u32 {
        let id = graph.nodes.len() as u32;
        let seq_id = graph.arena.push_seq(seq);
        graph
            .nodes
            .push(UnitigNode::new(id, seq_id, seq.len() as u32, 40.0));
        id
    }

    fn link_fwd(graph: &mut CdbgGraph, from: u32, to: u32) {
        let overlap = graph.k.saturating_sub(1).min(255) as u8;
        graph.nodes[from as usize].add_edge(
            false,
            GraphEdge::new(DirUnitigId::new(to, false), overlap, 10),
        );
        graph.nodes[to as usize].add_edge(
            true,
            GraphEdge::new(DirUnitigId::new(from, true), overlap, 10),
        );
    }

    struct AlleleMarks {
        major: Vec<u8>,
        minor: Vec<u8>,
        spur: Vec<u8>,
    }

    /// Branching k=15 graph plus reads that rebuild a SNP bubble and a short spur at k=21.
    fn allele_upgrade(
        minor_copies: usize,
        params: Option<&SimplifyParams>,
    ) -> (CdbgGraph, CdbgGraph, AlleleMarks) {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |seed: u64, len: usize| {
            let mut buf = Vec::with_capacity(len);
            for i in 0..len {
                let mixed = splitmix64(seed.wrapping_add(i as u64));
                buf.push(alphabet[(mixed % 4) as usize]);
            }
            buf
        };
        let left = gen(0xA11CE, 80);
        let right = gen(0xB0B, 80);
        let mut spur = gen(0x5A11, 30);
        spur[0] = b'G';

        let mut major_read = left.clone();
        major_read.push(b'A');
        major_read.extend_from_slice(&right);
        let mut minor_read = left.clone();
        minor_read.push(b'C');
        minor_read.extend_from_slice(&right);
        let mut spur_read = left.clone();
        spur_read.extend_from_slice(&spur);

        let mut major = left[left.len() - 10..].to_vec();
        major.push(b'A');
        major.extend_from_slice(&right[..10]);
        let mut minor = left[left.len() - 10..].to_vec();
        minor.push(b'C');
        minor.extend_from_slice(&right[..10]);

        let mut graph = CdbgGraph::new(15);
        let left_id = push_node(&mut graph, &left);
        let right_id = push_node(&mut graph, &right);
        let echo_id = push_node(&mut graph, &left[..40]);
        link_fwd(&mut graph, left_id, right_id);
        link_fwd(&mut graph, left_id, echo_id);

        let mut bank = ReadBank::new();
        for _ in 0..40 {
            bank.merged_reads.push_seq(&major_read);
        }
        for _ in 0..minor_copies {
            bank.merged_reads.push_seq(&minor_read);
        }
        for _ in 0..8 {
            bank.merged_reads.push_seq(&spur_read);
        }

        let mut ext = graph.clone();
        let mut legacy = graph;
        let ext_res = upgrade_multik_ext::<u64>(&mut ext, &bank, 21, Some(50_000), params);
        let legacy_res = upgrade_multik_legacy::<u64>(&mut legacy, &bank, 21, params);
        assert!(
            ext_res.executed,
            "ext upgrade did not run: {:?}",
            ext_res.early_stop_reason
        );
        assert!(
            legacy_res.executed,
            "legacy upgrade did not run: {:?}",
            legacy_res.early_stop_reason
        );
        (ext, legacy, AlleleMarks { major, minor, spur })
    }

    fn expect_mark(graph: &CdbgGraph, needle: &[u8], present: bool, what: &str) {
        let found = graph_contains(graph, needle);
        if found != present {
            let summary: Vec<String> = graph
                .nodes
                .iter()
                .filter(|node| !node.is_deleted)
                .map(|node| {
                    let seq = graph.get_unitig_seq(node.id);
                    let head: String = seq.iter().take(40).map(|b| *b as char).collect();
                    format!(
                        "id={} len={} cov={:.2} fwd={} rev={} {}",
                        node.id,
                        node.seq_len,
                        node.kmer_cov,
                        node.edges_fwd.len(),
                        node.edges_rev.len(),
                        head
                    )
                })
                .collect();
            panic!(
                "{what}: expected present={present}, found={found}. active=[{}]",
                summary.join(" || ")
            );
        }
    }

    #[test]
    fn test_multik_upgrade_respects_careful_bulge_and_cli_flags() {
        let careful = SimplifyParams::isolate(150, 4.0);
        assert!((careful.bulge_coverage_ratio - 0.5).abs() < f32::EPSILON);
        assert!(careful.enable_careful_bulge);
        assert!(careful.enable_bubble_pop);
        assert!(careful.enable_tip_clip);

        let (ext, legacy, marks) = allele_upgrade(30, Some(&careful));
        for (route, graph) in [("ext", &ext), ("legacy-cms", &legacy)] {
            expect_mark(
                graph,
                &marks.major,
                true,
                &format!("{route} keeps the 40x arm"),
            );
            expect_mark(
                graph,
                &marks.minor,
                true,
                &format!("{route} keeps the 30x arm under the 0.5 bulge ratio"),
            );
            expect_mark(
                graph,
                &marks.spur,
                false,
                &format!("{route} still clips the spur when tip clipping is on"),
            );
        }

        let (ext, legacy, marks) = allele_upgrade(8, Some(&careful));
        for (route, graph) in [("ext", &ext), ("legacy-cms", &legacy)] {
            expect_mark(
                graph,
                &marks.major,
                true,
                &format!("{route} keeps the 40x arm"),
            );
            expect_mark(
                graph,
                &marks.minor,
                false,
                &format!("{route} pops the 8x arm below the 0.5 bulge ratio"),
            );
            expect_mark(
                graph,
                &marks.spur,
                false,
                &format!("{route} clips the spur"),
            );
        }

        let mut flags_off = careful;
        flags_off.enable_bubble_pop = false;
        flags_off.enable_tip_clip = false;
        let (ext, legacy, marks) = allele_upgrade(8, Some(&flags_off));
        for (route, graph) in [("ext", &ext), ("legacy-cms", &legacy)] {
            expect_mark(
                graph,
                &marks.major,
                true,
                &format!("{route} keeps the 40x arm with CLI flags off"),
            );
            expect_mark(
                graph,
                &marks.minor,
                true,
                &format!("{route} honors --no-bubble-pop inside multi-k"),
            );
            expect_mark(
                graph,
                &marks.spur,
                true,
                &format!("{route} honors --no-tip-clip inside multi-k"),
            );
        }
    }

    fn push_len(graph: &mut CdbgGraph, len: u32, cov: f32) -> u32 {
        let stored = len.clamp(1, 64) as usize;
        let id = push_node(graph, &vec![b'A'; stored]);
        let node = &mut graph.nodes[id as usize];
        node.seq_len = len;
        node.kmer_cov = cov;
        id
    }

    /// Hand-built k1 graph: a 400 bp shallow dead end that RDE deletes, kept when
    /// the multi-k helper forces the filter off. Ten fillers make depth defined.
    #[test]
    fn test_simplify_upgraded_graph_keeps_shallow_dead_end() {
        let params = SimplifyParams::isolate(150, 4.0);
        assert!(params.enable_relative_dead_ends);
        assert_eq!(params.max_relative_dead_end_len, 500);

        let mut graph = CdbgGraph::new(31);
        let chrom = push_len(&mut graph, 5000, 40.0);
        let spur = push_len(&mut graph, 400, 2.0);
        let side = push_len(&mut graph, 2000, 40.0);
        link_fwd(&mut graph, chrom, spur);
        link_fwd(&mut graph, chrom, side);
        for _ in 0..10 {
            push_len(&mut graph, 2000, 40.0);
        }
        assert!(
            graph
                .nodes
                .iter()
                .filter(|node| !node.is_deleted && !node.is_circular)
                .count()
                >= 10
        );

        let mut control = graph.clone();
        let (removed, bp) = filter_relative_dead_ends(&mut control, &params);
        assert_eq!((removed, bp), (1, 400));
        assert!(control.nodes[spur as usize].is_deleted);

        simplify_upgraded_graph(&mut graph, Some(&params));
        assert!(
            !graph.nodes[spur as usize].is_deleted,
            "multi-k simplify must keep the shallow dead end"
        );
        assert_eq!(graph.nodes[spur as usize].seq_len, 400);
        assert!(!graph.nodes[chrom as usize].is_deleted);
        assert!(!graph.nodes[side as usize].is_deleted);
    }

    #[test]
    fn test_multik_upgrade_retains_shallow_dead_end_with_rde_disabled() {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |seed: u64, len: usize| {
            let mut buf = Vec::with_capacity(len);
            for i in 0..len {
                let mixed = splitmix64(seed.wrapping_add(i as u64));
                buf.push(alphabet[(mixed % 4) as usize]);
            }
            buf
        };

        let k2 = 21usize;
        let junction = gen(0xA11C_E001, k2);
        let mut deep = junction.clone();
        deep.push(b'A');
        deep.extend(gen(0xDEE9_0001, 1_600));
        let mut spur_read = junction.clone();
        spur_read.push(b'T');
        let spur_body = gen(0x5B1B_0001, 380);
        spur_read.extend_from_slice(&spur_body);
        let marker = spur_body[40..80].to_vec();

        let mut graph = CdbgGraph::new(15);
        let fork = push_node(&mut graph, &gen(0xF0A0_0001, 40));
        let arm_a = push_node(&mut graph, &gen(0xF0A0_0002, 40));
        let arm_b = push_node(&mut graph, &gen(0xF0A0_0003, 40));
        link_fwd(&mut graph, fork, arm_a);
        link_fwd(&mut graph, fork, arm_b);
        push_node(&mut graph, &junction);
        push_node(&mut graph, &deep);
        // Seeds are far apart so the filler streams do not share 21-mers.
        for i in 0..10 {
            let seed = 0xF000_0000_0000_0000u64.wrapping_add((i as u64 + 1) << 32);
            push_node(&mut graph, &gen(seed, 900));
        }

        let mut bank = ReadBank::new();
        for _ in 0..8 {
            bank.merged_reads.push_seq(&spur_read);
        }

        let prior: Vec<Vec<u8>> = graph
            .nodes
            .iter()
            .filter(|node| !node.is_deleted && !node.is_circular)
            .map(|node| graph.get_unitig_seq(node.id))
            .collect();
        let active = filter_active_reads(&bank, &graph);
        let mut raw =
            build_cdbg_with_contigs_ext::<u64>(&active, &prior, k2, Some(4), Some(50_000));
        let non_circular = raw
            .nodes
            .iter()
            .filter(|node| !node.is_deleted && !node.is_circular)
            .count();
        assert!(
            non_circular >= 10,
            "chromosomal depth undefined with {non_circular} non-circular unitigs (total {})",
            raw.nodes.len()
        );
        assert!(
            graph_contains(&raw, &marker),
            "rebuilt graph lost the shallow spur before simplification"
        );

        let params = SimplifyParams::isolate(150, 4.0);
        assert!(params.enable_relative_dead_ends);
        let (removed, _) = filter_relative_dead_ends(&mut raw, &params);
        assert!(
            removed >= 1,
            "RDE control removed nothing; the upgrade assertion would be vacuous"
        );
        assert!(
            !graph_contains(&raw, &marker),
            "RDE at k1 did not delete the shallow dead-end spur"
        );

        let mut ext = graph.clone();
        let mut legacy = graph;
        let ext_res = upgrade_multik_ext::<u64>(&mut ext, &bank, k2, Some(50_000), Some(&params));
        let legacy_res = upgrade_multik_legacy::<u64>(&mut legacy, &bank, k2, Some(&params));
        assert!(
            ext_res.executed,
            "ext upgrade did not run: {:?}",
            ext_res.early_stop_reason
        );
        assert!(
            legacy_res.executed,
            "legacy upgrade did not run: {:?}",
            legacy_res.early_stop_reason
        );
        expect_mark(
            &ext,
            &marker,
            true,
            "ext upgrade retains the shallow dead end with RDE disabled",
        );
        expect_mark(
            &legacy,
            &marker,
            true,
            "legacy upgrade retains the shallow dead end with RDE disabled",
        );
    }

    #[test]
    fn test_multik_circular_rescue_uses_sequence_equivalence() {
        // M1B-04 (FB-AUD-001.2): the multi-k circular rescue gate must
        // recognize prev-graph circular replicons in the rebuilt graph by
        // canonical rotated/RC sequence equivalence, never by
        // `|len_new - len_old| <= k2 + 10` length proximity.
        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |seed: u64, len: usize| -> Vec<u8> {
            let mut buf = Vec::with_capacity(len);
            for i in 0..len {
                let mixed = splitmix64(seed.wrapping_add(i as u64));
                buf.push(alphabet[(mixed % 4) as usize]);
            }
            buf
        };
        let rotate = |seq: &[u8], by: usize| -> Vec<u8> {
            let n = seq.len();
            let by = by % n;
            let mut out = Vec::with_capacity(n);
            out.extend_from_slice(&seq[by..]);
            out.extend_from_slice(&seq[..by]);
            out
        };
        let push_circular = |graph: &mut CdbgGraph, seq: &[u8]| -> u32 {
            let id = push_node(graph, seq);
            let overlap = graph.k.saturating_sub(1).min(255) as u8;
            let node = &mut graph.nodes[id as usize];
            node.is_circular = true;
            node.add_edge(
                false,
                GraphEdge::new(DirUnitigId::new(id, false), overlap, 10),
            );
            id
        };
        let circular_seqs = |graph: &CdbgGraph| -> Vec<Vec<u8>> {
            graph
                .nodes
                .iter()
                .filter(|n| !n.is_deleted && n.is_circular)
                .map(|n| graph.get_unitig_seq(n.id))
                .collect()
        };
        let k2 = 79usize;

        // (a) Two DISTINCT similar-length plasmids (5,000 / 5,050 bp) where
        // only the 5,050 bp plasmid survives the rebuild circularly: the
        // 5,000 bp plasmid must be rescued by sequence non-identity. The
        // old length gate (|diff| = 50 <= k2 + 10 = 89) suppressed the
        // rescue and silently dropped the missing plasmid. The seeds are far
        // apart: adjacent splitmix64 seeds produce streams shifted by one
        // base (~99.98% identical), which the equivalence gate would
        // legitimately treat as one replicon.
        let p1 = gen(0xE0A1_0001, 5_000);
        let p2 = gen(0xEAAB_4002, 5_050);
        let mut prev = CdbgGraph::new(31);
        push_circular(&mut prev, &p1);
        push_circular(&mut prev, &p2);
        let mut new_graph = CdbgGraph::new(k2);
        push_circular(&mut new_graph, &rotate(&p2, 1_234));

        rescue_circular_replicons(&prev, &mut new_graph, k2);

        let circular = circular_seqs(&new_graph);
        assert_eq!(
            circular.len(),
            2,
            "missing 5,000 bp plasmid must be rescued; rebuilt 5,050 bp plasmid must not duplicate"
        );
        assert_eq!(
            circular
                .iter()
                .filter(|seq| crate::common::circular::circular_equivalent(seq, &p1, 0.99))
                .count(),
            1
        );
        assert_eq!(
            circular
                .iter()
                .filter(|seq| crate::common::circular::circular_equivalent(seq, &p2, 0.99))
                .count(),
            1
        );

        // (b) The same plasmid rebuilt with a 100 bp contiguous length
        // drift (> k2 + 10 = 89) on a 12,000 bp replicon (12,000 / 12,100 =
        // 99.17% >= 99%): the drift-tolerant equivalence keeps a single copy;
        // the old length gate would have transferred a duplicate alongside
        // the drifted rebuild.
        let p = gen(0xE0A1_0003, 12_000);
        let insertion = gen(0xE0A1_0004, 100);
        let mut drifted = insertion.clone();
        drifted.extend_from_slice(&p);
        let mut prev = CdbgGraph::new(31);
        push_circular(&mut prev, &p);
        let mut new_graph = CdbgGraph::new(k2);
        push_circular(&mut new_graph, &rotate(&drifted, 777));

        rescue_circular_replicons(&prev, &mut new_graph, k2);

        assert_eq!(
            circular_seqs(&new_graph).len(),
            1,
            "drifted rebuild of the same plasmid must retain a single copy"
        );

        // (c) A pure rotation of the same plasmid: single copy retained.
        let mut prev = CdbgGraph::new(31);
        push_circular(&mut prev, &p);
        let mut new_graph = CdbgGraph::new(k2);
        push_circular(&mut new_graph, &rotate(&p, 173));

        rescue_circular_replicons(&prev, &mut new_graph, k2);

        assert_eq!(
            circular_seqs(&new_graph).len(),
            1,
            "rotated rebuild of the same plasmid must retain a single copy"
        );
    }

    #[test]
    fn test_m1b04_full_upgrade_multik_paths_rescue_and_dedup_circular_plasmids() {
        // M1B-04 (FB-AUD-001.2): exercises the FULL `upgrade_multik_ext` and
        // `upgrade_multik` paths (not just the rescue helper directly):
        //   1. A branching chromosome with a 2-copy 50 bp repeat guarantees
        //      `has_branching == true` at k1 = 31 so the k2 = 63 upgrade
        //      actually executes (`executed == true`).
        //   2. Distinct 4,000 bp plasmid `p1` (tiled with 55 bp reads: forms a
        //      circle at k1 = 31, cannot rebuild at k2 = 63 -> must be rescued)
        //      co-occurs with distinct 4,040 bp plasmid `p2` (tiled with 120 bp
        //      reads: survives rebuild circularly at k2 = 63). Even though
        //      |4040 - 4000| = 40 <= k2 + 10 = 73, BOTH plasmids must survive!
        //   3. A 99.8%-identical copy of `p2` carrying 8 substitutions across
        //      the 8 legacy seed positions in `prev_graph` must NOT trigger a
        //      duplicate transfer when `p2` rebuilds at k2 = 63.
        use crate::graph::build::build_cdbg;

        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |seed: u64, len: usize| -> Vec<u8> {
            (0..len)
                .map(|i| alphabet[(splitmix64(seed.wrapping_add(i as u64)) % 4) as usize])
                .collect()
        };

        // Branching linear chromosome with a 2-copy 50 bp repeat.
        let l1 = gen(0xB400_0001, 400);
        let rep = gen(0xB400_5000, 50);
        let mid = gen(0xB400_A000, 400);
        let r2 = gen(0xB400_F000, 400);
        let mut chrom = Vec::new();
        chrom.extend_from_slice(&l1);
        chrom.extend_from_slice(&rep);
        chrom.extend_from_slice(&mid);
        chrom.extend_from_slice(&rep);
        chrom.extend_from_slice(&r2);

        // Two distinct similar-length circular plasmids (4,000 bp and 4,040 bp).
        let p1 = gen(0xB411_0001, 4_000);
        let p2 = gen(0xB499_8002, 4_040);

        let mut bank = ReadBank::new();
        // Tile chromosome at 120 bp so it branches at k1=31 and resolves at k2=63.
        for _ in 0..5 {
            for start in (0..=chrom.len() - 120).step_by(10) {
                bank.merged_reads.push_seq(&chrom[start..start + 120]);
            }
        }
        // Tile p1 at 55 bp (< k2=63, >= k1=31): circular at k1=31, absent at k2=63.
        let mut p1_doubled = p1.clone();
        p1_doubled.extend_from_slice(&p1);
        for _ in 0..5 {
            for start in (0..p1.len()).step_by(5) {
                bank.merged_reads.push_seq(&p1_doubled[start..start + 55]);
            }
        }
        // Tile p2 at 120 bp (>= k2=63): circular at both k1=31 and k2=63.
        let mut p2_doubled = p2.clone();
        p2_doubled.extend_from_slice(&p2);
        for _ in 0..5 {
            for start in (0..p2.len()).step_by(10) {
                bank.merged_reads.push_seq(&p2_doubled[start..start + 120]);
            }
        }

        let k1 = 31usize;
        let k2 = 63usize;
        let mut base_graph = build_cdbg::<u64>(&bank, k1, Some(3));
        simplify_graph(&mut base_graph);

        let circular_seqs = |g: &CdbgGraph| -> Vec<Vec<u8>> {
            g.nodes
                .iter()
                .filter(|n| !n.is_deleted && n.is_circular)
                .map(|n| g.get_unitig_seq(n.id))
                .collect()
        };

        // Precondition: both plasmids exist as circular unitigs at k1 = 31,
        // and the chromosome has genuine branching.
        assert_eq!(
            circular_seqs(&base_graph).len(),
            2,
            "k1=31 graph must start with both circular plasmids"
        );
        assert!(
            base_graph.nodes.iter().any(|n| !n.is_deleted
                && !n.is_circular
                && (n.edges_fwd.len() > 1 || n.edges_rev.len() > 1)),
            "k1=31 graph must be branching so upgrade_multik does not early-exit"
        );

        // (a) Test full `upgrade_multik_ext`: both distinct similar-length
        //     plasmids survive (p1 rescued despite |4040-4000| = 40 <= k2+10).
        let mut g_ext = base_graph.clone();
        let res = upgrade_multik_ext::<u128>(&mut g_ext, &bank, k2, Some(50_000), None);
        assert!(
            res.executed,
            "upgrade_multik_ext must execute, got {:?}",
            res.early_stop_reason
        );
        let circ_ext = circular_seqs(&g_ext);
        assert_eq!(
            circ_ext.len(),
            2,
            "upgrade_multik_ext must preserve both 4,000 bp and 4,040 bp plasmids"
        );
        assert_eq!(
            circ_ext
                .iter()
                .filter(|s| crate::common::circular::circular_equivalent(s, &p1, 0.99))
                .count(),
            1
        );
        assert_eq!(
            circ_ext
                .iter()
                .filter(|s| crate::common::circular::circular_equivalent(s, &p2, 0.99))
                .count(),
            1
        );

        // (b) Test full `upgrade_multik` wrapper with a 99.8%-identical copy of
        //     `p2` carrying 8 substitutions on the 8 legacy seed offsets: must
        //     recognize the rebuilt `p2` and emit ZERO duplicate circular nodes.
        let mut g_mut = base_graph.clone();
        let mut p2_mut = p2.clone();
        for si in 0..8usize {
            let pos = si * (p2.len() - 31) / 8 + 15;
            p2_mut[pos] = match p2_mut[pos] {
                b'A' => b'C',
                _ => b'A',
            };
        }
        // Replace p2's circular node sequence in prev_graph with the 8-sub variant.
        let mut replaced = false;
        for node in &mut g_mut.nodes {
            if !node.is_deleted
                && node.is_circular
                && crate::common::circular::circular_equivalent(
                    &g_mut.arena.extract_ascii(node.seq_id),
                    &p2,
                    0.99,
                )
            {
                let new_seq_id = g_mut.arena.push_seq(&p2_mut);
                node.seq_id = new_seq_id;
                node.seq_len = p2_mut.len() as u32;
                replaced = true;
                break;
            }
        }
        assert!(replaced, "must locate p2 circular node in prev_graph");

        upgrade_multik::<u128>(&mut g_mut, &bank, k2);
        let circ_mut = circular_seqs(&g_mut);
        assert_eq!(
            circ_mut.len(),
            2,
            "upgrade_multik must detect 99.8%-identical circle with 8 seed substitutions and not transfer a duplicate"
        );
        assert_eq!(
            circ_mut
                .iter()
                .filter(|s| crate::common::circular::circular_equivalent(s, &p1, 0.99))
                .count(),
            1
        );
        assert_eq!(
            circ_mut
                .iter()
                .filter(|s| crate::common::circular::circular_equivalent(s, &p2, 0.99))
                .count(),
            1
        );
    }
}
