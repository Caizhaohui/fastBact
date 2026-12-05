//! Local multi-k graph upgrade: iteratively bridges branching regions using higher k-mer sizes.

use crate::common::bitseq::ReadBank;
use crate::common::kmer::KmerInt;
use crate::common::sketch::CountMinSketch;
use crate::diag::inspect_graph;
use crate::graph::build::{
    build_cdbg_with_prior_contigs_ext, estimate_adaptive_min_trans_cov, PriorContig,
};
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

/// Validates that a live circular source node carries exclusively its forward
/// and reverse same-strand `0M` self-loops with equal positive measured
/// support `s` (M1C-02 / `REV-01`).
fn verified_circular_seam_support(node: &UnitigNode) -> Result<u32, String> {
    if node.is_deleted || !node.is_circular {
        return Err(format!(
            "node {} is not a live circular unitig (deleted={}, circular={})",
            node.id, node.is_deleted, node.is_circular
        ));
    }
    if node.edges_fwd.len() != 1 || node.edges_rev.len() != 1 {
        return Err(format!(
            "circular node {} must have exactly 1 forward and 1 reverse self-loop (got fwd={}, rev={})",
            node.id,
            node.edges_fwd.len(),
            node.edges_rev.len()
        ));
    }
    let ef = node.edges_fwd[0];
    let er = node.edges_rev[0];
    let exp_fwd = DirUnitigId::new(node.id, false);
    let exp_rev = DirUnitigId::new(node.id, true);
    if ef.target != exp_fwd || er.target != exp_rev {
        return Err(format!(
            "circular node {} has non-self or wrong-strand loop targets (fwd={:?}, rev={:?})",
            node.id, ef.target, er.target
        ));
    }
    if ef.overlap_k != 0 || er.overlap_k != 0 {
        return Err(format!(
            "circular node {} must use 0M bare-period self-loops (got fwd={}M, rev={}M)",
            node.id, ef.overlap_k, er.overlap_k
        ));
    }
    if ef.support == 0 || ef.support != er.support {
        return Err(format!(
            "circular node {} must carry equal positive measured seam support (got fwd={}, rev={})",
            node.id, ef.support, er.support
        ));
    }
    Ok(ef.support)
}

/// Validates that no live `prev_graph` node holds an outgoing arc into the
/// rescue candidate from either strand (M1C-02 / `REV-01`).
///
/// `verified_circular_seam_support` only inspects the candidate's own edge
/// lists; an external incoming arc (`other+ -> cand+`, one-way or
/// reciprocal) lives in the OTHER node's lists. Transferring such a
/// candidate would silently drop that arc in the destination graph, so a
/// non-isolated cycle must be rejected before any mutation.
fn verified_no_external_incoming_arcs(
    prev_graph: &CdbgGraph,
    candidate_id: u32,
) -> Result<(), String> {
    for node in &prev_graph.nodes {
        if node.is_deleted || node.id == candidate_id {
            continue;
        }
        for edge in node.edges_fwd.iter().chain(node.edges_rev.iter()) {
            if edge.target.id() == candidate_id {
                return Err(format!(
                    "circular node {} has an external incoming arc from live node {} (overlap {}M, support {})",
                    candidate_id, node.id, edge.overlap_k, edge.support
                ));
            }
        }
    }
    Ok(())
}

/// Rescue gate + transfer for circular replicons across a multi-k rebuild.
///
/// M1B-04 (`FB-AUD-001.2`): a prev-graph circular replicon counts as
/// present in the rebuilt graph only when a new-graph circular node is
/// canonically rotated/RC equivalent to it (exact canonical match, or the
/// high-identity fallback that tolerates one contiguous length drift) —
/// never on `|len_new - len_old| <= k2 + 10` length proximity alone.
///
/// M1C-02 (`REV-01`): every missing live circular `old_node` is validated
/// BEFORE mutating `new_graph` to ensure its only incident arcs are symmetric
/// `0M` same-strand self-loops with equal positive measured support `s`, and
/// that no other live node holds an incoming arc into it (an isolated cycle;
/// an external incoming arc would be silently dropped by the transfer). The
/// rescued replicon inherits `(overlap_k = 0, support = s)` on both `u+ -> u+`
/// and `u- -> u-` without synthesizing `10` or deriving an overlap from `k2`.
fn rescue_circular_replicons(prev_graph: &CdbgGraph, new_graph: &mut CdbgGraph, _k2: usize) {
    let mut present: Vec<Vec<u8>> = new_graph
        .nodes
        .iter()
        .filter(|n| !n.is_deleted && n.is_circular)
        .map(|n| new_graph.get_unitig_seq(n.id))
        .collect();

    // Validate all candidates before mutating `new_graph` so an invalid source
    // pair fails cleanly as an invariant violation without partial mutation.
    let mut to_transfer: Vec<(Vec<u8>, f32, u32)> = Vec::new();
    for old_node in &prev_graph.nodes {
        if old_node.is_deleted || !old_node.is_circular {
            continue;
        }
        let old_seq = prev_graph.get_unitig_seq(old_node.id);
        let exists_in_new = present
            .iter()
            .any(|seq| crate::common::circular::circular_equivalent_drift(seq, &old_seq, 0.99));

        if !exists_in_new {
            let support = verified_circular_seam_support(old_node).unwrap_or_else(|msg| {
                panic!("M1C-02 circular rescue invariant failure: {msg}");
            });
            // M1C-02 (`REV-01`): the candidate must additionally be an
            // isolated cycle — zero incoming arcs from other live nodes —
            // and this too must hold BEFORE `new_graph` is mutated.
            if let Err(msg) = verified_no_external_incoming_arcs(prev_graph, old_node.id) {
                panic!("M1C-02 circular rescue invariant failure: {msg}");
            }
            present.push(old_seq.clone());
            to_transfer.push((old_seq, old_node.kmer_cov, support));
        }
    }

    for (old_seq, kmer_cov, support) in to_transfer {
        let seq_id = new_graph.arena.push_seq(&old_seq);
        let node_id = new_graph.nodes.len() as u32;
        let mut node = UnitigNode::new(node_id, seq_id, old_seq.len() as u32, kmer_cov);
        node.is_circular = true;
        node.edges_fwd.push(GraphEdge::with_support(
            DirUnitigId::new(node_id, false),
            0,
            support,
        ));
        node.edges_rev.push(GraphEdge::with_support(
            DirUnitigId::new(node_id, true),
            0,
            support,
        ));
        new_graph.nodes.push(node);
    }
}

/// Checks whether `bank` contains sufficient read length support for a multi-k
/// upgrade to `k2` (`M1D-02` / `FB-AUD-009.1`).
///
/// - Any `k2` requires at least one read of length `>= k2 + 1` (the minimum
///   length needed to witness a `(k2 + 1)`-mer transition; so `k2 = 127`
///   always skips libraries whose max read length is `<= 127 bp`, e.g. PE100).
/// - For `k2 >= 127`, when merged reads `>= k2 + 1` make up `< 5%` of reads
///   (including none), at least `12.5%` of read bases must witness
///   `(k2 + 1)`-mer transitions (`long_transitions * 8 >= total_bases`,
///   independent of `prev_graph.k`). This permits unmerged PE150 libraries
///   (`23/150 ≈ 15.3% >= 12.5%`) and long unmerged libraries (e.g. 251 bp PE
///   reads), while still blocking uniform 130 bp reads (`3/130 ≈ 2.3% <
///   12.5%`) and sparse `>= k2 + 1` bp tails (fewer than `5%` merged reads
///   and `< 12.5%` transition bases). Libraries whose merged reads `>= k2 + 1`
///   make up `>= 5%` of reads are permitted without a transition-base check.
fn check_multik_read_length_guard(bank: &ReadBank, k2: usize) -> Option<&'static str> {
    let min_k2_len = k2 + 1;

    let mut total_reads: u64 = 0;
    let mut total_bases: u64 = 0;
    let mut merged_ge_kp1: u64 = 0;
    let mut pe_ge_kp1: u64 = 0;
    let mut long_transitions: u64 = 0;

    for &len_u32 in &bank.merged_reads.lengths {
        let len = len_u32 as usize;
        total_reads += 1;
        total_bases = total_bases.saturating_add(len as u64);
        if len >= min_k2_len {
            merged_ge_kp1 += 1;
            long_transitions = long_transitions.saturating_add((len - k2) as u64);
        }
    }

    for arena in [&bank.pe_forward, &bank.pe_reverse] {
        for &len_u32 in &arena.lengths {
            let len = len_u32 as usize;
            total_reads += 1;
            total_bases = total_bases.saturating_add(len as u64);
            if len >= min_k2_len {
                pe_ge_kp1 += 1;
                long_transitions = long_transitions.saturating_add((len - k2) as u64);
            }
        }
    }

    let long_reads = merged_ge_kp1 + pe_ge_kp1;
    if long_reads == 0 {
        return Some("INSUFFICIENT_READ_LENGTH");
    }

    // M1RV-01 (CS-SE01): `k=127` requires `>= 12.5%` of read bases to witness
    // `(k2 + 1)`-mer transitions (`long_transitions * 8 >= total_bases`),
    // permitting unmerged PE150 (`23/150 ≈ 15.3%`) while still blocking
    // uniform 130 bp reads (`3/130 ≈ 2.3%`) and sparse `>= k2 + 1` bp tails.
    if k2 >= 127 {
        if merged_ge_kp1 == 0 {
            if total_bases == 0 || long_transitions.saturating_mul(8) < total_bases {
                return Some("INSUFFICIENT_LONG_READS_FOR_K127");
            }
        } else if total_reads > 0
            && merged_ge_kp1.saturating_mul(20) < total_reads
            && long_transitions.saturating_mul(8) < total_bases
        {
            return Some("INSUFFICIENT_LONG_READS_FOR_K127");
        }
    }

    None
}

/// Caps `min_trans_cov(k2)` to `<= prev_min_trans_cov` when `prev_graph`
/// recorded its build threshold (`M1D-02` / `FB-AUD-009.1`).
///
/// Since `k2 > k1`, every read spans strictly fewer `k2`-mers than `k1`-mers
/// (and carries higher per-k-mer error probability), so genuine chromosomal
/// `k2`-mer depth is `<= k1`-mer depth. Capping prevents a high-copy plasmid
/// peak at `k2` from ever escalating `min_trans_cov(k2)` above the `k1` stage.
///
/// M1R (CS-BS01/CS-SE01) verification: the cap is a pure `min(raw, prev)`, so
/// it can only LOWER the k2 threshold relative to the raw adaptive estimate
/// and never raises it — it cannot itself over-prune k2. The k2 over-pruning
/// root cause was `recount_linear_endpoints` counting only `active_bank`
/// reads (junctions whose reads were stripped by `filter_active_reads`
/// dropped to 0 witnesses); that is fixed in `build.rs` by recounting
/// linear endpoint witnesses against the unfiltered `ReadBank`
/// (`recount_bank`) while shards are built from the filtered `active_bank`.
#[inline]
fn cap_multik_min_trans_cov(raw_min_trans_cov: u16, prev_min_trans_cov: Option<u16>) -> u16 {
    match prev_min_trans_cov {
        Some(prev_min) if prev_min > 0 => raw_min_trans_cov.min(prev_min),
        _ => raw_min_trans_cov,
    }
}

/// Selects the effective `min_trans_cov(k2)` for a multi-k upgrade stage
/// (`M1R-03`): the ONE shared threshold policy used by both
/// `upgrade_multik_ext` and `upgrade_multik_legacy`.
///
/// The raw adaptive estimate is first capped to `<= prev_min_trans_cov`
/// ([`cap_multik_min_trans_cov`]). Then — only when `k2 >= 127` and the prev
/// stage recorded a positive threshold — the capped value is floored at
/// `prev.min(4)`.
///
/// Why the `k2 >= 127` floor: a read of length `L` witnesses only
/// `L - k + 1` k-mers, so at `k = 127` on PE150 reads (`L = 150`) each read
/// contributes 24 k-mers versus 120 at `k = 31` — a ~5x per-k-mer depth
/// collapse that drags the k=127 histogram mode down until the adaptive
/// `mode / 8` ceiling bottoms out at 2. On high-depth runs the k1 stage
/// recorded `prev >= 4` and noise rejection still requires `>= 4` solid
/// witnesses, so flooring at `prev.min(4)` restores that without ever
/// exceeding the k1 threshold. On 30x runs the k1 stage recorded `prev < 4`,
/// the floor equals `prev`, the capped estimate is already `<= prev`, and
/// calibrated 2-3 thresholds are preserved unchanged.
#[inline]
fn select_effective_multik_min_trans_cov(
    k2: usize,
    raw_min_trans_cov: u16,
    prev_min_trans_cov: Option<u16>,
) -> u16 {
    let capped = cap_multik_min_trans_cov(raw_min_trans_cov, prev_min_trans_cov);
    match prev_min_trans_cov {
        Some(prev) if k2 >= 127 && prev > 0 => capped.max(prev.min(4)),
        _ => capped,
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

    if let Some(reason) = check_multik_read_length_guard(bank, k2) {
        return MultiKUpgradeResult {
            executed: false,
            early_stop_reason: Some(reason),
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

    // Freeze long linear regions: collect all active NON-CIRCULAR unitig sequences
    // and their read-derived prior coverage (fallback-only for interior k-mers
    // whose reads are dropped by `filter_active_reads`; never added to read depth).
    let prior_records: Vec<(Vec<u8>, f32)> = prev_graph
        .nodes
        .iter()
        .filter(|n| !n.is_deleted && !n.is_circular)
        .map(|n| (prev_graph.get_unitig_seq(n.id), n.kmer_cov))
        .collect();
    let prior_contigs: Vec<PriorContig<'_>> = prior_records
        .iter()
        .map(|(seq, cov)| PriorContig {
            seq: seq.as_slice(),
            prior_cov: Some(*cov),
        })
        .collect();

    // 2. Derive adaptive `min_trans_cov(k2)` from the full unbiased `bank`
    //    (before `filter_active_reads` strips single-copy chromosome interiors,
    //    which would otherwise skew the k-mer histogram toward high-copy
    //    circular plasmids, multi-copy repeats, and tapered boundary windows),
    //    capped to `<= prev_graph.min_trans_cov()` since `k2`-mer depth <= `k1`,
    //    then floored at `prev.min(4)` when `k2 >= 127` (`M1R-03`: PE150
    //    `(L - k + 1)`-mer depth collapse; see
    //    `select_effective_multik_min_trans_cov`).
    let adaptive_est = estimate_adaptive_min_trans_cov::<K2>(bank, k2);
    let prev_min_trans_cov = prev_graph.min_trans_cov();
    let effective_min_trans_cov =
        select_effective_multik_min_trans_cov(k2, adaptive_est.min_trans_cov, prev_min_trans_cov);
    let adaptive_min_cov = effective_min_trans_cov.min(u8::MAX as u16) as u8;
    eprintln!(
        "[DIAG_MULTIK_ADAPTIVE] k2={} min_trans_cov={} raw_min_trans_cov={} prev_min_trans_cov={:?} mode={} valley={} sampled={} stride=1/{}",
        k2,
        effective_min_trans_cov,
        adaptive_est.min_trans_cov,
        prev_min_trans_cov,
        adaptive_est.genomic_mode,
        adaptive_est.histogram_valley,
        adaptive_est.sampled_kmers,
        adaptive_est.sample_stride
    );
    tracing::info!(
        "[ADAPTIVE_THRESHOLD] multik k={}: min_trans_cov={} (raw={}, prev={:?}, mode={}, valley={}, sampled_kmers={}, stride=1/{})",
        k2,
        effective_min_trans_cov,
        adaptive_est.min_trans_cov,
        prev_min_trans_cov,
        adaptive_est.genomic_mode,
        adaptive_est.histogram_valley,
        adaptive_est.sampled_kmers,
        adaptive_est.sample_stride
    );

    // 3. Filter active reads: drop interior reads of long resolved unitigs
    let active_bank = filter_active_reads(bank, prev_graph);

    // 4. Build cDBG at k2 with unbiased adaptive `min_trans_cov(k2)` and clean
    //    flag-based prior-contig protection (`M1D-02` / `FB-AUD-009.1`).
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

    // M1R Repair 1 (CS-BS01/CS-SE01): shards are built from `active_bank`
    // (filtered) plus prior contigs, but linear endpoint witnesses are
    // recounted against the unfiltered `bank` so junction-spanning reads
    // stripped by `filter_active_reads` keep their true measured read
    // support. Prior contigs are never counted as votes.
    let mut new_graph = build_cdbg_with_prior_contigs_ext::<K2>(
        &active_bank,
        &prior_contigs,
        k2,
        Some(adaptive_min_cov),
        Some(est_g),
        Some(bank),
    );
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

    if let Some(reason) = check_multik_read_length_guard(bank, k2) {
        return MultiKUpgradeResult {
            executed: false,
            early_stop_reason: Some(reason),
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

    let prior_records: Vec<(Vec<u8>, f32)> = prev_graph
        .nodes
        .iter()
        .filter(|n| !n.is_deleted && !n.is_circular)
        .map(|n| (prev_graph.get_unitig_seq(n.id), n.kmer_cov))
        .collect();
    let prior_contigs: Vec<PriorContig<'_>> = prior_records
        .iter()
        .map(|(seq, cov)| PriorContig {
            seq: seq.as_slice(),
            prior_cov: Some(*cov),
        })
        .collect();

    let adaptive_est = estimate_adaptive_min_trans_cov::<K2>(bank, k2);
    // M1R-03: shared threshold policy with `upgrade_multik_ext` (cap to prev,
    // then `prev.min(4)` floor at `k2 >= 127`).
    let effective_min_trans_cov = select_effective_multik_min_trans_cov(
        k2,
        adaptive_est.min_trans_cov,
        prev_graph.min_trans_cov(),
    );
    let adaptive_min_cov = effective_min_trans_cov.min(u8::MAX as u16) as u8;
    let active_bank = filter_active_reads(bank, prev_graph);

    // Legacy formula from Var 1 / dac6a57: sum of prior contigs lengths
    let legacy_est_g = if !prior_records.is_empty() {
        prior_records
            .iter()
            .map(|(c, _)| c.len() as u64)
            .sum::<u64>()
            .max(50_000)
    } else {
        (bank.total_bases() as u64 / 60).max(50_000)
    };
    let cms_width = CountMinSketch::width_for_genome_size(legacy_est_g);
    let cms_allocated_bytes = CountMinSketch::allocated_bytes_for_genome_size(legacy_est_g);

    // M1R Repair 1 (CS-BS01/CS-SE01): recount linear endpoint witnesses
    // against the unfiltered `bank` (true measured read support) while
    // building shards from the filtered `active_bank` (see upgrade_multik).
    let mut new_graph = build_cdbg_with_prior_contigs_ext::<K2>(
        &active_bank,
        &prior_contigs,
        k2,
        Some(adaptive_min_cov),
        Some(legacy_est_g),
        Some(bank),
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
    use crate::graph::build::build_cdbg;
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
        let id = push_node(graph, &vec![b'A'; len.max(1) as usize]);
        let node = &mut graph.nodes[id as usize];
        node.kmer_cov = cov;
        id
    }

    /// Hand-built k1 graph: a 400 bp shallow dead end that RDE deletes, kept when
    /// the multi-k helper forces the filter off. Ten connected fillers make the
    /// component-local depth defined.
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
            let f = push_len(&mut graph, 2000, 40.0);
            link_fwd(&mut graph, f, chrom);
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
        let stem = gen(0xA11C_0000, 40);
        let junction = gen(0xA11C_E001, k2);
        let mut deep_body = gen(0xDEE9_0001, 1_600);
        let mut deep = stem.clone();
        deep.extend_from_slice(&junction);
        deep.push(b'A');
        deep.extend_from_slice(&deep_body);

        // Bridge reads spanning `stem + junction + A` and `stem + junction + T`
        // so both branches are connected by real read-supported transitions.
        let mut deep_bridge = stem.clone();
        deep_bridge.extend_from_slice(&junction);
        deep_bridge.push(b'A');
        deep_bridge.extend_from_slice(&deep_body[..40]);

        let mut spur_read = stem.clone();
        spur_read.extend_from_slice(&junction);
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
        push_node(&mut graph, &deep);

        let mut bank = ReadBank::new();
        for _ in 0..8 {
            bank.merged_reads.push_seq(&spur_read);
            bank.merged_reads.push_seq(&deep_bridge);
        }

        // Attach a 2-level connected tree of 12 high-depth 900 bp prior nodes
        // off `deep`'s 3' end with read-supported branch bridges so `spur`
        // resides in a connected component with >= 10 deep reference unitigs.
        let deep_tail = deep[deep.len() - k2..].to_vec();
        let mut l1_tails = Vec::new();
        for (i, &b1) in [b'A', b'C', b'G'].iter().enumerate() {
            let mut branch = deep_tail.clone();
            branch.push(b1);
            let body = gen(
                0xF100_0000_0000_0000u64.wrapping_add((i as u64 + 1) << 32),
                900,
            );
            branch.extend_from_slice(&body);
            let mut bridge_read = deep[deep.len() - k2 - 20..].to_vec();
            bridge_read.push(b1);
            bridge_read.extend_from_slice(&body[..40]);
            for _ in 0..8 {
                bank.merged_reads.push_seq(&bridge_read);
            }
            push_node(&mut graph, &branch);
            l1_tails.push(branch);
        }
        for (parent_idx, parent) in l1_tails.iter().enumerate() {
            let p_tail = &parent[parent.len() - k2..];
            for (j, &b2) in [b'A', b'C', b'G'].iter().enumerate() {
                let mut leaf = p_tail.to_vec();
                leaf.push(b2);
                let seed =
                    0xF200_0000_0000_0000u64.wrapping_add(((parent_idx * 4 + j + 1) as u64) << 32);
                let body = gen(seed, 900);
                leaf.extend_from_slice(&body);
                let mut bridge_read = parent[parent.len() - k2 - 20..].to_vec();
                bridge_read.push(b2);
                bridge_read.extend_from_slice(&body[..40]);
                for _ in 0..8 {
                    bank.merged_reads.push_seq(&bridge_read);
                }
                push_node(&mut graph, &leaf);
            }
        }
        let _ = &mut deep_body;

        let prior_records: Vec<(Vec<u8>, f32)> = graph
            .nodes
            .iter()
            .filter(|node| !node.is_deleted && !node.is_circular)
            .map(|node| (graph.get_unitig_seq(node.id), node.kmer_cov))
            .collect();
        let prior: Vec<PriorContig<'_>> = prior_records
            .iter()
            .map(|(seq, cov)| PriorContig {
                seq: seq.as_slice(),
                prior_cov: Some(*cov),
            })
            .collect();
        let active = filter_active_reads(&bank, &graph);
        let mut raw =
            build_cdbg_with_prior_contigs_ext::<u64>(&active, &prior, k2, None, Some(50_000), None);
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
        let push_circular = |graph: &mut CdbgGraph, seq: &[u8], support: u32| -> u32 {
            let id = push_node(graph, seq);
            let node = &mut graph.nodes[id as usize];
            node.is_circular = true;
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
        // 5,000 bp plasmid must be rescued by sequence non-identity.
        let p1 = gen(0xE0A1_0001, 5_000);
        let p2 = gen(0xEAAB_4002, 5_050);
        let mut prev = CdbgGraph::new(31);
        push_circular(&mut prev, &p1, 23);
        push_circular(&mut prev, &p2, 31);
        let mut new_graph = CdbgGraph::new(k2);
        push_circular(&mut new_graph, &rotate(&p2, 1_234), 29);

        rescue_circular_replicons(&prev, &mut new_graph, k2);

        let circular = circular_seqs(&new_graph);
        assert_eq!(
            circular.len(),
            2,
            "missing 5,000 bp plasmid must be rescued; rebuilt 5,050 bp plasmid must not duplicate"
        );
        // Verify rescued p1 inherited exact (0M, support=23) symmetric loops.
        let rescued_p1 = new_graph
            .nodes
            .iter()
            .find(|n| {
                !n.is_deleted
                    && n.is_circular
                    && crate::common::circular::circular_equivalent(
                        &new_graph.get_unitig_seq(n.id),
                        &p1,
                        0.99,
                    )
            })
            .unwrap();
        assert_eq!(
            rescued_p1.edges_fwd.as_slice(),
            &[GraphEdge::with_support(
                DirUnitigId::new(rescued_p1.id, false),
                0,
                23
            )]
        );
        assert_eq!(
            rescued_p1.edges_rev.as_slice(),
            &[GraphEdge::with_support(
                DirUnitigId::new(rescued_p1.id, true),
                0,
                23
            )]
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
        // 99.17% >= 99%): the drift-tolerant equivalence keeps a single copy.
        let p = gen(0xE0A1_0003, 12_000);
        let insertion = gen(0xE0A1_0004, 100);
        let mut drifted = insertion.clone();
        drifted.extend_from_slice(&p);
        let mut prev = CdbgGraph::new(31);
        push_circular(&mut prev, &p, 19);
        let mut new_graph = CdbgGraph::new(k2);
        push_circular(&mut new_graph, &rotate(&drifted, 777), 21);

        rescue_circular_replicons(&prev, &mut new_graph, k2);

        assert_eq!(
            circular_seqs(&new_graph).len(),
            1,
            "drifted rebuild of the same plasmid must retain a single copy"
        );

        // (c) A pure rotation of the same plasmid: single copy retained.
        let mut prev = CdbgGraph::new(31);
        push_circular(&mut prev, &p, 19);
        let mut new_graph = CdbgGraph::new(k2);
        push_circular(&mut new_graph, &rotate(&p, 173), 21);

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

    #[test]
    fn test_m1c02_rev01_multik_plasmid_rescue_preserves_measured_support_and_gfa() {
        // M1C-02 (REV-01): exercise `rescue_circular_replicons` through BOTH
        // `upgrade_multik_ext` and `upgrade_multik` on a plasmid whose k1=31
        // seam support `s != 10`. Verify inherited `(0M, s)` symmetric loops,
        // zero external arcs, and pre-polish GFA round-trip expansion to both loops.
        use crate::graph::build::build_cdbg;
        use crate::polish::output::{curate_contigs, write_outputs};

        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |seed: u64, len: usize| -> Vec<u8> {
            (0..len)
                .map(|i| alphabet[(splitmix64(seed.wrapping_add(i as u64)) % 4) as usize])
                .collect()
        };

        // Branching chromosome (2-copy 50 bp repeat) so k2=63 upgrade executes.
        let l1 = gen(0xC100_0001, 350);
        let rep = gen(0xC100_5000, 50);
        let mid = gen(0xC100_A000, 350);
        let r2 = gen(0xC100_F000, 350);
        let mut chrom = Vec::new();
        chrom.extend_from_slice(&l1);
        chrom.extend_from_slice(&rep);
        chrom.extend_from_slice(&mid);
        chrom.extend_from_slice(&rep);
        chrom.extend_from_slice(&r2);

        let p1 = gen(0xC111_0001, 2_000);
        let mut p1_doubled = p1.clone();
        p1_doubled.extend_from_slice(&p1);

        let mut bank = ReadBank::new();
        for _ in 0..5 {
            for start in (0..=chrom.len() - 120).step_by(10) {
                bank.merged_reads.push_seq(&chrom[start..start + 120]);
            }
        }
        // Tile p1 with 55 bp reads (step 11 -> 5x base, repeat 3x -> seam support 15 != 10;
        // read length 55 < k2=63 so p1 cannot rebuild at k2 and must be rescued!).
        for _ in 0..3 {
            for start in (0..p1.len()).step_by(11) {
                bank.merged_reads.push_seq(&p1_doubled[start..start + 55]);
            }
        }

        let mut base = build_cdbg::<u64>(&bank, 31, Some(3));
        simplify_graph(&mut base);
        let old_p1 = base
            .nodes
            .iter()
            .find(|n| !n.is_deleted && n.is_circular)
            .expect("k1=31 graph must contain circular plasmid p1")
            .clone();
        let old_seq = base.get_unitig_seq(old_p1.id);
        let old_cov = old_p1.kmer_cov;
        assert_eq!(old_p1.edges_fwd.len(), 1);
        assert_eq!(old_p1.edges_rev.len(), 1);
        let old_support = old_p1.edges_fwd[0].support;
        assert_ne!(old_support, 10, "test must use measured seam support != 10");
        assert_eq!(old_p1.edges_fwd[0].overlap_k, 0);
        assert_eq!(old_p1.edges_rev[0].overlap_k, 0);
        assert_eq!(old_p1.edges_rev[0].support, old_support);

        for use_ext in [true, false] {
            let mut g = base.clone();
            if use_ext {
                let res = upgrade_multik_ext::<u128>(&mut g, &bank, 63, Some(50_000), None);
                assert!(res.executed, "upgrade_multik_ext must execute");
            } else {
                upgrade_multik::<u128>(&mut g, &bank, 63);
            }

            // Strengthened (M1C-02 / REV-01, Repair R1-Part A): an early
            // return in `upgrade_multik_ext` leaves `g` as the untouched
            // k1=31 clone of `base`, where the former `.find(...)` located
            // the ORIGINAL plasmid node and let every assertion below pass
            // vacuously. Verify the destination is the genuine k2=63
            // rebuild instead.
            assert_eq!(
                g.k, 63,
                "destination must be the rebuilt k2=63 graph, not the k1=31 source"
            );

            // Identify the TRANSFERRED node: `rescue_circular_replicons`
            // appends it as the last destination node, and the trailing
            // simplify pass never appends nodes, so the rescued replicon
            // must be the sole live circular node AND the final node —
            // never `old_p1` itself and never a rebuild-native circle.
            let live_circular: Vec<u32> = g
                .nodes
                .iter()
                .filter(|n| !n.is_deleted && n.is_circular)
                .map(|n| n.id)
                .collect();
            assert_eq!(
                live_circular,
                vec![(g.nodes.len() - 1) as u32],
                "the sole live circular replicon must be the final (transferred) destination node"
            );
            let rescued = g.nodes.last().expect("destination graph must be non-empty");
            assert_eq!(g.get_unitig_seq(rescued.id), old_seq);
            assert_eq!(rescued.kmer_cov.to_bits(), old_cov.to_bits());
            assert_eq!(
                rescued.edges_fwd.as_slice(),
                &[GraphEdge::with_support(
                    DirUnitigId::new(rescued.id, false),
                    0,
                    old_support
                )]
            );
            assert_eq!(
                rescued.edges_rev.as_slice(),
                &[GraphEdge::with_support(
                    DirUnitigId::new(rescued.id, true),
                    0,
                    old_support
                )]
            );

            // Pre-polish curate -> write_outputs -> independent GFA validator.
            let contigs = curate_contigs(&g, 100, 1.0);
            let dir = tempfile::tempdir().unwrap();
            write_outputs(&g, &contigs, dir.path()).unwrap();
            let gfa_bytes = std::fs::read(dir.path().join("assembly_graph.gfa")).unwrap();
            crate::polish::output::tests::validate_gfa_round_trip(&g, &contigs, &gfa_bytes)
                .unwrap();
            let gfa_text = String::from_utf8(gfa_bytes).unwrap();
            let circ_contig = contigs.iter().find(|c| c.is_circular).unwrap();
            let expected_loop = format!("L\t{}\t+\t{}\t+\t0M", circ_contig.name, circ_contig.name);
            assert_eq!(
                gfa_text.lines().filter(|&l| l == expected_loop).count(),
                1,
                "pre-polish GFA must emit exactly one 0M self-link for rescued plasmid:\n{gfa_text}"
            );
        }
    }

    #[test]
    fn test_m1c02_rev01_rescue_rejects_malformed_source_pair_without_mutating_dest() {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |seed: u64, len: usize| -> Vec<u8> {
            (0..len)
                .map(|i| alphabet[(splitmix64(seed.wrapping_add(i as u64)) % 4) as usize])
                .collect()
        };
        let p = gen(0xD001_0001, 500);

        // Case 1: legacy single forward `(k-1, 10)` loop.
        let mut prev_oneway = CdbgGraph::new(31);
        let id = push_node(&mut prev_oneway, &p);
        prev_oneway.nodes[id as usize].is_circular = true;
        prev_oneway.nodes[id as usize]
            .add_edge(false, GraphEdge::new(DirUnitigId::new(id, false), 30, 10));
        let mut dst = CdbgGraph::new(79);
        let before_nodes = dst.nodes.len();
        let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            rescue_circular_replicons(&prev_oneway, &mut dst, 79);
        }));
        assert!(
            caught.is_err(),
            "legacy one-way (k-1, 10) source pair must fail invariant"
        );
        assert_eq!(
            dst.nodes.len(),
            before_nodes,
            "destination graph must remain unmutated"
        );

        // Case 2: asymmetric support (fwd=12, rev=13).
        let mut prev_asym = CdbgGraph::new(31);
        let id = push_node(&mut prev_asym, &p);
        prev_asym.nodes[id as usize].is_circular = true;
        prev_asym.nodes[id as usize]
            .edges_fwd
            .push(GraphEdge::with_support(DirUnitigId::new(id, false), 0, 12));
        prev_asym.nodes[id as usize]
            .edges_rev
            .push(GraphEdge::with_support(DirUnitigId::new(id, true), 0, 13));
        let caught = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            rescue_circular_replicons(&prev_asym, &mut dst, 79);
        }));
        assert!(
            caught.is_err(),
            "asymmetric seam support must fail invariant"
        );
        assert_eq!(dst.nodes.len(), before_nodes);

        // Case 3 (M1C-02 / REV-01, Repair R1-Part A): two VALID symmetric
        // `(0M, s)` self-loops PLUS one extra one-way incoming arc from
        // another live node. `verified_circular_seam_support` alone accepts
        // this candidate (its own lists hold only the self-loops); the
        // external arc lives in the other node's outgoing list and would be
        // silently dropped by the transfer. The candidate must be rejected
        // as a non-isolated cycle WITHOUT mutating the destination graph.
        let mut prev_extra_in = CdbgGraph::new(31);
        let cand = push_node(&mut prev_extra_in, &p);
        prev_extra_in.nodes[cand as usize].is_circular = true;
        prev_extra_in.nodes[cand as usize]
            .edges_fwd
            .push(GraphEdge::with_support(
                DirUnitigId::new(cand, false),
                0,
                12,
            ));
        prev_extra_in.nodes[cand as usize]
            .edges_rev
            .push(GraphEdge::with_support(DirUnitigId::new(cand, true), 0, 12));
        let other = push_node(&mut prev_extra_in, &gen(0xD001_0002, 120));
        // One-way extra incoming arc `other+ -> cand+` (no reciprocal).
        prev_extra_in.nodes[other as usize]
            .edges_fwd
            .push(GraphEdge::with_support(
                DirUnitigId::new(cand, false),
                30,
                9,
            ));
        let mut dst3 = CdbgGraph::new(79);
        let before_nodes3 = dst3.nodes.len();
        let caught3 = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            rescue_circular_replicons(&prev_extra_in, &mut dst3, 79);
        }));
        assert!(
            caught3.is_err(),
            "extra one-way incoming arc from a live node must fail the isolated-cycle invariant"
        );
        assert_eq!(
            dst3.nodes.len(),
            before_nodes3,
            "destination graph must remain unmutated"
        );
    }

    #[test]
    fn test_m1c01_note01_stage4_connectivity_k79_and_k127() {
        // M1C-01 (NOTE-01): exercise reached Stage-4 upgrades at BOTH k2=79 and
        // k2=127. Under M1D-02 adaptive `min_trans_cov(k2)` (floor 2 on this
        // low-depth active bank), verify:
        //   - prior-supported lanes alone yield 0 o=k2 joins;
        //   - flanks supported separately (`a J c` and `d J b`) yield 0 o=k2 joins;
        //   - reads of length `k2 + 1` support `o = k2 - 1` but contribute 0 `k2 + 2` witnesses;
        //   - 1 complete `a J b` witness (< 2) in active bank yields 0 o=k2 joins;
        //   - 2 complete `a J b` witnesses (== 2) in active bank yield a qualifying reciprocal o=k2 join (support == 2).
        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |seed: u64, len: usize| -> Vec<u8> {
            (0..len)
                .map(|i| alphabet[(splitmix64(seed.wrapping_add(i as u64)) % 4) as usize])
                .collect()
        };

        for k2 in [79usize, 127usize] {
            let j_seq = gen(0x7900_0001 + k2 as u64, k2);
            let left_body = gen(0x7900_1001 + k2 as u64, 180);
            let right_body = gen(0x7900_2001 + k2 as u64, 180);
            let alt_left_body = gen(0x7900_3001 + k2 as u64, 180);
            let alt_right_body = gen(0x7900_4001 + k2 as u64, 180);

            // Force J to be a genuine 2-in, 2-out branching k2-mer:
            //   left_a  = left_body  + 'A' + J   (ends with 'A' + J)
            //   left_c  = alt_left   + 'C' + J   (ends with 'C' + J)
            //   right_g = J + 'G' + right_body   (starts with J + 'G')
            //   right_t = J + 'T' + alt_right    (starts with J + 'T')
            let mut left_a = left_body.clone();
            left_a.push(b'A');
            left_a.extend_from_slice(&j_seq);
            let mut left_c = alt_left_body.clone();
            left_c.push(b'C');
            left_c.extend_from_slice(&j_seq);
            let mut right_g = j_seq.clone();
            right_g.push(b'G');
            right_g.extend_from_slice(&right_body);
            let mut right_t = j_seq.clone();
            right_t.push(b'T');
            right_t.extend_from_slice(&alt_right_body);

            // Complete (k2+2)-mer witness `A + J + G` for `left_a -> right_g` (o = k2).
            let mut witness_ajg = Vec::with_capacity(k2 + 2);
            witness_ajg.push(b'A');
            witness_ajg.extend_from_slice(&j_seq);
            witness_ajg.push(b'G');
            // Separate flank reads: `A + J + T` and `C + J + G` (support `A J` and `J G` separately!).
            let mut sep_ajt = Vec::with_capacity(k2 + 2);
            sep_ajt.push(b'A');
            sep_ajt.extend_from_slice(&j_seq);
            sep_ajt.push(b'T');
            let mut sep_cjg = Vec::with_capacity(k2 + 2);
            sep_cjg.push(b'C');
            sep_cjg.extend_from_slice(&j_seq);
            sep_cjg.push(b'G');
            // Reads of length `k2 + 1`: `A + J` and `J + G`.
            let read_aj = &witness_ajg[..k2 + 1];
            let read_jg = &witness_ajg[1..k2 + 2];

            let build_k1_base = || -> CdbgGraph {
                let mut g = CdbgGraph::new(31);
                let u_la = push_node(&mut g, &left_a);
                let u_lc = push_node(&mut g, &left_c);
                let u_rg = push_node(&mut g, &right_g);
                let u_rt = push_node(&mut g, &right_t);
                // Create genuine branching in prev_graph so upgrade_multik_ext executes!
                link_fwd(&mut g, u_la, u_rg);
                link_fwd(&mut g, u_la, u_rt);
                link_fwd(&mut g, u_lc, u_rg);
                link_fwd(&mut g, u_lc, u_rt);
                g
            };

            let count_ok_edges = |g: &CdbgGraph, target_ov: u8| -> Vec<u32> {
                let mut sups = Vec::new();
                for n in &g.nodes {
                    if n.is_deleted {
                        continue;
                    }
                    for e in n.edges_fwd.iter().chain(n.edges_rev.iter()) {
                        if e.overlap_k == target_ov {
                            sups.push(e.support);
                        }
                    }
                }
                sups
            };

            let run_upgrade = |extra_reads: &[(&[u8], usize)]| -> (MultiKUpgradeResult, CdbgGraph) {
                let mut g = build_k1_base();
                let mut bank = ReadBank::new();
                // Always supply `k2 + 1` reads for `A J` and `J G` (6x) + separate flanks
                // `A J T` and `C J G`? No — only supply what each scenario requests!
                for &(seq, copies) in extra_reads {
                    for _ in 0..copies {
                        bank.merged_reads.push_seq(seq);
                    }
                }
                let mut no_simplify = SimplifyParams::legacy(false, false);
                no_simplify.max_iterations = 0;
                let res = upgrade_multik_ext::<[u64; 4]>(
                    &mut g,
                    &bank,
                    k2,
                    Some(50_000),
                    Some(&no_simplify),
                );
                assert!(
                    res.executed,
                    "k2={k2} upgrade must execute (early_stop={:?})",
                    res.early_stop_reason
                );
                (res, g)
            };

            // (a) Prior-supported lanes only + `k2 + 1` reads (`A J` and `J G` 6x each):
            //     Zero `k2 + 2` witnesses -> zero `o = k2` edges!
            let (_, g_kp1) = run_upgrade(&[(read_aj, 6), (read_jg, 6)]);
            assert!(
                count_ok_edges(&g_kp1, k2 as u8).is_empty(),
                "k2={k2}: reads of length k2+1 must contribute zero o=k2 joins"
            );

            // (b) Separate flanks (`A J T` 6x and `C J G` 6x) + `1` complete `A J G` witness:
            //     Under M1D-02 adaptive `min_trans_cov(k2)`, this low-depth active bank uses
            //     threshold 2; `A J T` and `C J G` each have 6 witnesses (connecting those pairs),
            //     while `A J G` has only 1 (< 2) -> `left_a -> right_g` o=k2 must NOT link!
            let (_, g_below) = run_upgrade(&[
                (sep_ajt.as_slice(), 6),
                (sep_cjg.as_slice(), 6),
                (witness_ajg.as_slice(), 1),
            ]);
            let edges_below = count_ok_edges(&g_below, k2 as u8);
            // Only the 2 reciprocal pairs for `A J T` (sup 6) and `C J G` (sup 6) = 4 directed edges.
            assert_eq!(
                edges_below.len(),
                4,
                "k2={k2}: 1 complete AJG witness (< adaptive threshold 2) must not qualify; got supports {edges_below:?}"
            );
            assert!(edges_below.iter().all(|&s| s == 6));

            // (c) Adding the 2nd complete `A J G` witness (exact adaptive threshold 2):
            //     Now `A J G` qualifies as an exact reciprocal `o = k2` pair with support == 2!
            let (_, g_exact) = run_upgrade(&[
                (sep_ajt.as_slice(), 6),
                (sep_cjg.as_slice(), 6),
                (witness_ajg.as_slice(), 2),
            ]);
            let edges_exact = count_ok_edges(&g_exact, k2 as u8);
            assert_eq!(
                edges_exact.len(),
                6,
                "k2={k2}: 2 complete AJG witnesses must qualify as reciprocal o=k2 pair; got {edges_exact:?}"
            );
            assert_eq!(
                edges_exact.iter().filter(|&&s| s == 2).count(),
                2,
                "k2={k2}: qualifying AJG reciprocal pair must carry exact support 2"
            );
        }
    }

    #[test]
    fn test_m1d02_k127_schedule_guard_skips_short_and_unmerged_reads() {
        // M1D-02 (FB-AUD-009.1 / M1RV-01 CS-SE01): `k=127` upgrade must skip
        // when max read length is `<= 127 bp` (cannot witness a 128-bp
        // transition) or when fewer than `12.5%` of read bases witness
        // `(k2 + 1)`-mer transitions: uniform 130 bp PE reads (`3/130 ≈ 2.3%`)
        // and sparse `>= 128 bp` tails (`< 5%` merged and `< 12.5%`
        // transition bases) skip, while unmerged PE150 reads
        // (`23/150 ≈ 15.3% >= 12.5%`, even with `< 5%` merged reads), 251 bp
        // PE libraries, and libraries with `>= 5%` merged reads `>= 128 bp`
        // are allowed.
        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |mut state: u64, len: usize| -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = splitmix64(state);
                    alphabet[(state % 4) as usize]
                })
                .collect()
        };

        let make_branching_k63 = || -> CdbgGraph {
            let mut g = CdbgGraph::new(63);
            let stem = push_node(&mut g, &gen(0x1270_0001, 200));
            let arm_a = push_node(&mut g, &gen(0x1270_0002, 200));
            let arm_b = push_node(&mut g, &gen(0x1270_0003, 200));
            link_fwd(&mut g, stem, arm_a);
            link_fwd(&mut g, stem, arm_b);
            g
        };

        // (a) 100 bp unmerged PE reads (< 127 bp): must skip with INSUFFICIENT_READ_LENGTH.
        let mut bank_100 = ReadBank::new();
        let r100 = gen(0x1270_1000, 100);
        for _ in 0..20 {
            bank_100.pe_forward.push_seq(&r100);
            bank_100.pe_reverse.push_seq(&r100);
        }
        let mut g_ext = make_branching_k63();
        let res_100 =
            upgrade_multik_ext::<[u64; 4]>(&mut g_ext, &bank_100, 127, Some(50_000), None);
        assert!(!res_100.executed);
        assert_eq!(res_100.early_stop_reason, Some("INSUFFICIENT_READ_LENGTH"));
        assert_eq!(g_ext.k, 63);

        let mut g_leg = make_branching_k63();
        let res_100_leg = upgrade_multik_legacy::<[u64; 4]>(&mut g_leg, &bank_100, 127, None);
        assert!(!res_100_leg.executed);
        assert_eq!(
            res_100_leg.early_stop_reason,
            Some("INSUFFICIENT_READ_LENGTH")
        );

        // (b) Exact 127 bp unmerged PE reads (0 transitions of length 128): must skip.
        let mut bank_127 = ReadBank::new();
        let r127 = gen(0x1270_1270, 127);
        for _ in 0..20 {
            bank_127.pe_forward.push_seq(&r127);
            bank_127.pe_reverse.push_seq(&r127);
        }
        let mut g_127 = make_branching_k63();
        let res_127 =
            upgrade_multik_ext::<[u64; 4]>(&mut g_127, &bank_127, 127, Some(50_000), None);
        assert!(!res_127.executed);
        assert_eq!(res_127.early_stop_reason, Some("INSUFFICIENT_READ_LENGTH"));

        // (c) 150 bp PE reads with ZERO merged reads from k1=63: permitted for
        //     k=127 (23/150 ≈ 15.3% >= 12.5% transition bases, merged == 0
        //     branch).
        let mut bank_150_unmerged = ReadBank::new();
        let r150 = gen(0x1270_1500, 150);
        for _ in 0..40 {
            bank_150_unmerged.pe_forward.push_seq(&r150);
            bank_150_unmerged.pe_reverse.push_seq(&r150);
        }
        assert_eq!(
            check_multik_read_length_guard(&bank_150_unmerged, 127),
            None
        );
        let mut g_150 = make_branching_k63();
        let res_150 =
            upgrade_multik_ext::<[u64; 4]>(&mut g_150, &bank_150_unmerged, 127, Some(50_000), None);
        assert!(res_150.executed);
        assert_eq!(res_150.early_stop_reason, None);
        assert_eq!(g_150.k, 127);

        let mut g_150_leg = make_branching_k63();
        let res_150_leg =
            upgrade_multik_legacy::<[u64; 4]>(&mut g_150_leg, &bank_150_unmerged, 127, None);
        assert!(res_150_leg.executed);
        assert_eq!(res_150_leg.early_stop_reason, None);
        assert_eq!(g_150_leg.k, 127);

        // (d) 251 bp unmerged PE reads (e.g. CS-PA01): allowed for k=127.
        let mut bank_251 = ReadBank::new();
        let r251 = gen(0x1270_2510, 251);
        for _ in 0..20 {
            bank_251.pe_forward.push_seq(&r251);
            bank_251.pe_reverse.push_seq(&r251);
        }
        assert_eq!(check_multik_read_length_guard(&bank_251, 127), None);

        // (e) 150 bp PE reads + >= 5% merged reads (220 bp): allowed for k=127.
        let mut bank_merged = bank_150_unmerged;
        let r220 = gen(0x1270_2200, 220);
        for _ in 0..10 {
            bank_merged.merged_reads.push_seq(&r220);
        }
        assert_eq!(check_multik_read_length_guard(&bank_merged, 127), None);

        // (f) 150 bp PE reads + < 5% merged reads (1 merged 220 bp read of 81
        //     total ≈ 1.2%): still permitted for k=127; PE150 transition bases
        //     (23/150 ≈ 15.3% >= 12.5%) carry the < 5% merged branch alone.
        let mut bank_150_lt5_merged = ReadBank::new();
        for _ in 0..40 {
            bank_150_lt5_merged.pe_forward.push_seq(&r150);
            bank_150_lt5_merged.pe_reverse.push_seq(&r150);
        }
        bank_150_lt5_merged.merged_reads.push_seq(&r220);
        assert_eq!(
            check_multik_read_length_guard(&bank_150_lt5_merged, 127),
            None
        );
        let mut g_150_lt5 = make_branching_k63();
        let res_150_lt5 = upgrade_multik_ext::<[u64; 4]>(
            &mut g_150_lt5,
            &bank_150_lt5_merged,
            127,
            Some(50_000),
            None,
        );
        assert!(res_150_lt5.executed);
        assert_eq!(res_150_lt5.early_stop_reason, None);
        assert_eq!(g_150_lt5.k, 127);

        // (g) Uniform 130 bp unmerged PE reads (3/130 ≈ 2.3% < 12.5%
        //     transition bases, merged == 0 branch): must skip with
        //     INSUFFICIENT_LONG_READS_FOR_K127.
        let mut bank_130 = ReadBank::new();
        let r130 = gen(0x1270_1300, 130);
        for _ in 0..40 {
            bank_130.pe_forward.push_seq(&r130);
            bank_130.pe_reverse.push_seq(&r130);
        }
        assert_eq!(
            check_multik_read_length_guard(&bank_130, 127),
            Some("INSUFFICIENT_LONG_READS_FOR_K127")
        );
        let mut g_130 = make_branching_k63();
        let res_130 =
            upgrade_multik_ext::<[u64; 4]>(&mut g_130, &bank_130, 127, Some(50_000), None);
        assert!(!res_130.executed);
        assert_eq!(
            res_130.early_stop_reason,
            Some("INSUFFICIENT_LONG_READS_FOR_K127")
        );
        assert_eq!(g_130.k, 63);

        let mut g_130_leg = make_branching_k63();
        let res_130_leg = upgrade_multik_legacy::<[u64; 4]>(&mut g_130_leg, &bank_130, 127, None);
        assert!(!res_130_leg.executed);
        assert_eq!(
            res_130_leg.early_stop_reason,
            Some("INSUFFICIENT_LONG_READS_FOR_K127")
        );

        // (h) Sparse 5% 150 bp tail inside a 100 bp PE library with < 5%
        //     merged reads (739/41660 ≈ 1.8% < 12.5% transition bases, < 5%
        //     merged branch): must skip with INSUFFICIENT_LONG_READS_FOR_K127.
        let mut bank_sparse_tail = ReadBank::new();
        let r100_tail = gen(0x1270_3100, 100);
        let r150_tail = gen(0x1270_3101, 150);
        for _ in 0..190 {
            bank_sparse_tail.pe_forward.push_seq(&r100_tail);
            bank_sparse_tail.pe_reverse.push_seq(&r100_tail);
        }
        for _ in 0..10 {
            bank_sparse_tail.pe_forward.push_seq(&r150_tail);
            bank_sparse_tail.pe_reverse.push_seq(&r150_tail);
        }
        for _ in 0..3 {
            bank_sparse_tail.merged_reads.push_seq(&r220);
        }
        assert_eq!(
            check_multik_read_length_guard(&bank_sparse_tail, 127),
            Some("INSUFFICIENT_LONG_READS_FOR_K127")
        );
        let mut g_sparse = make_branching_k63();
        let res_sparse = upgrade_multik_ext::<[u64; 4]>(
            &mut g_sparse,
            &bank_sparse_tail,
            127,
            Some(50_000),
            None,
        );
        assert!(!res_sparse.executed);
        assert_eq!(
            res_sparse.early_stop_reason,
            Some("INSUFFICIENT_LONG_READS_FOR_K127")
        );
        assert_eq!(g_sparse.k, 63);
    }

    #[test]
    fn test_m1d02_upgrade_multik_protects_prior_contigs_without_cov_inflation() {
        // M1D-02 (FB-AUD-009.1): upgrading a branching k1=31 graph with long
        // (>= 2000 bp) flanking unitigs whose interior reads are skipped by
        // `filter_active_reads` must preserve the resolved contig via the clean
        // `is_prior_contig` flag and keep read-derived `kmer_cov` realistic
        // (zero `+100` / `+50` inflation).
        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |mut state: u64, len: usize| -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = splitmix64(state);
                    alphabet[(state % 4) as usize]
                })
                .collect()
        };

        let l1 = gen(0x9001_0001, 2_500);
        let rep = gen(0x9001_0002, 50);
        let mid = gen(0x9001_0003, 600);
        let r2 = gen(0x9001_0004, 2_500);

        let mut chrom = Vec::with_capacity(l1.len() + rep.len() + mid.len() + rep.len() + r2.len());
        chrom.extend_from_slice(&l1);
        chrom.extend_from_slice(&rep);
        chrom.extend_from_slice(&mid);
        chrom.extend_from_slice(&rep);
        chrom.extend_from_slice(&r2);

        // Tile 150 bp reads at step 15 (2 passes -> ~20x base depth).
        let mut bank = ReadBank::new();
        for _ in 0..2 {
            for start in (0..=chrom.len() - 150).step_by(15) {
                bank.merged_reads.push_seq(&chrom[start..start + 150]);
            }
            bank.merged_reads.push_seq(&chrom[chrom.len() - 150..]);
        }

        let mut graph = build_cdbg::<u64>(&bank, 31, None);
        simplify_graph(&mut graph);
        assert!(
            graph.nodes.iter().any(|n| !n.is_deleted
                && !n.is_circular
                && (n.edges_fwd.len() > 1 || n.edges_rev.len() > 1)),
            "k1=31 graph must branch across the 2-copy 50 bp repeat"
        );

        let res = upgrade_multik_ext::<u128>(&mut graph, &bank, 63, Some(50_000), None);
        assert!(
            res.executed,
            "k2=63 upgrade must execute (early_stop={:?})",
            res.early_stop_reason
        );

        let resolved = graph
            .nodes
            .iter()
            .find(|n| !n.is_deleted && !n.is_circular && n.seq_len >= 5_500)
            .expect("k2=63 upgrade must resolve the ~5.7 kb chromosome into one contig");
        assert!(
            resolved.is_prior_contig,
            "resolved contig spanning prior-stage unitigs must set is_prior_contig=true"
        );
        assert!(
            (8.0..=30.0).contains(&resolved.kmer_cov),
            "multi-k upgraded contig must preserve realistic ~12-16x kmer_cov without +100 inflation (got {:.2})",
            resolved.kmer_cov
        );
    }

    #[test]
    fn test_m1d02_upgrade_multik_caps_k2_min_trans_cov_to_prev_graph() {
        // M1D-02 (FB-AUD-009.1): `k2 > k1` transitions have depth `<= k1`, so
        // `upgrade_multik_ext` and `upgrade_multik_legacy` must cap `k2`'s
        // `min_trans_cov` to `<= prev_graph.min_trans_cov()`.
        assert_eq!(cap_multik_min_trans_cov(5, Some(2)), 2);
        assert_eq!(cap_multik_min_trans_cov(5, Some(4)), 4);
        assert_eq!(cap_multik_min_trans_cov(2, Some(5)), 2);
        assert_eq!(cap_multik_min_trans_cov(4, None), 4);
        assert_eq!(cap_multik_min_trans_cov(4, Some(0)), 4);

        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |mut state: u64, len: usize| -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = splitmix64(state);
                    alphabet[(state % 4) as usize]
                })
                .collect()
        };

        let l1 = gen(0x9002_0001, 2_500);
        let rep = gen(0x9002_0002, 50);
        let mid = gen(0x9002_0003, 600);
        let r2 = gen(0x9002_0004, 2_500);
        let mut chrom = Vec::with_capacity(l1.len() + rep.len() + mid.len() + rep.len() + r2.len());
        chrom.extend_from_slice(&l1);
        chrom.extend_from_slice(&rep);
        chrom.extend_from_slice(&mid);
        chrom.extend_from_slice(&rep);
        chrom.extend_from_slice(&r2);

        // Low-depth k1=31 bank (~20x -> min_trans_cov = 2).
        let mut bank_k1 = ReadBank::new();
        for _ in 0..2 {
            for start in (0..=chrom.len() - 150).step_by(15) {
                bank_k1.merged_reads.push_seq(&chrom[start..start + 150]);
            }
            bank_k1.merged_reads.push_seq(&chrom[chrom.len() - 150..]);
        }

        let mut base_graph = build_cdbg::<u64>(&bank_k1, 31, None);
        simplify_graph(&mut base_graph);
        assert_eq!(
            base_graph.min_trans_cov(),
            Some(2),
            "k1=31 low-depth graph must record min_trans_cov = 2"
        );

        // Construct a k2=63 bank whose raw adaptive estimator returns >= 3
        // (simulating a pathological high-copy plasmid dominating k2=63 reads)
        // while keeping the low-depth chromosome reads in `bank_k2`.
        let mut bank_k2 = bank_k1.clone();
        let plasmid = gen(0x9002_9999, 8_000);
        let read_len = 150usize;
        let mut rng = 0xCAFE_BEEFu64;
        let n_plasmid_reads = (plasmid.len() * 240) / read_len;
        let mut read = Vec::with_capacity(read_len);
        for i in 0..n_plasmid_reads {
            rng = splitmix64(rng.wrapping_add(i as u64).wrapping_add(1));
            let start = (rng as usize) % plasmid.len();
            read.clear();
            for j in 0..read_len {
                let base = plasmid[(start + j) % plasmid.len()];
                if splitmix64(rng ^ ((j as u64).wrapping_mul(0x9E37_79B9))) % 200 == 0 {
                    let idx = match base {
                        b'A' => 0usize,
                        b'C' => 1,
                        b'G' => 2,
                        _ => 3,
                    };
                    let alt = 1 + (splitmix64(rng.wrapping_add(j as u64 * 31)) % 3) as usize;
                    read.push(alphabet[(idx + alt) % 4]);
                } else {
                    read.push(base);
                }
            }
            bank_k2.merged_reads.push_seq(&read);
        }

        let raw_k2_est = estimate_adaptive_min_trans_cov::<u128>(&bank_k2, 63);
        assert!(
            raw_k2_est.min_trans_cov > 2,
            "test precondition: raw k2=63 estimate must exceed prev_graph min_trans_cov=2 (got {:?})",
            raw_k2_est
        );

        let mut g_ext = base_graph.clone();
        let res_ext = upgrade_multik_ext::<u128>(&mut g_ext, &bank_k2, 63, Some(50_000), None);
        assert!(res_ext.executed, "upgrade_multik_ext must execute");
        assert_eq!(
            g_ext.min_trans_cov(),
            Some(2),
            "upgrade_multik_ext must cap k2 min_trans_cov to prev_graph's 2"
        );
        assert!(
            g_ext
                .nodes
                .iter()
                .any(|n| !n.is_deleted && !n.is_circular && n.seq_len >= 5_500),
            "capped k2=63 upgrade must preserve and resolve the ~5.7 kb chromosome"
        );

        let mut g_leg = base_graph;
        let res_leg = upgrade_multik_legacy::<u128>(&mut g_leg, &bank_k2, 63, None);
        assert!(res_leg.executed, "upgrade_multik_legacy must execute");
        assert_eq!(
            g_leg.min_trans_cov(),
            Some(2),
            "upgrade_multik_legacy must cap k2 min_trans_cov to prev_graph's 2"
        );
    }

    #[test]
    fn test_m1r03_select_effective_min_trans_cov_k63_returns_capped() {
        // M1R-03: below k2 = 127 the selection is EXACTLY the legacy cap —
        // the floor must never raise a k2 threshold on ordinary stages.
        let raw = 2u16;
        assert_eq!(select_effective_multik_min_trans_cov(63, raw, None), 2);
        assert_eq!(select_effective_multik_min_trans_cov(63, raw, Some(0)), 2);
        assert_eq!(select_effective_multik_min_trans_cov(63, raw, Some(2)), 2);
        assert_eq!(select_effective_multik_min_trans_cov(63, raw, Some(3)), 2);
        assert_eq!(select_effective_multik_min_trans_cov(63, raw, Some(4)), 2);
        assert_eq!(select_effective_multik_min_trans_cov(63, raw, Some(5)), 2);

        // For every raw/prev combination (including raw above prev) the
        // selector equals the raw cap, at k2 = 63 and at the k2 = 126
        // boundary just below the 127 floor.
        for raw in [1u16, 2, 3, 4, 5, 8] {
            for prev in [
                None,
                Some(0u16),
                Some(2),
                Some(3),
                Some(4),
                Some(5),
                Some(9),
            ] {
                for k2 in [63usize, 126] {
                    assert_eq!(
                        select_effective_multik_min_trans_cov(k2, raw, prev),
                        cap_multik_min_trans_cov(raw, prev),
                        "k2={k2} raw={raw} prev={prev:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn test_m1r03_select_effective_min_trans_cov_k127_floors_at_prev_min_4() {
        // M1R-03: at k2 >= 127 the (L - k + 1) depth collapse on PE150 drags
        // the raw adaptive estimate to 2, so a positive prev threshold floors
        // the effective threshold at prev.min(4): 2 for None/Some(0)/Some(2),
        // 3 for Some(3), 4 for Some(4)/Some(5).
        let raw = 2u16;
        assert_eq!(select_effective_multik_min_trans_cov(127, raw, None), 2);
        assert_eq!(select_effective_multik_min_trans_cov(127, raw, Some(0)), 2);
        assert_eq!(select_effective_multik_min_trans_cov(127, raw, Some(2)), 2);
        assert_eq!(select_effective_multik_min_trans_cov(127, raw, Some(3)), 3);
        assert_eq!(select_effective_multik_min_trans_cov(127, raw, Some(4)), 4);
        assert_eq!(select_effective_multik_min_trans_cov(127, raw, Some(5)), 4);

        // The floor saturates at 4 even for very high prev thresholds, lifts
        // raw estimates below 4 up to the floor, and never overrides a capped
        // value that already exceeds the floor.
        assert_eq!(select_effective_multik_min_trans_cov(127, 2, Some(9)), 4);
        assert_eq!(select_effective_multik_min_trans_cov(127, 2, Some(10)), 4);
        assert_eq!(select_effective_multik_min_trans_cov(127, 1, Some(5)), 4);
        assert_eq!(select_effective_multik_min_trans_cov(127, 5, Some(9)), 5);
        assert_eq!(select_effective_multik_min_trans_cov(127, 5, Some(4)), 4);
    }
}
