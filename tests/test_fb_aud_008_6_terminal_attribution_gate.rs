//! FB-AUD-008.6 (Case A terminal attribution) isolated fixtures (M1-D1).
//!
//! D1 root cause (`CS-SA01 contig_77`, 14,139 bp chimera): Stage 4b clipped
//! the true `R -> R1` exit, leaving `L1, L2 -> R -> R2` (a 2-in, 1-out trap),
//! and Stage 5's Case A zero-valid-successor arm appended the terminal
//! suffix `R2` with **zero paired-end validation** from the anchored walk's
//! own locus, committing `L1+ -> R+ -> R2+` even though only `L2 -> R2`
//! molecules exist.
//!
//! Fixtures (RED pre-fix -> GREEN post-fix, plus a matched positive):
//! 1. Negative: separate `L1, L2 -> R -> R2` with `L2 -> R2` support only.
//!    The anchored `L1` walk must stop before the first unsupported join
//!    (the entry into the shared tract), retain its attributable prefix
//!    (the anchor stays un-consumed), and protect the withheld nodes from
//!    cleanup. Evidence keyed at the other incoming locus counts zero.
//!    `L2` is a short (< 500 bp) root, so its lineage is unresolved —
//!    exercising the contract's "convergence of distinct or unresolved
//!    lineages" — and no other seed consumes the withheld nodes, keeping
//!    the protection outcome directly observable.
//! 2. Matched positive: identical topology plus qualifying in-window
//!    support from the tested anchor (`L1 -> R2`). The bridge is admitted
//!    and the composite commits, proving the gate is not over-restrictive.
//! 3. Compacted negative: Stage 4b compaction may merge `R+ -> R2+` into a
//!    single `2-in, 0-out` node. The anchored walk must not blindly append
//!    the compacted convergence-terminal without anchor-keyed support.

use fastbact::common::bitseq::reverse_complement_ascii;
use fastbact::common::sketch::splitmix64;
use fastbact::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge, UnitigNode};
use fastbact::resolve::exspander::{resolve_repeats_exspander_with_stats, ExspanderParams};
use fastbact::resolve::mapper::{InsertSizeDist, PairLinkMatrix, ReadPairEvidence};

const K: usize = 31;
const OV: usize = 30;

fn dna(seed: u64, len: usize) -> Vec<u8> {
    (0..len)
        .map(|i| {
            let mixed = seed
                .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                .wrapping_add((i as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9));
            b"ACGT"[(splitmix64(mixed) % 4) as usize]
        })
        .collect()
}

fn junction(seed: u64) -> Vec<u8> {
    let seq = dna(seed, OV);
    assert_ne!(seq, reverse_complement_ascii(&seq));
    seq
}

fn span_node(left: &[u8], fill_seed: u64, total_len: usize, right: &[u8]) -> Vec<u8> {
    let mut seq = left.to_vec();
    seq.extend(dna(fill_seed, total_len - left.len() - right.len()));
    seq.extend_from_slice(right);
    assert_eq!(seq.len(), total_len);
    seq
}

fn add_node(graph: &mut CdbgGraph, seq: &[u8]) -> DirUnitigId {
    let id = graph.nodes.len() as u32;
    let seq_id = graph.arena.push_seq(seq);
    graph
        .nodes
        .push(UnitigNode::new(id, seq_id, seq.len() as u32, 25.0));
    DirUnitigId::new(id, false)
}

fn add_edge(graph: &mut CdbgGraph, from: DirUnitigId, to: DirUnitigId) {
    graph.nodes[from.id() as usize].add_edge(from.is_rc(), GraphEdge::new(to, OV as u8, 10));
    graph.nodes[to.id() as usize]
        .add_edge(to.twin().is_rc(), GraphEdge::new(from.twin(), OV as u8, 10));
}

fn add_pairs(
    matrix: &mut PairLinkMatrix,
    from: DirUnitigId,
    to: DirUnitigId,
    pair_ids: std::ops::Range<u32>,
    dist_u1_exit: u32,
    dist_u2_entry: u32,
) {
    for pair_id in pair_ids {
        matrix.add_evidence(
            from,
            to,
            ReadPairEvidence {
                pair_id,
                dist_u1_exit,
                dist_u2_entry,
                r1_len: 150,
                r2_len: 150,
            },
        );
    }
}

fn splice(seqs: &[&[u8]]) -> Vec<u8> {
    let mut out = seqs[0].to_vec();
    for s in &seqs[1..] {
        assert_eq!(&out[out.len() - OV..], &s[..OV]);
        out.extend_from_slice(&s[OV..]);
    }
    out
}

fn has_active_seq(graph: &CdbgGraph, target: &[u8]) -> bool {
    let rc_target = reverse_complement_ascii(target);
    graph.nodes.iter().filter(|n| !n.is_deleted).any(|n| {
        let s = graph.get_unitig_seq(n.id);
        s == target || s == rc_target
    })
}

/// Shared 2-in / 1-out convergence graph: `L1, L2 -> R -> R2` (k = 31, OV = 30).
///
/// `R+` has two incoming lineages: `L1` (1000 bp, established single-context
/// root) and `L2` (300 bp, unresolved short root), so `R` is a convergence of
/// distinct-or-unresolved lineages and `R2` (600 bp) is the long terminal
/// suffix beyond the shared tract.
fn build_two_in_one_out(
    j_r: &[u8],
    j_x: &[u8],
) -> (
    CdbgGraph,
    DirUnitigId,
    DirUnitigId,
    DirUnitigId,
    DirUnitigId,
    Vec<u8>,
    Vec<u8>,
    Vec<u8>,
) {
    let l1_seq = span_node(&[], 0x8810, 1000, j_r);
    let l2_seq = span_node(&[], 0x8811, 300, j_r);
    let r_seq = span_node(j_r, 0x8812, 300, j_x);
    let r2_seq = span_node(j_x, 0x8813, 600, &[]);

    let mut graph = CdbgGraph::new(K);
    let l1 = add_node(&mut graph, &l1_seq);
    let l2 = add_node(&mut graph, &l2_seq);
    let r = add_node(&mut graph, &r_seq);
    let r2 = add_node(&mut graph, &r2_seq);
    for (u, v) in [(l1, r), (l2, r), (r, r2)] {
        add_edge(&mut graph, u, v);
    }
    (graph, l1, l2, r, r2, l1_seq, r_seq, r2_seq)
}

/// D1 fixture 1 (RED pre-fix -> GREEN post-fix): `L2 -> R2` support only.
///
/// Pre-fix the anchored `L1+` walk blindly appends `R+` then the terminal
/// `R2+` and commits the 1,840 bp chimera `L1 -> R -> R2`. Post-fix the
/// bridge from the tested anchor `L1+` to the flank `R2+` (overlap-adjusted
/// separation: anchor_gap 300 - 30 = 270, minus the `R -> R2` overlap 30 =
/// 240) has zero attributable in-window pair IDs — the `L2 -> R2` rows are
/// keyed at another incoming locus and count zero — so the walk stops
/// before the first unsupported join.
#[test]
fn fb_aud_008_6_terminal_bridge_negative_withholds_unsupported_join() {
    let j_r = junction(0x8801);
    let j_x = junction(0x8802);

    let (mut graph, l1, l2, r, r2, l1_seq, r_seq, r2_seq) = build_two_in_one_out(&j_r, &j_x);

    // Only the other incoming locus bridges the shared tract into the flank.
    let mut matrix = PairLinkMatrix::new();
    add_pairs(&mut matrix, l2, r2, 500..510, 150, 100);

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &matrix,
        &InsertSizeDist::default(),
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let chimera = splice(&[&l1_seq, &r_seq, &r2_seq]);
    assert_eq!(chimera.len(), 1840);

    // Stops before the first unsupported join: no chimera, no composite node.
    assert!(
        !has_active_seq(&graph, &chimera),
        "L1 -> R -> R2 chimeric composite must not be committed"
    );
    assert_eq!(graph.nodes.len(), 4, "no composite node may be created");

    // Retains the attributable prefix: the anchored locus stays un-consumed.
    assert!(
        !graph.nodes[l1.id() as usize].is_deleted,
        "attributable prefix (anchor L1) must be retained"
    );

    // Protects the withheld nodes from cleanup.
    assert!(!graph.nodes[r.id() as usize].is_deleted, "R must survive");
    assert!(!graph.nodes[r2.id() as usize].is_deleted, "R2 must survive");
    assert!(
        !graph.nodes[l2.id() as usize].is_deleted,
        "the other incoming locus must survive"
    );

    // A clean withhold, not a validation rejection.
    assert_eq!(stats.rejected_invalid_joins, 0);
    assert_eq!(
        stats.valid_k_joins + stats.valid_k_minus_1_joins + stats.valid_other_joins,
        0
    );
}

/// D1 fixture 2 (matched positive): qualifying support from the tested anchor.
///
/// Same topology as fixture 1 plus 10 in-window `L1 -> R2` rows (span =
/// 200 + 240 + 100 = 540 in [250, 700]). The bridge from the eligible
/// directed anchor `L1+` to the flank `R2+` carries >= min_support distinct
/// pair IDs, so the crossing is attributable and commits exactly once.
#[test]
fn fb_aud_008_6_terminal_bridge_positive_with_anchor_support_commits() {
    let j_r = junction(0x8801);
    let j_x = junction(0x8802);

    let (mut graph, l1, l2, r, r2, l1_seq, r_seq, r2_seq) = build_two_in_one_out(&j_r, &j_x);

    let mut matrix = PairLinkMatrix::new();
    // Rows from the other incoming locus: must count zero for the L1 bridge.
    add_pairs(&mut matrix, l2, r2, 500..510, 150, 100);
    // Qualifying rows from the tested anchor: 10 distinct pair IDs, in-window.
    add_pairs(&mut matrix, l1, r2, 600..610, 200, 100);

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &matrix,
        &InsertSizeDist::default(),
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let expected = splice(&[&l1_seq, &r_seq, &r2_seq]);
    assert_eq!(expected.len(), 1840);
    assert!(has_active_seq(&graph, &expected));
    assert_eq!(graph.nodes.len(), 5);
    assert_eq!(stats.rejected_invalid_joins, 0);
    assert_eq!(stats.valid_k_minus_1_joins, 2);
    assert!(graph.nodes[l1.id() as usize].is_deleted);
    assert!(graph.nodes[r.id() as usize].is_deleted);
    assert!(graph.nodes[r2.id() as usize].is_deleted);
    // The rival unresolved locus is a protected neighbor and survives cleanup.
    assert!(
        !graph.nodes[l2.id() as usize].is_deleted,
        "L2 must survive as a protected neighbor"
    );
}

/// D1 fixture 3 (RED pre-fix -> GREEN post-fix): compacted 2-in, 0-out node.
///
/// Stage 4b compaction may merge `R+ -> R2+` into one 900 bp `RR2` node with
/// two incoming lineages and no outgoing edge. The anchored `L1+` walk hits
/// the zero-valid-successor arm directly on the compacted node; without the
/// bridge gate it appends the whole convergence-terminal blindly and commits
/// the same chimera.
#[test]
fn fb_aud_008_6_compacted_two_in_zero_out_negative_withholds() {
    let j_r = junction(0x8901);

    let l1_seq = span_node(&[], 0x8910, 1000, &j_r);
    let l2_seq = span_node(&[], 0x8911, 300, &j_r);
    let rr2_seq = span_node(&j_r, 0x8912, 900, &[]);

    let mut graph = CdbgGraph::new(K);
    let l1 = add_node(&mut graph, &l1_seq);
    let l2 = add_node(&mut graph, &l2_seq);
    let rr2 = add_node(&mut graph, &rr2_seq);
    for (u, v) in [(l1, rr2), (l2, rr2)] {
        add_edge(&mut graph, u, v);
    }

    // Only the other incoming locus has support into the compacted node.
    let mut matrix = PairLinkMatrix::new();
    add_pairs(&mut matrix, l2, rr2, 500..510, 150, 350);

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &matrix,
        &InsertSizeDist::default(),
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let chimera = splice(&[&l1_seq, &rr2_seq]);
    assert_eq!(chimera.len(), 1870);

    assert!(
        !has_active_seq(&graph, &chimera),
        "compacted L1 -> RR2 chimeric composite must not be committed"
    );
    assert_eq!(graph.nodes.len(), 3, "no composite node may be created");
    assert!(
        !graph.nodes[l1.id() as usize].is_deleted,
        "attributable prefix (anchor L1) must be retained"
    );
    assert!(
        !graph.nodes[rr2.id() as usize].is_deleted,
        "the withheld compacted node must be protected from cleanup"
    );
    assert!(
        !graph.nodes[l2.id() as usize].is_deleted,
        "the other incoming locus must survive"
    );
    assert_eq!(stats.rejected_invalid_joins, 0);
    assert_eq!(stats.withheld_terminal_bridge, 1);
    assert_eq!(
        stats.valid_k_joins + stats.valid_k_minus_1_joins + stats.valid_other_joins,
        0
    );
}

/// Codex AMEND_REQUIRED regression A (RED for the rival-matrix-row guard):
/// weak anchor-only evidence.
///
/// Same `L1, L2 -> R -> R2` topology as fixture 1, but the only bridge rows
/// are ONE in-window `L1 -> R2` pair (anchor-keyed) and ZERO rival
/// `L2 -> R2` rows. The pre-amendment gate required a rival matrix row keyed
/// at another incoming locus to reach the terminal, so with no rival rows it
/// let the anchored walk complete the crossing on 1 (< min_support = 5)
/// anchor-only pair IDs and commit the 1,840 bp chimera. The amended gate
/// enforces `min_support` unconditionally at the genuine convergence
/// (reciprocally valid `L2 -> R` edge) and withholds.
#[test]
fn fb_aud_008_6_weak_anchor_only_bridge_negative_withholds() {
    let j_r = junction(0x8801);
    let j_x = junction(0x8802);

    let (mut graph, l1, l2, r, r2, l1_seq, r_seq, r2_seq) = build_two_in_one_out(&j_r, &j_x);

    // Only one anchor-keyed bridge row, and no rival L2 -> R2 rows at all.
    let mut matrix = PairLinkMatrix::new();
    add_pairs(&mut matrix, l1, r2, 700..701, 200, 100);

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &matrix,
        &InsertSizeDist::default(),
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let chimera = splice(&[&l1_seq, &r_seq, &r2_seq]);
    assert_eq!(chimera.len(), 1840);

    assert!(
        !has_active_seq(&graph, &chimera),
        "1 anchor-only pair (< min_support) must not complete the terminal bridge"
    );
    assert_eq!(graph.nodes.len(), 4, "no composite node may be created");
    assert!(
        !graph.nodes[l1.id() as usize].is_deleted,
        "attributable prefix (anchor L1) must be retained"
    );
    assert!(!graph.nodes[r.id() as usize].is_deleted, "R must survive");
    assert!(!graph.nodes[r2.id() as usize].is_deleted, "R2 must survive");
    assert!(
        !graph.nodes[l2.id() as usize].is_deleted,
        "the other incoming locus must survive"
    );

    // A clean 008.6 withhold, not a validation rejection.
    assert_eq!(stats.rejected_invalid_joins, 0);
    assert_eq!(stats.withheld_terminal_bridge, 1);
    assert_eq!(
        stats.valid_k_joins + stats.valid_k_minus_1_joins + stats.valid_other_joins,
        0
    );
}

/// Codex AMEND_REQUIRED regression B (RED without the destination-coordinate
/// check): compacted repeat-only evidence.
///
/// `L1 -> RR2` (2-in, 0-out compacted, the fixture-3 shape) where the
/// `L1 -> RR2` rows are in-window and anchored at the tested locus — enough
/// to pass `min_support` — but their mates land wholly INSIDE the shared
/// prefix of `RR2` (none reach the distinguishing flank beyond the shared
/// tract). The compacted convergence-terminal is itself the shared tract, so
/// mates landing inside it confirm only the shared prefix, not the crossing,
/// and the gate must withhold even though the anchor-keyed row count alone
/// would satisfy `min_support`.
#[test]
fn fb_aud_008_6_compacted_repeat_only_evidence_negative_withholds() {
    let j_r = junction(0x8901);

    let l1_seq = span_node(&[], 0x8910, 1000, &j_r);
    let l2_seq = span_node(&[], 0x8911, 300, &j_r);
    let rr2_seq = span_node(&j_r, 0x8912, 900, &[]);

    let mut graph = CdbgGraph::new(K);
    let l1 = add_node(&mut graph, &l1_seq);
    let l2 = add_node(&mut graph, &l2_seq);
    let rr2 = add_node(&mut graph, &rr2_seq);
    for (u, v) in [(l1, rr2), (l2, rr2)] {
        add_edge(&mut graph, u, v);
    }

    let mut matrix = PairLinkMatrix::new();
    // Rival locus rows reach deep into the compacted node.
    add_pairs(&mut matrix, l2, rr2, 500..510, 150, 350);
    // Anchor-keyed rows, in-window (span = 200 + 0 - 30 + 100 = 270 in
    // [250, 700]) and ten distinct pair IDs, but the mates land wholly
    // inside the shared prefix of RR2 (3' end 100 bp in, far short of the
    // flank beyond the shared tract).
    add_pairs(&mut matrix, l1, rr2, 900..910, 200, 100);

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &matrix,
        &InsertSizeDist::default(),
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let chimera = splice(&[&l1_seq, &rr2_seq]);
    assert_eq!(chimera.len(), 1870);

    assert!(
        !has_active_seq(&graph, &chimera),
        "mates wholly inside the shared prefix of the compacted node must not \
         count as terminal-bridge support"
    );
    assert_eq!(graph.nodes.len(), 3, "no composite node may be created");
    assert!(
        !graph.nodes[l1.id() as usize].is_deleted,
        "attributable prefix (anchor L1) must be retained"
    );
    assert!(
        !graph.nodes[rr2.id() as usize].is_deleted,
        "the withheld compacted node must be protected from cleanup"
    );
    assert!(
        !graph.nodes[l2.id() as usize].is_deleted,
        "the other incoming locus must survive"
    );

    // A clean 008.6 withhold, not a validation rejection.
    assert_eq!(stats.rejected_invalid_joins, 0);
    assert_eq!(stats.withheld_terminal_bridge, 1);
    assert_eq!(
        stats.valid_k_joins + stats.valid_k_minus_1_joins + stats.valid_other_joins,
        0
    );
}

/// Codex gpt-6.2-sol review regression (task-119, RED pre-fix -> GREEN
/// post-fix): double convergence with a compacted terminal.
///
/// Walk `L1 -> R -> RR2` where BOTH the intermediate node `R` (rival
/// `R_rival -> R`) and the compacted terminal `RR2` (rival `L2 -> RR2`)
/// carry reciprocally valid rival incoming edges, and the anchor-keyed
/// `L1 -> RR2` rows are in-window with >= min_support distinct pair IDs —
/// but their mates land wholly INSIDE `RR2`'s shared tract (the whole 900 bp
/// compacted node). Pre-fix the gate stopped its convergence scan at the
/// first genuine convergence (the intermediate `R`, which fixes the
/// rollback point) and skipped the terminal's own rival check, setting the
/// flank's shared-tract portion to zero; the repeat-prefix-only rows then
/// passed as distinguishing flank support, the bridge cleared
/// `min_support`, and the walk crossed the double convergence and committed
/// the 2,140 bp chimera. Post-fix the terminal's convergence is determined
/// independently of the rollback point: the compacted terminal itself is
/// the shared tract, the destination-coordinate check drops every
/// anchor-keyed row (none reaches a flank beyond the shared tract), the
/// bridge falls below `min_support`, and the walk withholds — rolling back
/// before `R` and retaining `L1`.
#[test]
fn fb_aud_008_6_double_convergence_compacted_terminal_negative_withholds() {
    let j_r = junction(0x8A01);
    let j_x = junction(0x8A02);

    let l1_seq = span_node(&[], 0x8A10, 1000, &j_r);
    let r_rival_seq = span_node(&[], 0x8A11, 300, &j_r);
    let r_seq = span_node(&j_r, 0x8A12, 300, &j_x);
    let l2_seq = span_node(&[], 0x8A13, 300, &j_x);
    let rr2_seq = span_node(&j_x, 0x8A14, 900, &[]);

    let mut graph = CdbgGraph::new(K);
    let l1 = add_node(&mut graph, &l1_seq);
    let r_rival = add_node(&mut graph, &r_rival_seq);
    let r = add_node(&mut graph, &r_seq);
    let l2 = add_node(&mut graph, &l2_seq);
    let rr2 = add_node(&mut graph, &rr2_seq);
    for (u, v) in [(l1, r), (r_rival, r), (r, rr2), (l2, rr2)] {
        add_edge(&mut graph, u, v);
    }

    let mut matrix = PairLinkMatrix::new();
    // Rival locus rows reach deep into the compacted terminal.
    add_pairs(&mut matrix, l2, rr2, 500..510, 150, 350);
    // Anchor-keyed rows: ten distinct pair IDs (>= min_support), in-window
    // (span = 200 + 240 + 100 = 540 in [250, 700]) — but the mates land
    // wholly inside RR2's shared tract (3' end 100 bp into the 900 bp
    // compacted node, far short of any distinguishing flank), so they
    // confirm only the shared prefix and must count zero.
    add_pairs(&mut matrix, l1, rr2, 900..910, 200, 100);

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &matrix,
        &InsertSizeDist::default(),
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let chimera = splice(&[&l1_seq, &r_seq, &rr2_seq]);
    assert_eq!(chimera.len(), 2140);

    assert!(
        !has_active_seq(&graph, &chimera),
        "a double convergence whose only anchor-keyed rows land wholly inside \
         the compacted terminal's shared tract must not be committed"
    );
    assert_eq!(graph.nodes.len(), 5, "no composite node may be created");
    // Rollback before R: the anchored locus stays un-consumed.
    assert!(
        !graph.nodes[l1.id() as usize].is_deleted,
        "attributable prefix (anchor L1) must be retained"
    );
    // The withheld nodes are protected from cleanup.
    assert!(!graph.nodes[r.id() as usize].is_deleted, "R must survive");
    assert!(
        !graph.nodes[rr2.id() as usize].is_deleted,
        "the withheld compacted terminal must be protected from cleanup"
    );
    assert!(
        !graph.nodes[l2.id() as usize].is_deleted,
        "the terminal's rival locus must survive"
    );
    assert!(
        !graph.nodes[r_rival.id() as usize].is_deleted,
        "the intermediate rival locus must survive"
    );

    // A clean 008.6 withhold, not a validation rejection.
    assert_eq!(stats.rejected_invalid_joins, 0);
    assert_eq!(stats.withheld_terminal_bridge, 1);
    assert_eq!(
        stats.valid_k_joins + stats.valid_k_minus_1_joins + stats.valid_other_joins,
        0
    );
}
