//! FB-AUD-008.5 (Case A terminal reuse) isolated fixtures (M1-D2).
//!
//! Primary witness (RED pre-fix, GREEN post-fix): a shared `>= 500 bp`
//! Case A dead-end `T` reached by both `fwd_ext(S+)` and `bwd_ext(S-)` of
//! one seed duplicates `T` in the pre-fix terminal append arm, so
//! `validate_and_splice_path` rejects the whole candidate instead of
//! committing the valid prefix `B1- -> S+ -> A1+ -> T+`.
//!
//! Controls:
//! - 1A (GREEN pre- & post-fix): `< 500 bp` opposite-strand revisits stay
//!   permitted — the guard must not over-restrict short nodes.
//! - 1B (RED pre-fix, GREEN post-fix): short `R` revisited on both strands
//!   while the `>= 500 bp` terminal `E` is deduplicated — a naive guard
//!   without the `seq_len >= 500` condition would also break 1A.
//! - 2 (GREEN pre- & post-fix): ordinary single-visit `>= 500 bp` terminal
//!   appends on both ends of a linear walk stay permitted.
//!
//! Graphs, sequences, edges, pair weights, and expected composite lengths
//! are taken verbatim from
//! `M1_D2_CASE_A_FIXTURE.md` (§2–§4).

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

/// Primary FB-AUD-008.5 witness (RED pre-fix -> GREEN post-fix).
#[test]
fn fb_aud_008_5_shared_long_terminal_preserves_valid_prefix() {
    let j_f = junction(0x8501);
    let j_b = junction(0x8502);
    let j_t = junction(0x8503);

    let s_seq = span_node(&reverse_complement_ascii(&j_b), 0x8510, 1000, &j_f);
    let a1_seq = span_node(&j_f, 0x8511, 250, &j_t);
    let a2_seq = span_node(&j_f, 0x8512, 250, &j_t);
    let b1_seq = span_node(&j_b, 0x8513, 250, &j_t);
    let b2_seq = span_node(&j_b, 0x8514, 250, &j_t);
    let t_seq = span_node(&j_t, 0x8515, 600, &[]);

    let mut graph = CdbgGraph::new(K);
    let s = add_node(&mut graph, &s_seq); // id = 0 (1000 bp)
    let a1 = add_node(&mut graph, &a1_seq); // id = 1 (250 bp)
    let a2 = add_node(&mut graph, &a2_seq); // id = 2 (250 bp)
    let b1 = add_node(&mut graph, &b1_seq); // id = 3 (250 bp)
    let b2 = add_node(&mut graph, &b2_seq); // id = 4 (250 bp)
    let t = add_node(&mut graph, &t_seq); // id = 5 (600 bp >= 500 bp)

    for (u, v) in [
        (s, a1),
        (s, a2),
        (a1, t),
        (a2, t),
        (s.twin(), b1),
        (s.twin(), b2),
        (b1, t),
        (b2, t),
    ] {
        add_edge(&mut graph, u, v);
    }

    let mut matrix = PairLinkMatrix::new();
    add_pairs(&mut matrix, s, a1, 0..10, 280, 200);
    add_pairs(&mut matrix, s, a2, 10..12, 280, 200);
    add_pairs(&mut matrix, s.twin(), b1, 100..110, 280, 200);
    add_pairs(&mut matrix, s.twin(), b2, 110..112, 280, 200);

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &matrix,
        &InsertSizeDist::default(),
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let b1_rc = reverse_complement_ascii(&b1_seq);
    let expected = splice(&[&b1_rc, &s_seq, &a1_seq, &t_seq]);
    assert_eq!(expected.len(), 2010);

    // Pre-fix FAILS here: rejected_invalid_joins == 1, valid_k_minus_1_joins == 0, expected absent.
    // Post-fix PASSES: single visit of T, valid prefix B1- -> S+ -> A1+ -> T+ committed.
    assert_eq!(stats.rejected_invalid_joins, 0);
    assert_eq!(stats.valid_k_minus_1_joins, 3);
    assert!(has_active_seq(&graph, &expected));
    assert!(!graph.nodes[a2.id() as usize].is_deleted);
    assert!(!graph.nodes[b2.id() as usize].is_deleted);
}

/// Control 1A: short (<500 bp) opposite-strand revisit stays permitted (GREEN pre- & post-fix).
#[test]
fn fb_aud_008_5_control_short_opposite_strand_revisit_preserved() {
    let j_r = junction(0x8601);
    let j_e = junction(0x8602);
    let j_t = junction(0x8503);
    let j_f = junction(0x8501);

    let s_seq = span_node(&reverse_complement_ascii(&j_r), 0x8610, 1000, &j_r);
    let r_seq = span_node(&j_r, 0x8611, 300, &j_e);
    let f_seq = span_node(&j_e, 0x8612, 100, &j_t);
    let c1_seq = span_node(&j_t, 0x8613, 150, &j_f);
    let c2_seq = span_node(&j_t, 0x8614, 150, &j_f);
    let e_seq = span_node(&j_f, 0x8615, 600, &[]);

    let mut graph = CdbgGraph::new(K);
    let s = add_node(&mut graph, &s_seq);
    let r = add_node(&mut graph, &r_seq);
    let f = add_node(&mut graph, &f_seq);
    let c1 = add_node(&mut graph, &c1_seq);
    let c2 = add_node(&mut graph, &c2_seq);
    let e = add_node(&mut graph, &e_seq);

    for (u, v) in [
        (s, r),
        (s.twin(), r),
        (r, f),
        (f, c1),
        (f, c2),
        (c1, e),
        (c2, e),
    ] {
        add_edge(&mut graph, u, v);
    }

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &PairLinkMatrix::new(),
        &InsertSizeDist::default(),
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let r_rc = reverse_complement_ascii(&r_seq);
    let expected = splice(&[&r_rc, &s_seq, &r_seq]);
    assert_eq!(expected.len(), 1540);
    assert_eq!(stats.rejected_invalid_joins, 0);
    assert_eq!(stats.valid_k_minus_1_joins, 2);
    assert!(has_active_seq(&graph, &expected));
}

/// Control 1B: short (<500 bp) opposite-strand revisit combined with >=500 bp terminal guard.
#[test]
fn fb_aud_008_5_control_short_revisit_with_long_terminal_dedup() {
    let j_r = junction(0x8601);
    let j_e = junction(0x8602);

    let s_seq = span_node(&reverse_complement_ascii(&j_r), 0x8620, 1000, &j_r);
    let r_seq = span_node(&j_r, 0x8621, 300, &j_e);
    let e_seq = span_node(&j_e, 0x8622, 600, &[]);

    let mut graph = CdbgGraph::new(K);
    let s = add_node(&mut graph, &s_seq);
    let r = add_node(&mut graph, &r_seq);
    let e = add_node(&mut graph, &e_seq);
    for (u, v) in [(s, r), (s.twin(), r), (r, e)] {
        add_edge(&mut graph, u, v);
    }

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &PairLinkMatrix::new(),
        &InsertSizeDist::default(),
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let r_rc = reverse_complement_ascii(&r_seq);
    let expected = splice(&[&r_rc, &s_seq, &r_seq, &e_seq]);
    assert_eq!(expected.len(), 2110);
    assert_eq!(stats.rejected_invalid_joins, 0);
    assert_eq!(stats.valid_k_minus_1_joins, 3);
    assert!(has_active_seq(&graph, &expected));
}

/// Control 2: ordinary single-visit >=500 bp terminal append on both ends (GREEN pre- & post-fix).
#[test]
fn fb_aud_008_5_control_ordinary_single_visit_terminal_append() {
    let j_b = junction(0x8502);
    let j_f = junction(0x8501);
    let j_t = junction(0x8503);

    let l_seq = span_node(&[], 0x8710, 600, &j_b);
    let s_seq = span_node(&j_b, 0x8711, 1000, &j_f);
    let m_seq = span_node(&j_f, 0x8712, 250, &j_t);
    let t_seq = span_node(&j_t, 0x8713, 600, &[]);

    let mut graph = CdbgGraph::new(K);
    let l = add_node(&mut graph, &l_seq);
    let s = add_node(&mut graph, &s_seq);
    let m = add_node(&mut graph, &m_seq);
    let t = add_node(&mut graph, &t_seq);
    for (u, v) in [(l, s), (s, m), (m, t)] {
        add_edge(&mut graph, u, v);
    }

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &PairLinkMatrix::new(),
        &InsertSizeDist::default(),
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let expected = splice(&[&l_seq, &s_seq, &m_seq, &t_seq]);
    assert_eq!(expected.len(), 2360);
    assert_eq!(stats.rejected_invalid_joins, 0);
    assert_eq!(stats.valid_k_minus_1_joins, 3);
    assert!(has_active_seq(&graph, &expected));
}
