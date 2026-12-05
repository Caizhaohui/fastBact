//! M1D-03 (`FB-AUD-012.1a`) regression and F23 boundary control suite.
//!
//! Verifies:
//!   (a) Full-unitig / interior insert-size sampling on a 10 kb unitig (250 bp reads,
//!       800 bp insert -> median within +/-20 bp), dynamic full-read probe offsets
//!       recovering reads with SNPs in `[0..100]` via `[100..250-k]`, and adaptive
//!       span cap `max(1500, median + 6 * MAD)` admitting valid pairs `> 1,500 bp`
//!       on a 1,200 bp library while rejecting chimeric outliers.
//!   (b) Mapper-driven end-to-end F23 boundary controls (`map_paired_reads -> exspander`):
//!       (i) Positive control: single-context (`T34`-class) self-loop splice survives
//!           after expanded interior indexing, dynamic probes, and adaptive span.
//!       (ii) Negative control: pooled-only evidence delivered by `map_paired_reads`
//!            still fails to decide a shared-context (`F9(b)`/`SLC`-class) exit.

use fastbact::common::bitseq::{reverse_complement_ascii, ReadBank};
use fastbact::common::sketch::splitmix64;
use fastbact::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge, UnitigNode};
use fastbact::resolve::exspander::{
    resolve_repeats_exspander_with_stats, score_candidate_path, ExspanderParams,
};
use fastbact::resolve::mapper::map_paired_reads;

const K: usize = 31;

fn dna(seed: u64, len: usize) -> Vec<u8> {
    // Mix `seed` before indexing so nearby seeds (e.g. +1) yield independent sequences
    // rather than shifted substrings that collide in the unique k-mer mapper index.
    let base = splitmix64(seed);
    (0..len)
        .map(|i| {
            let mixed = base ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
            b"ACGT"[(splitmix64(mixed) % 4) as usize]
        })
        .collect()
}

fn mutate_base(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// Introduces SNPs throughout `[0..=100]` so every k-mer starting in `0..=100`
/// mismatches the unitig index and the read can ONLY map via probes in `(100..=L-k]`.
fn corrupt_prefix_0_100(read: &mut [u8]) {
    for &pos in &[0usize, 20, 40, 60, 80, 100] {
        if pos < read.len() {
            read[pos] = mutate_base(read[pos]);
        }
    }
}

fn add_node(graph: &mut CdbgGraph, seq: &[u8]) -> DirUnitigId {
    let id = graph.nodes.len() as u32;
    let seq_id = graph.arena.push_seq(seq);
    graph
        .nodes
        .push(UnitigNode::new(id, seq_id, seq.len() as u32, 30.0));
    DirUnitigId::new(id, false)
}

fn add_edge(graph: &mut CdbgGraph, from: DirUnitigId, to: DirUnitigId, overlap: u8) {
    graph.nodes[from.id() as usize].add_edge(from.is_rc(), GraphEdge::new(to, overlap, 10));
    graph.nodes[to.id() as usize]
        .add_edge(to.twin().is_rc(), GraphEdge::new(from.twin(), overlap, 10));
}

fn span_node(left_ov: &[u8], seed: u64, total_len: usize, right_ov: &[u8]) -> Vec<u8> {
    assert!(total_len >= left_ov.len() + right_ov.len());
    let mid_len = total_len - left_ov.len() - right_ov.len();
    let mut seq = Vec::with_capacity(total_len);
    seq.extend_from_slice(left_ov);
    seq.extend_from_slice(&dna(seed, mid_len));
    seq.extend_from_slice(right_ov);
    assert_eq!(seq.len(), total_len);
    seq
}

fn splice(seqs: &[&[u8]], overlaps: &[usize]) -> Vec<u8> {
    assert_eq!(seqs.len(), overlaps.len() + 1);
    let mut out = seqs[0].to_vec();
    for (seq, &ov) in seqs[1..].iter().zip(overlaps.iter()) {
        assert_eq!(&out[out.len() - ov..], &seq[..ov]);
        out.extend_from_slice(&seq[ov..]);
    }
    out
}

fn contains_subseq(haystack: &[u8], needle: &[u8]) -> bool {
    haystack.windows(needle.len()).any(|w| w == needle)
}

fn active_sequences(graph: &CdbgGraph) -> Vec<Vec<u8>> {
    graph
        .nodes
        .iter()
        .filter(|n| !n.is_deleted)
        .map(|n| graph.get_unitig_seq(n.id))
        .collect()
}

fn has_active_seq_or_rc(graph: &CdbgGraph, target: &[u8]) -> bool {
    let rc = reverse_complement_ascii(target);
    active_sequences(graph)
        .iter()
        .any(|s| s.as_slice() == target || s.as_slice() == rc.as_slice())
}

/// Pushes a calibration library on `calib_seq` (10 kb) centered at `median = 1200`, `MAD = 100`
/// with valid pairs up to `1650 bp` (> 1,500 bp) tiled deep across the interior `[1500..8500]`.
fn push_1200bp_calibration_pairs(bank: &mut ReadBank, calib_seq: &[u8], read_len: usize) {
    // Exact symmetric distribution:
    // 10 each of [1000, 1100, 1100, 1200, 1200, 1200, 1300, 1300, 1400, 1550, 1650]
    // -> wait: let's make MAD = 100 exact:
    // 15x 1000, 15x 1100, 21x 1200, 15x 1300, 10x 1400, 5x 1600 -> 81 pairs:
    // sorted diffs from 1200: 21 zeros, 30x 100, 25x 200, 5x 400 -> idx 40 is 100!
    // Median = 1200, MAD = 100, min_insert = 850, max_insert = 1550, cap = 1800.
    let mut inserts = Vec::with_capacity(81);
    inserts.extend(std::iter::repeat_n(1_000usize, 15));
    inserts.extend(std::iter::repeat_n(1_100usize, 15));
    inserts.extend(std::iter::repeat_n(1_200usize, 21));
    inserts.extend(std::iter::repeat_n(1_300usize, 15));
    inserts.extend(std::iter::repeat_n(1_400usize, 10));
    inserts.extend(std::iter::repeat_n(1_600usize, 5));
    assert_eq!(inserts.len(), 81);

    for (idx, &ins) in inserts.iter().enumerate() {
        let start = 1_500 + idx * 75;
        assert!(start + ins <= calib_seq.len());
        let mut r1 = calib_seq[start..start + read_len].to_vec();
        let mut r2 = reverse_complement_ascii(&calib_seq[start + ins - read_len..start + ins]);
        // Exercise dynamic probes in [100..250-k] on a subset of calibration pairs too.
        if idx % 4 == 0 {
            corrupt_prefix_0_100(&mut r1);
            corrupt_prefix_0_100(&mut r2);
        }
        bank.pe_forward.push_seq(&r1);
        bank.pe_reverse.push_seq(&r2);
    }
}

/// 4(a)-1: 10 kb unitig with 250 bp reads and 800 bp insert size (spanning > 1,000 bp upper tail).
/// Verifies full-unitig / interior indexing eliminates 1,000 bp right-truncation bias.
#[test]
fn test_m1d03_10kb_unitig_250bp_reads_800bp_insert_unbiased() {
    let mut graph = CdbgGraph::new(K);
    let unitig = dna(0x1203_0001, 10_000);
    add_node(&mut graph, &unitig);

    let read_len = 250usize;
    let mut bank = ReadBank::new();

    // Symmetric insert distribution centered at 800 bp (600..1,100 bp, crossing 1,000 bp!)
    // tiled uniformly across the entire 10 kb unitig.
    let offsets_from_800: [i32; 11] = [-200, -160, -120, -80, -40, 0, 40, 80, 120, 160, 200];
    for step in 0..330 {
        let ins = (800i32 + offsets_from_800[step % offsets_from_800.len()]) as usize;
        // Spread starts uniformly from 0 to 8,800 bp (covering terminals AND deep interior).
        let start = (step * 27) % (unitig.len() - ins);
        let r1 = &unitig[start..start + read_len];
        let r2 = reverse_complement_ascii(&unitig[start + ins - read_len..start + ins]);
        if step % 2 == 0 {
            bank.pe_forward.push_seq(r1);
            bank.pe_reverse.push_seq(&r2);
        } else {
            // Also exercise reverse-strand R1 / forward-strand R2 concordant orientation.
            bank.pe_forward.push_seq(&r2);
            bank.pe_reverse.push_seq(r1);
        }
    }

    let (_matrix, dist) = map_paired_reads::<u64>(&graph, &bank, K);
    assert!(
        (dist.median - 800.0).abs() <= 20.0,
        "10 kb unitig 800 bp insert estimate must be within +/-20 bp of 800, got median={} (mad={})",
        dist.median,
        dist.mad
    );

    // Strictly interior reads only ([2000..8000]): old terminal-1,000 bp index maps 0 pairs
    // and collapses to default 450.0.
    let mut interior_bank = ReadBank::new();
    for i in 0..50 {
        let start = 2_000 + i * 100;
        let ins = (800i32 + offsets_from_800[i % offsets_from_800.len()]) as usize;
        let r1 = &unitig[start..start + read_len];
        let r2 = reverse_complement_ascii(&unitig[start + ins - read_len..start + ins]);
        interior_bank.pe_forward.push_seq(r1);
        interior_bank.pe_reverse.push_seq(&r2);
    }

    let (_m2, interior_dist) = map_paired_reads::<u64>(&graph, &interior_bank, K);
    assert!(
        (interior_dist.median - 800.0).abs() <= 20.0,
        "Interior-only 10 kb pairs must estimate ~800 bp (not default 450 bp), got {}",
        interior_dist.median
    );
}

/// 4(a)-2: 250 bp reads carrying SNPs throughout `[0..=100]` map via dynamic probes in `[100..250-k]`.
#[test]
fn test_m1d03_snps_in_0_100_map_via_dynamic_probes_100_to_250_minus_k() {
    let mut graph = CdbgGraph::new(K);
    let unitig_a = dna(0x1203_0101, 10_000);
    let unitig_b = dna(0x1203_0202, 2_000);
    let ua = add_node(&mut graph, &unitig_a);
    let ub = add_node(&mut graph, &unitig_b);

    let read_len = 250usize;
    let mut bank = ReadBank::new();

    // 40 intra-unitig 800 bp pairs on the 10 kb unitig with SNPs across [0..=100] in BOTH mates.
    for i in 0..40 {
        let start = 2_500 + i * 120;
        let mut r1 = unitig_a[start..start + read_len].to_vec();
        let mut r2 = reverse_complement_ascii(&unitig_a[start + 800 - read_len..start + 800]);
        corrupt_prefix_0_100(&mut r1);
        corrupt_prefix_0_100(&mut r2);
        bank.pe_forward.push_seq(&r1);
        bank.pe_reverse.push_seq(&r2);
    }

    // 15 inter-unitig pairs linking A -> B where both mates have SNPs across [0..=100].
    // R1 starts at offset (10_000 - 400) on A (dist_u1_exit = 400);
    // R2 ends at offset 400 on B (dist_u2_entry = 400).
    for _ in 0..15 {
        let mut r1 = unitig_a[9_600..9_600 + read_len].to_vec();
        let mut r2 = reverse_complement_ascii(&unitig_b[150..150 + read_len]);
        corrupt_prefix_0_100(&mut r1);
        corrupt_prefix_0_100(&mut r2);
        bank.pe_forward.push_seq(&r1);
        bank.pe_reverse.push_seq(&r2);
    }

    let (matrix, dist) = map_paired_reads::<u64>(&graph, &bank, K);
    assert!(
        (dist.median - 800.0).abs() <= 20.0,
        "Reads with SNPs in [0..100] must map via probes in [100..250-k] and recover 800 bp median, got {}",
        dist.median
    );

    let evs = matrix
        .get_evidence(ua, ub)
        .expect("inter-unitig pairs with SNPs in [0..100] must map into PairLinkMatrix");
    assert_eq!(
        evs.len(),
        15,
        "all 15 SNP-bearing inter-unitig pairs must map"
    );
    assert!(
        evs.iter()
            .all(|ev| ev.dist_u1_exit == 400 && ev.dist_u2_entry == 400),
        "dynamic probes beyond 100 must preserve exact fragment coordinates (400, 400), got {:?}",
        evs.first()
    );
}

/// 4(a)-3: 1,200 bp library with valid pairs `> 1,500 bp` passing adaptive `max(1500, median + 6*MAD)`
/// while chimeric outliers beyond `median + 6*MAD` are rejected.
#[test]
fn test_m1d03_adaptive_span_cap_1200bp_library_passes_over_1500bp() {
    let mut graph = CdbgGraph::new(K);
    let unitig_calib = dna(0x1203_0301, 15_000);
    let unitig_u1 = dna(0x1203_0302, 3_000);
    let unitig_u2 = dna(0x1203_0303, 3_000);
    add_node(&mut graph, &unitig_calib);
    let u1 = add_node(&mut graph, &unitig_u1);
    let u2 = add_node(&mut graph, &unitig_u2);

    let read_len = 250usize;
    let mut bank = ReadBank::new();

    // 1,200 bp library with MAD = 150 bp:
    // valid spans range from 850..1,750 bp (including 25 pairs > 1,500 bp that old 1,500 cap dropped!),
    // plus 4 chimeric outliers at 5,500 bp (> median + 6*MAD = 2,100 bp).
    // Counts: 15x 900, 15x 1050, 21x 1200, 15x 1350, 15x 1550, 10x 1650 (91 valid pairs).
    let mut valid_spans = Vec::new();
    valid_spans.extend(std::iter::repeat_n(900usize, 15));
    valid_spans.extend(std::iter::repeat_n(1_050usize, 15));
    valid_spans.extend(std::iter::repeat_n(1_200usize, 21));
    valid_spans.extend(std::iter::repeat_n(1_350usize, 15));
    valid_spans.extend(std::iter::repeat_n(1_550usize, 15));
    valid_spans.extend(std::iter::repeat_n(1_650usize, 10));

    for (idx, &ins) in valid_spans.iter().enumerate() {
        let start = 1_500 + idx * 120;
        let r1 = &unitig_calib[start..start + read_len];
        let r2 = reverse_complement_ascii(&unitig_calib[start + ins - read_len..start + ins]);
        bank.pe_forward.push_seq(r1);
        bank.pe_reverse.push_seq(&r2);
    }

    // Add 4 chimeric 5,500 bp intra-unitig outliers (must be filtered by median + 6*MAD).
    for i in 0..4 {
        let start = 1_000 + i * 200;
        let r1 = &unitig_calib[start..start + read_len];
        let r2 = reverse_complement_ascii(&unitig_calib[start + 5_500 - read_len..start + 5_500]);
        bank.pe_forward.push_seq(r1);
        bank.pe_reverse.push_seq(&r2);
    }

    // Add 10 inter-unitig pairs with span = 1,600 bp (> 1,500 bp; d1 = 1,150 from u1 exit, d2 = 450 into u2).
    // Note d1 = 1,150 also lies beyond the old 1,000 bp terminal index!
    for _ in 0..10 {
        let r1 = &unitig_u1[3_000 - 1_150..3_000 - 1_150 + read_len];
        let r2 = reverse_complement_ascii(&unitig_u2[450 - read_len..450]);
        bank.pe_forward.push_seq(r1);
        bank.pe_reverse.push_seq(&r2);
    }

    let (matrix, dist) = map_paired_reads::<u64>(&graph, &bank, K);
    assert!(
        (dist.median - 1_200.0).abs() <= 20.0,
        "1,200 bp library median must be within +/-20 bp of 1200 (no 1500 bp truncation), got {}",
        dist.median
    );
    assert!(
        dist.max_insert > 1_500,
        "1,200 bp library max_insert must exceed 1,500 bp, got {}",
        dist.max_insert
    );
    assert!(
        dist.mad <= 250.0,
        "5,500 bp chimeric outliers must be rejected by adaptive cap, got mad={}",
        dist.mad
    );

    // Inter-unitig 1,600 bp pairs (> 1,500 bp) must be mapped and score positively under exSPAnder.
    assert_eq!(
        matrix.get_support(u1, u2),
        10,
        "all 10 valid >1,500 bp inter-unitig pairs must survive mapping"
    );
    let (support, weight) = score_candidate_path(&matrix, &dist, u1, u2, 0);
    assert_eq!(
        support, 10,
        "valid 1,600 bp inter-unitig pairs on 1,200 bp library must score valid"
    );
    assert!(weight > 0.0);
}

/// 4(b)(i): Mapper-driven end-to-end F23 POSITIVE control (`T34`-class single-context splice).
///
/// Exercises `ReadBank -> map_paired_reads -> resolve_repeats_exspander_with_stats`
/// with interior calibration (10 kb, 1,200 bp library, max_insert > 1,500 bp),
/// dynamic full-read probes (SNPs in `[0..100]`), and `> 1,500 bp` supporting pairs.
/// Proves a supported single-context `T34`-class self-loop splice (`S-P-C-C-X`) still commits
/// and preserves the weak decoy exit `D`.
#[test]
fn test_m1d03_f23_positive_control_mapper_driven_t34_single_context_splice_survives() {
    let mut graph = CdbgGraph::new(K);
    let calib_seq = dna(0x1203_0400, 10_000);
    let _calib_id = add_node(&mut graph, &calib_seq);

    let j_a = dna(0x1203_0401, K);
    let j_b = dna(0x1203_0402, K);
    assert_ne!(j_a, j_b);

    // Single-context T34-class topology (overlap = K = 31):
    //   S(2500) -> P(120) -> C(420)
    //   P -> X(1500)
    //   C -> C (self-loop, short < 500 bp)
    //   C -> D(1500) (weak decoy)
    //   C -> X(1500) (authentic exit after 2 laps of C)
    let s_seq = span_node(&[], 0x1203_0411, 2_500, &j_a);
    let p_seq = span_node(&j_a, 0x1203_0412, 120, &j_b);
    let c_seq = span_node(&j_b, 0x1203_0413, 420, &j_b);
    let d_seq = span_node(&j_b, 0x1203_0414, 1_500, &[]);
    let x_seq = span_node(&j_b, 0x1203_0415, 1_500, &[]);

    let s_id = add_node(&mut graph, &s_seq);
    let p_id = add_node(&mut graph, &p_seq);
    let c_id = add_node(&mut graph, &c_seq);
    let d_id = add_node(&mut graph, &d_seq);
    let x_id = add_node(&mut graph, &x_seq);

    for (from, to) in [
        (s_id, p_id),
        (p_id, c_id),
        (p_id, x_id),
        (c_id, c_id),
        (c_id, d_id),
        (c_id, x_id),
    ] {
        add_edge(&mut graph, from, to, K as u8);
    }

    let true_path = splice(&[&s_seq, &p_seq, &c_seq, &c_seq, &x_seq], &[K, K, K, K]);
    let decoy_path = splice(&[&c_seq, &d_seq], &[K]);

    let read_len = 250usize;
    let mut bank = ReadBank::new();

    // 1. Calibrate 1,200 bp library (median=1200, mad=100, min=850, max=1550, cap=1800) on 10 kb interior.
    push_1200bp_calibration_pairs(&mut bank, &calib_seq, read_len);

    // 2. Decision 1 (at P): 20 pairs S -> C with span = 1,520 bp (> 1,500 bp!) and d1 = 1,200 (> 1,000 bp!)
    //    and SNPs in [0..=100], actively requiring ALL THREE M1D-03 improvements.
    //    On true_path: S=[0..2500), P_tail=[2500..2589), C1=[2558..2978).
    //    s1 = 2500 - 1200 = 1300; e2 = 1300 + 1520 = 2820 (wholly inside C1=[2558..2978)!).
    for _ in 0..20 {
        let mut r1 = true_path[1_300..1_300 + read_len].to_vec();
        let mut r2 = reverse_complement_ascii(&true_path[2_820 - read_len..2_820]);
        corrupt_prefix_0_100(&mut r1);
        corrupt_prefix_0_100(&mut r2);
        bank.pe_forward.push_seq(&r1);
        bank.pe_reverse.push_seq(&r2);
    }

    // 3. Decision 2 (at C): 20 pairs spanning C1 -> C2 -> X at true span = 1,200 bp with SNPs in [0..=100].
    //    C1=[2558..2978), C2=[2947..3367), X=[3336..4836).
    //    s1 = 2558 + 40 = 2598 (d1 = 380 inside C1); e2 = 2598 + 1200 = 3798 (d2 = 462 inside X).
    //    Check: C -> C -> X span = 380 + 358 + 462 = 1200 (Z=0, weight 1.0);
    //           1-lap C -> X span = 380 - 31 + 462 = 811 < 850 (weight 0.0).
    for _ in 0..20 {
        let mut r1 = true_path[2_598..2_598 + read_len].to_vec();
        let mut r2 = reverse_complement_ascii(&true_path[3_798 - read_len..3_798]);
        corrupt_prefix_0_100(&mut r1);
        corrupt_prefix_0_100(&mut r2);
        bank.pe_forward.push_seq(&r1);
        bank.pe_reverse.push_seq(&r2);
    }

    // 4. Weak decoy C -> D: 5 pairs at span = 1,200 bp on C-D (ratio 20:5 = 4.0 >= 2.5).
    for _ in 0..5 {
        let mut r1 = decoy_path[40..40 + read_len].to_vec();
        let mut r2 = reverse_complement_ascii(&decoy_path[1_240 - read_len..1_240]);
        corrupt_prefix_0_100(&mut r1);
        corrupt_prefix_0_100(&mut r2);
        bank.pe_forward.push_seq(&r1);
        bank.pe_reverse.push_seq(&r2);
    }

    let (matrix, dist) = map_paired_reads::<u64>(&graph, &bank, K);
    assert!(
        (dist.median - 1_200.0).abs() <= 20.0 && dist.max_insert > 1_500,
        "precondition: 1,200 bp calibration must yield median ~1200 and max_insert > 1500, got {:?}",
        dist
    );
    assert_eq!(matrix.get_support(s_id, c_id), 20, "precondition: S->C");
    assert_eq!(matrix.get_support(c_id, x_id), 20, "precondition: C->X");
    assert_eq!(matrix.get_support(c_id, d_id), 5, "precondition: C->D");

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &matrix,
        &dist,
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    assert_eq!(
        stats.withheld_no_unique_anchor, 0,
        "single-context T34-class fork must not be withheld"
    );
    assert!(
        has_active_seq_or_rc(&graph, &true_path),
        "single-context T34-class splice S-P-C-C-X must survive mapper-driven resolution"
    );
    assert!(
        !graph.nodes[d_id.id() as usize].is_deleted,
        "weak decoy exit D must remain conserved"
    );
}

/// 4(b)(ii): Mapper-driven end-to-end F23 NEGATIVE control (`F9(b)`/`SLC`-class shared-context exit).
///
/// Exercises `ReadBank -> map_paired_reads -> resolve_repeats_exspander_with_stats` on a
/// multi-context cycle topology (`S_A -> C1..C5 -> L`, `S_B -> L`, `L -> R -> L`, `L -> F -> {T, W}`).
/// `map_paired_reads` delivers strong (20:6) pooled-only evidence from `L` to `{W, T}` via
/// expanded probes and adaptive span, with zero unique-anchored pairs from `S_A` or `S_B`.
/// Proves exSPAnder still withholds the shared-context fork and emits zero chimeric joins.
#[test]
fn test_m1d03_f23_negative_control_mapper_driven_f9b_pooled_only_withholds() {
    let mut graph = CdbgGraph::new(K);
    let calib_seq = dna(0x1203_0500, 10_000);
    let _calib_id = add_node(&mut graph, &calib_seq);

    let j_chain = dna(0x1203_0501, K);
    let j_l = dna(0x1203_0502, K);
    let j_f = dna(0x1203_0503, K);
    assert_ne!(j_chain, j_l);
    assert_ne!(j_l, j_f);
    assert_ne!(j_chain, j_f);

    // Multi-context F9(b)/SLC-class topology (overlap = K = 31):
    //   S_A(1500) -> C1(400) -> C2(400) -> C3(400) -> C4(400) -> C5(400) -> L(320)
    //   S_B(1500) -> L(320)
    //   Cycle: L(320) -> R(200) -> L(320)
    //   Fork:  L(320) -> F(200) -> { T(2000), W(2000) }
    // Distance from S_A to L is 5 * (400 - 31) = 1,845 bp > max_insert (1,550 bp).
    // L has two independent external lineages (S_A and S_B) -> multi-context (DCC == 2).
    let sa_seq = span_node(&[], 0x1203_0510, 1_500, &j_chain);
    let c1_seq = span_node(&j_chain, 0x1203_0511, 400, &j_chain);
    let c2_seq = span_node(&j_chain, 0x1203_0512, 400, &j_chain);
    let c3_seq = span_node(&j_chain, 0x1203_0513, 400, &j_chain);
    let c4_seq = span_node(&j_chain, 0x1203_0514, 400, &j_chain);
    let c5_seq = span_node(&j_chain, 0x1203_0515, 400, &j_l);
    let sb_seq = span_node(&[], 0x1203_0516, 1_500, &j_l);
    let l_seq = span_node(&j_l, 0x1203_0517, 320, &j_l);
    let r_seq = span_node(&j_l, 0x1203_0518, 200, &j_l);
    let f_seq = span_node(&j_l, 0x1203_0519, 200, &j_f);
    let t_seq = span_node(&j_f, 0x1203_051A, 2_000, &[]);
    let w_seq = span_node(&j_f, 0x1203_051B, 2_000, &[]);

    let sa = add_node(&mut graph, &sa_seq);
    let c1 = add_node(&mut graph, &c1_seq);
    let c2 = add_node(&mut graph, &c2_seq);
    let c3 = add_node(&mut graph, &c3_seq);
    let c4 = add_node(&mut graph, &c4_seq);
    let c5 = add_node(&mut graph, &c5_seq);
    let sb = add_node(&mut graph, &sb_seq);
    let l = add_node(&mut graph, &l_seq);
    let r = add_node(&mut graph, &r_seq);
    let f = add_node(&mut graph, &f_seq);
    let t = add_node(&mut graph, &t_seq);
    let w = add_node(&mut graph, &w_seq);

    for (from, to) in [
        (sa, c1),
        (c1, c2),
        (c2, c3),
        (c3, c4),
        (c4, c5),
        (c5, l),
        (sb, l),
        (l, r),
        (r, l),
        (l, f),
        (f, t),
        (f, w),
    ] {
        add_edge(&mut graph, from, to, K as u8);
    }

    let lw_path = splice(&[&l_seq, &f_seq, &w_seq], &[K, K]);
    let lt_path = splice(&[&l_seq, &f_seq, &t_seq], &[K, K]);

    let read_len = 250usize;
    let mut bank = ReadBank::new();

    // 1. Calibrate 1,200 bp library (median=1200, mad=100, max_insert=1550) on 10 kb interior.
    push_1200bp_calibration_pairs(&mut bank, &calib_seq, read_len);

    // 2. Pooled-only evidence from multi-context L -> W (20 pairs, ratio 20:6 = 3.33x >= 2.5):
    //    15 pairs at 1,200 bp + 5 pairs at 1,520 bp (> 1,500 bp), all carrying SNPs in [0..=100].
    //    L=[0..320), F_tail=[320..489), W_tail=[489..2458).
    for idx in 0..20 {
        let span = if idx < 15 { 1_200usize } else { 1_520usize };
        let s1 = 35usize;
        let e2 = s1 + span;
        let mut r1 = lw_path[s1..s1 + read_len].to_vec();
        let mut r2 = reverse_complement_ascii(&lw_path[e2 - read_len..e2]);
        corrupt_prefix_0_100(&mut r1);
        corrupt_prefix_0_100(&mut r2);
        bank.pe_forward.push_seq(&r1);
        bank.pe_reverse.push_seq(&r2);
    }

    // 3. Weaker pooled-only evidence from L -> T (6 pairs at 1,200 bp, SNPs in [0..=100]).
    for _ in 0..6 {
        let s1 = 35usize;
        let e2 = s1 + 1_200;
        let mut r1 = lt_path[s1..s1 + read_len].to_vec();
        let mut r2 = reverse_complement_ascii(&lt_path[e2 - read_len..e2]);
        corrupt_prefix_0_100(&mut r1);
        corrupt_prefix_0_100(&mut r2);
        bank.pe_forward.push_seq(&r1);
        bank.pe_reverse.push_seq(&r2);
    }

    let (matrix, dist) = map_paired_reads::<u64>(&graph, &bank, K);

    // Non-vacuity preconditions: mapper MUST deliver the pooled-only 20:6 evidence and >1500 max_insert.
    assert!(
        (dist.median - 1_200.0).abs() <= 20.0 && dist.max_insert > 1_500,
        "precondition: 1,200 bp calibration failed, got {:?}",
        dist
    );
    assert_eq!(
        matrix.get_support(l, w),
        20,
        "precondition: mapper must deliver all 20 pooled L->W pairs"
    );
    assert_eq!(
        matrix.get_support(l, t),
        6,
        "precondition: mapper must deliver all 6 pooled L->T pairs"
    );
    assert_eq!(matrix.get_support(sa, w), 0);
    assert_eq!(matrix.get_support(sb, w), 0);

    let stats = resolve_repeats_exspander_with_stats(
        &mut graph,
        &matrix,
        &dist,
        ExspanderParams::default(),
    )
    .expect("repeat resolution failed");

    let seqs = active_sequences(&graph);
    let sa_sig = &sa_seq[100..220];
    let sb_sig = &sb_seq[100..220];
    let w_sig = &w_seq[200..320];
    let t_sig = &t_seq[200..320];

    let same_contig = |a: &[u8], b: &[u8]| -> bool {
        let a_rc = reverse_complement_ascii(a);
        let b_rc = reverse_complement_ascii(b);
        seqs.iter().any(|s| {
            (contains_subseq(s, a) || contains_subseq(s, &a_rc))
                && (contains_subseq(s, b) || contains_subseq(s, &b_rc))
        })
    };

    assert!(
        !same_contig(sa_sig, w_sig) && !same_contig(sa_sig, t_sig),
        "pooled-only evidence at shared-context F9(b) cycle must NOT commit S_A..W or S_A..T"
    );
    assert!(
        !same_contig(sb_sig, w_sig) && !same_contig(sb_sig, t_sig),
        "pooled-only evidence at shared-context F9(b) cycle must NOT commit S_B..W or S_B..T"
    );
    assert!(
        !graph.nodes[sa.id() as usize].is_deleted && !graph.nodes[sb.id() as usize].is_deleted,
        "both upstream lineages S_A and S_B must remain unconsumed"
    );
    assert!(
        seqs.iter().any(|s| contains_subseq(s, w_sig))
            && seqs.iter().any(|s| contains_subseq(s, t_sig)),
        "both fork exits W and T must be conserved"
    );
    assert!(
        stats.withheld_no_unique_anchor >= 1,
        "shared-context fork must be recorded as withheld (stats={:?})",
        stats
    );
}
