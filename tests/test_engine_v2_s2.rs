//! Phase S2 adversarial acceptance tests (`FASTBACT_V2_SPEC_V1_1` §8 + V1.2
//! `RT-S0-10`).
//!
//! Covers S-U2 (high-k local resolution, k275/276 `[u64; 9]`, MissingSupport
//! telemetry), S-U3 (Gaussian tail and length-biased crossing moments,
//! 450 bp positive gap accepted / 1,500 bp false bridge rejected), S-U5
//! (short-fragment quarantine, docking index exclusion, rollback of undocked
//! tails), S-U6 (25% competition, inversion, coverage hole, circular `0M` GFA
//! self-loops, `RT-S0-10` k31 copy-number provenance), and S-U7 (4t vs 8t
//! deterministic SHA-256 of a synthetic S2 run).

use fastbact::common::bitseq::reverse_complement_ascii;
use fastbact::common::sketch::splitmix64;
use fastbact::engine_v2::bridge_verify::{
    calibrate_insert, check_reciprocal, competition_support_for_endpoint, crossing_moments,
    crossing_moments_empirical, crossing_moments_for_candidate, crossing_moments_for_z,
    effective_rho_local, lock4_discordance_veto, pair_lock1_proposals, promote_one_sided,
    q_function, run_s2_rounds, verify_join, verify_join_batch, verify_join_batch_with_key_limit,
    InsertCalibration, JoinCandidate, JoinVerification, Lock2RejectReason,
    PersistentMinimizerCache, S2Config, VALIDATION_BATCH_MAX_UNION_KEYS,
};
use fastbact::engine_v2::finalize::{build_final_graph, finalize_and_write, FinalContigSpec};
use fastbact::engine_v2::local_extend::{
    mix64, run_local_extension_round, run_local_extension_round_with_cache,
    suppressed_by_relative_noise, DockProposal, Kmer9, LocalExtensionConfig, LocalExtensionOutcome,
    SeedEnd, StopReason, TerminusSide,
};
use fastbact::engine_v2::local_index::{
    extract_minimizer_keys_k21_w15, minimizer_index_bytes, tag_sr_ord,
    terminal_minimizer_keys_calibrated, terminal_minimizer_keys_uncalibrated, MinimizerIndex,
    PackedPePool, PackedSuperReadPool, SeedDockIndex, SeedSeq, SeedUniqIndex, ValidationIndex,
    CSR_FILL_WAVE_CHUNKS, MINIMIZER_INDEX_BUDGET_BYTES, MINIMIZER_MAX_FREQUENCY,
};
use fastbact::engine_v2::spill::{SpillTotals, SpillWriter, TempSpillFile};
use fastbact::polish::output::{curate_contigs, write_outputs};
use sha2::{Digest, Sha256};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

fn test_dir(name: &str) -> PathBuf {
    let base = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let dir = base.join(format!("engine_v2_s2_{}_{}", name, std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create test directory");
    dir
}

fn random_dna(seed: u64, len: usize) -> Vec<u8> {
    const ALPHABET: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut out = Vec::with_capacity(len);
    let mut state = seed;
    for i in 0..len {
        state = splitmix64(
            state
                .wrapping_add(i as u64)
                .wrapping_add(0x9e37_79b9_7f4a_7c15),
        );
        out.push(ALPHABET[(state & 3) as usize]);
    }
    out
}

fn make_pool(pairs: &[(Vec<u8>, Vec<u8>)]) -> PackedPePool {
    let refs: Vec<(&[u8], &[u8])> = pairs
        .iter()
        .map(|(a, b)| (a.as_slice(), b.as_slice()))
        .collect();
    PackedPePool::from_pairs_for_test(&refs).expect("packed PE pool")
}

fn make_sr_pool(entries: &[(u32, Vec<u8>)]) -> PackedSuperReadPool {
    let refs: Vec<(u32, &[u8])> = entries
        .iter()
        .map(|(pid, seq)| (*pid, seq.as_slice()))
        .collect();
    PackedSuperReadPool::from_srs_for_test(&refs).expect("packed SR pool")
}

fn seed(id: u32, seq: Vec<u8>) -> SeedSeq {
    SeedSeq::new(id, seq, false, 10, 127, 10)
}

// ---------------------------------------------------------------------------
// S-U2: exact [u64;9], relative noise, high-k resolution, MissingSupport
// ---------------------------------------------------------------------------

#[test]
fn s_u2_kmer9_k275_k276_roundtrip_and_reverse_complement() {
    let seq = random_dna(0x2750_0001, 276);
    let k275 = Kmer9::from_ascii(&seq[..275], 275).expect("k275 packed");
    let k276 = Kmer9::from_ascii(&seq[..276], 276).expect("k276 packed");
    assert_eq!(k275.to_ascii(275), seq[..275]);
    assert_eq!(k276.to_ascii(276), seq);
    // 276 bases = 552 bits span 9 words (word 8 carries bits 512..551).
    assert_ne!(k276.w[8], 0, "k276 high word must be significant");
    // Unused high bits above 552 must be zero.
    assert_eq!(k276.w[8] >> 40, 0, "unused high bits must be zero");
    let rc = k276.revcomp(276);
    let expected = reverse_complement_ascii(&seq);
    assert_eq!(rc.to_ascii(276), expected);
    let (canon, raw_is_rc) = k276.canonicalize(276);
    assert_eq!(raw_is_rc, expected < seq);
    let (canon_rc, raw_rc_is_rc) = rc.canonicalize(276);
    assert_eq!(canon, canon_rc);
    assert_eq!(raw_rc_is_rc, !raw_is_rc);
    // A high-word difference changes ordering and equality.
    let mut other = k276;
    other.w[8] ^= 1;
    assert_ne!(other, k276);
    assert_ne!(other, k276.revcomp(276));
}

#[test]
fn s_u2_relative_branch_noise_boundaries() {
    assert!(suppressed_by_relative_noise(9, 300), "floor(0.03*300)=9");
    assert!(
        !suppressed_by_relative_noise(10, 300),
        "support 10 preserved"
    );
    assert!(!suppressed_by_relative_noise(15, 19), "main<20 disables");
    assert!(!suppressed_by_relative_noise(19, 19));
    assert!(suppressed_by_relative_noise(1, 20), "max(1,floor)=1");
    assert!(!suppressed_by_relative_noise(2, 20));
}

#[test]
fn s_u2_repeat_unresolved_until_k127_via_sr_local_and_missing_support() {
    let a = random_dna(0x51A2_0001, 1200);
    let b = random_dna(0x51A2_0002, 1200);

    // True SR spans the source A suffix into target B's left terminal prefix.
    let mut true_seq = Vec::new();
    true_seq.extend_from_slice(&a[900..1200]);
    true_seq.extend_from_slice(&b[..120]);
    // Decoy SR has 105 bases of A + 20 bp tail = 125 bp total (supports k<=101
    // but cannot create a k=127 context).
    let mut decoy_tail = random_dna(0x51A2_0003, 20);
    if decoy_tail[0] == b[0] {
        decoy_tail[0] = if b[0] == b'A' { b'C' } else { b'A' };
    }
    let mut decoy_seq = Vec::new();
    decoy_seq.extend_from_slice(&a[1095..1200]);
    decoy_seq.extend_from_slice(&decoy_tail);

    let dummy = random_dna(0x51A2_0004, 36);
    let mut pairs = Vec::new();
    for _ in 0..3 {
        pairs.push((true_seq.clone(), dummy.clone()));
    }
    for _ in 0..3 {
        pairs.push((decoy_seq.clone(), dummy.clone()));
    }
    let mut srs = Vec::new();
    for pid in 0..3u32 {
        srs.push((pid, true_seq.clone()));
    }
    for pid in 3..6u32 {
        srs.push((pid, decoy_seq.clone()));
    }
    let pe = make_pool(&pairs);
    let sr = make_sr_pool(&srs);
    let seeds = vec![seed(0, a.clone()), seed(1, b.clone())];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq");
    let dock = SeedDockIndex::build_from_uniq(&seeds, &uniq).expect("dock");
    let keys = terminal_minimizer_keys_uncalibrated(&seeds);
    let index = MinimizerIndex::build_for_seed_set(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY)
        .expect("minimizer index");
    let pool4 = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("pool");
    let cfg = LocalExtensionConfig::for_tests();
    let result =
        run_local_extension_round(&pool4, &seeds, &pe, &sr, &index, &uniq, &dock, &cfg, None)
            .expect("local extension round");
    let a_right = result
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A right outcome");
    assert_eq!(a_right.stop_reason.as_str(), "Docked");
    assert!(
        a_right.max_k_loc >= 127,
        "resolved at k>=127: {}",
        a_right.max_k_loc
    );
    assert!(a_right.recruited_srs >= 6);
    let proposal = a_right.proposal.as_ref().expect("docking proposal");
    assert_eq!(proposal.target_end, SeedEnd::new(1, TerminusSide::Left));
    assert_eq!(proposal.gap, 0);
    assert!(proposal.agreement_bases >= 80);
    // walks_ok is exclusively the count of Docked outcomes.
    let docked = result
        .outcomes
        .iter()
        .filter(|o| o.stop_reason.as_str() == "Docked")
        .count() as u64;
    assert_eq!(result.walks_ok(), docked);

    // MissingSupport task: recruited local evidence exists but has no
    // supported transition past the source suffix; it must not count as
    // walks_ok and must emit MissingSupport.
    let s = random_dna(0x51A2_0010, 1200);
    let r1 = s[1100..1200].to_vec();
    let r2 = random_dna(0x51A2_0011, 36);
    let pe2 = make_pool(&[(r1, r2)]);
    let sr2 = make_sr_pool(&[]);
    let seeds2 = vec![seed(0, s.clone())];
    let uniq2 = SeedUniqIndex::build(&seeds2).expect("uniq2");
    let dock2 = SeedDockIndex::build_from_uniq(&seeds2, &uniq2).expect("dock2");
    let keys2 = terminal_minimizer_keys_uncalibrated(&seeds2);
    let index2 = MinimizerIndex::build_for_seed_set(&pe2, &sr2, &keys2, MINIMIZER_MAX_FREQUENCY)
        .expect("index2");
    let res2 = run_local_extension_round(
        &pool4, &seeds2, &pe2, &sr2, &index2, &uniq2, &dock2, &cfg, None,
    )
    .expect("local round 2");
    assert_eq!(res2.walks_ok(), 0);
    assert!(res2.stop_counts.missing_support >= 1);
    for o in &res2.outcomes {
        assert_ne!(o.stop_reason.as_str(), "Docked");
        assert!(o.proposal.is_none());
    }
}

// ---------------------------------------------------------------------------
// S-U3: Gaussian tail, length-biased crossing moments, positive gap tests
// ---------------------------------------------------------------------------

#[test]
fn s_u3_gaussian_tail_and_length_biased_crossing_moments() {
    // z=0 exact standardized crossing moments.
    let m0 = crossing_moments_for_z(0.0, 1.0, 1.0, 0.0).expect("z=0 moments");
    let expected_mean = (std::f64::consts::PI / 2.0).sqrt();
    let expected_var = 2.0 - std::f64::consts::PI / 2.0;
    assert!((m0.standardized_mean() - expected_mean).abs() < 1e-9);
    assert!((m0.standardized_variance() - expected_var).abs() < 1e-9);
    // Tail stability and symmetry.
    let q1 = q_function(1.0).expect("Q(1)");
    let qm1 = q_function(-1.0).expect("Q(-1)");
    assert!((q1 + qm1 - 1.0).abs() < 1e-12);
    let q2 = q_function(2.0).expect("Q(2) series");
    let q2b = q_function(2.0001).expect("Q(2.0001) CF");
    assert!((q2 - q2b).abs() < 1e-4);
    let q5 = q_function(5.0).expect("Q(5)");
    assert!(q5 > 0.0 && q5 < 1e-6);
    assert!(q_function(8.0).is_err(), "Q(8) < 1e-12 rejected");
    // z > 2 continued fraction and negative z moments remain finite.
    for z in [-4.0f64, -1.0, 0.0, 1.0, 2.0, 3.0, 5.0] {
        let m = crossing_moments_for_z(500.0, 40.0, 10.0, z).expect("moments");
        assert!(m.e_cross.is_finite() && m.v_cross.is_finite());
        assert!(m.q >= 1e-12);
        assert!(m.n_exp > 0.0);
        assert!(m.n_min >= 3);
    }
    // Frozen examples: N_exp=235 -> 118 and 511 -> 256.
    let calc_nmin = |n_exp: f64| -> u64 {
        let v_n = n_exp + (0.25 * n_exp) * (0.25 * n_exp);
        let v = 3.0f64
            .max((n_exp - 2.0 * v_n.sqrt()).ceil())
            .max((0.5 * n_exp).ceil());
        v as u64
    };
    assert_eq!(calc_nmin(235.0), 118);
    assert_eq!(calc_nmin(511.0), 256);
}

struct BridgeFixture {
    seeds: Vec<SeedSeq>,
    pe: PackedPePool,
    sr: PackedSuperReadPool,
    uniq: SeedUniqIndex,
    calib: InsertCalibration,
    candidate: JoinCandidate,
}

#[derive(Clone, Copy)]
struct FixtureOptions {
    crossing_count: usize,
    include_middle_bridge_tile: bool,
    alt_competitor_pairs: usize,
    target_competitor_pairs: usize,
    mismatched_crossing_pairs: usize,
    discordant_pairs: usize,
    repeat_len: Option<usize>,
    repeat_high_depth_pairs: usize,
    repeat_flank_depth_pairs: usize,
    circular_repeat_seed: bool,
    unrelated_seed_discordant_pairs: usize,
    source_outside_window_pairs: usize,
    target_outside_window_pairs: usize,
    rf_inverted_pairs: usize,
}

impl Default for FixtureOptions {
    fn default() -> Self {
        Self {
            crossing_count: 30,
            include_middle_bridge_tile: true,
            alt_competitor_pairs: 0,
            target_competitor_pairs: 0,
            mismatched_crossing_pairs: 0,
            discordant_pairs: 0,
            repeat_len: None,
            repeat_high_depth_pairs: 0,
            repeat_flank_depth_pairs: 0,
            circular_repeat_seed: false,
            unrelated_seed_discordant_pairs: 0,
            source_outside_window_pairs: 0,
            target_outside_window_pairs: 0,
            rf_inverted_pairs: 0,
        }
    }
}

fn build_bridge_fixture(tag: u64, opts: FixtureOptions) -> BridgeFixture {
    let a = random_dna(tag ^ 0xA1, 1600);
    let b = random_dna(tag ^ 0xB2, 1600);
    let gap = 450usize;
    let mut j = random_dna(tag ^ 0xC3, gap);
    let mut c_repeat_seq: Option<(Vec<u8>, usize, usize)> = None;
    if let Some(rep_len) = opts.repeat_len {
        let r = random_dna(tag ^ 0xD4, rep_len);
        let j_off = 155usize;
        j[j_off..j_off + rep_len].copy_from_slice(&r);
        let mut c = random_dna(tag ^ 0xE5, 1600);
        let c_off = if opts.circular_repeat_seed {
            c.len() - 10
        } else {
            700usize
        };
        if opts.circular_repeat_seed {
            let c_len = c.len();
            for i in 0..rep_len {
                c[(c_off + i) % c_len] = r[i];
            }
        } else {
            c[c_off..c_off + rep_len].copy_from_slice(&r);
        }
        c_repeat_seq = Some((c, c_off, rep_len));
    }
    let mut x = Vec::with_capacity(a.len() + j.len() + b.len());
    x.extend_from_slice(&a);
    x.extend_from_slice(&j);
    x.extend_from_slice(&b);
    let a0 = a.len();
    let b0 = a0 + j.len();

    let mut seeds = vec![seed(0, a.clone()), seed(1, b.clone())];
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let bg_copies = 16usize;

    // Background tiling of left A flank [a0-300, a0] and right B flank
    // [b0, b0+300].
    for &p in &[a0 - 300, a0 - 200] {
        for _ in 0..bg_copies {
            let fwd = a[p..p + 100].to_vec();
            let rev = reverse_complement_ascii(&a[p + 100..p + 200]);
            pairs.push((fwd, rev));
        }
    }
    for &p in &[0usize, 100usize] {
        for _ in 0..bg_copies {
            let fwd = b[p..p + 100].to_vec();
            let rev = reverse_complement_ascii(&b[p + 100..p + 200]);
            pairs.push((fwd, rev));
        }
    }
    // Bridge tiling [a0, b0].
    let bridge_tiles: Vec<usize> = if opts.include_middle_bridge_tile {
        vec![0, 100, 250]
    } else {
        vec![0, 250]
    };
    for &p in &bridge_tiles {
        for _ in 0..bg_copies {
            let fwd = j[p..p + 100].to_vec();
            let rev = reverse_complement_ascii(&j[p + 100..p + 200]);
            pairs.push((fwd, rev));
        }
    }
    // Junction-spanning pairs for both positive-gap junctions.
    for _ in 0..3 {
        let fwd = x[a0 - 50..a0 + 50].to_vec();
        let rev = reverse_complement_ascii(&x[a0 + 100..a0 + 200]);
        pairs.push((fwd, rev));
    }
    for _ in 0..3 {
        let fwd = x[b0 - 50..b0 + 50].to_vec();
        let rev = reverse_complement_ascii(&x[b0 + 100..b0 + 200]);
        pairs.push((fwd, rev));
    }
    // Crossing pairs (fully inside the exclusive flanks, 80 bp each).
    for _ in 0..opts.crossing_count {
        let fwd = a[a0 - 80..a0].to_vec();
        let rev = reverse_complement_ascii(&b[0..80]);
        pairs.push((fwd, rev));
    }
    // A target-side competitor D Right -> B Left adds Lock 3 `r_b` support.
    if opts.target_competitor_pairs > 0 {
        let d_seq = random_dna(tag ^ 0xA7, 1600);
        let d_id = seeds.len() as u32;
        seeds.push(seed(d_id, d_seq.clone()));
        for _ in 0..opts.target_competitor_pairs {
            let fwd = d_seq[1600 - 80..].to_vec();
            let rev = reverse_complement_ascii(&b[0..80]);
            pairs.push((fwd, rev));
        }
    }
    // Crossing pairs with 2 mismatches per 100 bp mate still align as unique
    // Collapsed x placements and contribute observed Lock 2 lengths, while
    // strict seed `unique_placement` rejects them from Lock 3 `s_a` support.
    for _ in 0..opts.mismatched_crossing_pairs {
        let mut left_oriented = a[a0 - 100..a0].to_vec();
        left_oriented[5] = flip_branch_base(left_oriented[5]);
        left_oriented[6] = flip_branch_base(left_oriented[6]);
        let mut right_oriented = b[0..100].to_vec();
        right_oriented[5] = flip_branch_base(right_oriented[5]);
        right_oriented[6] = flip_branch_base(right_oriented[6]);
        pairs.push((left_oriented, reverse_complement_ascii(&right_oriented)));
    }
    // Discordant same-orientation Collapsed pairs inside the bridge window.
    if opts.discordant_pairs > 0 {
        for _ in 0..opts.discordant_pairs {
            pairs.push((j[100..180].to_vec(), j[200..280].to_vec()));
        }
    }
    // Alternative competitor seed C and pairs A Right -> C Left.
    if opts.alt_competitor_pairs > 0 {
        let c_alt = random_dna(tag ^ 0xF6, 1600);
        seeds.push(seed(2, c_alt.clone()));
        for _ in 0..opts.alt_competitor_pairs {
            let fwd = a[a0 - 80..a0].to_vec();
            let rev = reverse_complement_ascii(&c_alt[0..80]);
            pairs.push((fwd, rev));
        }
    }
    if let Some((c, c_off, rep_len)) = &c_repeat_seq {
        let c_id = seeds.len() as u32;
        let mut c_seed = seed(c_id, c.clone());
        c_seed.k_origin = 151;
        c_seed.is_circular = opts.circular_repeat_seed;
        seeds.push(c_seed);
        if opts.repeat_high_depth_pairs > 0 {
            let r: Vec<u8> = (0..*rep_len).map(|i| c[(*c_off + i) % c.len()]).collect();
            let dummy = random_dna(tag ^ 0x77, 40);
            for _ in 0..opts.repeat_high_depth_pairs {
                pairs.push((r.clone(), dummy.clone()));
            }
        }
        if opts.repeat_flank_depth_pairs > 0 {
            if opts.circular_repeat_seed {
                // Origin-spanning 200 bp read covers both circular flank
                // baselines and all 30 wraparound 31-mers `[len-30, len)`.
                let origin_read: Vec<u8> = ((c.len() - 100)..(c.len() + 100))
                    .map(|p| c[p % c.len()])
                    .collect();
                let dummy = random_dna(tag ^ 0x78, 40);
                for _ in 0..opts.repeat_flank_depth_pairs {
                    pairs.push((origin_read.clone(), dummy.clone()));
                }
            } else {
                for _ in 0..opts.repeat_flank_depth_pairs {
                    pairs.push((c[..100].to_vec(), c[1500..1600].to_vec()));
                }
            }
        }
    }

    if opts.unrelated_seed_discordant_pairs > 0 {
        let c = random_dna(tag ^ 0x5A, 1600);
        let c_id = seeds.len() as u32;
        seeds.push(seed(c_id, c.clone()));
        for _ in 0..opts.unrelated_seed_discordant_pairs {
            pairs.push((j[100..180].to_vec(), c[0..80].to_vec()));
        }
    }
    for _ in 0..opts.source_outside_window_pairs {
        // A mate lies outside the 300 bp validation window; source_seed A is
        // excluded from PlacementEngine so it must remain Collapsed on x_seq
        // and concordant with the in-window reverse mate.
        pairs.push((
            a[1200..1280].to_vec(),
            reverse_complement_ascii(&j[100..180]),
        ));
    }
    for _ in 0..opts.target_outside_window_pairs {
        // B mate lies outside the 300 bp validation window; target_seed B is
        // excluded and remains Collapsed-concordant with the in-window mate.
        pairs.push((
            j[100..180].to_vec(),
            reverse_complement_ascii(&b[1000..1080]),
        ));
    }
    for _ in 0..opts.rf_inverted_pairs {
        // Opposite orientations with forward start > reverse start.
        pairs.push((reverse_complement_ascii(&j[100..180]), j[200..280].to_vec()));
    }

    let pe = make_pool(&pairs);
    let sr = make_sr_pool(&[]);
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq");
    let calib = InsertCalibration {
        mu: 520.0,
        sigma: 40.0,
        rho: 20.0,
        m: 680,
        eligible_pairs: 1000,
        domain_bases: 100_000,
        ..InsertCalibration::default()
    };
    let candidate = JoinCandidate {
        source_end: SeedEnd::new(0, TerminusSide::Right),
        target_end: SeedEnd::new(1, TerminusSide::Left),
        gap: gap as i64,
        bridge: j,
        one_sided: false,
    };
    BridgeFixture {
        seeds,
        pe,
        sr,
        uniq,
        calib,
        candidate,
    }
}

#[test]
fn s_u3_positive_450_gap_accepted_and_1500_false_bridge_rejected() {
    let fx = build_bridge_fixture(0x4500_0001, FixtureOptions::default());
    let ver = verify_join(
        &fx.seeds,
        &fx.pe,
        &fx.sr,
        &fx.uniq,
        &fx.calib,
        &fx.candidate,
    )
    .expect("verify_join");
    assert!(
        ver.accepted,
        "450 bp positive gap must be accepted; rejection={:?} g_eff={} n_obs={} med={:?}",
        ver.rejection, ver.g_eff, ver.n_obs, ver.median_l_obs
    );
    assert_eq!(ver.g_eff, 450.0);
    assert!(ver.n_obs >= 30);
    assert_eq!(ver.junction_supports.len(), 2);

    let mut bad = fx.candidate.clone();
    bad.gap = 1500;
    bad.bridge = random_dna(0x1500_0001, 1500);
    let ver_bad =
        verify_join(&fx.seeds, &fx.pe, &fx.sr, &fx.uniq, &fx.calib, &bad).expect("verify bad");
    assert!(!ver_bad.accepted);
    assert_eq!(ver_bad.rejection, Some("Lock2MomentsRejected"));
}

// ---------------------------------------------------------------------------
// S-U5: short-fragment quarantine, docking index exclusion, rollback
// ---------------------------------------------------------------------------

#[test]
fn s_u5_short_fragments_excluded_from_dock_index_and_relay() {
    let active = random_dna(0x5000_0001, 1200);
    let short357 = random_dna(0x5000_0002, 357);
    let short999 = random_dna(0x5000_0003, 999);
    let seeds = vec![
        seed(0, active.clone()),
        SeedSeq::new(1, short357.clone(), false, 3, 127, 3),
        SeedSeq::new(2, short999.clone(), false, 3, 127, 3),
    ];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq");
    let dock = SeedDockIndex::build_from_uniq(&seeds, &uniq).expect("dock");
    assert!(!dock.is_empty());
    assert!(
        dock.anchors().iter().all(|a| a.seed_id == 0),
        "only >=1,000 bp linear seeds may contribute docking anchors"
    );
    // 357 bp unitig_68 has no docking anchors and no local-extension task.
    let pe = make_pool(&[]);
    let sr = make_sr_pool(&[]);
    let keys = terminal_minimizer_keys_uncalibrated(&seeds[..1]);
    let index = MinimizerIndex::build_for_seed_set(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY)
        .expect("index");
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("pool");
    let res = run_local_extension_round(
        &pool,
        &seeds,
        &pe,
        &sr,
        &index,
        &uniq,
        &dock,
        &LocalExtensionConfig::for_tests(),
        None,
    )
    .expect("round");
    assert!(res.outcomes.iter().all(|o| o.source_end.seed_id == 0));
    assert_eq!(res.walks_ok(), 0);
    assert_eq!(res.outcomes.len(), 2);
}

#[test]
fn s_u5_undocked_repeat_tail_rolls_back_completely() {
    let a = random_dna(0x5100_0001, 1200);
    let tail = random_dna(0x5100_0002, 150);
    let mut ev = Vec::new();
    ev.extend_from_slice(&a[900..1200]);
    ev.extend_from_slice(&tail);
    let dummy = random_dna(0x5100_0003, 36);
    let mut pairs = Vec::new();
    let mut srs = Vec::new();
    for pid in 0..3u32 {
        pairs.push((ev.clone(), dummy.clone()));
        srs.push((pid, ev.clone()));
    }
    let pe = make_pool(&pairs);
    let sr = make_sr_pool(&srs);
    let seeds = vec![seed(0, a.clone())];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq");
    let dock = SeedDockIndex::build_from_uniq(&seeds, &uniq).expect("dock");
    let keys = terminal_minimizer_keys_uncalibrated(&seeds);
    let index = MinimizerIndex::build_for_seed_set(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY)
        .expect("index");
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("pool");
    let res = run_local_extension_round(
        &pool,
        &seeds,
        &pe,
        &sr,
        &index,
        &uniq,
        &dock,
        &LocalExtensionConfig::for_tests(),
        None,
    )
    .expect("round");
    assert_eq!(res.walks_ok(), 0);
    let a_right = res
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A right");
    assert!(
        a_right.extension_bases > 0,
        "walk extended into repeat tail"
    );
    assert!(a_right.proposal.is_none());
    assert_ne!(a_right.stop_reason.as_str(), "Docked");
    // Rollback: original accepted seed is byte-identical.
    assert_eq!(seeds[0].seq, a);
    let specs = vec![FinalContigSpec {
        seq: seeds[0].seq.clone(),
        is_circular: false,
        closure_support: 10,
        coverage: 5.0,
        provenance_id: 0,
    }];
    let graph = build_final_graph(&specs).expect("graph");
    assert_eq!(graph.nodes.len(), 1);
    let got = graph.get_unitig_seq(0);
    assert!(
        got == a || got == reverse_complement_ascii(&a),
        "final linear contig must equal original seed or its canonical RC"
    );
}

// ---------------------------------------------------------------------------
// S-U6: locks, competition, inversion, coverage hole, circles, RT-S0-10
// ---------------------------------------------------------------------------

#[test]
fn s_u6_competition_25_percent_and_inversion_veto() {
    let fx = build_bridge_fixture(
        0x6000_0001,
        FixtureOptions {
            crossing_count: 24,
            alt_competitor_pairs: 6,
            ..Default::default()
        },
    );
    let uniq = SeedUniqIndex::build(&fx.seeds).expect("uniq");
    let (s, r) = competition_support_for_endpoint(
        SeedEnd::new(0, TerminusSide::Right),
        SeedEnd::new(1, TerminusSide::Left),
        fx.candidate.gap,
        &fx.seeds,
        &fx.pe,
        &uniq,
        &fx.calib,
    );
    assert_eq!(s, 24);
    assert_eq!(r, 6);
    assert!((r as u128) * 4 >= s as u128, "exactly 25% veto");
    let ver =
        verify_join(&fx.seeds, &fx.pe, &fx.sr, &uniq, &fx.calib, &fx.candidate).expect("verify");
    assert!(!ver.accepted);
    assert_eq!(ver.rejection, Some("Lock3CompetitionSource"));

    // Lock 1 inversion / same-end self proposal rejected.
    let inv = DockProposal {
        source_end: SeedEnd::new(0, TerminusSide::Right),
        target_end: SeedEnd::new(0, TerminusSide::Right),
        gap: 0,
        bridge: Vec::new(),
        agreement_bases: 100,
        unique_anchors: 2,
    };
    let rev = DockProposal {
        source_end: SeedEnd::new(0, TerminusSide::Right),
        target_end: SeedEnd::new(0, TerminusSide::Right),
        gap: 0,
        bridge: Vec::new(),
        agreement_bases: 100,
        unique_anchors: 2,
    };
    assert!(check_reciprocal(&inv, &rev).is_none());
    let fx2 = build_bridge_fixture(0x6000_0002, FixtureOptions::default());
    let uniq2 = SeedUniqIndex::build(&fx2.seeds).expect("uniq2");
    let bad_self = JoinCandidate {
        source_end: SeedEnd::new(0, TerminusSide::Right),
        target_end: SeedEnd::new(0, TerminusSide::Right),
        gap: 0,
        bridge: Vec::new(),
        one_sided: false,
    };
    let ver_self = verify_join(&fx2.seeds, &fx2.pe, &fx2.sr, &uniq2, &fx2.calib, &bad_self)
        .expect("verify self inversion");
    assert!(!ver_self.accepted);
    assert_eq!(ver_self.rejection, Some("Lock1SameEnd"));
}

#[test]
fn s_u6_coverage_hole_veto() {
    let fx = build_bridge_fixture(
        0x6100_0001,
        FixtureOptions {
            include_middle_bridge_tile: false,
            ..Default::default()
        },
    );
    let ver = verify_join(
        &fx.seeds,
        &fx.pe,
        &fx.sr,
        &fx.uniq,
        &fx.calib,
        &fx.candidate,
    )
    .expect("verify hole");
    assert!(!ver.accepted);
    assert_eq!(ver.rejection, Some("Lock4CoverageHole"));
}

#[test]
fn s_u6_circle_symmetric_zero_overlap_gfa_links() {
    let circle = SeedSeq::new(0, random_dna(0x6200_0001, 1200), true, 17, 51, 20);
    let specs = vec![FinalContigSpec {
        seq: circle.seq.clone(),
        is_circular: true,
        closure_support: 17,
        coverage: 20.0,
        provenance_id: 0,
    }];
    let graph = build_final_graph(&specs).expect("final graph");
    assert_eq!(graph.nodes.len(), 1);
    let node = &graph.nodes[0];
    assert!(node.is_circular);
    assert_eq!(node.edges_fwd.len(), 1);
    assert_eq!(node.edges_rev.len(), 1);
    assert_eq!(node.edges_fwd[0].overlap_k, 0);
    assert_eq!(node.edges_rev[0].overlap_k, 0);
    assert_eq!(
        node.edges_fwd[0].target,
        fastbact::graph::cdbg::DirUnitigId::new(0, false)
    );
    assert_eq!(
        node.edges_rev[0].target,
        fastbact::graph::cdbg::DirUnitigId::new(0, true)
    );
    assert_eq!(node.edges_fwd[0].support, node.edges_rev[0].support);
    assert_eq!(node.edges_fwd[0].support, 17);
    let contigs = curate_contigs(&graph, 500, 1.0);
    assert!(contigs.len() == 1 && contigs[0].is_circular);
    let dir = test_dir("circle_gfa");
    write_outputs(&graph, &contigs, &dir).expect("write outputs");
    let gfa = std::fs::read_to_string(dir.join("assembly_graph.gfa")).expect("read gfa");
    assert!(
        gfa.lines()
            .filter(|l| l.starts_with("L\t") && l.contains("\t0M"))
            .count()
            == 1
    );
    assert!(gfa.contains("L\tcontig_1\t+\tcontig_1\t+\t0M"));
}

#[test]
fn s_u6_rt_s0_10_two_copy_repeat_k31_provenance_exempts_127_150bp() {
    let repeat_len = 140usize; // 127..150 sibling case
    let fx = build_bridge_fixture(
        0x6300_0001,
        FixtureOptions {
            crossing_count: 30,
            repeat_len: Some(repeat_len),
            repeat_high_depth_pairs: 12,
            repeat_flank_depth_pairs: 4,
            ..Default::default()
        },
    );
    // Seed C carrying the repeat is an S1 k=151 seed (k_origin=151).
    assert!(fx.seeds.iter().any(|s| s.k_origin == 151));
    let ver = verify_join(
        &fx.seeds,
        &fx.pe,
        &fx.sr,
        &fx.uniq,
        &fx.calib,
        &fx.candidate,
    )
    .expect("verify rt-s0-10");
    assert!(
        ver.accepted,
        "verified 2-copy repeat must be exempt under RT-S0-10; rejection={:?}",
        ver.rejection
    );
    assert!(ver.repeat_exemptions >= 1);
    assert_eq!(ver.duplication_candidates, 0);

    // Sibling repeat case in the same 127..150 bp window after a round
    // snapshot rebuild: the exact k=31 depth profile against the unique-flank
    // baseline still governs exemption (no missing merged-bridge high-k
    // provenance dependency).
    let fx2 = build_bridge_fixture(
        0x6300_0002,
        FixtureOptions {
            crossing_count: 30,
            repeat_len: Some(145),
            repeat_high_depth_pairs: 12,
            repeat_flank_depth_pairs: 4,
            ..Default::default()
        },
    );
    let uniq2 = SeedUniqIndex::build(&fx2.seeds).expect("uniq round2");
    let ver2 = verify_join(
        &fx2.seeds,
        &fx2.pe,
        &fx2.sr,
        &uniq2,
        &fx2.calib,
        &fx2.candidate,
    )
    .expect("verify sibling round2");
    assert!(
        ver2.accepted,
        "Round-2 sibling repeat exemption must remain valid; rejection={:?}",
        ver2.rejection
    );
    assert!(ver2.repeat_exemptions >= 1);
}

fn build_raw_sample_floor_fixture(tag: u64, sampled_crossing_count: usize) -> BridgeFixture {
    // 6x Horvitz-Thompson subsampling multiplier: 24,576 candidate pairs are
    // deterministically subsampled to MAX_VERIFY_CANDIDATE_PAIRS = 4,096.
    const SAMPLE_CAP: usize = 4_096;
    const TOTAL_PAIRS: usize = 6 * SAMPLE_CAP;
    let a = random_dna(tag ^ 0xA1, 1600);
    let b = random_dna(tag ^ 0xB2, 1600);
    let gap = 450usize;
    let j = random_dna(tag ^ 0xC3, gap);
    let a0 = a.len();
    // True crossing pair inside the exclusive flanks (observed outer length
    // 610 bp, matching the calibrated crossing moments).
    let crossing_r1 = a[a0 - 80..a0].to_vec();
    let crossing_r2 = reverse_complement_ascii(&b[0..80]);
    // Filler pair tiling left flank seed A only. Both mates are candidate
    // postings in the validation window but cannot satisfy right_intersection
    // >= 62 against x_b, so no filler pair contributes an observed length.
    let filler_r1 = a[a0 - 200..a0 - 100].to_vec();
    let filler_r2 = reverse_complement_ascii(&a[a0 - 100..a0]);
    // Deterministic subsampling retains the 4,096 pids with smallest
    // mix64(pid); place crossing pairs at the first `sampled_crossing_count`
    // retained pids so the sampled raw crossing count is exact.
    let mut ranked: Vec<(u64, u32)> = (0..TOTAL_PAIRS as u32)
        .map(|pid| (mix64(pid as u64), pid))
        .collect();
    ranked.sort_unstable();
    let mut crossing_pids: Vec<u32> = ranked[..sampled_crossing_count]
        .iter()
        .map(|&(_, pid)| pid)
        .collect();
    crossing_pids.sort_unstable();
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(TOTAL_PAIRS);
    for pid in 0..TOTAL_PAIRS as u32 {
        if crossing_pids.binary_search(&pid).is_ok() {
            pairs.push((crossing_r1.clone(), crossing_r2.clone()));
        } else {
            pairs.push((filler_r1.clone(), filler_r2.clone()));
        }
    }
    let pe = make_pool(&pairs);
    let sr = make_sr_pool(&[]);
    // Keep the validation posting cap above the shared-key posting frequency
    // so all 24,576 filler pairs are collected as candidate pairs.
    let seeds = vec![
        SeedSeq::new(0, a, false, 10, 127, 10_000),
        SeedSeq::new(1, b, false, 10, 127, 10_000),
    ];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq raw floor");
    let calib = InsertCalibration {
        mu: 520.0,
        sigma: 40.0,
        rho: 2.0, // Length-biased n_min floor = 3.
        m: 680,
        eligible_pairs: 1000,
        domain_bases: 100_000,
        ..InsertCalibration::default()
    };
    let candidate = JoinCandidate {
        source_end: SeedEnd::new(0, TerminusSide::Right),
        target_end: SeedEnd::new(1, TerminusSide::Left),
        gap: gap as i64,
        bridge: j,
        one_sided: false,
    };
    BridgeFixture {
        seeds,
        pe,
        sr,
        uniq,
        calib,
        candidate,
    }
}

#[test]
fn s_u6_lock2_raw_sample_floor_rejects_under_6x_upscaling() {
    for sampled in [1usize, 2] {
        let fx = build_raw_sample_floor_fixture(0x6400_0000 + sampled as u64, sampled);
        let ver = verify_join(
            &fx.seeds,
            &fx.pe,
            &fx.sr,
            &fx.uniq,
            &fx.calib,
            &fx.candidate,
        )
        .expect("verify raw sample floor");
        assert!(!ver.accepted, "raw n_obs_sample={sampled} must be rejected");
        assert_eq!(ver.rejection, Some("Lock2RawSampleBelowMinimum"));
        assert_eq!(ver.n_obs, sampled as u64);
        assert_eq!(ver.candidate_pairs, 4_096);
        assert_eq!(ver.candidate_pairs_total, 24_576);
        assert!(ver.subsampled_pairs);
    }
}

// ---------------------------------------------------------------------------
// S-U7: 4-thread vs 8-thread deterministic synthetic S2 run
// ---------------------------------------------------------------------------

fn write_spill_from_pairs(dir: &Path, pairs: &[(Vec<u8>, Vec<u8>)]) -> TempSpillFile {
    let mut spill = TempSpillFile::create(dir).expect("spill create");
    let refs: Vec<(&[u8], &[u8])> = pairs
        .iter()
        .map(|(a, b)| (a.as_slice(), b.as_slice()))
        .collect();
    let totals = SpillTotals::from_pairs(&refs).expect("spill totals");
    let mut writer = SpillWriter::new(spill.file_mut(), totals).expect("spill writer");
    for (r1, r2) in pairs {
        writer.write_pair(r1, r2).expect("write pair");
    }
    writer.finish().expect("finish spill");
    spill.refresh_len().expect("refresh");
    spill
}

fn sha256_file(path: &Path) -> String {
    let data = std::fs::read(path).expect("read file for sha");
    let mut hasher = Sha256::new();
    hasher.update(&data);
    format!("{:x}", hasher.finalize())
}

fn run_synthetic_s2_rounds_for_threads(threads: usize) -> (String, String) {
    let dir = test_dir(&format!("s_u7_t{}", threads));
    let a = random_dna(0x7000_0001, 1200);
    let fwd = a[400..500].to_vec();
    let rev = reverse_complement_ascii(&a[600..700]);
    let mut pairs = Vec::new();
    for _ in 0..24 {
        pairs.push((fwd.clone(), rev.clone()));
    }
    let pe_pool = make_pool(&pairs);
    let sr_pool = make_sr_pool(&[]);
    let seeds = vec![seed(0, a.clone())];
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("thread pool");
    let mut cfg = S2Config::for_tests();
    cfg.num_rounds = 3;
    let outcome = fastbact::engine_v2::bridge_verify::run_s2_rounds(
        &pool,
        seeds,
        &[],
        &pe_pool,
        &sr_pool,
        &cfg,
    )
    .expect("s2 rounds");
    assert!(!outcome.seeds.is_empty());
    let mut spill = write_spill_from_pairs(&dir, &pairs);
    let outdir = dir.join("out");
    let _ = std::fs::create_dir_all(&outdir);
    finalize_and_write(
        outcome.seeds,
        pe_pool,
        &mut spill,
        500usize,
        1.0,
        true,
        &outdir,
    )
    .expect("finalize");
    let fa_hash = sha256_file(&outdir.join("contigs.fa"));
    let gfa_hash = sha256_file(&outdir.join("assembly_graph.gfa"));
    (fa_hash, gfa_hash)
}

#[test]
fn s_u7_four_threads_and_eight_threads_identical_sha256() {
    let (fa4, gfa4) = run_synthetic_s2_rounds_for_threads(4);
    let (fa8, gfa8) = run_synthetic_s2_rounds_for_threads(8);
    assert_eq!(fa4, fa8, "FASTA SHA-256 must be thread-independent");
    assert_eq!(gfa4, gfa8, "GFA SHA-256 must be thread-independent");
}

#[test]
fn s_u7_high_depth_600x_subsampling_no_walk_abort_and_deterministic() {
    // 600x-like high depth: 3 disjoint terminal-window cohorts x 5,600 pairs
    // = 16,800 eligible candidate pairs (> MAX_TASK_SOURCE_PAIRS = 16,384),
    // while each minimizer key frequency (5,600) stays under the 8,192
    // recruitment CSR frequency ceiling.
    let a = random_dna(0x7200_0001, 1200);
    let dummy = random_dna(0x7200_0002, 101);
    let offsets = [700usize, 850, 1100];
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for &off in &offsets {
        let r1 = a[off..off + 100].to_vec();
        for _ in 0..5_600 {
            pairs.push((r1.clone(), dummy.clone()));
        }
    }
    assert_eq!(pairs.len(), 16_800);
    let pe = make_pool(&pairs);
    let sr = make_sr_pool(&[]);
    let seeds = vec![seed(0, a.clone())];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq");
    let dock = SeedDockIndex::build_from_uniq(&seeds, &uniq).expect("dock");
    let keys = terminal_minimizer_keys_uncalibrated(&seeds);
    let index = MinimizerIndex::build_for_seed_set(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY)
        .expect("minimizer index");
    let cfg = LocalExtensionConfig::for_tests();
    let run_with = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("pool");
        run_local_extension_round(&pool, &seeds, &pe, &sr, &index, &uniq, &dock, &cfg, None)
            .expect("high-depth local extension round")
    };
    let res4 = run_with(4);
    let res8 = run_with(8);
    let high_depth = res4
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A right outcome");
    assert!(
        high_depth.recruited_pairs >= 10_000 && high_depth.recruited_pairs <= 12_288,
        "high-depth task must subsample to safe target 10,000..=12,288 pairs, got {}",
        high_depth.recruited_pairs
    );
    assert!(
        high_depth.max_k_loc > 0 && high_depth.graph_vertices > 0,
        "walk must still run on uniformly subsampled evidence (no walk_ms=0 abort): \
         max_k_loc={} graph_vertices={} stop={}",
        high_depth.max_k_loc,
        high_depth.graph_vertices,
        high_depth.stop_reason.as_str()
    );
    assert_ne!(high_depth.stop_reason.as_str(), "ScratchLimit");
    assert_eq!(
        format!("{:?}", res4.outcomes),
        format!("{:?}", res8.outcomes),
        "high-depth subsampled round must be 100% deterministic across 4t vs 8t"
    );
    assert_eq!(res4.stop_counts, res8.stop_counts);
}

#[test]
fn s_u7_saturated_task_stops_without_ghost_pass_and_is_thread_deterministic() {
    // Saturation fixture: pass 1 finds 240 eligible candidate pairs against a
    // configured safe target of 64, admits exactly 64, and the walk stops with
    // a retryable reason (no outgoing support beyond the seed terminus).  The
    // task must stop on pass 1 instead of scheduling a pass 2 that admits 0
    // pairs and re-walks identical recruited_pairs.
    let a = random_dna(0x7300_0001, 1200);
    let dummy = random_dna(0x7300_0002, 101);
    let offsets = [700usize, 850, 1100];
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for &off in &offsets {
        let r1 = a[off..off + 100].to_vec();
        for _ in 0..80 {
            pairs.push((r1.clone(), dummy.clone()));
        }
    }
    assert_eq!(pairs.len(), 240);
    let pe = make_pool(&pairs);
    let sr = make_sr_pool(&[]);
    let seeds = vec![seed(0, a)];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq");
    let dock = SeedDockIndex::build_from_uniq(&seeds, &uniq).expect("dock");
    let keys = terminal_minimizer_keys_uncalibrated(&seeds);
    let index = MinimizerIndex::build_for_seed_set(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY)
        .expect("minimizer index");
    let mut cfg = LocalExtensionConfig::for_tests();
    cfg.max_source_pairs = 64;
    let run_with = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("pool");
        run_local_extension_round(&pool, &seeds, &pe, &sr, &index, &uniq, &dock, &cfg, None)
            .expect("saturated local extension round")
    };
    let res4 = run_with(4);
    let res8 = run_with(8);
    let right4 = res4
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A right outcome");
    assert_eq!(
        right4.recruited_pairs, 64,
        "saturated task must cap at the configured safe target"
    );
    assert_eq!(
        right4.pass_count, 1,
        "saturated task must finalize on the saturation pass, not schedule a 0-progress ghost pass"
    );
    assert!(
        matches!(
            right4.stop_reason,
            StopReason::MissingSupport | StopReason::AmbiguousBranch | StopReason::NoFeasibleK
        ),
        "fixture walk must end with a retryable stop, got {}",
        right4.stop_reason.as_str()
    );
    assert_eq!(
        format!("{:?}", res4.outcomes),
        format!("{:?}", res8.outcomes),
        "saturated task stop must be deterministic across 4t vs 8t"
    );
    assert_eq!(res4.stop_counts, res8.stop_counts);
}

#[test]
fn s_u6_high_frequency_repeat_k31_100_bridges_perf_under_2s_and_locks_preserved() {
    // Perf fixture: high-frequency repeat k=31 anchors appear:
    //   1) 600 times in the PE pool (ValidationIndex posting > 256 cap),
    //   2) >64 times inside seed C (GlobalSeedAnchorIndex repeat filter).
    // 100 candidate bridges inject the repeat k-mers.  The shared round must
    // filter them, finish in <2s (even test profile), and preserve Lock 1-4
    // rejection semantics.
    let repeat = random_dna(0x7B00_0001, 140);
    let a = random_dna(0x7B00_0002, 1600);
    let b = random_dna(0x7B00_0003, 1600);
    let r31 = repeat[..31].to_vec();
    let sep = random_dna(0x7B00_0004, 10);
    let mut c_seq = Vec::with_capacity(70 * (31 + sep.len()));
    for _ in 0..70 {
        c_seq.extend_from_slice(&r31);
        c_seq.extend_from_slice(&sep);
    }
    let seeds = vec![
        seed(0, a.clone()),
        seed(1, b.clone()),
        seed(2, c_seq.clone()),
    ];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq");
    let dummy = random_dna(0x7B00_0005, 101);
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..600 {
        pairs.push((repeat.clone(), dummy.clone()));
    }
    let pe = make_pool(&pairs);
    let sr = make_sr_pool(&[]);
    let calib = InsertCalibration {
        mu: 520.0,
        sigma: 40.0,
        rho: 20.0,
        m: 680,
        eligible_pairs: 1000,
        domain_bases: 100_000,
        ..InsertCalibration::default()
    };
    let mut candidates: Vec<JoinCandidate> = Vec::with_capacity(100);
    for i in 0..100u32 {
        let mut bridge = Vec::with_capacity(450);
        while bridge.len() < 450 {
            bridge.extend_from_slice(&repeat);
        }
        bridge.truncate(450);
        let tag = random_dna(0x7C00_0000 + i as u64, 6);
        bridge[..6].copy_from_slice(&tag);
        candidates.push(JoinCandidate {
            source_end: SeedEnd::new(0, TerminusSide::Right),
            target_end: SeedEnd::new(1, TerminusSide::Left),
            gap: 450,
            bridge,
            one_sided: false,
        });
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .expect("pool");
    let t0 = Instant::now();
    let report = verify_join_batch(&pool, &seeds, &pe, &sr, &uniq, &calib, &candidates)
        .expect("verify batch");
    let elapsed = t0.elapsed();
    assert!(
        elapsed < Duration::from_secs(2),
        "100-candidate repeat-loaded verify round took {:?} (must be <2s)",
        elapsed
    );
    assert_eq!(report.verifications.len(), 100);
    assert!(
        report.filtered_repeat_keys > 0,
        "ValidationIndex repeat keys must be filtered"
    );
    assert!(
        report.seed_filtered_repeat_keys > 0,
        "GlobalSeedAnchorIndex repeat keys must be filtered"
    );
    assert_eq!(report.lock2_rej, 100);
    assert_eq!(report.lock4_pass, 0);
    for ver in &report.verifications {
        assert!(!ver.accepted);
        assert_eq!(ver.candidate_pairs, 0);
        assert_eq!(ver.rejection, Some("Lock2RawSampleBelowMinimum"));
    }

    // Lock 1-4 rejection correctness preserved on the standard fixture.
    let fx = build_bridge_fixture(0x7D00_0001, FixtureOptions::default());
    let ver_ok = verify_join(
        &fx.seeds,
        &fx.pe,
        &fx.sr,
        &fx.uniq,
        &fx.calib,
        &fx.candidate,
    )
    .expect("valid verify");
    assert!(ver_ok.accepted, "valid fixture join must remain accepted");

    let bad_self = JoinCandidate {
        source_end: SeedEnd::new(0, TerminusSide::Right),
        target_end: SeedEnd::new(0, TerminusSide::Right),
        gap: 0,
        bridge: Vec::new(),
        one_sided: false,
    };
    let ver_lock1 = verify_join(&fx.seeds, &fx.pe, &fx.sr, &fx.uniq, &fx.calib, &bad_self)
        .expect("lock1 verify");
    assert_eq!(ver_lock1.rejection, Some("Lock1SameEnd"));

    let mut bad_gap = fx.candidate.clone();
    bad_gap.gap = 1500;
    bad_gap.bridge = random_dna(0x7D00_0002, 1500);
    let ver_lock2 = verify_join(&fx.seeds, &fx.pe, &fx.sr, &fx.uniq, &fx.calib, &bad_gap)
        .expect("lock2 verify");
    assert_eq!(ver_lock2.rejection, Some("Lock2MomentsRejected"));

    let fx_comp = build_bridge_fixture(
        0x7D00_0003,
        FixtureOptions {
            crossing_count: 24,
            alt_competitor_pairs: 6,
            ..Default::default()
        },
    );
    let ver_lock3 = verify_join(
        &fx_comp.seeds,
        &fx_comp.pe,
        &fx_comp.sr,
        &fx_comp.uniq,
        &fx_comp.calib,
        &fx_comp.candidate,
    )
    .expect("lock3 verify");
    assert_eq!(ver_lock3.rejection, Some("Lock3CompetitionSource"));

    let fx_hole = build_bridge_fixture(
        0x7D00_0004,
        FixtureOptions {
            include_middle_bridge_tile: false,
            ..Default::default()
        },
    );
    let ver_lock4 = verify_join(
        &fx_hole.seeds,
        &fx_hole.pe,
        &fx_hole.sr,
        &fx_hole.uniq,
        &fx_hole.calib,
        &fx_hole.candidate,
    )
    .expect("lock4 verify");
    assert_eq!(ver_lock4.rejection, Some("Lock4CoverageHole"));
}

#[test]
fn s_u7_calibration_helper_smoke() {
    // Direct calibration smoke test with unique inward same-seed pairs.
    let a = random_dna(0x7100_0001, 1600);
    let fwd = a[400..500].to_vec();
    let rev = reverse_complement_ascii(&a[600..700]);
    let mut pairs = Vec::new();
    for _ in 0..25 {
        pairs.push((fwd.clone(), rev.clone()));
    }
    let pe = make_pool(&pairs);
    let seeds = vec![seed(0, a)];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq");
    let calib = calibrate_insert(&pe, &seeds, &uniq, 20)
        .expect("calibrate")
        .expect("sufficient calibration");
    assert!((calib.mu - 300.0).abs() < 1e-9);
    assert_eq!(calib.sigma, 1.0);
    assert!(calib.rho > 0.0 && calib.m > 0);
}

// ---------------------------------------------------------------------------
// S-U8: mate-anchor hardening + graph cache + S2 early stop / Lock 2 breakdown
// ---------------------------------------------------------------------------

fn local_ext_round(
    threads: usize,
    seeds: &[SeedSeq],
    pairs: &[(Vec<u8>, Vec<u8>)],
    srs: &[(u32, Vec<u8>)],
    mu_sigma: Option<(f64, f64)>,
    cfg: &LocalExtensionConfig,
) -> fastbact::engine_v2::local_extend::LocalExtensionRoundResult {
    let pe = make_pool(pairs);
    let sr = make_sr_pool(srs);
    let uniq = SeedUniqIndex::build(seeds).expect("uniq");
    let dock = SeedDockIndex::build_from_uniq(seeds, &uniq).expect("dock");
    let keys = match mu_sigma {
        Some((mu, sigma)) => terminal_minimizer_keys_calibrated(seeds, mu, sigma),
        None => terminal_minimizer_keys_uncalibrated(seeds),
    };
    let index = MinimizerIndex::build_for_seed_set(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY)
        .expect("minimizer index");
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("pool");
    run_local_extension_round(&pool, seeds, &pe, &sr, &index, &uniq, &dock, cfg, mu_sigma)
        .expect("local extension round")
}

#[test]
fn s_u8_rt_ma1_repeat_tail_anchor_rejected_and_unique_flank_resolves_branch() {
    let tag = 0x8A10_0000u64;
    let au = random_dna(tag + 1, 1000);
    // Repeat tail longer than the max local k (275) keeps both branches
    // feasible through k=275 so branch disambiguation (not higher-k One
    // escalation) is exercised.
    let r = random_dna(tag + 2, 280);
    let mut a = au.clone();
    a.extend_from_slice(&r);
    let b = random_dna(tag + 3, 1200);
    let cu = random_dna(tag + 4, 1000);
    let mut c = cu.clone();
    c.extend_from_slice(&r);
    let d = random_dna(tag + 5, 1200);
    let a_len = a.len();
    let c_len = c.len();
    let seeds = vec![
        seed(0, a.clone()),
        seed(1, b.clone()),
        // Circular C shares the repeat tail, making its 31-mers non-unique
        // without adding an active C extension task.
        SeedSeq::new(2, c.clone(), true, 10, 127, 10),
        seed(3, d.clone()),
    ];
    let dummy = random_dna(tag + 6, 60);
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    // 6 true A-unique-flank anchored pairs spanning R -> B.
    for _ in 0..6 {
        let mut r1 = a[a_len - 400..].to_vec();
        r1.extend_from_slice(&b[0..140]);
        pairs.push((r1, dummy.clone()));
    }
    // 10 repeat-tail-only decoy pairs into D.
    let mut repeat_decoy = r.clone();
    repeat_decoy.extend_from_slice(&d[0..80]);
    for _ in 0..10 {
        pairs.push((repeat_decoy.clone(), dummy.clone()));
    }
    // 10 C-anchored decoy pairs into D.
    for _ in 0..10 {
        let mut r1 = c[c_len - 400..].to_vec();
        r1.extend_from_slice(&d[0..60]);
        pairs.push((r1, dummy.clone()));
    }
    // P1-01: 3 A-anchored PE pairs carrying a chimeric SR into D.  The SR
    // shares only the repeat tail and must not credit anchored D transitions
    // (otherwise D would reach anchored support 3 and veto the 6:0 B win).
    let anchored_sr_start = pairs.len() as u32;
    for _ in 0..3 {
        pairs.push((a[a_len - 400..].to_vec(), dummy.clone()));
    }
    let sr_only_pid = pairs.len() as u32;
    pairs.push((dummy.clone(), dummy.clone()));
    let mut srs: Vec<(u32, Vec<u8>)> = Vec::new();
    let chimeric = repeat_decoy.clone();
    for pid in anchored_sr_start..anchored_sr_start + 3 {
        srs.push((pid, chimeric.clone()));
    }
    srs.push((sr_only_pid, chimeric.clone()));

    let cfg = LocalExtensionConfig::for_tests();
    let result = local_ext_round(4, &seeds, &pairs, &srs, Some((520.0, 40.0)), &cfg);
    let a_right = result
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A:Right outcome");
    assert_eq!(a_right.stop_reason.as_str(), "Docked");
    let proposal = a_right.proposal.as_ref().expect("A:Right proposal");
    assert_eq!(proposal.target_end, SeedEnd::new(1, TerminusSide::Left));
    assert!(
        result.anchored_pairs_admitted >= 6,
        "anchored_pairs_admitted={}",
        result.anchored_pairs_admitted
    );
    assert!(
        result.repeat_tail_anchors_rejected >= 10,
        "repeat_tail_anchors_rejected={}",
        result.repeat_tail_anchors_rejected
    );
    assert!(
        a_right.anchor_resolved_branches >= 1,
        "anchor_resolved_branches={}",
        a_right.anchor_resolved_branches
    );
    for out in &result.outcomes {
        if let Some(p) = &out.proposal {
            assert_ne!(
                p.target_end.seed_id, 3,
                "no outcome may dock onto decoy D: source={:?} proposal={:?}",
                out.source_end, p
            );
        }
    }
}

fn ma2_round(
    anchored_b: usize,
    anchored_d: usize,
    unrelated: usize,
    unanchored_b_len: usize,
    unanchored_d_len: usize,
) -> fastbact::engine_v2::local_extend::LocalExtensionRoundResult {
    let tag = 0x8A20_0000u64;
    let au = random_dna(tag + 1, 1000);
    let r = random_dna(tag + 2, 200);
    let mut a = au.clone();
    a.extend_from_slice(&r);
    let b = random_dna(tag + 3, 1200);
    let d = random_dna(tag + 4, 1200);
    let cu = random_dna(tag + 5, 1000);
    let mut c = cu.clone();
    c.extend_from_slice(&r);
    let seeds = vec![
        seed(0, a.clone()),
        seed(1, b.clone()),
        seed(2, d.clone()),
        SeedSeq::new(3, c.clone(), true, 10, 127, 10),
    ];
    let dummy = random_dna(tag + 6, 60);
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..anchored_b {
        let mut r1 = a[900..1200].to_vec();
        r1.extend_from_slice(&b[0..60]);
        pairs.push((r1, dummy.clone()));
    }
    for _ in 0..anchored_d {
        let mut r1 = a[900..1200].to_vec();
        r1.extend_from_slice(&d[0..60]);
        pairs.push((r1, dummy.clone()));
    }
    for _ in 0..unrelated {
        // Anchored on A but ends at the terminus and never crosses the branch.
        pairs.push((a[900..1200].to_vec(), dummy.clone()));
    }
    for _ in 0..10 {
        let mut r1 = r[r.len() - unanchored_b_len..].to_vec();
        r1.extend_from_slice(&b[0..60]);
        pairs.push((r1, dummy.clone()));
    }
    for _ in 0..10 {
        let mut r1 = r[r.len() - unanchored_d_len..].to_vec();
        r1.extend_from_slice(&d[0..60]);
        pairs.push((r1, dummy.clone()));
    }
    let cfg = LocalExtensionConfig::for_tests();
    let result = local_ext_round(4, &seeds, &pairs, &[], Some((520.0, 40.0)), &cfg);
    result
}

#[test]
fn s_u8_rt_ma2_sparse_tail_noise_bridge_rejected_below_floor_and_ratio() {
    // (a) 2:0 anchored but global anchored_pairs >= 3 via unrelated anchored
    // pairs (P1-06): transition floor a_top1 >= 3 must reject.
    let res_a = ma2_round(2, 0, 2, 200, 200);
    let a_right = res_a
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A:Right");
    assert_eq!(a_right.stop_reason.as_str(), "AmbiguousBranch");
    assert_eq!(a_right.anchor_resolved_branches, 0);
    assert!(
        res_a.anchored_pairs_admitted >= 3,
        "global anchored pairs must clear the >=3 gate: {}",
        res_a.anchored_pairs_admitted
    );

    // (b) 6:2 dominance veto: 6 < 4 * 2.
    let res_b = ma2_round(6, 2, 0, 200, 200);
    let b_right = res_b
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A:Right");
    assert_eq!(b_right.stop_reason.as_str(), "AmbiguousBranch");
    assert_eq!(b_right.anchor_resolved_branches, 0);

    // (c) 8:2 satisfies dominance-before-dissent and resolves.
    let res_c = ma2_round(8, 2, 0, 200, 200);
    let c_right = res_c
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A:Right");
    assert!(
        c_right.anchor_resolved_branches >= 1,
        "8:2 must resolve: stop={} resolved={}",
        c_right.stop_reason.as_str(),
        c_right.anchor_resolved_branches
    );
    assert_ne!(c_right.stop_reason.as_str(), "AmbiguousBranch");

    // P1-03: higher-k One bypass guard locks the anchored floor even when the
    // decoy branch vanishes above k=101.
    let res_p = ma2_round(2, 0, 2, 200, 100);
    let p_right = res_p
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A:Right");
    assert_eq!(p_right.stop_reason.as_str(), "AmbiguousBranch");
    assert_eq!(p_right.anchor_resolved_branches, 0);
}

struct Ma3Fixture {
    seeds: Vec<SeedSeq>,
    pairs: Vec<(Vec<u8>, Vec<u8>)>,
    calib_pairs: usize,
}

fn build_ma3_fixture() -> Ma3Fixture {
    let tag = 0x8A30_0000u64;
    // A is long enough that calibration pairs sit in the interior and are
    // never recruited by the terminal query window.
    let a = random_dna(tag + 1, 2600);
    let b = random_dna(tag + 2, 1600);
    let y = random_dna(tag + 3, 150);
    let seeds = vec![seed(0, a.clone()), seed(1, b.clone())];
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    // 24 calibration pairs: outer span = 1020 + 100 - 600 = 520 bp.
    let cfwd = a[600..700].to_vec();
    let crev = reverse_complement_ascii(&a[1020..1120]);
    for _ in 0..24 {
        pairs.push((cfwd.clone(), crev.clone()));
    }
    let calib_pairs = 24;
    // Pass-1 evidence: anchored on A terminus, extends Y[0..120].
    let mut r1 = a[2300..2600].to_vec();
    r1.extend_from_slice(&y[0..120]);
    let dummy = random_dna(tag + 4, 60);
    for _ in 0..2 {
        pairs.push((r1.clone(), dummy.clone()));
    }
    // Pass-2 evidence: starts with Y only (no A overlap), bridges to B prefix.
    let mut r2 = y[0..150].to_vec();
    r2.extend_from_slice(&b[0..140]);
    for _ in 0..2 {
        pairs.push((r2.clone(), random_dna(tag + 5, 60)));
    }
    Ma3Fixture {
        seeds,
        pairs,
        calib_pairs,
    }
}

#[test]
fn s_u8_rt_ma3_graph_cache_single_walk_determinism_and_4t_8t_sha256() {
    let fx = build_ma3_fixture();
    assert_eq!(fx.calib_pairs, 24);
    let cfg = LocalExtensionConfig::for_tests();
    let res4 = local_ext_round(4, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &cfg);
    let a4 = res4
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A:Right 4t");
    assert_eq!(
        a4.stop_reason.as_str(),
        "Docked",
        "pass2 evidence must dock"
    );
    assert!(
        a4.pass_count >= 2,
        "pass2 must run: pass_count={}",
        a4.pass_count
    );
    let proposal = a4.proposal.as_ref().expect("4t proposal");
    assert_eq!(proposal.target_end, SeedEnd::new(1, TerminusSide::Left));
    assert!(
        proposal.agreement_bases >= 80,
        "agreement={}",
        proposal.agreement_bases
    );

    // Escalation + de-escalation fixture: schedule [41, 61, 127].
    // k=41 is ambiguous (true + decoy), k=61 resolves One -> escalation; after
    // walking the bridge at k=61, only short k=41-only reads extend into B,
    // forcing a deterministic de-escalation back to k=41 and docking B.
    {
        let tag = 0x8A31_0000u64;
        let a = random_dna(tag + 1, 1200);
        let s_bridge = random_dna(tag + 2, 150);
        let b = random_dna(tag + 3, 1200);
        let seeds = vec![seed(0, a.clone()), seed(1, b.clone())];
        let dummy = random_dna(tag + 4, 40);
        let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        // True pair (x2): anchored on A, spans into S[0..150].
        let mut true_read = a[1000..1200].to_vec();
        true_read.extend_from_slice(&s_bridge);
        for _ in 0..2 {
            pairs.push((true_read.clone(), dummy.clone()));
        }
        // k=41-only decoy branch at the A terminus (x2, length < 62 so not
        // anchored and cannot supply a k=61 context).
        let mut decoy_base = a[1159..1200].to_vec();
        decoy_base.push(if s_bridge[0] == b'A' { b'C' } else { b'A' });
        decoy_base.extend_from_slice(&random_dna(tag + 5, 13));
        for _ in 0..2 {
            pairs.push((decoy_base.clone(), dummy.clone()));
        }
        // Boundary read with only 60 bp of S before B (one short of a k=61
        // context at the S/B junction, so it cannot prevent de-escalation),
        // but enough B[0..100] to dock once k=41 is restored.
        let mut boundary = s_bridge[150 - 60..].to_vec();
        boundary.extend_from_slice(&b[0..100]);
        for _ in 0..2 {
            pairs.push((boundary.clone(), dummy.clone()));
        }
        // S2 config schedule for this local fixture.
        let mut cfg_esc = LocalExtensionConfig::for_tests();
        cfg_esc.k_schedule = vec![41, 61, 127];
        let res_esc = local_ext_round(4, &seeds, &pairs, &[], None, &cfg_esc);
        let a_esc = res_esc
            .outcomes
            .iter()
            .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
            .expect("escalation fixture A:Right");
        assert_eq!(a_esc.stop_reason.as_str(), "Docked");
        assert!(a_esc.escalations >= 1, "escalations={}", a_esc.escalations);
        assert!(
            a_esc.de_escalations >= 1,
            "de_escalations={} stop={}",
            a_esc.de_escalations,
            a_esc.stop_reason.as_str()
        );
        assert!(a_esc.max_k_loc >= 61);
        let p_esc = a_esc.proposal.as_ref().expect("escalation proposal");
        assert_eq!(p_esc.target_end, SeedEnd::new(1, TerminusSide::Left));
    }

    // Forced-eviction: search the tightest budget that preserves default
    // outcomes, then verify deterministic eviction/rebuild at 4t vs 8t.
    let mut lo = 0usize;
    let mut hi = cfg.max_task_arena_bytes;
    let default_4 = format!("{:?}", res4.outcomes);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let mut c = cfg.clone();
        c.max_task_arena_bytes = mid;
        let r = local_ext_round(4, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &c);
        let same = format!("{:?}", r.outcomes) == default_4
            && r.outcomes
                .iter()
                .all(|o| o.stop_reason.as_str() != "ScratchLimit");
        if same {
            hi = mid;
        } else {
            lo = mid.saturating_add(1);
        }
    }
    let tight = lo;
    assert!(tight < cfg.max_task_arena_bytes);
    let mut cfg_tight4 = cfg.clone();
    cfg_tight4.max_task_arena_bytes = tight;
    let tight4 = local_ext_round(
        4,
        &fx.seeds,
        &fx.pairs,
        &[],
        Some((520.0, 1.0)),
        &cfg_tight4,
    );
    let mut cfg_tight8 = cfg.clone();
    cfg_tight8.max_task_arena_bytes = tight;
    let tight8 = local_ext_round(
        8,
        &fx.seeds,
        &fx.pairs,
        &[],
        Some((520.0, 1.0)),
        &cfg_tight8,
    );
    assert!(
        tight4
            .outcomes
            .iter()
            .all(|o| o.stop_reason.as_str() != "ScratchLimit"),
        "tight budget must evict cleanly, not ScratchLimit"
    );
    assert_eq!(format!("{:?}", tight4.outcomes), default_4);
    assert_eq!(format!("{:?}", tight8.outcomes), default_4);
    assert_eq!(
        format!("{:?}", res4.stop_counts),
        format!("{:?}", tight4.stop_counts)
    );

    // Full S2 4t vs 8t deterministic telemetry (excluding wall-clock) + FASTA/GFA SHA.
    let run_s2 = |threads: usize| -> (String, String, String, Vec<String>) {
        let dir = test_dir(&format!("s_u8_ma3_t{}", threads));
        let pe = make_pool(&fx.pairs);
        let sr = make_sr_pool(&[]);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("pool");
        let mut cfg = S2Config::for_tests();
        cfg.num_rounds = 3;
        let outcome = fastbact::engine_v2::bridge_verify::run_s2_rounds(
            &pool,
            fx.seeds.clone(),
            &[],
            &pe,
            &sr,
            &cfg,
        )
        .expect("s2 rounds");
        let mut telemetry = Vec::new();
        for r in &outcome.rounds {
            telemetry.push(format!(
                "round={} endpoints={} recruited={} walks_ok={} max_k_loc={} accepted_joins={} circles_closed={} calibratable={} mu={:.6} sigma={:.6} rho={:.6e} lock2_rej={} lock2_bd={:?} lock3_rej={} lock4_rej={} anchored={} repeat_rej={} resolved={}",
                r.round,
                r.endpoints,
                r.recruited_pairs,
                r.walks_ok,
                r.max_k_loc,
                r.accepted_joins,
                r.circles_closed,
                r.calibratable,
                r.mu,
                r.sigma,
                r.rho,
                r.lock2_rejections,
                r.lock2_breakdown,
                r.lock3_rejections,
                r.lock4_rejections,
                r.anchored_pairs_admitted,
                r.repeat_tail_anchors_rejected,
                r.anchor_resolved_branches,
            ));
        }
        let summary = format!(
            "seeds={} reclaimed={} rounds={} walks_ok={} telemetry={:?}",
            outcome.seeds.len(),
            outcome.reclaimed_islands,
            outcome.rounds.len(),
            outcome.walks_ok(),
            telemetry
        );
        let mut spill = write_spill_from_pairs(&dir, &fx.pairs);
        let outdir = dir.join("out");
        let _ = std::fs::create_dir_all(&outdir);
        finalize_and_write(outcome.seeds, pe, &mut spill, 500usize, 1.0, true, &outdir)
            .expect("finalize");
        let fa = sha256_file(&outdir.join("contigs.fa"));
        let gfa = sha256_file(&outdir.join("assembly_graph.gfa"));
        (fa, gfa, summary, telemetry)
    };
    let (fa4, gfa4, sum4, _) = run_s2(4);
    let (fa8, gfa8, sum8, _) = run_s2(8);
    assert_eq!(fa4, fa8, "FASTA SHA-256 must match 4t vs 8t");
    assert_eq!(gfa4, gfa8, "GFA SHA-256 must match 4t vs 8t");
    assert_eq!(sum4, sum8, "S2 deterministic telemetry must match 4t vs 8t");
}

#[test]
fn s_u8_s2_round_early_stop_and_lock2_subreason_breakdown() {
    // (a) selected.is_empty(): calibrated round with zero accepted joins must
    // stop at round 1 while still reclaiming an eligible 500..=999 bp island.
    let tag = 0x8A40_0000u64;
    let a = random_dna(tag + 1, 1200);
    let fwd = a[400..500].to_vec();
    let rev = reverse_complement_ascii(&a[600..700]);
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..24 {
        pairs.push((fwd.clone(), rev.clone()));
    }
    let pe = make_pool(&pairs);
    let sr = make_sr_pool(&[]);
    let island = random_dna(tag + 2, 800);
    let islands = vec![seed(1, island.clone())];
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("pool");
    let mut cfg = S2Config::for_tests();
    cfg.num_rounds = 3;
    let outcome = fastbact::engine_v2::bridge_verify::run_s2_rounds(
        &pool,
        vec![seed(0, a.clone())],
        &islands,
        &pe,
        &sr,
        &cfg,
    )
    .expect("s2 early stop");
    assert_eq!(
        outcome.rounds.len(),
        1,
        "early stop must break after round 1"
    );
    assert_eq!(outcome.rounds[0].accepted_joins, 0);
    assert!(outcome.rounds[0].calibratable);
    assert_eq!(outcome.reclaimed_islands, 1);
    assert!(outcome.seeds.iter().any(|s| s.seq == island));
    assert_eq!(
        outcome.rounds[0].lock2_breakdown.total(),
        outcome.rounds[0].lock2_rejections
    );

    // calib_opt.is_none() also breaks immediately at round 1.
    let a2 = random_dna(tag + 3, 1200);
    let pe2 = make_pool(&[(random_dna(tag + 4, 50), random_dna(tag + 5, 50))]);
    let island2 = random_dna(tag + 6, 700);
    let outcome2 = fastbact::engine_v2::bridge_verify::run_s2_rounds(
        &pool,
        vec![seed(0, a2)],
        &[seed(1, island2.clone())],
        &pe2,
        &sr,
        &cfg,
    )
    .expect("s2 calib-none early stop");
    assert_eq!(outcome2.rounds.len(), 1);
    assert!(!outcome2.rounds[0].calibratable);
    assert_eq!(outcome2.reclaimed_islands, 1);
    assert!(outcome2.seeds.iter().any(|s| s.seq == island2));

    // post-round !changed: two accepted joins forming a 2-seed cycle are
    // rejected by deterministic component commit (accepted_joins == 0), so
    // the round loop must still early-stop after round 1 and reclaim islands.
    {
        let tag = 0x8A50_0000u64;
        let a = random_dna(tag + 1, 2400);
        let b = random_dna(tag + 2, 2400);
        let j1 = random_dna(tag + 3, 450);
        let j2 = random_dna(tag + 4, 450);
        let mut cycle_pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut toggle = 0usize;
        let mut add_cov = |seq: &[u8], tile: usize, rev_cover: bool| {
            let outer = if toggle % 2 == 0 { 493usize } else { 547usize };
            toggle += 1;
            let (f, r) = if rev_cover {
                let fs = tile + 100 - outer;
                (
                    seq[fs..fs + 100].to_vec(),
                    reverse_complement_ascii(&seq[tile..tile + 100]),
                )
            } else {
                let rs = tile + outer - 100;
                (
                    seq[tile..tile + 100].to_vec(),
                    reverse_complement_ascii(&seq[rs..rs + 100]),
                )
            };
            for _ in 0..16 {
                cycle_pairs.push((f.clone(), r.clone()));
            }
        };
        for &tile in &[2100usize, 2200, 2300] {
            add_cov(&a, tile, true);
        }
        for &tile in &[0usize, 100, 200] {
            add_cov(&a, tile, false);
        }
        for &tile in &[2100usize, 2200, 2300] {
            add_cov(&b, tile, true);
        }
        for &tile in &[0usize, 100, 200] {
            add_cov(&b, tile, false);
        }
        let mut add_calib = |seq: &[u8], outer: usize| {
            let rev_start = 700 + outer - 100;
            let f = seq[700..800].to_vec();
            let r = reverse_complement_ascii(&seq[rev_start..rev_start + 100]);
            for _ in 0..12 {
                cycle_pairs.push((f.clone(), r.clone()));
            }
        };
        add_calib(&a, 493);
        add_calib(&a, 547);
        add_calib(&b, 493);
        add_calib(&b, 547);
        // Empirical insert moments require histogram mass above the Lock 2
        // threshold t = g_eff + 124 = 574 while preserving mu/sigma; add a
        // symmetric 430/610 tail whose upper point matches observed crossings.
        add_calib(&a, 430);
        add_calib(&a, 610);
        add_calib(&b, 430);
        add_calib(&b, 610);
        let mut add_junction = |src: &[u8], bridge: &[u8], tgt: &[u8]| {
            let mut span = src[2200..2400].to_vec();
            span.extend_from_slice(bridge);
            span.extend_from_slice(&tgt[0..140]);
            let rcspan = reverse_complement_ascii(&span);
            for _ in 0..6 {
                cycle_pairs.push((span.clone(), rcspan.clone()));
            }
            let cross_f = src[2320..2400].to_vec();
            let cross_r = reverse_complement_ascii(&tgt[0..80]);
            for _ in 0..30 {
                cycle_pairs.push((cross_f.clone(), cross_r.clone()));
            }
            for &p in &[0usize, 100, 250] {
                let f = bridge[p..p + 100].to_vec();
                let r = reverse_complement_ascii(&bridge[p + 100..p + 200]);
                for _ in 0..16 {
                    cycle_pairs.push((f.clone(), r.clone()));
                }
            }
            let mut jleft = src[2350..2400].to_vec();
            jleft.extend_from_slice(&bridge[0..50]);
            let jleft_r = reverse_complement_ascii(&bridge[100..200]);
            let mut jright = bridge[400..450].to_vec();
            jright.extend_from_slice(&tgt[0..50]);
            let jright_r = reverse_complement_ascii(&tgt[100..200]);
            for _ in 0..3 {
                cycle_pairs.push((jleft.clone(), jleft_r.clone()));
                cycle_pairs.push((jright.clone(), jright_r.clone()));
            }
        };
        add_junction(&a, &j1, &b);
        add_junction(&b, &j2, &a);
        let cycle_pe = make_pool(&cycle_pairs);
        let cycle_sr = make_sr_pool(&[]);
        let cycle_island = random_dna(tag + 5, 800);
        let outcome_cycle = fastbact::engine_v2::bridge_verify::run_s2_rounds(
            &pool,
            vec![seed(0, a.clone()), seed(1, b.clone())],
            &[seed(2, cycle_island.clone())],
            &cycle_pe,
            &cycle_sr,
            &cfg,
        )
        .expect("s2 cycle post-round early stop");
        let r0 = &outcome_cycle.rounds[0];
        assert_eq!(outcome_cycle.rounds.len(), 1);
        assert_eq!(r0.accepted_joins, 0);
        assert!(r0.walks_ok >= 2, "cycle proposals must dock both termini");
        assert!(
            r0.lock1_rejections == 0
                && r0.lock2_rejections == 0
                && r0.lock3_rejections == 0
                && r0.lock4_rejections == 0,
            "cycle fixture must reach commit rejection without Lock 1-4 rejections: {:?}",
            r0
        );
        assert_eq!(outcome_cycle.reclaimed_islands, 1);
        assert!(outcome_cycle.seeds.iter().any(|s| s.seq == cycle_island));
    }

    // (b) verify_join_batch over 5 targeted candidates exercises all 5 Lock 2
    // sub-reason counters.
    let dup = random_dna(tag + 10, 1600);
    let mut seeds = vec![seed(0, dup.clone()), seed(1, dup.clone())];
    for i in 0..4u32 {
        let base = 2 + i * 2;
        seeds.push(seed(base, random_dna(tag + 20 + i as u64 * 2, 1600)));
        seeds.push(seed(base + 1, random_dna(tag + 21 + i as u64 * 2, 1600)));
    }
    // IDs: 0,1 duplicate; 2,3 moments; 4,5 raw_lt3; 6,7 ht_min; 8,9 median.
    let mut batch_pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    // 2 crossing pairs for raw <3 (source 4 suffix80 -> target 5 prefix80).
    let a4 = seeds[4].seq.clone();
    let b5 = seeds[5].seq.clone();
    let r4 = a4[a4.len() - 80..].to_vec();
    let r5 = reverse_complement_ascii(&b5[..80]);
    for _ in 0..2 {
        batch_pairs.push((r4.clone(), r5.clone()));
    }
    // 3 crossing pairs for Ht count below minimum (source 6 -> target 7).
    let a6 = seeds[6].seq.clone();
    let b7 = seeds[7].seq.clone();
    let r6 = a6[a6.len() - 80..].to_vec();
    let r7 = reverse_complement_ascii(&b7[..80]);
    for _ in 0..3 {
        batch_pairs.push((r6.clone(), r7.clone()));
    }
    // 20 long crossing pairs for median mismatch (source 8 -> target 9).
    let a8 = seeds[8].seq.clone();
    let b9 = seeds[9].seq.clone();
    let r8 = a8[a8.len() - 150..].to_vec();
    let r9 = reverse_complement_ascii(&b9[..150]);
    for _ in 0..20 {
        batch_pairs.push((r8.clone(), r9.clone()));
    }
    let batch_pe = make_pool(&batch_pairs);
    let batch_sr = make_sr_pool(&[]);
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq");
    let calib = InsertCalibration {
        mu: 520.0,
        sigma: 40.0,
        rho: 20.0,
        m: 680,
        eligible_pairs: 1000,
        domain_bases: 100_000,
        ..InsertCalibration::default()
    };
    let candidates = vec![
        JoinCandidate {
            source_end: SeedEnd::new(0, TerminusSide::Right),
            target_end: SeedEnd::new(1, TerminusSide::Left),
            gap: 450,
            bridge: random_dna(tag + 100, 450),
            one_sided: false,
        },
        JoinCandidate {
            source_end: SeedEnd::new(2, TerminusSide::Right),
            target_end: SeedEnd::new(3, TerminusSide::Left),
            gap: 1500,
            bridge: random_dna(tag + 101, 1500),
            one_sided: false,
        },
        JoinCandidate {
            source_end: SeedEnd::new(4, TerminusSide::Right),
            target_end: SeedEnd::new(5, TerminusSide::Left),
            gap: 450,
            bridge: random_dna(tag + 102, 450),
            one_sided: false,
        },
        JoinCandidate {
            source_end: SeedEnd::new(6, TerminusSide::Right),
            target_end: SeedEnd::new(7, TerminusSide::Left),
            gap: 450,
            bridge: random_dna(tag + 103, 450),
            one_sided: false,
        },
        JoinCandidate {
            source_end: SeedEnd::new(8, TerminusSide::Right),
            target_end: SeedEnd::new(9, TerminusSide::Left),
            gap: 450,
            bridge: random_dna(tag + 104, 450),
            one_sided: false,
        },
    ];
    let report = verify_join_batch(
        &pool,
        &seeds,
        &batch_pe,
        &batch_sr,
        &uniq,
        &calib,
        &candidates,
    )
    .expect("verify batch");
    assert_eq!(report.verifications.len(), 5);
    let reasons: Vec<Option<&str>> = report.verifications.iter().map(|v| v.rejection).collect();
    assert_eq!(
        reasons,
        vec![
            Some("Lock2NoAnchorableBoundary"),
            Some("Lock2MomentsRejected"),
            Some("Lock2RawSampleBelowMinimum"),
            Some("Lock2CountBelowMinimum"),
            Some("Lock2MedianMismatch"),
        ]
    );
    assert_eq!(report.lock2_rej, 5);
    assert_eq!(report.lock2_breakdown.no_anchorable_boundary, 1);
    assert_eq!(report.lock2_breakdown.moments_rejected, 1);
    assert_eq!(report.lock2_breakdown.n_obs_sample_lt_3, 1);
    assert_eq!(report.lock2_breakdown.ht_count_below_min, 1);
    assert_eq!(report.lock2_breakdown.median_mismatch, 1);
    assert_eq!(report.lock2_breakdown.total(), report.lock2_rej);
}

// ---------------------------------------------------------------------------
// S-U9: tip/micro-bubble lookahead, CSR fast path, walk cache, persistent cache
// ---------------------------------------------------------------------------

fn flip_branch_base(base: u8) -> u8 {
    match base {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

#[test]
fn s_u9_tip_and_micro_bubble_lookahead_and_repeat_guard() {
    let mut cfg = LocalExtensionConfig::for_tests();
    cfg.k_schedule = vec![41];
    let run_round = |seeds: &[SeedSeq],
                     pairs: &[(Vec<u8>, Vec<u8>)]|
     -> fastbact::engine_v2::local_extend::LocalExtensionRoundResult {
        local_ext_round(4, seeds, pairs, &[], Some((520.0, 1.0)), &cfg)
    };
    let make_seeds = |tag: u64| -> (Vec<u8>, Vec<u8>, Vec<SeedSeq>) {
        let u = random_dna(tag + 1, 1000);
        let r = random_dna(tag + 2, 200);
        let mut a = u;
        a.extend_from_slice(&r);
        let b = random_dna(tag + 3, 1200);
        let mut c = random_dna(tag + 4, 1000);
        c.extend_from_slice(&r);
        let seeds = vec![
            seed(0, a.clone()),
            seed(1, b.clone()),
            SeedSeq::new(2, c, true, 10, 127, 10),
        ];
        (a, b, seeds)
    };

    // (a) Genuine dead-end short tip (< 0.25 * s_main): 16 anchored main
    // branch copies vs 2 unanchored dead-end copies within tip_win=73.
    {
        let tag = 0x9A10_0000u64;
        let (a, b, seeds) = make_seeds(tag);
        let dummy = random_dna(tag + 5, 60);
        let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut main_read = a[1000..1200].to_vec();
        main_read.extend_from_slice(&b[0..150]);
        for _ in 0..16 {
            pairs.push((main_read.clone(), dummy.clone()));
        }
        let mut dead_tail = random_dna(tag + 6, 20);
        dead_tail[0] = flip_branch_base(b[0]);
        let mut dead_read = a[1000..1200].to_vec();
        dead_read.extend_from_slice(&dead_tail);
        for _ in 0..2 {
            pairs.push((dead_read.clone(), dummy.clone()));
        }
        let res = run_round(&seeds, &pairs);
        let a_right = res
            .outcomes
            .iter()
            .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
            .expect("A:Right tip outcome");
        assert_eq!(
            a_right.stop_reason.as_str(),
            "Docked",
            "tip resolution must continue to dock B: stop={} tip={} bubble={}",
            a_right.stop_reason.as_str(),
            a_right.tip_resolved_branches,
            a_right.bubble_resolved_branches
        );
        assert!(a_right.tip_resolved_branches >= 1);
        let proposal = a_right.proposal.as_ref().expect("tip docking proposal");
        assert_eq!(proposal.target_end, SeedEnd::new(1, TerminusSide::Left));
    }

    // (b) Positive reconvergent 1-SNP error micro-bubble cases (40:2 and
    // 12:4) with anchored main support >= 3 and zero anchored minor support.
    for (tag, main_cnt, minor_cnt) in [
        (0x9A11_0000u64, 40usize, 2usize),
        (0x9A12_0000u64, 12usize, 4usize),
    ] {
        let (a, b, seeds) = make_seeds(tag);
        let dummy = random_dna(tag + 5, 60);
        let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut main_read = a[900..1200].to_vec();
        main_read.extend_from_slice(&b[0..150]);
        for _ in 0..main_cnt {
            pairs.push((main_read.clone(), dummy.clone()));
        }
        let mut bmut = b[0..150].to_vec();
        bmut[0] = flip_branch_base(bmut[0]);
        let mut minor_read = a[1000..1200].to_vec();
        minor_read.extend_from_slice(&bmut);
        for _ in 0..minor_cnt {
            pairs.push((minor_read.clone(), dummy.clone()));
        }
        let res = run_round(&seeds, &pairs);
        let a_right = res
            .outcomes
            .iter()
            .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
            .expect("A:Right bubble outcome");
        assert_eq!(
            a_right.stop_reason.as_str(),
            "Docked",
            "micro-bubble {main_cnt}:{minor_cnt} must resolve and dock: stop={} tip={} bubble={} anchor={}",
            a_right.stop_reason.as_str(),
            a_right.tip_resolved_branches,
            a_right.bubble_resolved_branches,
            a_right.anchor_resolved_branches
        );
        assert!(
            a_right.bubble_resolved_branches + a_right.anchor_resolved_branches >= 1,
            "bubble/anchor resolution telemetry: bubble={} anchor={}",
            a_right.bubble_resolved_branches,
            a_right.anchor_resolved_branches
        );
        assert_eq!(a_right.tip_resolved_branches, 0);
        let proposal = a_right.proposal.as_ref().expect("bubble docking proposal");
        assert_eq!(proposal.target_end, SeedEnd::new(1, TerminusSide::Left));
    }

    // (b2) Unanchored 40:2 1-SNP reconvergent micro-bubble exercises Rule B
    // directly (error guard `s_minor <= 2`, no anchored pairs).
    {
        let tag = 0x9A15_0000u64;
        let (a, b, seeds) = make_seeds(tag);
        let dummy = random_dna(tag + 5, 60);
        let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut main_read = a[1000..1200].to_vec();
        main_read.extend_from_slice(&b[0..150]);
        for _ in 0..40 {
            pairs.push((main_read.clone(), dummy.clone()));
        }
        let mut bmut = b[0..150].to_vec();
        bmut[0] = flip_branch_base(bmut[0]);
        let mut minor_read = a[1000..1200].to_vec();
        minor_read.extend_from_slice(&bmut);
        for _ in 0..2 {
            pairs.push((minor_read.clone(), dummy.clone()));
        }
        let res = run_round(&seeds, &pairs);
        let a_right = res
            .outcomes
            .iter()
            .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
            .expect("A:Right unanchored bubble outcome");
        assert_eq!(a_right.stop_reason.as_str(), "Docked");
        assert!(
            a_right.bubble_resolved_branches >= 1,
            "unanchored 40:2 must resolve via micro-bubble lookahead: bubble={} anchor={}",
            a_right.bubble_resolved_branches,
            a_right.anchor_resolved_branches
        );
    }

    // (c) Repeat guards: imbalanced 2-copy 10:5 and small-margin 6:2 must
    // reject as AmbiguousBranch with zero resolutions even when both copies
    // carry anchored support.
    for (tag, main_cnt, minor_cnt) in [
        (0x9A13_0000u64, 10usize, 6usize),
        (0x9A14_0000u64, 6usize, 2usize),
    ] {
        let (a, b, seeds) = make_seeds(tag);
        let dummy = random_dna(tag + 5, 60);
        let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut main_read = a[900..1200].to_vec();
        main_read.extend_from_slice(&b[0..150]);
        for _ in 0..main_cnt {
            pairs.push((main_read.clone(), dummy.clone()));
        }
        let mut bmut = b[0..150].to_vec();
        bmut[0] = flip_branch_base(bmut[0]);
        let mut minor_read = a[900..1200].to_vec();
        minor_read.extend_from_slice(&bmut);
        for _ in 0..minor_cnt {
            pairs.push((minor_read.clone(), dummy.clone()));
        }
        let res = run_round(&seeds, &pairs);
        let a_right = res
            .outcomes
            .iter()
            .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
            .expect("A:Right repeat outcome");
        assert_eq!(
            a_right.stop_reason.as_str(),
            "AmbiguousBranch",
            "repeat {main_cnt}:{minor_cnt} must stay ambiguous: stop={} tip={} bubble={}",
            a_right.stop_reason.as_str(),
            a_right.tip_resolved_branches,
            a_right.bubble_resolved_branches
        );
        assert_eq!(a_right.tip_resolved_branches, 0);
        assert_eq!(a_right.bubble_resolved_branches, 0);
    }
}

fn oracle_record_keys(seq: &[u8], exact31: bool) -> Vec<u64> {
    if !exact31 {
        return extract_minimizer_keys_k21_w15(seq);
    }
    let mut out: Vec<u64> = Vec::new();
    if seq.len() < 31 {
        return out;
    }
    for start in 0..=seq.len() - 31 {
        if let Some(kmer) = Kmer9::from_ascii(&seq[start..start + 31], 31) {
            let (canon, _) = kmer.canonicalize(31);
            out.push(canon.w[0]);
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

fn oracle_csr(
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    keys: &[u64],
    exact31: bool,
    freq_cap: usize,
) -> (Vec<u64>, Vec<u32>, Vec<u32>) {
    let mut query: Vec<u64> = keys.to_vec();
    query.sort_unstable();
    query.dedup();
    let mut map: std::collections::BTreeMap<u64, Vec<u32>> =
        query.iter().map(|&k| (k, Vec::<u32>::new())).collect();
    let mut buf = Vec::new();
    for ord in 0..pe.mate_count() as u32 {
        pe.decode_mate_into(ord, &mut buf);
        for key in oracle_record_keys(&buf, exact31) {
            if let Some(v) = map.get_mut(&key) {
                v.push(ord);
            }
        }
    }
    for ord in 0..sr.sr_count() as u32 {
        sr.decode_sr_into(ord, &mut buf);
        let posting = tag_sr_ord(ord);
        for key in oracle_record_keys(&buf, exact31) {
            if let Some(v) = map.get_mut(&key) {
                v.push(posting);
            }
        }
    }
    let mut keys_out: Vec<u64> = Vec::new();
    let mut offsets: Vec<u32> = vec![0];
    let mut postings: Vec<u32> = Vec::new();
    for (key, list) in map {
        let freq = list.len();
        if freq > 0 && freq <= freq_cap {
            keys_out.push(key);
            postings.extend_from_slice(&list);
            offsets.push(postings.len() as u32);
        }
    }
    (keys_out, offsets, postings)
}

#[test]
fn s_u9_csr_prefilter_and_single_pass_equivalence() {
    let tag = 0x9B20_0000u64;
    let repeat_seq = random_dna(tag, 60);
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for i in 0..12u64 {
        let mut r1 = random_dna(tag + 10 + i * 2, 260);
        let mut r2 = random_dna(tag + 11 + i * 2, 260);
        if i == 1 {
            r1[150] = b'N';
        }
        if i == 2 {
            r2[200] = b'N';
        }
        if i < 8 {
            r1[60..120].copy_from_slice(&repeat_seq);
        }
        if i < 5 {
            r2[100..160].copy_from_slice(&repeat_seq);
        }
        pairs.push((r1, r2));
    }
    let big_seq = random_dna(tag + 900, 60_000);
    pairs.push((big_seq.clone(), random_dna(tag + 901, 200)));
    let pe = make_pool(&pairs);
    let mut srs: Vec<(u32, Vec<u8>)> = Vec::new();
    for i in 0..6u32 {
        let mut s = random_dna(tag + 500 + i as u64, 220);
        if i == 3 {
            s[120] = b'N';
        }
        if i < 4 {
            s[20..80].copy_from_slice(&repeat_seq);
        }
        srs.push((i, s));
    }
    let sr = make_sr_pool(&srs);

    let repeat_min_keys = extract_minimizer_keys_k21_w15(&repeat_seq);
    let repeat_exact_keys = oracle_record_keys(&repeat_seq, true);
    assert!(!repeat_min_keys.is_empty());
    assert!(!repeat_exact_keys.is_empty());

    let mut small_min: Vec<u64> = Vec::new();
    let mut small_exact: Vec<u64> = Vec::new();
    for (r1, r2) in pairs.iter().take(4) {
        small_min.extend(extract_minimizer_keys_k21_w15(r1));
        small_min.extend(extract_minimizer_keys_k21_w15(r2));
        small_exact.extend(oracle_record_keys(r1, true));
        small_exact.extend(oracle_record_keys(r2, true));
    }
    for (_, s) in srs.iter().take(3) {
        small_min.extend(extract_minimizer_keys_k21_w15(s));
        small_exact.extend(oracle_record_keys(s, true));
    }
    small_min.extend(repeat_min_keys.iter().copied());
    small_exact.extend(repeat_exact_keys.iter().copied());
    small_min.sort_unstable();
    small_min.dedup();
    small_exact.sort_unstable();
    small_exact.dedup();
    assert!(!small_min.is_empty());
    assert!(!small_exact.is_empty());
    assert!(small_min.len() <= 4096);
    assert!(small_exact.len() <= 4096);

    let mut big_min: Vec<u64> = Vec::new();
    let mut big_exact: Vec<u64> = Vec::new();
    for (r1, r2) in &pairs {
        big_min.extend(extract_minimizer_keys_k21_w15(r1));
        big_min.extend(extract_minimizer_keys_k21_w15(r2));
        big_exact.extend(oracle_record_keys(r1, true));
        big_exact.extend(oracle_record_keys(r2, true));
    }
    for (_, s) in &srs {
        big_min.extend(extract_minimizer_keys_k21_w15(s));
        big_exact.extend(oracle_record_keys(s, true));
    }
    big_min.sort_unstable();
    big_min.dedup();
    big_exact.sort_unstable();
    big_exact.dedup();
    assert!(
        big_min.len() > 4096,
        "big minimizer query set must exceed single-pass threshold: {}",
        big_min.len()
    );
    assert!(
        big_exact.len() > 4096,
        "big exact31 query set must exceed single-pass threshold: {}",
        big_exact.len()
    );

    let build_min = |keys: &[u64], threads: usize| -> MinimizerIndex {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("csr pool");
        pool.install(|| {
            MinimizerIndex::build_for_seed_set(&pe, &sr, keys, 5).expect("minimizer index")
        })
    };
    let build_val = |keys: &[u64], threads: usize| -> ValidationIndex {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("csr pool");
        pool.install(|| ValidationIndex::build_for_keys(&pe, &sr, keys).expect("validation index"))
    };

    for (label, keys, exact) in [
        ("min-small-single-pass", &small_min, false),
        ("min-big-two-pass", &big_min, false),
        ("val-small-single-pass", &small_exact, true),
        ("val-big-two-pass", &big_exact, true),
    ] {
        let oracle = oracle_csr(&pe, &sr, keys, exact, if exact { usize::MAX } else { 5 });
        if exact {
            let idx4 = build_val(keys, 4);
            let idx8 = build_val(keys, 8);
            assert_eq!(idx4, idx8, "{label}: 4t vs 8t CSR must match");
            assert_eq!(idx4.keys, oracle.0, "{label}: keys vs oracle");
            assert_eq!(idx4.offsets, oracle.1, "{label}: offsets vs oracle");
            assert_eq!(idx4.postings, oracle.2, "{label}: postings vs oracle");
        } else {
            let idx4 = build_min(keys, 4);
            let idx8 = build_min(keys, 8);
            assert_eq!(idx4, idx8, "{label}: 4t vs 8t CSR must match");
            assert_eq!(idx4.keys, oracle.0, "{label}: keys vs oracle");
            assert_eq!(idx4.offsets, oracle.1, "{label}: offsets vs oracle");
            assert_eq!(idx4.postings, oracle.2, "{label}: postings vs oracle");
        }
    }
    // Over-cap repeat key is filtered from the minimizer CSR (freq cap 5)
    // while retained by the complete ValidationIndex (`usize::MAX` cap).
    let overcap_key = repeat_min_keys[0];
    let min_index = build_min(&big_min, 4);
    assert!(!min_index.has_key(overcap_key));
    let val_index = build_val(&big_exact, 4);
    assert!(val_index.has_key(repeat_exact_keys[0]));
}

#[test]
fn s_u9_walk_cache_pre_eviction_and_anchor_hoist_parity() {
    // Tight-budget pre-eviction: positive evictions, zero ScratchLimit, exact
    // outcome parity 4t == 8t and default parity.
    let fx = build_ma3_fixture();
    let cfg = LocalExtensionConfig::for_tests();
    let default_res = local_ext_round(4, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &cfg);
    let default_outcomes = format!("{:?}", default_res.outcomes);
    let mut lo = 0usize;
    let mut hi = cfg.max_task_arena_bytes;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let mut c = cfg.clone();
        c.max_task_arena_bytes = mid;
        let r = local_ext_round(4, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &c);
        let ok = format!("{:?}", r.outcomes) == default_outcomes
            && r.outcomes
                .iter()
                .all(|o| o.stop_reason.as_str() != "ScratchLimit");
        if ok {
            hi = mid;
        } else {
            lo = mid.saturating_add(1);
        }
    }
    let tight = lo;
    assert!(tight < cfg.max_task_arena_bytes);
    let mut c4 = cfg.clone();
    c4.max_task_arena_bytes = tight;
    let r4 = local_ext_round(4, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &c4);
    let mut c8 = cfg.clone();
    c8.max_task_arena_bytes = tight;
    let r8 = local_ext_round(8, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &c8);
    assert!(
        r4.outcomes
            .iter()
            .all(|o| o.stop_reason.as_str() != "ScratchLimit"),
        "tight cache must evict not ScratchLimit"
    );
    assert!(
        r4.graph_cache_evictions >= 1,
        "tight cache must record positive evictions: {}",
        r4.graph_cache_evictions
    );
    assert_eq!(r4.graph_cache_evictions, r8.graph_cache_evictions);
    assert_eq!(format!("{:?}", r4.outcomes), default_outcomes);
    assert_eq!(format!("{:?}", r8.outcomes), default_outcomes);
    assert_eq!(
        format!("{:?}", r4.stop_counts),
        format!("{:?}", r8.stop_counts)
    );

    // PE-only vs SR-only anchored pairing parity after anchor flag hoisting
    // (P1-01 per-record provenance).
    let tag = 0x9B30_0000u64;
    let a = random_dna(tag + 1, 1200);
    let b = random_dna(tag + 2, 1200);
    let seeds = vec![seed(0, a.clone()), seed(1, b.clone())];
    let dummy1 = random_dna(tag + 3, 60);
    let dummy2 = random_dna(tag + 4, 60);
    let mut anchored = a[900..1200].to_vec();
    anchored.extend_from_slice(&b[0..150]);
    let pe_only_pairs: Vec<(Vec<u8>, Vec<u8>)> =
        (0..6).map(|_| (anchored.clone(), dummy1.clone())).collect();
    let pe_dummy_pairs: Vec<(Vec<u8>, Vec<u8>)> =
        (0..6).map(|_| (dummy1.clone(), dummy2.clone())).collect();
    let srs: Vec<(u32, Vec<u8>)> = (0..6u32).map(|i| (i, anchored.clone())).collect();
    let simple = LocalExtensionConfig::for_tests();
    let pe_res = local_ext_round(4, &seeds, &pe_only_pairs, &[], Some((520.0, 1.0)), &simple);
    let sr_res = local_ext_round(
        4,
        &seeds,
        &pe_dummy_pairs,
        &srs,
        Some((520.0, 1.0)),
        &simple,
    );
    assert!(pe_res.anchored_pairs_admitted >= 6);
    assert!(sr_res.anchored_pairs_admitted >= 6);
    let pe_ar = pe_res
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("PE A:Right");
    let sr_ar = sr_res
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("SR A:Right");
    assert_eq!(pe_ar.stop_reason.as_str(), "Docked");
    assert_eq!(sr_ar.stop_reason.as_str(), "Docked");
    assert_eq!(pe_ar.proposal, sr_ar.proposal);
    assert_eq!(
        pe_ar.anchor_resolved_branches,
        sr_ar.anchor_resolved_branches
    );
}

#[test]
fn s_u9_persistent_minimizer_cache_and_lock2_single_source_of_truth() {
    // Persistent CSR cache across repeated rounds/passes, delta build only
    // for new keys, and cached-vs-uncached query parity through reset.
    let fx = build_ma3_fixture();
    let pe = make_pool(&fx.pairs);
    let sr = make_sr_pool(&[]);
    let keys = terminal_minimizer_keys_calibrated(&fx.seeds, 520.0, 1.0);
    assert!(!keys.is_empty());
    let mut cache = PersistentMinimizerCache::new();
    let miss1 = cache
        .ensure_keys(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY)
        .expect("ensure keys first");
    assert_eq!(miss1, keys.len());
    assert_eq!(cache.delta_builds, 1);
    assert_eq!(cache.total_missing_keys, keys.len());
    assert!(cache.total_bytes > 0);
    let miss2 = cache
        .ensure_keys(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY)
        .expect("ensure keys repeat");
    assert_eq!(miss2, 0, "repeated terminal keys must report 0 missing");
    assert_eq!(cache.delta_builds, 1);
    assert_eq!(cache.total_missing_keys, keys.len());

    let extra_seq = random_dna(0x9C40_0001, 1200);
    let extra_all = extract_minimizer_keys_k21_w15(&extra_seq);
    let extra_missing: Vec<u64> = extra_all
        .into_iter()
        .filter(|k| !cache.covered_keys.contains(k))
        .collect();
    assert!(!extra_missing.is_empty());
    let mut combined = keys.clone();
    combined.extend(extra_missing.iter().copied());
    combined.sort_unstable();
    combined.dedup();
    let miss3 = cache
        .ensure_keys(&pe, &sr, &combined, MINIMIZER_MAX_FREQUENCY)
        .expect("ensure delta keys");
    assert_eq!(miss3, extra_missing.len());
    assert_eq!(cache.delta_builds, 2);
    assert_eq!(cache.total_missing_keys, keys.len() + extra_missing.len());
    let uncached = MinimizerIndex::build_for_seed_set(&pe, &sr, &combined, MINIMIZER_MAX_FREQUENCY)
        .expect("uncached minimizer index");
    for &key in &combined {
        let mut cached_postings: Vec<u32> = Vec::new();
        for idx in &cache.indices {
            cached_postings.extend_from_slice(idx.query(key));
        }
        cached_postings.sort_unstable();
        assert_eq!(
            cached_postings.as_slice(),
            uncached.query(key),
            "cached vs uncached postings for key {key}"
        );
    }

    // Cap-identity change resets and recomputes all currently pending keys.
    let new_cap = 7usize;
    let miss_reset = cache
        .ensure_keys(&pe, &sr, &combined, new_cap)
        .expect("ensure reset on cap change");
    assert_eq!(miss_reset, combined.len());
    assert_eq!(cache.indices.len(), 1);
    assert_eq!(cache.delta_builds, 3);
    let uncached_new_cap = MinimizerIndex::build_for_seed_set(&pe, &sr, &combined, new_cap)
        .expect("uncached minimizer index new cap");
    for &key in &combined {
        let mut cached_postings: Vec<u32> = Vec::new();
        for idx in &cache.indices {
            cached_postings.extend_from_slice(idx.query(key));
        }
        cached_postings.sort_unstable();
        assert_eq!(
            cached_postings.as_slice(),
            uncached_new_cap.query(key),
            "reset cached vs uncached postings for key {key}"
        );
    }

    // Pool identity change also invalidates and recomputes all pending keys.
    let pe2 = make_pool(&fx.pairs);
    let sr2 = make_sr_pool(&[]);
    let miss_pool = cache
        .ensure_keys(&pe2, &sr2, &combined, new_cap)
        .expect("ensure reset on pool change");
    assert_eq!(miss_pool, combined.len());
    assert_eq!(cache.indices.len(), 1);

    // Cached round wrapper parity vs uncached run_local_extension_round.
    let uniq = SeedUniqIndex::build(&fx.seeds).expect("uniq");
    let dock = SeedDockIndex::build_from_uniq(&fx.seeds, &uniq).expect("dock");
    let pool4 = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("pool4");
    let cfg = LocalExtensionConfig::for_tests();
    let initial = MinimizerIndex::build_for_seed_set(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY)
        .expect("initial");
    let uncached_round = run_local_extension_round(
        &pool4,
        &fx.seeds,
        &pe,
        &sr,
        &initial,
        &uniq,
        &dock,
        &cfg,
        Some((520.0, 1.0)),
    )
    .expect("uncached round");
    let mut round_cache = PersistentMinimizerCache::new();
    round_cache
        .ensure_keys(&pe, &sr, &keys, 3)
        .expect("force different cap");
    let cached_round = run_local_extension_round_with_cache(
        &pool4,
        &fx.seeds,
        &pe,
        &sr,
        &mut round_cache,
        &uniq,
        &dock,
        &cfg,
        Some((520.0, 1.0)),
    )
    .expect("cached round");
    assert_eq!(
        format!("{:?}", cached_round.outcomes),
        format!("{:?}", uncached_round.outcomes),
        "cached vs uncached local round outcomes"
    );
    assert_eq!(
        format!("{:?}", cached_round.stop_counts),
        format!("{:?}", uncached_round.stop_counts)
    );

    // Full S2 rounds 4t vs 8t SHA-256 deterministic with persistent cache.
    let (fa4, gfa4) = run_synthetic_s2_rounds_for_threads(4);
    let (fa8, gfa8) = run_synthetic_s2_rounds_for_threads(8);
    assert_eq!(fa4, fa8);
    assert_eq!(gfa4, gfa8);

    // Lock 2 typed single source of truth over all 5 failure modes.
    let tag = 0x9C41_0000u64;
    let dup = random_dna(tag + 10, 1600);
    let mut seeds = vec![seed(0, dup.clone()), seed(1, dup.clone())];
    for i in 0..4u32 {
        let base = 2 + i * 2;
        seeds.push(seed(base, random_dna(tag + 20 + i as u64 * 2, 1600)));
        seeds.push(seed(base + 1, random_dna(tag + 21 + i as u64 * 2, 1600)));
    }
    let mut batch_pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let a4 = seeds[4].seq.clone();
    let b5 = seeds[5].seq.clone();
    let r4 = a4[a4.len() - 80..].to_vec();
    let r5 = reverse_complement_ascii(&b5[..80]);
    for _ in 0..2 {
        batch_pairs.push((r4.clone(), r5.clone()));
    }
    let a6 = seeds[6].seq.clone();
    let b7 = seeds[7].seq.clone();
    let r6 = a6[a6.len() - 80..].to_vec();
    let r7 = reverse_complement_ascii(&b7[..80]);
    for _ in 0..3 {
        batch_pairs.push((r6.clone(), r7.clone()));
    }
    let a8 = seeds[8].seq.clone();
    let b9 = seeds[9].seq.clone();
    let r8 = a8[a8.len() - 150..].to_vec();
    let r9 = reverse_complement_ascii(&b9[..150]);
    for _ in 0..20 {
        batch_pairs.push((r8.clone(), r9.clone()));
    }
    let batch_pe = make_pool(&batch_pairs);
    let batch_sr = make_sr_pool(&[]);
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq");
    let calib = InsertCalibration {
        mu: 520.0,
        sigma: 40.0,
        rho: 20.0,
        m: 680,
        eligible_pairs: 1000,
        domain_bases: 100_000,
        ..InsertCalibration::default()
    };
    let candidates = vec![
        JoinCandidate {
            source_end: SeedEnd::new(0, TerminusSide::Right),
            target_end: SeedEnd::new(1, TerminusSide::Left),
            gap: 450,
            bridge: random_dna(tag + 100, 450),
            one_sided: false,
        },
        JoinCandidate {
            source_end: SeedEnd::new(2, TerminusSide::Right),
            target_end: SeedEnd::new(3, TerminusSide::Left),
            gap: 1500,
            bridge: random_dna(tag + 101, 1500),
            one_sided: false,
        },
        JoinCandidate {
            source_end: SeedEnd::new(4, TerminusSide::Right),
            target_end: SeedEnd::new(5, TerminusSide::Left),
            gap: 450,
            bridge: random_dna(tag + 102, 450),
            one_sided: false,
        },
        JoinCandidate {
            source_end: SeedEnd::new(6, TerminusSide::Right),
            target_end: SeedEnd::new(7, TerminusSide::Left),
            gap: 450,
            bridge: random_dna(tag + 103, 450),
            one_sided: false,
        },
        JoinCandidate {
            source_end: SeedEnd::new(8, TerminusSide::Right),
            target_end: SeedEnd::new(9, TerminusSide::Left),
            gap: 450,
            bridge: random_dna(tag + 104, 450),
            one_sided: false,
        },
    ];
    let report = verify_join_batch(
        &pool4,
        &seeds,
        &batch_pe,
        &batch_sr,
        &uniq,
        &calib,
        &candidates,
    )
    .expect("verify batch");
    let expected = [
        (
            Lock2RejectReason::NoAnchorableBoundary,
            "Lock2NoAnchorableBoundary",
            0u64,
        ),
        (
            Lock2RejectReason::MomentsRejected,
            "Lock2MomentsRejected",
            0u64,
        ),
        (
            Lock2RejectReason::NObsSampleLt3,
            "Lock2RawSampleBelowMinimum",
            2u64,
        ),
        (
            Lock2RejectReason::HtCountBelowMin,
            "Lock2CountBelowMinimum",
            3u64,
        ),
        (
            Lock2RejectReason::MedianMismatch,
            "Lock2MedianMismatch",
            20u64,
        ),
    ];
    assert_eq!(report.verifications.len(), 5);
    for (ver, (reason, reason_str, n_obs_gate)) in
        report.verifications.iter().zip(expected.into_iter())
    {
        assert!(!ver.accepted);
        assert_eq!(ver.lock2_reason, Some(reason));
        assert_eq!(ver.rejection, Some(reason_str));
        assert_eq!(ver.n_obs_gate, n_obs_gate);
    }
    assert_eq!(report.lock2_rej, 5);
    assert_eq!(report.lock2_breakdown.total(), 5);
    assert_eq!(report.lock2_rej, report.lock2_breakdown.total());
    assert_eq!(report.lock2_breakdown.no_anchorable_boundary, 1);
    assert_eq!(report.lock2_breakdown.moments_rejected, 1);
    assert_eq!(report.lock2_breakdown.n_obs_sample_lt_3, 1);
    assert_eq!(report.lock2_breakdown.ht_count_below_min, 1);
    assert_eq!(report.lock2_breakdown.median_mismatch, 1);
}

// ---------------------------------------------------------------------------
// Breakthrough R1 S2 adversarial tests
// ---------------------------------------------------------------------------

#[test]
fn r1_s2_lock2_anchorable_boundary_ignores_isolated_snp_island() {
    let tag = 0x52A0_0000u64;
    let a = random_dna(tag + 1, 1200);
    let b = random_dna(tag + 2, 1200);
    // C shares A almost exactly; a single SNP inside the 400 bp repeat tail
    // creates only ~31 overlapping unique A 31-mers (an isolated SNP island),
    // which can never supply two non-overlapping anchors.
    let mut c = a.clone();
    let snp_pos = 1100usize;
    c[snp_pos] = if c[snp_pos] == b'A' { b'C' } else { b'A' };
    let seeds = vec![seed(0, a.clone()), seed(1, b.clone()), seed(2, c.clone())];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq island");
    let pairs = vec![(a[1000..1100].to_vec(), random_dna(tag + 3, 60))];
    let pe = make_pool(&pairs);
    let sr = make_sr_pool(&[]);
    let calib = InsertCalibration {
        mu: 520.0,
        sigma: 40.0,
        rho: 20.0,
        m: 680,
        eligible_pairs: 1000,
        domain_bases: 100_000,
        median_read_len: 150,
        ..InsertCalibration::default()
    };
    let candidate = JoinCandidate {
        source_end: SeedEnd::new(0, TerminusSide::Right),
        target_end: SeedEnd::new(1, TerminusSide::Left),
        gap: 450,
        bridge: random_dna(tag + 4, 450),
        one_sided: false,
    };
    let ver =
        verify_join(&seeds, &pe, &sr, &uniq, &calib, &candidate).expect("verify island boundary");
    assert_eq!(
        ver.lock2_reason,
        Some(Lock2RejectReason::NoAnchorableBoundary),
        "overlapping isolated SNP-island anchors must be skipped: rejection={:?} x_a={:?}",
        ver.rejection,
        ver.x_a
    );
    assert_eq!(ver.rejection, Some("Lock2NoAnchorableBoundary"));

    // max_span below LOCK2_MIN_ANCHOR_DEPTH (62) rejects even a valid bridge.
    let mut fx = build_bridge_fixture(tag + 0x1000, FixtureOptions::default());
    fx.calib.median_read_len = 61;
    let ver_short = verify_join(
        &fx.seeds,
        &fx.pe,
        &fx.sr,
        &fx.uniq,
        &fx.calib,
        &fx.candidate,
    )
    .expect("verify short max_span");
    assert_eq!(
        ver_short.lock2_reason,
        Some(Lock2RejectReason::NoAnchorableBoundary)
    );
}

#[test]
fn r1_s2_lock2_seed_rho_local_and_missing_domain_clamp() {
    let mut calib = InsertCalibration {
        mu: 520.0,
        sigma: 40.0,
        rho: 20.0,
        m: 680,
        eligible_pairs: 1000,
        domain_bases: 100_000,
        ..InsertCalibration::default()
    };
    // Missing per-seed rates fall back to global rho.
    assert!((effective_rho_local(&calib, 0, 1) - 20.0).abs() < 1e-12);
    // Low-density seed clamps at 0.25 * rho.
    calib.seed_rho.insert(0, 1.0);
    calib.seed_rho.insert(1, 100.0);
    assert!((effective_rho_local(&calib, 0, 1) - 5.0).abs() < 1e-12);
    // Above-floor minimum uses min(seed_rho[A], seed_rho[B], rho).
    calib.seed_rho.insert(0, 8.0);
    calib.seed_rho.insert(1, 7.0);
    assert!((effective_rho_local(&calib, 0, 1) - 7.0).abs() < 1e-12);
    // One missing domain seed falls back to global rho before min/clamp.
    calib.seed_rho.insert(0, 2.0);
    calib.seed_rho.remove(&1);
    assert!((effective_rho_local(&calib, 0, 1) - 5.0).abs() < 1e-12);
    // Non-finite values are ignored in favor of global rho.
    calib.seed_rho.insert(0, f64::NAN);
    calib.seed_rho.insert(1, 20.0);
    let r_nonfinite = effective_rho_local(&calib, 0, 1);
    assert!(r_nonfinite.is_finite());
    assert!((r_nonfinite - 20.0).abs() < 1e-12);
    // Invalid effective/local rho is rejected cleanly by the empirical moments.
    let mut bad = calib.clone();
    bad.insert_hist = vec![0u32; 2];
    bad.insert_hist[1] = 10;
    bad.m = 1;
    assert!(crossing_moments_empirical(&bad, 0.0, 0.0).is_err());
    assert!(crossing_moments_empirical(&bad, f64::NAN, 0.0).is_err());
    let mut bad_global = calib.clone();
    bad_global.rho = 0.0;
    assert_eq!(effective_rho_local(&bad_global, 0, 1), 0.0);

    // calibrate_insert records per-seed in-domain rho only for seeds with
    // len > 2*m; a short zero-domain seed must fall back without NaN.
    let a = random_dna(0x52A1_0001, 1600);
    let short = random_dna(0x52A1_0002, 500);
    let fwd = a[400..500].to_vec();
    let rev = reverse_complement_ascii(&a[600..700]);
    let mut pairs = Vec::new();
    for _ in 0..25 {
        pairs.push((fwd.clone(), rev.clone()));
    }
    let pe = make_pool(&pairs);
    let seeds = vec![seed(0, a.clone()), seed(9, short)];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq seed_rho");
    let calib_run = calibrate_insert(&pe, &seeds, &uniq, 20)
        .expect("calibrate seed_rho")
        .expect("sufficient calibration");
    assert!(calib_run.seed_rho.contains_key(&0));
    assert!(!calib_run.seed_rho.contains_key(&9));
    let rho_local = effective_rho_local(&calib_run, 0, 9);
    let expected = calib_run.seed_rho[&0]
        .min(calib_run.rho)
        .max(0.25 * calib_run.rho);
    assert!((rho_local - expected).abs() < 1e-12);
    assert!(rho_local.is_finite() && rho_local >= 0.25 * calib_run.rho);
    assert_eq!(
        calib_run.m,
        (calib_run.mu + 4.0 * calib_run.sigma).ceil() as usize
    );
    assert_eq!(calib_run.insert_hist.len(), calib_run.m + 1);
}

#[test]
fn r1_s2_lock2_empirical_hist_heavy_tail_blocks_78kb_outlier() {
    // Calibration fixture: 25 normal inward pairs (outer span 300 bp) plus
    // one chimeric pair spanning 78,000 bp on the same 80 kb seed.  The 78 kb
    // outlier must be excluded from insert_hist while histogram length stays
    // exactly m + 1.
    let tag = 0x52A2_0000u64;
    let long_seed = random_dna(tag + 1, 80_000);
    let fwd_norm = long_seed[5000..5100].to_vec();
    let rev_norm = reverse_complement_ascii(&long_seed[5200..5300]);
    let fwd_outlier = long_seed[1100..1200].to_vec();
    let rev_outlier = reverse_complement_ascii(&long_seed[79_000..79_100]);
    let mut pairs = Vec::new();
    for _ in 0..25 {
        pairs.push((fwd_norm.clone(), rev_norm.clone()));
    }
    let baseline_pairs = pairs.clone();
    pairs.push((fwd_outlier, rev_outlier));
    let pe_base = make_pool(&baseline_pairs);
    let pe = make_pool(&pairs);
    let seeds = vec![seed(0, long_seed)];
    let uniq = SeedUniqIndex::build(&seeds).expect("uniq long seed");
    let baseline = calibrate_insert(&pe_base, &seeds, &uniq, 20)
        .expect("calibrate baseline")
        .expect("sufficient baseline calibration");
    let calib = calibrate_insert(&pe, &seeds, &uniq, 20)
        .expect("calibrate heavy-tail outlier")
        .expect("sufficient calibration");
    assert_eq!(calib.mu, 300.0);
    assert_eq!(calib.sigma, 1.0);
    assert_eq!(calib.m, 304);
    assert_eq!(
        calib.eligible_pairs, 25,
        "lu > m outlier must be excluded from eligible_pairs"
    );
    assert_eq!(baseline.eligible_pairs, 25);
    assert_eq!(calib.insert_hist.len(), calib.m + 1);
    let hist_sum: u32 = calib.insert_hist.iter().sum();
    assert_eq!(hist_sum, 25, "78 kb outlier must be dropped from histogram");
    assert_eq!(calib.insert_hist[300], 25);
    assert!(
        calib.insert_hist.iter().skip(301).all(|&c| c == 0),
        "no insert > m may enter insert_hist"
    );
    // [RT-BR-2] Adding `lu > m` (78 kb) outliers must leave `rho`,
    // `seed_rho` and expected crossing count `N_exp` bit-identical.
    assert_eq!(
        calib.rho.to_bits(),
        baseline.rho.to_bits(),
        "rho must be bit-identical under lu > m outliers"
    );
    assert_eq!(
        calib.seed_rho.get(&0).map(|v| v.to_bits()),
        baseline.seed_rho.get(&0).map(|v| v.to_bits()),
        "seed_rho must be bit-identical under lu > m outliers"
    );
    assert_eq!(hist_sum as usize, calib.eligible_pairs);
    let base_moments =
        crossing_moments_for_candidate(&baseline, 0, 0, 124.0).expect("baseline moments");
    let heavy_moments =
        crossing_moments_for_candidate(&calib, 0, 0, 124.0).expect("outlier moments");
    assert_eq!(
        heavy_moments.n_exp.to_bits(),
        base_moments.n_exp.to_bits(),
        "N_exp must be bit-identical under lu > m outliers"
    );

    // Empirical heavy-tail crossing moments: weighted median and weighted
    // variance over L > t = g_eff + 124, with median_tol = max(20, 2.5*std).
    let mut heavy = InsertCalibration {
        mu: 520.0,
        sigma: 40.0,
        rho: 20.0,
        m: 800,
        eligible_pairs: 30,
        domain_bases: 100_000,
        ..InsertCalibration::default()
    };
    heavy.insert_hist = vec![0u32; heavy.m + 1];
    heavy.insert_hist[600] = 10;
    heavy.insert_hist[700] = 10;
    heavy.insert_hist[780] = 10;
    let g_eff = 450.0f64;
    let t = g_eff + 2.0 * 62.0;
    let moments =
        crossing_moments_empirical(&heavy, 20.0, g_eff).expect("empirical heavy-tail moments");
    let weights = [
        (600usize, 10.0 * (600.0 - t)),
        (700usize, 10.0 * (700.0 - t)),
        (780usize, 10.0 * (780.0 - t)),
    ];
    let w_tot: f64 = weights.iter().map(|(_, w)| *w).sum();
    let mean_w: f64 = weights.iter().map(|(l, w)| *l as f64 * *w).sum::<f64>() / w_tot;
    let var_emp: f64 = weights
        .iter()
        .map(|(l, w)| *w * (*l as f64 - mean_w).powi(2))
        .sum::<f64>()
        / w_tot;
    let std_emp = var_emp.sqrt();
    assert!((moments.e_cross - 780.0).abs() < 1e-12);
    assert!((moments.v_cross - var_emp).abs() < 1e-9);
    assert!((moments.median_tolerance() - (2.5 * std_emp).max(20.0)).abs() < 1e-9);
    assert_eq!(moments.median_tol, moments.median_tolerance());
    let expected_n_exp = 20.0 * (w_tot / 30.0);
    assert!((moments.n_exp - expected_n_exp).abs() < 1e-9);
    // Empirical moments shift E_cross materially away from Gaussian moments.
    let gaussian =
        crossing_moments(heavy.mu, heavy.sigma, 20.0, g_eff).expect("gaussian comparison moments");
    assert!(
        (moments.e_cross - gaussian.e_cross).abs() > 20.0,
        "heavy-tail empirical E_cross {} must shift from gaussian {}",
        moments.e_cross,
        gaussian.e_cross
    );
    // Empty histogram falls back exactly to Gaussian parametric moments.
    let mut empty_hist = heavy.clone();
    empty_hist.insert_hist.clear();
    let fallback = crossing_moments_empirical(&empty_hist, 20.0, g_eff)
        .expect("empty histogram gaussian fallback");
    assert_eq!(fallback, gaussian);
}

fn r1_local_extend_fixture(tag: u64) -> (Vec<u8>, Vec<u8>, Vec<SeedSeq>) {
    let u = random_dna(tag + 1, 1000);
    let r = random_dna(tag + 2, 200);
    let mut a = u;
    a.extend_from_slice(&r);
    let b = random_dna(tag + 3, 1200);
    let mut c = random_dna(tag + 4, 1000);
    c.extend_from_slice(&r);
    let seeds = vec![
        seed(0, a.clone()),
        seed(1, b.clone()),
        SeedSeq::new(2, c, true, 10, 127, 10),
    ];
    (a, b, seeds)
}

#[test]
fn r1_s2_local_extend_1x_bubble_vs_2x_repeat_and_rt_tb2_a_winner_lt3() {
    let mut cfg = LocalExtensionConfig::for_tests();
    cfg.k_schedule = vec![41];
    let run = |seeds: &[SeedSeq], pairs: &[(Vec<u8>, Vec<u8>)]| {
        local_ext_round(4, seeds, pairs, &[], Some((520.0, 1.0)), &cfg)
    };
    let find_a_right = |res: &fastbact::engine_v2::local_extend::LocalExtensionRoundResult| {
        res.outcomes
            .iter()
            .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
            .expect("A:Right outcome")
            .clone()
    };

    // (1) 1x clean dead-end short tip (unanchored) resolves and docks B.
    {
        let (a, b, seeds) = r1_local_extend_fixture(0x52A3_0000);
        let dummy = random_dna(0x52A3_0010, 60);
        let mut pairs = Vec::new();
        let mut main_read = a[1000..1200].to_vec();
        main_read.extend_from_slice(&b[0..150]);
        for _ in 0..16 {
            pairs.push((main_read.clone(), dummy.clone()));
        }
        let mut dead_tail = random_dna(0x52A3_0011, 20);
        dead_tail[0] = flip_branch_base(b[0]);
        let mut dead_read = a[1000..1200].to_vec();
        dead_read.extend_from_slice(&dead_tail);
        for _ in 0..2 {
            pairs.push((dead_read.clone(), dummy.clone()));
        }
        let res = run(&seeds, &pairs);
        let a_right = find_a_right(&res);
        assert_eq!(
            a_right.stop_reason.as_str(),
            "Docked",
            "1x tip must resolve cleanly: tip={} bubble={}",
            a_right.tip_resolved_branches,
            a_right.bubble_resolved_branches
        );
        assert!(a_right.tip_resolved_branches >= 1);
        assert_eq!(
            a_right.proposal.as_ref().expect("tip proposal").target_end,
            SeedEnd::new(1, TerminusSide::Left)
        );
    }

    // (2) 1x unanchored micro-bubble 12:2 with upstream depth 14 resolves
    // via Rule B (2*minor, diff>=5, total<=1.65*local_depth, 4x/error guard).
    {
        let (a, b, seeds) = r1_local_extend_fixture(0x52A3_0100);
        let dummy = random_dna(0x52A3_0110, 60);
        let mut pairs = Vec::new();
        let mut main_read = a[1000..1200].to_vec();
        main_read.extend_from_slice(&b[0..150]);
        for _ in 0..12 {
            pairs.push((main_read.clone(), dummy.clone()));
        }
        let mut bmut = b[0..150].to_vec();
        bmut[0] = flip_branch_base(bmut[0]);
        let mut minor_read = a[1000..1200].to_vec();
        minor_read.extend_from_slice(&bmut);
        for _ in 0..2 {
            pairs.push((minor_read.clone(), dummy.clone()));
        }
        let res = run(&seeds, &pairs);
        let a_right = find_a_right(&res);
        assert_eq!(
            a_right.stop_reason.as_str(),
            "Docked",
            "1x micro-bubble must resolve: bubble={} anchor={}",
            a_right.bubble_resolved_branches,
            a_right.anchor_resolved_branches
        );
        assert!(a_right.bubble_resolved_branches >= 1);
    }

    // (3) Divergent 10:5 anchored repeat is strictly rejected (a_minor != 0
    // blocks the anchored Rule B path despite ratio/depth passing).
    {
        let (a, b, seeds) = r1_local_extend_fixture(0x52A3_0200);
        let dummy = random_dna(0x52A3_0210, 60);
        let mut pairs = Vec::new();
        let mut main_read = a[900..1200].to_vec();
        main_read.extend_from_slice(&b[0..150]);
        for _ in 0..10 {
            pairs.push((main_read.clone(), dummy.clone()));
        }
        let mut bmut = b[0..150].to_vec();
        bmut[0] = flip_branch_base(bmut[0]);
        let mut minor_read = a[900..1200].to_vec();
        minor_read.extend_from_slice(&bmut);
        for _ in 0..5 {
            pairs.push((minor_read.clone(), dummy.clone()));
        }
        let res = run(&seeds, &pairs);
        let a_right = find_a_right(&res);
        assert_eq!(
            a_right.stop_reason.as_str(),
            "AmbiguousBranch",
            "10:5 anchored divergent repeat must reject: bubble={} tip={}",
            a_right.bubble_resolved_branches,
            a_right.tip_resolved_branches
        );
        assert_eq!(a_right.bubble_resolved_branches, 0);
        assert_eq!(a_right.tip_resolved_branches, 0);
    }

    // (4) 2x depth repeat: upstream one-copy depth 10, fork 18:2 (total 20 >
    // 1.65 * 10). All unanchored guards pass, so the local-depth gate must
    // reject it as AmbiguousBranch.
    {
        let (a, b, seeds) = r1_local_extend_fixture(0x52A3_0300);
        let dummy = random_dna(0x52A3_0310, 60);
        let mut pairs = Vec::new();
        for _ in 0..10 {
            pairs.push((a[1100..1200].to_vec(), dummy.clone()));
        }
        let suffix = a[a.len() - 41..].to_vec();
        let mut main_read = suffix.clone();
        main_read.extend_from_slice(&b[0..150]);
        for _ in 0..18 {
            pairs.push((main_read.clone(), dummy.clone()));
        }
        let mut bmut = b[0..150].to_vec();
        bmut[0] = flip_branch_base(bmut[0]);
        let mut minor_read = suffix.clone();
        minor_read.extend_from_slice(&bmut);
        for _ in 0..2 {
            pairs.push((minor_read.clone(), dummy.clone()));
        }
        let res = run(&seeds, &pairs);
        let a_right = find_a_right(&res);
        assert_eq!(
            a_right.stop_reason.as_str(),
            "AmbiguousBranch",
            "2x depth repeat must reject on local_depth 10 vs fork 20: bubble={} tip={}",
            a_right.bubble_resolved_branches,
            a_right.tip_resolved_branches
        );
        assert_eq!(a_right.bubble_resolved_branches, 0);
    }

    // (5) [RT-TB-2] anchored floor: a_winner = 2 < 3 must reject Rule A (tip)
    // even though all unanchored dominance/noise conditions are satisfied.
    {
        let (a, b, seeds) = r1_local_extend_fixture(0x52A3_0400);
        let dummy = random_dna(0x52A3_0410, 60);
        let mut pairs = Vec::new();
        // 2 anchored branch reads supply a_winner = 2.
        let mut anchored_main = a[900..1200].to_vec();
        anchored_main.extend_from_slice(&b[0..150]);
        for _ in 0..2 {
            pairs.push((anchored_main.clone(), dummy.clone()));
        }
        // 16 unanchored main copies + 2 dead tip copies.
        let mut main_read = a[1000..1200].to_vec();
        main_read.extend_from_slice(&b[0..150]);
        for _ in 0..16 {
            pairs.push((main_read.clone(), dummy.clone()));
        }
        let mut dead_tail = random_dna(0x52A3_0411, 20);
        dead_tail[0] = flip_branch_base(b[0]);
        let mut dead_read = a[1000..1200].to_vec();
        dead_read.extend_from_slice(&dead_tail);
        for _ in 0..2 {
            pairs.push((dead_read.clone(), dummy.clone()));
        }
        // 3 anchored endpoint-only reads raise anchored_pairs >= 3 without
        // contributing any outgoing branch transition.
        for _ in 0..3 {
            pairs.push((a[900..1200].to_vec(), dummy.clone()));
        }
        let res = run(&seeds, &pairs);
        assert!(
            res.anchored_pairs_admitted >= 3,
            "anchored_active gate must be live: {}",
            res.anchored_pairs_admitted
        );
        let a_right = find_a_right(&res);
        assert_eq!(
            a_right.stop_reason.as_str(),
            "AmbiguousBranch",
            "Rule A must reject a_winner=2: tip={} anchor={}",
            a_right.tip_resolved_branches,
            a_right.anchor_resolved_branches
        );
        assert_eq!(a_right.tip_resolved_branches, 0);
    }

    // (6) [RT-TB-2] anchored floor: a_winner = 2 < 3 must reject Rule B
    // (micro-bubble) as well.
    {
        let (a, b, seeds) = r1_local_extend_fixture(0x52A3_0500);
        let dummy = random_dna(0x52A3_0510, 60);
        let mut pairs = Vec::new();
        let mut anchored_main = a[900..1200].to_vec();
        anchored_main.extend_from_slice(&b[0..150]);
        for _ in 0..2 {
            pairs.push((anchored_main.clone(), dummy.clone()));
        }
        let mut main_read = a[1000..1200].to_vec();
        main_read.extend_from_slice(&b[0..150]);
        for _ in 0..10 {
            pairs.push((main_read.clone(), dummy.clone()));
        }
        let mut bmut = b[0..150].to_vec();
        bmut[0] = flip_branch_base(bmut[0]);
        let mut minor_read = a[1000..1200].to_vec();
        minor_read.extend_from_slice(&bmut);
        for _ in 0..2 {
            pairs.push((minor_read.clone(), dummy.clone()));
        }
        for _ in 0..3 {
            pairs.push((a[900..1200].to_vec(), dummy.clone()));
        }
        let res = run(&seeds, &pairs);
        assert!(res.anchored_pairs_admitted >= 3);
        let a_right = find_a_right(&res);
        assert_eq!(
            a_right.stop_reason.as_str(),
            "AmbiguousBranch",
            "Rule B must reject a_winner=2: bubble={} anchor={}",
            a_right.bubble_resolved_branches,
            a_right.anchor_resolved_branches
        );
        assert_eq!(a_right.bubble_resolved_branches, 0);
    }
}

#[test]
fn r1_s2_p1_04_allocation_time_scratch_limit_and_cache_eviction() {
    let fx = build_ma3_fixture();
    let cfg = LocalExtensionConfig::for_tests();
    let default_res = local_ext_round(4, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &cfg);
    let default_outcomes = format!("{:?}", default_res.outcomes);

    // Pathologically small arena rejects via ScratchLimit before any
    // allocation, deterministically.
    let mut tiny = cfg.clone();
    tiny.max_task_arena_bytes = 1;
    let r_tiny = local_ext_round(4, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &tiny);
    assert!(
        r_tiny
            .outcomes
            .iter()
            .all(|o| o.stop_reason.as_str() == "ScratchLimit"),
        "base_bytes > max_task_arena_bytes must return ScratchLimit"
    );

    // Minimal tight budget that still preserves default outcomes with
    // deterministic cache eviction.
    let mut lo = 0usize;
    let mut hi = cfg.max_task_arena_bytes;
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let mut c = cfg.clone();
        c.max_task_arena_bytes = mid;
        let r = local_ext_round(4, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &c);
        let ok = format!("{:?}", r.outcomes) == default_outcomes
            && r.outcomes
                .iter()
                .all(|o| o.stop_reason.as_str() != "ScratchLimit");
        if ok {
            hi = mid;
        } else {
            lo = mid.saturating_add(1);
        }
    }
    let tight = lo;
    assert!(tight < cfg.max_task_arena_bytes);

    // Just below the tight threshold, build_local_graph must fail closed with
    // ScratchLimit before exceeding the per-task budget (including scratch).
    let mut c_over = cfg.clone();
    c_over.max_task_arena_bytes = tight.saturating_sub(1);
    let r_over = local_ext_round(4, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &c_over);
    assert!(
        r_over
            .outcomes
            .iter()
            .any(|o| o.stop_reason.as_str() == "ScratchLimit"),
        "tight-1 budget must trigger allocation-time ScratchLimit"
    );

    let mut c4 = cfg.clone();
    c4.max_task_arena_bytes = tight;
    let r4 = local_ext_round(4, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &c4);
    let mut c8 = cfg.clone();
    c8.max_task_arena_bytes = tight;
    let r8 = local_ext_round(8, &fx.seeds, &fx.pairs, &[], Some((520.0, 1.0)), &c8);
    assert!(
        r4.outcomes
            .iter()
            .all(|o| o.stop_reason.as_str() != "ScratchLimit"),
        "tight budget must evict and fit cleanly"
    );
    assert!(
        r4.graph_cache_evictions >= 1,
        "tight budget must exercise deterministic eviction: {}",
        r4.graph_cache_evictions
    );
    assert_eq!(r4.graph_cache_evictions, r8.graph_cache_evictions);
    assert_eq!(format!("{:?}", r4.outcomes), default_outcomes);
    assert_eq!(format!("{:?}", r8.outcomes), default_outcomes);
}

#[test]
fn r1_s2_rt_tb1_persistent_cache_reset_shrink_budget_and_dedicated_pool() {
    let fx = build_ma3_fixture();
    let pe = make_pool(&fx.pairs);
    let sr = make_sr_pool(&[]);
    let keys = terminal_minimizer_keys_uncalibrated(&fx.seeds);
    assert!(!keys.is_empty());
    let mut cache = PersistentMinimizerCache::new();
    let miss = cache
        .ensure_keys(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY)
        .expect("ensure keys");
    assert_eq!(miss, keys.len());
    assert!(cache.total_bytes > 0);
    assert!(cache.total_bytes <= MINIMIZER_INDEX_BUDGET_BYTES);
    assert!(cache.indices.capacity() > 0);
    assert!(cache.covered_keys.capacity() > 0);

    // Identity mismatch with empty key set resets storage and drops capacity
    // (`shrink_to_fit` on both indices and covered_keys).
    let miss_empty = cache
        .ensure_keys_with_budget(
            &pe,
            &sr,
            &[],
            MINIMIZER_MAX_FREQUENCY + 1,
            MINIMIZER_INDEX_BUDGET_BYTES,
        )
        .expect("empty reset");
    assert_eq!(miss_empty, 0);
    assert!(cache.indices.is_empty());
    assert_eq!(cache.indices.capacity(), 0, "reset must shrink indices");
    assert!(cache.covered_keys.is_empty());
    assert_eq!(
        cache.covered_keys.capacity(),
        0,
        "reset must shrink covered_keys"
    );
    assert_eq!(cache.total_bytes, 0);

    // Too-tight explicit budget fails closed after reset with total_bytes
    // <= budget (hard post-rebuild check).
    let err = cache
        .ensure_keys_with_budget(&pe, &sr, &keys, MINIMIZER_MAX_FREQUENCY, 64)
        .expect_err("64-byte budget must reject");
    assert!(!format!("{err:#}").is_empty());
    assert!(cache.total_bytes <= 64);
    assert!(cache.total_bytes <= MINIMIZER_INDEX_BUDGET_BYTES);

    // Normal rebuild stays under the 512 MiB resident budget.
    let miss2 = cache
        .ensure_keys_with_budget(
            &pe,
            &sr,
            &keys,
            MINIMIZER_MAX_FREQUENCY,
            MINIMIZER_INDEX_BUDGET_BYTES,
        )
        .expect("rebuild under production budget");
    assert_eq!(miss2, keys.len());
    assert!(cache.total_bytes <= MINIMIZER_INDEX_BUDGET_BYTES);

    // run_s2_rounds with a uniquely named dedicated ThreadPool executes the
    // full round (including ensure_keys / local extension cache calls).
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .thread_name(|i| format!("skesa-s2-dedicated-{}", i))
        .build()
        .expect("dedicated pool");
    let mut s2_cfg = S2Config::for_tests();
    s2_cfg.num_rounds = 1;
    let outcome = run_s2_rounds(&pool, fx.seeds.clone(), &[], &pe, &sr, &s2_cfg)
        .expect("run_s2_rounds dedicated pool");
    assert_eq!(outcome.rounds.len(), 1);
    assert_eq!(outcome.rounds[0].endpoints, 4);

    // Structural guard: both persistent-cache ensure_keys and delta
    // build_for_seed_set calls are wrapped in pool.install closures.
    let src = include_str!("../src/engine_v2/local_extend/walk.rs");
    let lines: Vec<&str> = src.lines().collect();
    for needle in [
        "cache_ref.ensure_keys(",
        "MinimizerIndex::build_for_seed_set(",
    ] {
        let pos = lines
            .iter()
            .position(|line| line.contains(needle))
            .unwrap_or_else(|| panic!("missing call {needle}"));
        let window_start = pos.saturating_sub(4);
        assert!(
            lines[window_start..=pos]
                .iter()
                .any(|line| line.contains("pool.install(||")),
            "{needle} must execute inside dedicated pool.install closure"
        );
    }
}

#[test]
fn r1_s2_rt_br3_mate_dominance_blocks_2x_reconvergent_repeat() {
    let mut cfg = LocalExtensionConfig::for_tests();
    cfg.k_schedule = vec![41];
    let (a, b, seeds) = r1_local_extend_fixture(0x52B1_0000);
    let dummy = random_dna(0x52B1_0010, 60);
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();

    let mut main = a[900..1200].to_vec();
    main.extend_from_slice(&b[0..150]);
    let mut bmut = b[0..150].to_vec();
    bmut[0] = flip_branch_base(bmut[0]);
    let mut minor = a[900..1200].to_vec();
    minor.extend_from_slice(&bmut);
    // Anchored support 4:1 dominates under ANCHOR_BRANCH_DOMINANCE_RATIO=4.
    for _ in 0..4 {
        pairs.push((main.clone(), dummy.clone()));
    }
    pairs.push((minor.clone(), dummy.clone()));

    // Unanchored 41-bp-A-overlap reads raise total fork depth to 10:5 without
    // contributing upstream k+1 windows (local depth stays 5).  Combined fork
    // depth 15 > 1.65 * 5 => a divergent 2-copy reconvergent repeat.
    let mut main_short = a[1159..1200].to_vec();
    main_short.extend_from_slice(&b[0..150]);
    let mut minor_short = a[1159..1200].to_vec();
    minor_short.extend_from_slice(&bmut);
    for _ in 0..6 {
        pairs.push((main_short.clone(), dummy.clone()));
    }
    for _ in 0..4 {
        pairs.push((minor_short.clone(), dummy.clone()));
    }

    let res = local_ext_round(4, &seeds, &pairs, &[], Some((520.0, 1.0)), &cfg);
    assert!(
        res.anchored_pairs_admitted >= 5,
        "anchored_pairs_admitted={}",
        res.anchored_pairs_admitted
    );
    let a_right = res
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A:Right outcome");
    assert_eq!(
        a_right.stop_reason.as_str(),
        "AmbiguousBranch",
        "2x reconvergent repeat must block Mate dominance: anchor={} tip={} bubble={}",
        a_right.anchor_resolved_branches,
        a_right.tip_resolved_branches,
        a_right.bubble_resolved_branches
    );
    assert_eq!(
        a_right.anchor_resolved_branches, 0,
        "Mate dominance must not collapse a 2x depth reconvergent repeat"
    );
    assert_eq!(a_right.tip_resolved_branches, 0);
    assert_eq!(a_right.bubble_resolved_branches, 0);
}

#[test]
fn r1_s2_rt_br3_higher_k_noise_mate_does_not_veto_1x_bubble() {
    let mut cfg = LocalExtensionConfig::for_tests();
    cfg.k_schedule = vec![41, 61];
    let (a, b, seeds) = r1_local_extend_fixture(0x52B2_0000);
    let dummy = random_dna(0x52B2_0010, 60);
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();

    let b0 = b[0];
    let u0 = flip_branch_base(b0);
    let x0 = flip_branch_base(u0);
    let mut bmut = b[0..150].to_vec();
    bmut[0] = u0;
    let mut xmut = b[0..150].to_vec();
    xmut[0] = x0;

    // 3 anchored main reads (anchored support 3 at k=41/k=61).
    let mut main_long = a[900..1200].to_vec();
    main_long.extend_from_slice(&b[0..150]);
    for _ in 0..3 {
        pairs.push((main_long.clone(), dummy.clone()));
    }
    // 77 unanchored short main reads: total main support 80 => relative-noise
    // floor = 2 at k=41, suppressing the 2-support noise base X.
    let mut main_short = a[1159..1200].to_vec();
    main_short.extend_from_slice(&b[0..150]);
    for _ in 0..77 {
        pairs.push((main_short.clone(), dummy.clone()));
    }
    // 4 unanchored micro-bubble branch reads (U = flip of main base).
    let mut bubble_short = a[1159..1200].to_vec();
    bubble_short.extend_from_slice(&bmut);
    for _ in 0..4 {
        pairs.push((bubble_short.clone(), dummy.clone()));
    }
    // 1 anchored + 1 unanchored long noise mate base X: at k=61 this is a
    // second surviving branch with anchored support exactly 1 (a_top2 == 1);
    // at k=41 its 2-support transition is relative-noise-suppressed.
    let mut noise_long_anchored = a[900..1200].to_vec();
    noise_long_anchored.extend_from_slice(&xmut.clone());
    pairs.push((noise_long_anchored, dummy.clone()));
    let mut noise_long_unanchored = a[1139..1200].to_vec();
    noise_long_unanchored.extend_from_slice(&xmut);
    pairs.push((noise_long_unanchored, dummy.clone()));
    // 60 unanchored upstream reads keep local_depth = 65 and fork 80:4 inside
    // the Rule B 1.65x single-copy combined-depth guard.
    for _ in 0..60 {
        pairs.push((a[1100..1200].to_vec(), dummy.clone()));
    }

    let res = local_ext_round(4, &seeds, &pairs, &[], Some((520.0, 1.0)), &cfg);
    assert!(
        res.anchored_pairs_admitted >= 4,
        "anchored_pairs_admitted={}",
        res.anchored_pairs_admitted
    );
    let a_right = res
        .outcomes
        .iter()
        .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
        .expect("A:Right outcome");
    assert_eq!(
        a_right.stop_reason.as_str(),
        "Docked",
        "clean 1x same-flank micro-bubble must resolve despite 1-read higher-k noise mate: anchor={} tip={} bubble={}",
        a_right.anchor_resolved_branches,
        a_right.tip_resolved_branches,
        a_right.bubble_resolved_branches
    );
    assert!(
        a_right.bubble_resolved_branches >= 1,
        "bubble_resolved_branches={} anchor={}",
        a_right.bubble_resolved_branches,
        a_right.anchor_resolved_branches
    );
}

// ---------------------------------------------------------------------------
// S2-Unblock (GPT-6.3-revised) targeted regression tests
// ---------------------------------------------------------------------------

fn assert_join_verification_bit_identical(a: &JoinVerification, b: &JoinVerification) {
    assert_eq!(a.accepted, b.accepted);
    assert_eq!(a.rejection, b.rejection);
    assert_eq!(a.lock2_reason, b.lock2_reason);
    assert_eq!(a.candidate, b.candidate);
    assert_eq!(a.g_eff.to_bits(), b.g_eff.to_bits());
    assert_eq!(a.x_a, b.x_a);
    assert_eq!(a.x_b, b.x_b);
    match (&a.moments, &b.moments) {
        (None, None) => {}
        (Some(x), Some(y)) => {
            assert_eq!(x.mu.to_bits(), y.mu.to_bits());
            assert_eq!(x.sigma.to_bits(), y.sigma.to_bits());
            assert_eq!(x.rho.to_bits(), y.rho.to_bits());
            assert_eq!(x.t.to_bits(), y.t.to_bits());
            assert_eq!(x.z.to_bits(), y.z.to_bits());
            assert_eq!(x.phi.to_bits(), y.phi.to_bits());
            assert_eq!(x.q.to_bits(), y.q.to_bits());
            assert_eq!(x.lambda.to_bits(), y.lambda.to_bits());
            assert_eq!(x.e_cross.to_bits(), y.e_cross.to_bits());
            assert_eq!(x.v_cross.to_bits(), y.v_cross.to_bits());
            assert_eq!(x.n_exp.to_bits(), y.n_exp.to_bits());
            assert_eq!(x.n_min, y.n_min);
            assert_eq!(x.median_tol.to_bits(), y.median_tol.to_bits());
        }
        _ => panic!("moments presence mismatch"),
    }
    assert_eq!(a.n_obs, b.n_obs);
    assert_eq!(a.n_obs_gate, b.n_obs_gate);
    match (a.median_l_obs, b.median_l_obs) {
        (None, None) => {}
        (Some(x), Some(y)) => assert_eq!(x.to_bits(), y.to_bits()),
        _ => panic!("median_l_obs presence mismatch"),
    }
    assert_eq!(a.junction_supports, b.junction_supports);
    assert_eq!(a.competition_support, b.competition_support);
    assert_eq!(a.duplication_candidates, b.duplication_candidates);
    assert_eq!(a.repeat_exemptions, b.repeat_exemptions);
    assert_eq!(a.window_len, b.window_len);
    assert_eq!(a.candidate_pairs, b.candidate_pairs);
    assert_eq!(a.candidate_pairs_total, b.candidate_pairs_total);
    assert_eq!(a.filtered_repeat_keys, b.filtered_repeat_keys);
    assert_eq!(a.subsampled_pairs, b.subsampled_pairs);
    assert_eq!(a.max_disc_num, b.max_disc_num);
    assert_eq!(a.max_disc_den, b.max_disc_den);
}

fn assert_batch_report_scientific_eq(
    a: &fastbact::engine_v2::bridge_verify::VerifyBatchReport,
    b: &fastbact::engine_v2::bridge_verify::VerifyBatchReport,
) {
    assert_eq!(a.verifications.len(), b.verifications.len());
    for (va, vb) in a.verifications.iter().zip(b.verifications.iter()) {
        assert_join_verification_bit_identical(va, vb);
    }
    assert_eq!(a.filtered_repeat_keys, b.filtered_repeat_keys);
    assert_eq!(a.seed_filtered_repeat_keys, b.seed_filtered_repeat_keys);
    assert_eq!(a.subsampled_cands, b.subsampled_cands);
    assert_eq!(a.lock1_pass, b.lock1_pass);
    assert_eq!(a.lock1_rej, b.lock1_rej);
    assert_eq!(a.lock2_pass, b.lock2_pass);
    assert_eq!(a.lock2_rej, b.lock2_rej);
    assert_eq!(a.lock2_breakdown, b.lock2_breakdown);
    assert_eq!(a.lock3_pass, b.lock3_pass);
    assert_eq!(a.lock3_rej, b.lock3_rej);
    assert_eq!(a.lock4_pass, b.lock4_pass);
    assert_eq!(a.lock4_rej, b.lock4_rej);
}

#[test]
fn s2_unblock_wave_csr_and_batched_validation_equivalence() {
    assert_eq!(VALIDATION_BATCH_MAX_UNION_KEYS, 400_000);
    assert_eq!(CSR_FILL_WAVE_CHUNKS, 16);
    let tag = 0x52D0_0000u64;
    let rep = random_dna(tag + 999_999, 40);
    // 9,000 PE pairs (18,000 mates -> 2 chunks) + 17,000 SR records
    // (2 chunks) = 4 ordered chunks; shared repeat sequence spans every chunk.
    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(9000);
    for i in 0..9000u64 {
        let mut r1 = random_dna(tag + 1 + i * 2, 40);
        let r2 = random_dna(tag + 2 + i * 2, 40);
        if i == 0 || i == 5000 || i == 8999 {
            r1.copy_from_slice(&rep);
        }
        pairs.push((r1, r2));
    }
    let pe = make_pool(&pairs);
    assert!(pe.mate_count() > 16_384);
    let srs: Vec<(u32, Vec<u8>)> = (0..17_000u32)
        .map(|i| {
            let mut seq = random_dna(tag + 100_000 + i as u64, 40);
            if i == 0 || i == 10_000 || i == 16_999 {
                seq.copy_from_slice(&rep);
            }
            (i, seq)
        })
        .collect();
    let sr_refs: Vec<(u32, &[u8])> = srs.iter().map(|(id, seq)| (*id, seq.as_slice())).collect();
    let sr = PackedSuperReadPool::from_srs_for_test(&sr_refs).expect("sr pool");
    assert!(sr.sr_count() > 16_384);

    let mut keys: Vec<u64> = Vec::new();
    let mut buf: Vec<u8> = Vec::new();
    for ord in 0..500u32 {
        pe.decode_mate_into(ord, &mut buf);
        keys.extend(oracle_record_keys(&buf, true));
    }
    for ord in 0..200u32 {
        sr.decode_sr_into(ord, &mut buf);
        keys.extend(oracle_record_keys(&buf, true));
    }
    keys.sort_unstable();
    keys.dedup();
    assert!(
        keys.len() > 4096,
        "wave CSR fixture must force Pass 2 (>4096 exact keys): {}",
        keys.len()
    );
    let oracle = oracle_csr(&pe, &sr, &keys, true, usize::MAX);
    for threads in [4usize, 8usize] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("wave pool");
        for wave in [1usize, CSR_FILL_WAVE_CHUNKS, usize::MAX] {
            let idx = pool
                .install(|| ValidationIndex::build_for_keys_with_wave_chunks(&pe, &sr, &keys, wave))
                .expect("wave validation index");
            assert_eq!(idx.keys, oracle.0, "threads={threads} wave={wave} keys");
            assert_eq!(
                idx.offsets, oracle.1,
                "threads={threads} wave={wave} offsets"
            );
            assert_eq!(
                idx.postings, oracle.2,
                "threads={threads} wave={wave} postings"
            );
        }
    }

    // Batched validation equivalence: overlapping keys, early reject (`None`
    // key prep), and oversized singleton candidates under a tiny key limit.
    let fx = build_bridge_fixture(tag + 77, FixtureOptions::default());
    let mut c2 = fx.candidate.clone();
    c2.bridge[0] = flip_branch_base(c2.bridge[0]);
    let mut c3 = fx.candidate.clone();
    c3.bridge[10] = flip_branch_base(c3.bridge[10]);
    let early_reject = JoinCandidate {
        source_end: fx.candidate.source_end,
        target_end: fx.candidate.source_end,
        gap: 0,
        bridge: Vec::new(),
        one_sided: false,
    };
    let candidates = vec![fx.candidate.clone(), early_reject, c2, c3];
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("batch equivalence pool");
    let all = verify_join_batch_with_key_limit(
        &pool,
        &fx.seeds,
        &fx.pe,
        &fx.sr,
        &fx.uniq,
        &fx.calib,
        &candidates,
        usize::MAX,
    )
    .expect("unbatched verification");
    let batched = verify_join_batch_with_key_limit(
        &pool,
        &fx.seeds,
        &fx.pe,
        &fx.sr,
        &fx.uniq,
        &fx.calib,
        &candidates,
        64,
    )
    .expect("small-limit batched verification");
    let default_batched = verify_join_batch(
        &pool,
        &fx.seeds,
        &fx.pe,
        &fx.sr,
        &fx.uniq,
        &fx.calib,
        &candidates,
    )
    .expect("default batched verification");
    assert_eq!(all.verify_batches, 1);
    assert!(batched.verify_batches >= 2);
    assert!(
        batched.max_batch_union_keys > 64,
        "oversized singleton batch must exceed the 64-key limit: {}",
        batched.max_batch_union_keys
    );
    assert!(
        all.max_batch_union_keys < batched.max_batch_union_keys.saturating_mul(2),
        "overlapping candidate key unions must dedup across candidates: all={} single={}",
        all.max_batch_union_keys,
        batched.max_batch_union_keys
    );
    assert_batch_report_scientific_eq(&batched, &all);
    assert_batch_report_scientific_eq(&default_batched, &all);
    // Original candidate index order is preserved across batches.
    for (idx, cand) in candidates.iter().enumerate() {
        assert_eq!(
            batched.verifications[idx].candidate, *cand,
            "orig_idx={idx} candidate mismatch"
        );
    }
    assert_eq!(
        batched.verifications[1].rejection,
        Some("Lock1SameEnd"),
        "early-rejected candidate must stay at original index 1"
    );
    for &(idx, _, _) in &batched.top5_slow {
        assert!(idx < candidates.len(), "top5_slow index {idx} out of range");
    }
}

#[test]
fn s2_unblock_lock4_discordance_diagnostics_and_terminal_overlap() {
    let win_len = 1050usize;
    let max_k = win_len - 100;
    // (a) 3 full-length discordant / 0 concordant must still be rejected.
    let mut disc = vec![0u32; win_len];
    let mut info = vec![0u32; win_len];
    for k in 0..=max_k {
        disc[k] = 3;
        info[k] = 3;
    }
    let (rejected, num, den) = lock4_discordance_veto(&disc, &info, 100);
    assert!(rejected, "3 discordant / 0 concordant must reject");
    assert_eq!((num, den), (3, 3));

    // (b) 6 discordant covering the final 49 bp alongside 16 full-length
    // concordant pairs: 6/22 at the terminal overlap must still reject.
    let mut disc_term = vec![0u32; win_len];
    let mut info_term = vec![0u32; win_len];
    for k in 0..=max_k {
        info_term[k] = 16;
    }
    for k in (win_len - 148)..=max_k {
        info_term[k] += 6;
        disc_term[k] += 6;
    }
    assert!(4 * disc_term[max_k] >= info_term[max_k]);
    let (rejected_term, num_term, den_term) = lock4_discordance_veto(&disc_term, &info_term, 100);
    assert!(
        rejected_term,
        "terminal 6/22 discordant overlap must still reject"
    );
    assert_eq!((num_term, den_term), (6, 22));

    // End-to-end: 40 same-orientation discordant bridge pairs trigger
    // Lock4Discordance and report the worst 40/72 visible window ratio.
    let fx = build_bridge_fixture(
        0x52D1_0000,
        FixtureOptions {
            discordant_pairs: 40,
            ..Default::default()
        },
    );
    let ver = verify_join(
        &fx.seeds,
        &fx.pe,
        &fx.sr,
        &fx.uniq,
        &fx.calib,
        &fx.candidate,
    )
    .expect("verify discordant fixture");
    assert!(!ver.accepted);
    assert_eq!(ver.rejection, Some("Lock4Discordance"));
    assert_eq!(ver.max_disc_num, 40);
    assert_eq!(ver.max_disc_den, 72);

    let ok_fx = build_bridge_fixture(0x52D1_0001, FixtureOptions::default());
    let ok_ver = verify_join(
        &ok_fx.seeds,
        &ok_fx.pe,
        &ok_fx.sr,
        &ok_fx.uniq,
        &ok_fx.calib,
        &ok_fx.candidate,
    )
    .expect("verify concordant fixture");
    assert!(ok_ver.accepted);
    assert_eq!(ok_ver.max_disc_num, 0);
    assert!(ok_ver.max_disc_den > 0);
}

fn make_extension_outcome(
    source_end: SeedEnd,
    stop_reason: StopReason,
    proposal: Option<DockProposal>,
) -> LocalExtensionOutcome {
    LocalExtensionOutcome {
        source_end,
        stop_reason,
        recruited_pairs: 0,
        recruited_srs: 0,
        max_k_loc: 0,
        escalations: 0,
        de_escalations: 0,
        extension_bases: 0,
        graph_vertices: 0,
        graph_transitions: 0,
        pass_count: 0,
        anchored_pairs_admitted: 0,
        repeat_tail_anchors_rejected: 0,
        anchor_resolved_branches: 0,
        tip_resolved_branches: 0,
        bubble_resolved_branches: 0,
        proposal,
    }
}

#[test]
fn s2_unblock_exclusive_onesided_promotion_and_tightened_locks() {
    let a = SeedEnd::new(0, TerminusSide::Right);
    let b = SeedEnd::new(1, TerminusSide::Left);
    let c = SeedEnd::new(2, TerminusSide::Right);
    let d = SeedEnd::new(3, TerminusSide::Left);
    let proposal = |source_end: SeedEnd, target_end: SeedEnd| DockProposal {
        source_end,
        target_end,
        gap: 0,
        bridge: Vec::new(),
        agreement_bases: 100,
        unique_anchors: 2,
    };
    let docked = |s: SeedEnd, t: SeedEnd| {
        make_extension_outcome(s, StopReason::Docked, Some(proposal(s, t)))
    };
    let ambiguous = |s: SeedEnd| make_extension_outcome(s, StopReason::AmbiguousDock, None);

    // Exclusive A -> B promotes as one-sided.
    let (cands, rej) = pair_lock1_proposals(&[docked(a, b)]);
    assert_eq!(rej, 0);
    assert_eq!(cands.len(), 1);
    assert!(cands[0].one_sided);
    assert_eq!((cands[0].source_end, cands[0].target_end), (a, b));
    assert!(promote_one_sided(&proposal(a, a)).is_none());
    let mut bad_gap = proposal(a, b);
    bad_gap.gap = 10;
    assert!(promote_one_sided(&bad_gap).is_none());

    // Any exclusivity violation rejects instead of promoting.
    for (label, outcomes, expected_rej) in [
        ("B AmbiguousDock", vec![docked(a, b), ambiguous(b)], 1usize),
        ("B -> C", vec![docked(a, b), docked(b, c)], 2),
        ("D -> B", vec![docked(a, b), docked(d, b)], 2),
        ("D -> A", vec![docked(a, b), docked(d, a)], 2),
    ] {
        let (cands, rej) = pair_lock1_proposals(&outcomes);
        assert!(cands.is_empty(), "{label} must not promote");
        assert_eq!(rej, expected_rej, "{label} rejection count");
    }

    // Reciprocal A <-> B stays non-one-sided.
    let (cands, rej) = pair_lock1_proposals(&[docked(a, b), docked(b, a)]);
    assert_eq!(rej, 0);
    assert_eq!(cands.len(), 1);
    assert!(!cands[0].one_sided);

    // n_obs=4 / s_a=4 fixture passes for one_sided=false but fails for true.
    let fx4 = {
        let mut fx = build_bridge_fixture(
            0x52D2_0000,
            FixtureOptions {
                crossing_count: 4,
                ..Default::default()
            },
        );
        fx.calib.rho = 4.0;
        fx
    };
    let ver_recip = verify_join(
        &fx4.seeds,
        &fx4.pe,
        &fx4.sr,
        &fx4.uniq,
        &fx4.calib,
        &fx4.candidate,
    )
    .expect("reciprocal crossing_count=4 verify");
    assert!(
        ver_recip.accepted,
        "crossing_count=4 must pass reciprocal locks: rejection={:?} n_obs={}",
        ver_recip.rejection, ver_recip.n_obs
    );
    assert_eq!(ver_recip.n_obs, 4);
    let mut one_sided_4 = fx4.candidate.clone();
    one_sided_4.one_sided = true;
    let ver_one4 = verify_join(
        &fx4.seeds,
        &fx4.pe,
        &fx4.sr,
        &fx4.uniq,
        &fx4.calib,
        &one_sided_4,
    )
    .expect("one-sided n_obs=4 verify");
    assert!(!ver_one4.accepted);
    assert_eq!(ver_one4.rejection, Some("Lock2RawSampleBelowMinimum"));

    // n_obs=5 but s_a=s_b=4 (mismatched observed pair not counted in Lock 3).
    let fx5_s4 = {
        let mut fx = build_bridge_fixture(
            0x52D2_0100,
            FixtureOptions {
                crossing_count: 4,
                mismatched_crossing_pairs: 1,
                ..Default::default()
            },
        );
        fx.calib.rho = 4.0;
        fx
    };
    let ver_recip5 = verify_join(
        &fx5_s4.seeds,
        &fx5_s4.pe,
        &fx5_s4.sr,
        &fx5_s4.uniq,
        &fx5_s4.calib,
        &fx5_s4.candidate,
    )
    .expect("reciprocal n_obs=5 s=4 verify");
    assert!(
        ver_recip5.accepted,
        "n_obs=5, s=4 must pass reciprocal locks: rejection={:?} n_obs={} comp={:?}",
        ver_recip5.rejection, ver_recip5.n_obs, ver_recip5.competition_support
    );
    assert_eq!(ver_recip5.n_obs, 5);
    assert_eq!(ver_recip5.competition_support.0, 4);
    let mut one_sided_s4 = fx5_s4.candidate.clone();
    one_sided_s4.one_sided = true;
    let ver_one_s4 = verify_join(
        &fx5_s4.seeds,
        &fx5_s4.pe,
        &fx5_s4.sr,
        &fx5_s4.uniq,
        &fx5_s4.calib,
        &one_sided_s4,
    )
    .expect("one-sided s=4 verify");
    assert!(!ver_one_s4.accepted);
    assert_eq!(ver_one_s4.rejection, Some("Lock3CompetitionSource"));

    // Accepted one-sided baseline: n_obs=5, s_a=s_b=5, 4*r<s.
    let fx5 = {
        let mut fx = build_bridge_fixture(
            0x52D2_0200,
            FixtureOptions {
                crossing_count: 5,
                ..Default::default()
            },
        );
        fx.calib.rho = 5.0;
        fx
    };
    let mut one_sided_ok = fx5.candidate.clone();
    one_sided_ok.one_sided = true;
    let ver_one_ok = verify_join(
        &fx5.seeds,
        &fx5.pe,
        &fx5.sr,
        &fx5.uniq,
        &fx5.calib,
        &one_sided_ok,
    )
    .expect("one-sided accepted verify");
    assert!(
        ver_one_ok.accepted,
        "one-sided n_obs=5, s_a=s_b=5, r=0 must accept: rejection={:?} n_obs={} comp={:?}",
        ver_one_ok.rejection, ver_one_ok.n_obs, ver_one_ok.competition_support
    );

    // Target-side r_b competition rejects Lock3CompetitionTarget.
    let fx_rb = {
        let mut fx = build_bridge_fixture(
            0x52D2_0300,
            FixtureOptions {
                crossing_count: 5,
                target_competitor_pairs: 2,
                ..Default::default()
            },
        );
        fx.calib.rho = 5.0;
        fx
    };
    let mut one_sided_rb = fx_rb.candidate.clone();
    one_sided_rb.one_sided = true;
    let ver_rb = verify_join(
        &fx_rb.seeds,
        &fx_rb.pe,
        &fx_rb.sr,
        &fx_rb.uniq,
        &fx_rb.calib,
        &one_sided_rb,
    )
    .expect("target-side r_b verify");
    assert!(!ver_rb.accepted);
    assert_eq!(ver_rb.rejection, Some("Lock3CompetitionTarget"));
    assert_eq!(ver_rb.competition_support, (5, 2, 5));
}

#[test]
fn s2_unblock_rule_a_per_branch_dissent_and_dominance_145_guard() {
    let dummy_for = |tag: u64| random_dna(tag, 60);

    // (a1) Rule A positive: anchored main 10 > anchored dead-end loser 2,
    // with higher-k=81 dissent recorded on the proven dead-end branch only.
    {
        let mut cfg = LocalExtensionConfig::for_tests();
        cfg.k_schedule = vec![41, 61, 81];
        let tag = 0x52D3_0000u64;
        let (a, b, seeds) = r1_local_extend_fixture(tag);
        let dummy = dummy_for(tag + 50);
        let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        // 4 long anchored main reads (support k=41/61/81).
        let mut long_main = a[900..1200].to_vec();
        long_main.extend_from_slice(&b[0..150]);
        for _ in 0..4 {
            pairs.push((long_main.clone(), dummy.clone()));
        }
        // 6 short-62 anchored main reads (support k=41/61, not k=81).
        let mut short62_main = a[1138..1200].to_vec();
        short62_main.extend_from_slice(&b[0..150]);
        for _ in 0..6 {
            pairs.push((short62_main.clone(), dummy.clone()));
        }
        // 6 unanchored 41-bp-overlap main reads (boost total main support to 16).
        let mut short41_main = a[1159..1200].to_vec();
        short41_main.extend_from_slice(&b[0..150]);
        for _ in 0..6 {
            pairs.push((short41_main.clone(), dummy.clone()));
        }
        // 2 long anchored dead-end branch reads (strict dead end at k=41/61/81).
        let mut dead_tail = random_dna(tag + 51, 20);
        dead_tail[0] = flip_branch_base(b[0]);
        let mut dead_read = a[900..1200].to_vec();
        dead_read.extend_from_slice(&dead_tail);
        for _ in 0..2 {
            pairs.push((dead_read.clone(), dummy.clone()));
        }
        let res = local_ext_round(4, &seeds, &pairs, &[], Some((520.0, 1.0)), &cfg);
        let a_right = res
            .outcomes
            .iter()
            .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
            .expect("A:Right");
        assert_eq!(
            a_right.stop_reason.as_str(),
            "Docked",
            "per-branch proven dead-end dissent must resolve Rule A: tip={} anchor={} bubble={}",
            a_right.tip_resolved_branches,
            a_right.anchor_resolved_branches,
            a_right.bubble_resolved_branches
        );
        assert!(a_right.tip_resolved_branches >= 1);
    }

    // (a2) Dissent bit from a branch not proven dead-end at current k (e here
    // is relative-noise-suppressed at k=41 but survives at k=61) keeps veto.
    {
        let mut cfg = LocalExtensionConfig::for_tests();
        cfg.k_schedule = vec![41, 61];
        let tag = 0x52D3_0100u64;
        let (a, b, seeds) = r1_local_extend_fixture(tag);
        let dummy = dummy_for(tag + 50);
        let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut long_main = a[900..1200].to_vec();
        long_main.extend_from_slice(&b[0..150]);
        for _ in 0..7 {
            pairs.push((long_main.clone(), dummy.clone()));
        }
        let mut short41_main = a[1159..1200].to_vec();
        short41_main.extend_from_slice(&b[0..150]);
        for _ in 0..60 {
            pairs.push((short41_main.clone(), dummy.clone()));
        }
        let mut dead_tail = random_dna(tag + 51, 20);
        dead_tail[0] = flip_branch_base(b[0]);
        let mut dead_read = a[900..1200].to_vec();
        dead_read.extend_from_slice(&dead_tail);
        for _ in 0..3 {
            pairs.push((dead_read.clone(), dummy.clone()));
        }
        let base_main = b[0];
        let base_dead = flip_branch_base(base_main);
        let base_e = [b'A', b'C', b'G', b'T']
            .into_iter()
            .find(|&x| x != base_main && x != base_dead)
            .expect("third base");
        let mut e_tail = random_dna(tag + 52, 20);
        e_tail[0] = base_e;
        let mut e_read = a[900..1200].to_vec();
        e_read.extend_from_slice(&e_tail);
        for _ in 0..2 {
            pairs.push((e_read.clone(), dummy.clone()));
        }
        let res = local_ext_round(4, &seeds, &pairs, &[], Some((520.0, 1.0)), &cfg);
        let a_right = res
            .outcomes
            .iter()
            .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
            .expect("A:Right");
        assert_eq!(
            a_right.stop_reason.as_str(),
            "AmbiguousBranch",
            "unexamined dissent bit must veto Rule A: tip={} bubble={}",
            a_right.tip_resolved_branches,
            a_right.bubble_resolved_branches
        );
        assert_eq!(a_right.tip_resolved_branches, 0);
    }

    // (a3) a_winner == max_other must reject (requires strict >).
    {
        let mut cfg = LocalExtensionConfig::for_tests();
        cfg.k_schedule = vec![41, 61];
        let tag = 0x52D3_0200u64;
        let (a, b, seeds) = r1_local_extend_fixture(tag);
        let dummy = dummy_for(tag + 50);
        let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut long_main = a[900..1200].to_vec();
        long_main.extend_from_slice(&b[0..150]);
        for _ in 0..3 {
            pairs.push((long_main.clone(), dummy.clone()));
        }
        let mut short41_main = a[1159..1200].to_vec();
        short41_main.extend_from_slice(&b[0..150]);
        for _ in 0..10 {
            pairs.push((short41_main.clone(), dummy.clone()));
        }
        let mut dead_tail = random_dna(tag + 51, 20);
        dead_tail[0] = flip_branch_base(b[0]);
        let mut dead_read = a[900..1200].to_vec();
        dead_read.extend_from_slice(&dead_tail);
        for _ in 0..3 {
            pairs.push((dead_read.clone(), dummy.clone()));
        }
        let res = local_ext_round(4, &seeds, &pairs, &[], Some((520.0, 1.0)), &cfg);
        let a_right = res
            .outcomes
            .iter()
            .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
            .expect("A:Right");
        assert_eq!(
            a_right.stop_reason.as_str(),
            "AmbiguousBranch",
            "a_winner == max_other must reject Rule A: tip={} bubble={}",
            a_right.tip_resolved_branches,
            a_right.bubble_resolved_branches
        );
        assert_eq!(a_right.tip_resolved_branches, 0);
    }

    // (b) Anchored 8:2, total 10:5 reconvergent repeat at local_depth=10
    // (1.50x > 1.45x) must be blocked before the 4:1 Mate dominance path.
    {
        let mut cfg = LocalExtensionConfig::for_tests();
        cfg.k_schedule = vec![41];
        let tag = 0x52D3_0300u64;
        let (a, b, seeds) = r1_local_extend_fixture(tag);
        let dummy = dummy_for(tag + 50);
        let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut main = a[900..1200].to_vec();
        main.extend_from_slice(&b[0..150]);
        let mut bmut = b[0..150].to_vec();
        bmut[0] = flip_branch_base(bmut[0]);
        let mut minor = a[900..1200].to_vec();
        minor.extend_from_slice(&bmut);
        for _ in 0..8 {
            pairs.push((main.clone(), dummy.clone()));
        }
        for _ in 0..2 {
            pairs.push((minor.clone(), dummy.clone()));
        }
        let mut main_short = a[1159..1200].to_vec();
        main_short.extend_from_slice(&b[0..150]);
        let mut minor_short = a[1159..1200].to_vec();
        minor_short.extend_from_slice(&bmut);
        for _ in 0..2 {
            pairs.push((main_short.clone(), dummy.clone()));
        }
        for _ in 0..3 {
            pairs.push((minor_short.clone(), dummy.clone()));
        }
        let res = local_ext_round(4, &seeds, &pairs, &[], Some((520.0, 1.0)), &cfg);
        assert!(
            res.anchored_pairs_admitted >= 10,
            "anchored_pairs_admitted={}",
            res.anchored_pairs_admitted
        );
        let a_right = res
            .outcomes
            .iter()
            .find(|o| o.source_end == SeedEnd::new(0, TerminusSide::Right))
            .expect("A:Right");
        assert_eq!(
            a_right.stop_reason.as_str(),
            "AmbiguousBranch",
            "anchored 8:2 1.50x reconvergent repeat must block Mate dominance: anchor={} tip={} bubble={}",
            a_right.anchor_resolved_branches,
            a_right.tip_resolved_branches,
            a_right.bubble_resolved_branches
        );
        assert_eq!(a_right.anchor_resolved_branches, 0);
        assert_eq!(a_right.tip_resolved_branches, 0);
        assert_eq!(a_right.bubble_resolved_branches, 0);
    }
}

// ---------------------------------------------------------------------------
// fastBact-v2-Lock24-Cert targeted certification tests (Step 1)
// ---------------------------------------------------------------------------

#[test]
fn s2_cert_csr_skewed_wave_budget_accounting() {
    let tag = 0x52E0_0000u64;
    let filler = vec![b'A'; 35];
    let long_seqs: Vec<Vec<u8>> = (0..1000u64)
        .map(|i| random_dna(tag + 1000 + i, 300))
        .collect();
    let mut query_keys: Vec<u64> = long_seqs
        .iter()
        .flat_map(|s| extract_minimizer_keys_k21_w15(s))
        .collect();
    query_keys.sort_unstable();
    query_keys.dedup();
    assert!(
        query_keys.len() > 4096,
        "wave accounting fixture must force Pass 2: {} keys",
        query_keys.len()
    );

    // Skewed pool: all 1,000 long records live in ordinal chunk 0 among four
    // PE chunks, plus one 5th SR chunk of constant filler.
    let mut skew_pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::with_capacity(32_768);
    for p in 0..32_768usize {
        if p < 500 {
            skew_pairs.push((long_seqs[p * 2].clone(), long_seqs[p * 2 + 1].clone()));
        } else {
            skew_pairs.push((filler.clone(), filler.clone()));
        }
    }
    let pe_skew = make_pool(&skew_pairs);
    let sr_skew = make_sr_pool(&[(0u32, filler.clone())]);
    assert_eq!(pe_skew.mate_count(), 65_536);
    assert_eq!(sr_skew.sr_count(), 1);

    // Uniform pool: the same 1,000 long sequences spread evenly across all
    // four PE chunks (200 records each) and the single SR chunk (200 records).
    let mut uniform_pairs: Vec<(Vec<u8>, Vec<u8>)> = vec![(filler.clone(), filler.clone()); 32_768];
    for chunk in 0..4usize {
        for j in 0..100usize {
            let pair_idx = chunk * 8192 + j;
            let base = chunk * 200 + j * 2;
            uniform_pairs[pair_idx] = (long_seqs[base].clone(), long_seqs[base + 1].clone());
        }
    }
    let pe_uniform = make_pool(&uniform_pairs);
    let sr_entries: Vec<(u32, Vec<u8>)> = (0..200usize)
        .map(|i| (2000u32 + i as u32, long_seqs[800 + i].clone()))
        .collect();
    let sr_uniform = make_sr_pool(&sr_entries);
    assert_eq!(pe_uniform.mate_count(), 65_536);
    assert_eq!(sr_uniform.sr_count(), 200);

    let oracle_skew = oracle_csr(&pe_skew, &sr_skew, &query_keys, false, usize::MAX);
    let oracle_uniform = oracle_csr(&pe_uniform, &sr_uniform, &query_keys, false, usize::MAX);
    assert_eq!(oracle_skew.2.len(), oracle_uniform.2.len());
    let total_postings = oracle_skew.2.len();
    let final_bytes = minimizer_index_bytes(oracle_skew.0.len(), total_postings);
    let total_chunks = 5usize;
    let skew_wave_bytes = total_postings
        .saturating_mul(16)
        .saturating_add(4 * 8 + std::mem::size_of::<Vec<u64>>());
    let old_wave_bytes = total_postings
        .div_ceil(total_chunks)
        .saturating_mul(16)
        .max(16_384usize * 8)
        .saturating_add(std::mem::size_of::<Vec<u64>>());

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("budget pool");
    let build = |pe: &PackedPePool, sr: &PackedSuperReadPool, budget: usize, wave: usize| {
        pool.install(|| {
            MinimizerIndex::build_for_seed_set_with_budget_and_wave(
                pe,
                sr,
                &query_keys,
                usize::MAX,
                budget,
                wave,
            )
        })
    };

    // Find the exact skewed required budget (fill-wave dominated with
    // wave_chunks=1), then choose one byte below it: strictly above the old
    // average-chunk estimate yet below the true chunk-0 wave peak.
    let mut lo = final_bytes;
    let mut hi = final_bytes.saturating_add(64 * 1024 * 1024);
    assert!(
        build(&pe_skew, &sr_skew, hi, 1).is_ok(),
        "upper budget probe must succeed"
    );
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if build(&pe_skew, &sr_skew, mid, 1).is_ok() {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    let min_skewed_budget = lo;
    let budget = min_skewed_budget.saturating_sub(1);
    let old_estimate_lower_bound = min_skewed_budget
        .saturating_sub(skew_wave_bytes)
        .saturating_add(old_wave_bytes);
    assert!(
        budget > old_estimate_lower_bound,
        "budget={budget} must exceed old average-chunk estimate {old_estimate_lower_bound}"
    );
    assert!(
        budget < min_skewed_budget,
        "budget={budget} must be below true chunk-0 peak {min_skewed_budget}"
    );

    let err = build(&pe_skew, &sr_skew, budget, 1).expect_err("skewed wave budget must reject");
    let msg = format!("{err:#}");
    assert!(
        msg.contains("minimizer index budget exceeded"),
        "unexpected rejection: {msg}"
    );

    let uniform_idx = build(&pe_uniform, &sr_uniform, budget, 1)
        .expect("uniform distribution must pass under the same budget");
    assert_eq!(uniform_idx.keys, oracle_uniform.0);
    assert_eq!(uniform_idx.offsets, oracle_uniform.1);
    assert_eq!(uniform_idx.postings, oracle_uniform.2);

    let skew_idx = build(&pe_skew, &sr_skew, min_skewed_budget, 1)
        .expect("skewed distribution must pass with sufficient budget");
    assert_eq!(skew_idx.keys, oracle_skew.0);
    assert_eq!(skew_idx.offsets, oracle_skew.1);
    assert_eq!(skew_idx.postings, oracle_skew.2);
}

fn circular_31_key(seq: &[u8], start: usize) -> u64 {
    let len = seq.len();
    let mut buf = [0u8; 31];
    for i in 0..31 {
        buf[i] = seq[(start + i) % len];
    }
    let kmer = Kmer9::from_ascii(&buf, 31).expect("circular 31mer");
    let (canon, _) = kmer.canonicalize(31);
    canon.w[0]
}

fn independent_depth(index: &ValidationIndex, key: u64) -> u32 {
    let mut last_pair: Option<u32> = None;
    let mut count = 0u32;
    for &posting in index.query(key) {
        if posting & (1u32 << 31) != 0 {
            break;
        }
        let pair = posting >> 1;
        if last_pair != Some(pair) {
            count = count.saturating_add(1);
            last_pair = Some(pair);
        }
    }
    count
}

fn test_lower_median(values: &mut [u32]) -> u32 {
    values.sort_unstable();
    values[(values.len() - 1) / 2]
}

#[test]
fn s2_cert_oversized_singleton_chunked_validation_equivalence() {
    let fx = build_bridge_fixture(
        0x52F0_0000,
        FixtureOptions {
            repeat_len: Some(70),
            repeat_high_depth_pairs: 12,
            repeat_flank_depth_pairs: 4,
            circular_repeat_seed: true,
            ..Default::default()
        },
    );
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("chunked validation pool");
    let candidates = vec![fx.candidate.clone()];
    let unlimited = verify_join_batch_with_key_limit(
        &pool,
        &fx.seeds,
        &fx.pe,
        &fx.sr,
        &fx.uniq,
        &fx.calib,
        &candidates,
        usize::MAX,
    )
    .expect("unlimited verification");
    assert_eq!(unlimited.verifications.len(), 1);
    assert_eq!(unlimited.oversized_singletons, 0);
    let union_len = unlimited.max_batch_union_keys;
    assert!(
        union_len > 64,
        "fixture must exercise oversized singleton validation: union_len={union_len}"
    );
    assert_eq!(unlimited.max_index_build_keys, union_len);
    let ver_unlimited = &unlimited.verifications[0];
    assert!(
        ver_unlimited.accepted,
        "circular repeat fixture must be accepted: rejection={:?}",
        ver_unlimited.rejection
    );
    assert!(
        ver_unlimited.repeat_exemptions >= 1,
        "Lock 4.4 DepthProfile must execute and exempt the verified repeat"
    );
    assert_eq!(ver_unlimited.duplication_candidates, 0);

    // Independent full-circle reference (P0-01): construct the exact
    // full-circle 31-mer support (matched circular interval plus the complete
    // circular flank baseline including wraparound starts [len-30, len)) in
    // the test itself, and verify the duplication/exemption decision matches.
    let cseed = fx
        .seeds
        .iter()
        .find(|s| s.is_circular)
        .expect("circular repeat seed");
    let c_len = cseed.seq.len();
    let rep_start = c_len - 10;
    let rep_len = 70usize;
    let flank = c_len.min(100);
    let mut ref_keys: Vec<u64> = Vec::new();
    for p in 0..=flank.saturating_sub(31) {
        ref_keys.push(circular_31_key(&cseed.seq, p));
    }
    for p in (c_len - flank)..c_len {
        ref_keys.push(circular_31_key(&cseed.seq, p));
    }
    for i in 0..(rep_len - 30) {
        ref_keys.push(circular_31_key(&cseed.seq, (rep_start + i) % c_len));
    }
    ref_keys.sort_unstable();
    ref_keys.dedup();
    let ref_index = ValidationIndex::build_for_keys(&fx.pe, &fx.sr, &ref_keys)
        .expect("full-circle reference index");
    let mut ref_interval_depths: Vec<u32> = (0..(rep_len - 30))
        .map(|i| {
            let key = circular_31_key(&cseed.seq, (rep_start + i) % c_len);
            independent_depth(&ref_index, key)
        })
        .collect();
    let mut ref_baseline_depths: Vec<u32> = Vec::new();
    for p in 0..=flank.saturating_sub(31) {
        ref_baseline_depths.push(independent_depth(
            &ref_index,
            circular_31_key(&cseed.seq, p),
        ));
    }
    for p in (c_len - flank)..c_len {
        ref_baseline_depths.push(independent_depth(
            &ref_index,
            circular_31_key(&cseed.seq, p),
        ));
    }
    let ref_baseline = test_lower_median(&mut ref_baseline_depths);
    let ref_median = test_lower_median(&mut ref_interval_depths);
    assert!(ref_baseline > 0);
    let ref_above = ref_interval_depths
        .iter()
        .filter(|&&d| (d as u64) * 2 > (ref_baseline as u64) * 3)
        .count();
    assert!(
        (ref_median as u64) * 2 > (ref_baseline as u64) * 3
            && (ref_above as u64) * 5 >= (ref_interval_depths.len() as u64) * 4,
        "independent full-circle reference must authorize the exemption: \
         baseline={ref_baseline} median={ref_median} above={ref_above}/{}",
        ref_interval_depths.len()
    );

    for limit in [0usize, 1, 64, union_len, usize::MAX] {
        let effective_limit = limit.max(1);
        let report = verify_join_batch_with_key_limit(
            &pool,
            &fx.seeds,
            &fx.pe,
            &fx.sr,
            &fx.uniq,
            &fx.calib,
            &candidates,
            limit,
        )
        .expect("bounded verification");
        assert_eq!(report.max_batch_union_keys, union_len);
        assert!(
            report.max_index_build_keys <= effective_limit,
            "limit={limit} effective={effective_limit} physical build={}",
            report.max_index_build_keys
        );
        if union_len > effective_limit {
            assert_eq!(report.oversized_singletons, 1, "limit={limit}");
        } else {
            assert_eq!(report.oversized_singletons, 0, "limit={limit}");
        }
        assert_batch_report_scientific_eq(&report, &unlimited);
    }
}

#[test]
fn s2_cert_lock4_unrelated_seed_and_regression_guards() {
    // PlacementLocus::Seed(other) for a third, unrelated seed must trigger
    // Lock4Discordance (RETAIN_LOCK4_UNCHANGED).
    let unrelated = build_bridge_fixture(
        0x5300_0000,
        FixtureOptions {
            unrelated_seed_discordant_pairs: 40,
            ..Default::default()
        },
    );
    let unrelated_ver = verify_join(
        &unrelated.seeds,
        &unrelated.pe,
        &unrelated.sr,
        &unrelated.uniq,
        &unrelated.calib,
        &unrelated.candidate,
    )
    .expect("verify unrelated-seed discordance");
    assert!(!unrelated_ver.accepted);
    assert_eq!(unrelated_ver.rejection, Some("Lock4Discordance"));
    assert_eq!(unrelated_ver.max_disc_num, 40);

    // Endpoint source_seed/target_seed mates outside the 300 bp validation
    // window are represented as Collapsed x_seq placements (neither endpoint
    // seed may be emitted as PlacementLocus::Seed(_)), so they remain
    // concordant and never create discordance votes.
    let base = build_bridge_fixture(0x5300_0100, FixtureOptions::default());
    let base_ver = verify_join(
        &base.seeds,
        &base.pe,
        &base.sr,
        &base.uniq,
        &base.calib,
        &base.candidate,
    )
    .expect("verify baseline endpoint fixture");
    assert!(base_ver.accepted);
    let endpoints = build_bridge_fixture(
        0x5300_0200,
        FixtureOptions {
            source_outside_window_pairs: 4,
            target_outside_window_pairs: 4,
            ..Default::default()
        },
    );
    let endpoints_ver = verify_join(
        &endpoints.seeds,
        &endpoints.pe,
        &endpoints.sr,
        &endpoints.uniq,
        &endpoints.calib,
        &endpoints.candidate,
    )
    .expect("verify endpoint-outside-window fixture");
    assert!(
        endpoints_ver.accepted,
        "endpoint mates outside 300 bp window must remain Collapsed-concordant: rejection={:?}",
        endpoints_ver.rejection
    );
    assert_eq!(endpoints_ver.max_disc_num, 0);
    assert!(
        endpoints_ver.max_disc_den >= base_ver.max_disc_den,
        "endpoint fixture informative pairs must remain counted: base={} endpoints={}",
        base_ver.max_disc_den,
        endpoints_ver.max_disc_den
    );

    // Same-strand Collapsed pairs stay rejected as discordant.
    let same_strand = build_bridge_fixture(
        0x5300_0300,
        FixtureOptions {
            discordant_pairs: 40,
            ..Default::default()
        },
    );
    let same_strand_ver = verify_join(
        &same_strand.seeds,
        &same_strand.pe,
        &same_strand.sr,
        &same_strand.uniq,
        &same_strand.calib,
        &same_strand.candidate,
    )
    .expect("verify same-strand guard");
    assert!(!same_strand_ver.accepted);
    assert_eq!(same_strand_ver.rejection, Some("Lock4Discordance"));

    // Opposite-strand rf_inverted (sf > sr) pairs stay rejected.
    let rf_inverted = build_bridge_fixture(
        0x5300_0400,
        FixtureOptions {
            rf_inverted_pairs: 40,
            ..Default::default()
        },
    );
    let rf_inverted_ver = verify_join(
        &rf_inverted.seeds,
        &rf_inverted.pe,
        &rf_inverted.sr,
        &rf_inverted.uniq,
        &rf_inverted.calib,
        &rf_inverted.candidate,
    )
    .expect("verify rf_inverted guard");
    assert!(!rf_inverted_ver.accepted);
    assert_eq!(rf_inverted_ver.rejection, Some("Lock4Discordance"));
    assert_eq!(rf_inverted_ver.max_disc_num, 40);

    // Terminal window veto arithmetic: 3/3 and terminal 6/22 stay rejected.
    let win_len = 1050usize;
    let max_k = win_len - 100;
    let mut disc_3 = vec![0u32; win_len];
    let mut info_3 = vec![0u32; win_len];
    for k in 0..=max_k {
        disc_3[k] = 3;
        info_3[k] = 3;
    }
    let (rejected_3, num_3, den_3) = lock4_discordance_veto(&disc_3, &info_3, 100);
    assert!(rejected_3);
    assert_eq!((num_3, den_3), (3, 3));
    let mut disc_term = vec![0u32; win_len];
    let mut info_term = vec![0u32; win_len];
    for k in 0..=max_k {
        info_term[k] = 16;
    }
    for k in (win_len - 148)..=max_k {
        info_term[k] += 6;
        disc_term[k] += 6;
    }
    let (rejected_term, num_term, den_term) = lock4_discordance_veto(&disc_term, &info_term, 100);
    assert!(rejected_term);
    assert_eq!((num_term, den_term), (6, 22));
}
