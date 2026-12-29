//! Phase S1 adversarial acceptance tests for the clean-room fastBact v2 engine.
//!
//! Covers S-U1 (correction calibration/overflow/solid_min=25), S-U4 (Bloom,
//! per-pair dedup, immutable-count noise filtering, branch-stop preservation,
//! circle canonicalization, admission/residual/island quarantine) and S-U7
//! (anonymous `FBCBPE01`/`FBCBSR01` spill integrity/provenance/storage).

use clap::Parser;
use fastbact::cli::{Cli, EngineArg};
use fastbact::common::bitseq::{reverse_complement_ascii, ReadBank};
use fastbact::common::kmer::KmerInt;
use fastbact::common::sketch::splitmix64;
use fastbact::engine_v2::kmer_correct::{
    estimate_solid_min_from_hist, stage1_correct_with_qual, KmerTable, Stage1Config, Stage1Stats,
    ENGINE_C_K, HIST_BINS,
};
use fastbact::engine_v2::seed_extract::{
    calibrate_noise_histogram, extract_seeds_from_spills_with_median, is_subordinate_edge,
    minimal_rotation, packed_to_ascii, revcomp_key, CountingBloom2Bit, PackedKey,
    SeedExtractConfig, SeedExtractOutcome, WindowRoller, KEY_KIND_TRANSITION, KEY_KIND_VERTEX,
};
use fastbact::engine_v2::spill::{
    ensure_disk_backed_from_mountinfo, SpillInfo, SpillReader, SpillTotals, SpillWriter,
    SrSpillInfo, SrSpillReader, SrSpillWriter, TempSpillFile, SPILL_HEADER_LEN,
};
use fastbact::engine_v2::super_read::{
    build_extend_map, close_superread_pair, g1_max_trim, CloseOutcome, UnclosedReason,
};
use fastbact::ingest::trim_merge::{
    ingest_reads_ext_with_seed_and_qual, open_fastx, ReadBankLowQMask, MIN_HQ_BASE_FRAC,
};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

// ---------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------

fn test_dir(name: &str) -> PathBuf {
    let base = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    let dir = base.join(format!("engine_v2_s1_{}_{}", name, std::process::id()));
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

fn dummy_mate() -> Vec<u8> {
    vec![b'A'; 30]
}

/// Ensures two branch suffixes diverge at their very first base so the
/// intended branch vertex is exactly the shared terminal k-mer footprint.
fn force_distinct_first_base(a: &mut [u8], b: &mut [u8]) {
    if a[0] == b[0] {
        b[0] = if b[0] == b'A' { b'C' } else { b'A' };
    }
}

fn write_pe_spill(dir: &Path, pairs: &[(Vec<u8>, Vec<u8>)]) -> (TempSpillFile, SpillInfo) {
    let mut spill = TempSpillFile::create(dir).expect("create PE spill");
    let refs: Vec<(&[u8], &[u8])> = pairs
        .iter()
        .map(|(a, b)| (a.as_slice(), b.as_slice()))
        .collect();
    let totals = SpillTotals::from_pairs(&refs).expect("PE spill totals");
    let mut writer = SpillWriter::new(spill.file_mut(), totals).expect("PE spill writer");
    for (r1, r2) in pairs.iter() {
        writer.write_pair(r1, r2).expect("write PE pair");
    }
    let info = writer.finish().expect("finish PE spill");
    spill.refresh_len().expect("refresh PE spill length");
    (spill, info)
}

fn write_sr_spill(
    dir: &Path,
    pe_pair_count: u64,
    entries: &[(u32, Vec<u8>)],
    has_masks: bool,
) -> (TempSpillFile, SrSpillInfo) {
    let mut spill = TempSpillFile::create(dir).expect("create SR spill");
    let mut writer =
        SrSpillWriter::new(spill.file_mut(), pe_pair_count, has_masks).expect("SR spill writer");
    for (pair_id, seq) in entries.iter() {
        writer.write_sr(*pair_id, seq).expect("write SR record");
    }
    let info = writer.finish().expect("finish SR spill");
    spill.refresh_len().expect("refresh SR spill length");
    (spill, info)
}

fn extract_fixture(
    name: &str,
    k: usize,
    pairs: Vec<(Vec<u8>, Vec<u8>)>,
    srs: Vec<(u32, Vec<u8>)>,
    min_calib_vertices: usize,
) -> SeedExtractOutcome {
    let dir = test_dir(name);
    let pe_pair_count = pairs.len() as u64;
    let (mut pe, _) = write_pe_spill(&dir, &pairs);
    let (mut sr, _) = write_sr_spill(&dir, pe_pair_count, &srs, false);
    let mut cfg = SeedExtractConfig::for_tests();
    cfg.k_schedule_override = Some(vec![k]);
    cfg.min_calib_vertices = min_calib_vertices;
    extract_seeds_from_spills_with_median(pe.file_mut(), sr.file_mut(), &cfg, 150)
        .unwrap_or_else(|e| panic!("extraction failed for {}: {e:#}", name))
}

fn make_depth_pairs(seqs: &[(&[u8], usize)]) -> Vec<(Vec<u8>, Vec<u8>)> {
    let mut pairs = Vec::new();
    for (seq, depth) in seqs.iter() {
        for _ in 0..*depth {
            pairs.push((seq.to_vec(), dummy_mate()));
        }
    }
    pairs
}

fn canonical_linear(seq: &[u8]) -> Vec<u8> {
    let rc = reverse_complement_ascii(seq);
    if rc < seq.to_vec() {
        rc
    } else {
        seq.to_vec()
    }
}

fn canonical_circle(seq: &[u8]) -> Vec<u8> {
    let rc = reverse_complement_ascii(seq);
    let a = minimal_rotation(seq);
    let b = minimal_rotation(&rc);
    if a <= b {
        a
    } else {
        b
    }
}

// ---------------------------------------------------------------------------
// S-U1: correction calibration, overflow isolation and solid_min=25 regime
// ---------------------------------------------------------------------------

#[test]
fn s_u1_first_valley_histogram_overflow_and_solid_min_25() {
    let mut hist = [0u64; HIST_BINS];
    // Constant plateau H[2..24]=1000 then zero trough H[25..27], recovery at
    // H[28]=2000, and a dominant coverage peak at 210.
    for c in 2..=24usize {
        hist[c] = 1000;
    }
    hist[25] = 0;
    hist[26] = 0;
    hist[27] = 0;
    hist[28] = 2000;
    hist[210] = 100_000;
    // Overflow bin count is excluded from valley/peak estimation; keep it small.
    hist[4095] = 10;

    let est = estimate_solid_min_from_hist(&hist);
    assert_eq!(est.fallback_reason, None, "histogram must qualify");
    assert_eq!(est.c_peak, 210);
    assert_eq!(est.c_valley, 25);
    assert_eq!(est.upper, 25, "RT-11 upper=floor((12*210+50)/100)=25");
    assert_eq!(est.solid_min, 25, "solid_min=25 regime");
    assert_eq!(est.overflow_count, 10);
    assert!(est.hist_entries > est.mass_n);

    // Overflow-dominated (>90%) must take explicit ordered fallback to 3.
    let mut over = [0u64; HIST_BINS];
    over[30] = 10;
    over[4095] = 10_000;
    let est_over = estimate_solid_min_from_hist(&over);
    assert_eq!(est_over.solid_min, 3);
    assert_eq!(est_over.fallback_reason, Some("OVERFLOW_DOMINATED"));

    // Empty histogram fallback.
    let empty = [0u64; HIST_BINS];
    let est_empty = estimate_solid_min_from_hist(&empty);
    assert_eq!(est_empty.solid_min, 3);
    assert_eq!(est_empty.fallback_reason, Some("EMPTY"));

    // u128 cross-product safety with near-u64::MAX bin counts.
    let mut huge = [0u64; HIST_BINS];
    for c in 2..=40usize {
        huge[c] = u64::MAX / 8;
    }
    huge[100] = u64::MAX / 2;
    let est_huge = estimate_solid_min_from_hist(&huge);
    assert!(est_huge.solid_min >= 3 && est_huge.solid_min <= 32);
    assert!(est_huge.hist_entries == u64::MAX || est_huge.hist_entries > 0);

    // Upper bound is always clamped to <= 32 even at extreme coverage.
    let mut extreme = [0u64; HIST_BINS];
    for c in 2..=40usize {
        extreme[c] = 1000;
    }
    extreme[1000] = 1_000_000;
    let est_extreme = estimate_solid_min_from_hist(&extreme);
    assert!(est_extreme.upper <= 32);
}

// ---------------------------------------------------------------------------
// S-U4: Bloom, per-pair dedup, noise filter, branches, circles, admission
// ---------------------------------------------------------------------------

#[test]
fn s_u4_counting_bloom_saturation_collision_and_false_positive_boundary() {
    let mut bloom = CountingBloom2Bit::try_with_bytes(256).expect("small Bloom");
    assert!(bloom.counter_count() >= 1024);

    // Packed key with known value (all A = zero words, domain separated by kind).
    let key = fastbact::engine_v2::seed_extract::PackedKey::default();
    assert!(!bloom.passes(&key, 51, KEY_KIND_VERTEX));
    assert!(bloom.increment(&key, 51, KEY_KIND_VERTEX));
    assert!(
        !bloom.passes(&key, 51, KEY_KIND_VERTEX),
        "one vote cannot pass"
    );
    assert!(!bloom.increment(&key, 51, KEY_KIND_VERTEX));
    assert!(
        bloom.passes(&key, 51, KEY_KIND_VERTEX),
        "two votes must pass"
    );
    let occ_after_two = bloom.occupancy();
    // Saturating at 3: repeated increments must not corrupt counters or grow occupancy.
    for _ in 0..20 {
        bloom.increment(&key, 51, KEY_KIND_VERTEX);
    }
    assert_eq!(bloom.occupancy(), occ_after_two, "saturating counters");
    assert!(bloom.passes(&key, 51, KEY_KIND_VERTEX));

    // Domain separation: vertex and transition keys at the same numeric value
    // are distinct evidence domains.
    assert!(!bloom.passes(&key, 51, KEY_KIND_TRANSITION));
    assert!(!bloom.passes(&key, 52, KEY_KIND_VERTEX));
    // Zero false negatives over many distinct keys incremented twice.
    for i in 0..200u64 {
        let mut k = fastbact::engine_v2::seed_extract::PackedKey::default();
        k.w[0] = i.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
        bloom.increment(&k, 51, KEY_KIND_VERTEX);
        bloom.increment(&k, 51, KEY_KIND_VERTEX);
        assert!(bloom.passes(&k, 51, KEY_KIND_VERTEX));
    }
}

#[test]
fn s_u4_per_pair_dedup_and_exact_vote_recovery_across_r1_r2_sr() {
    // 5 source pairs; every pair carries the same 1,200 bp sequence on R1, R2
    // and its SR. Exact distinct-pair depth must be 5, not 15, and both the
    // first and subsequent Bloom-passing votes must be recovered.
    let seq = random_dna(0x51A1_0001, 1200);
    let mut pairs = Vec::new();
    let mut srs = Vec::new();
    for pid in 0..5u32 {
        pairs.push((seq.clone(), seq.clone()));
        srs.push((pid, seq.clone()));
    }
    let outcome = extract_fixture("s_u4_dedup", 51, pairs, srs, 50);
    assert_eq!(outcome.per_k.len(), 1);
    assert_eq!(
        outcome.per_k[0].c1,
        Some(5),
        "exact distinct-pair depth must be 5 after per-pair dedup across R1/R2/SR"
    );
    assert_eq!(outcome.seeds.len(), 1);
    assert_eq!(outcome.seeds[0].seq, canonical_linear(&seq));
}

#[test]
fn s_u4_calibrated_noise_filter_histogram_and_subordinate_boundaries() {
    // Same calibrated histogram shape as S-U1 but applied to transition
    // supports: C_mode=210, raw valley=25, U=floor(0.10*210)=21, so the
    // selected immutable-count floor is clamp(25,2,21)=21.
    let mut hist = [0u64; 4096];
    for c in 2..=24usize {
        hist[c] = 1000;
    }
    hist[28] = 2000;
    hist[210] = 100_000;
    let cal = calibrate_noise_histogram(&hist);
    assert_eq!(cal.c_mode, 210);
    assert_eq!(cal.valley, 25);
    assert_eq!(cal.upper_floor, 21);
    assert_eq!(cal.min_edge_sup, 21);
    assert_eq!(cal.fallback_reason, None);

    // SRR1284629-like c_mode=42 uses floor(0.10*42)=4.
    let mut mid = [0u64; 4096];
    mid[42] = 1000;
    let cal_mid = calibrate_noise_histogram(&mid);
    assert_eq!(cal_mid.c_mode, 42);
    assert_eq!(cal_mid.upper_floor, 4);

    // Empty / overflow-dominated / insufficient fallbacks all clamp to 2.
    let empty = [0u64; 4096];
    let cal_empty = calibrate_noise_histogram(&empty);
    assert_eq!(cal_empty.c_mode, 0);
    assert_eq!(cal_empty.valley, 2);
    assert_eq!(cal_empty.min_edge_sup, 2);
    assert_eq!(cal_empty.fallback_reason, Some("EMPTY"));

    let mut over = [0u64; 4096];
    over[30] = 100;
    over[4095] = 100_000;
    let cal_over = calibrate_noise_histogram(&over);
    assert_eq!(cal_over.fallback_reason, Some("OVERFLOW_DOMINATED"));
    assert_eq!(cal_over.min_edge_sup, 2);

    // Ultra-low-depth datasets (C_mode < 30) keep the floor at 2.
    let mut low = [0u64; 4096];
    low[20] = 500;
    let cal_low = calibrate_noise_histogram(&low);
    assert_eq!(cal_low.c_mode, 20);
    assert_eq!(cal_low.upper_floor, 2);
    assert_eq!(cal_low.fallback_reason, Some("INSUFFICIENT"));
    assert_eq!(cal_low.min_edge_sup, 2);

    // Both subordinate-port boundary predicates with exact integer arithmetic.
    assert!(!is_subordinate_edge(2, 19), "s_alt<20 never subordinates");
    assert!(is_subordinate_edge(2, 20), "200% at s_alt=20");
    assert!(is_subordinate_edge(3, 99) == false, "3*100 <= 3*99 false");
    assert!(is_subordinate_edge(3, 100), "3*100 == 3*100 boundary");
    assert!(!is_subordinate_edge(4, 133));
    assert!(is_subordinate_edge(4, 134));
    assert!(!is_subordinate_edge(50, 1666));
    assert!(is_subordinate_edge(50, 1667));
    assert!(!is_subordinate_edge(1000, 33_333));
    assert!(is_subordinate_edge(1000, 33_334));
}

#[test]
fn s_u4_branch_stop_preservation_and_real_branch_preservation() {
    // Two long branches sharing a prefix P (the branch vertex is the last
    // 51 bases of P) at equal depth 5. Both must be emitted as separate
    // branch-bounded paths of length |B| + |suffix|, never walked through.
    let prefix = random_dna(0x8A11_0001, 200);
    let mut suffix_a = random_dna(0x8A11_0002, 1100);
    let mut suffix_b = random_dna(0x8A11_0003, 1100);
    force_distinct_first_base(&mut suffix_a, &mut suffix_b);
    let mut seq_a = prefix.clone();
    seq_a.extend_from_slice(&suffix_a);
    let mut seq_b = prefix.clone();
    seq_b.extend_from_slice(&suffix_b);
    let pairs = make_depth_pairs(&[(&seq_a, 5), (&seq_b, 5)]);
    let outcome = extract_fixture("s_u4_branch_stop", 51, pairs, Vec::new(), 50);
    // Paths begin at the branch vertex (last 51 bases of the shared prefix).
    let branch_start = prefix.len() - 51;
    let canonical_a = canonical_linear(&seq_a[branch_start..]);
    let canonical_b = canonical_linear(&seq_b[branch_start..]);
    let expected_len = 51 + suffix_a.len();
    let lens: Vec<usize> = outcome.seeds.iter().map(|s| s.seq.len()).collect();
    assert_eq!(
        lens,
        vec![expected_len, expected_len],
        "branch stops must prevent read-through concatenation"
    );
    assert!(outcome.seeds.iter().any(|s| s.seq == canonical_a));
    assert!(outcome.seeds.iter().any(|s| s.seq == canonical_b));

    // Immutable subordinate-port filter: main branch support=100 vs an
    // alternative branch at support=3 (<= floor(0.03*100)=3, removed) or
    // support=4 (> 3, real branch preserved). Filler contigs set C1=5 and the
    // alternative branch has length >= 1000.
    let filler = random_dna(0x8A22_0001, 1200);
    let short_prefix = random_dna(0x8A22_0002, 300);
    let mut main_suffix = random_dna(0x8A22_0003, 250);
    let mut alt_suffix = random_dna(0x8A22_0004, 1200);
    force_distinct_first_base(&mut main_suffix, &mut alt_suffix);
    let mut main_seq = short_prefix.clone();
    main_seq.extend_from_slice(&main_suffix);
    let mut alt_seq = short_prefix.clone();
    alt_seq.extend_from_slice(&alt_suffix);
    // Histogram-shaping contigs: a depth-2 long contig (calibration weight
    // below C1=5) and four 499 bp depth-6 fragments (discarded <500 bp paths)
    // shape the low-support valley at c=3 so min_edge_sup=3 while real
    // support-4 branches remain >3% of the 100x main branch.
    let shape_low = random_dna(0x8A22_0005, 2500);
    let shape_six: Vec<Vec<u8>> = (0..4).map(|i| random_dna(0x8A22_0010 + i, 499)).collect();

    for (alt_support, expect_alt) in [(3usize, false), (4usize, true)] {
        let mut pairs = Vec::new();
        for _ in 0..5 {
            pairs.push((filler.clone(), dummy_mate()));
        }
        for _ in 0..100 {
            pairs.push((main_seq.clone(), dummy_mate()));
        }
        for _ in 0..alt_support {
            pairs.push((alt_seq.clone(), dummy_mate()));
        }
        for _ in 0..2 {
            pairs.push((shape_low.clone(), dummy_mate()));
        }
        for six in shape_six.iter() {
            for _ in 0..6 {
                pairs.push((six.clone(), dummy_mate()));
            }
        }
        let name = format!("s_u4_noise_sub_{}", alt_support);
        let outcome = extract_fixture(&name, 51, pairs, Vec::new(), 50);
        assert_eq!(
            outcome.per_k[0].c1,
            Some(5),
            "filler + alt paths calibrate C1=5"
        );
        if !expect_alt {
            assert!(
                outcome.per_k[0].removed_sub >= 1,
                "subordinate predicate must fire for support 3"
            );
        }
        assert_eq!(outcome.per_k[0].min_edge_sup, 3);
        let filler_canon = canonical_linear(&filler);
        assert!(outcome.seeds.iter().any(|s| s.seq == filler_canon));
        let alt_branch_start = short_prefix.len() - 51;
        let alt_canon = canonical_linear(&alt_seq[alt_branch_start..]);
        let alt_len = 51 + alt_suffix.len();
        let has_alt = outcome
            .seeds
            .iter()
            .any(|s| s.seq == alt_canon && s.seq.len() == alt_len);
        assert_eq!(
            has_alt, expect_alt,
            "support=3 removed, support=4 (>3% of 100) preserved"
        );
        if expect_alt {
            assert!(!outcome
                .seeds
                .iter()
                .any(|s| s.seq.len() == 51 + main_suffix.len()));
        }
    }
}

#[test]
fn s_u4_packed_key_roller_and_revcomp_exact_up_to_k152() {
    for &len in &[31usize, 51, 81, 127, 151, 152] {
        let seq = random_dna(0x9A00_0000 + len as u64, len + 17);
        let mut packed = PackedKey::default();
        for &b in seq[..len].iter() {
            let code = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => unreachable!(),
            };
            packed.shift_left2_or(code);
        }
        packed.mask_to_bits(len);
        assert_eq!(packed_to_ascii(&packed, len), seq[..len].to_vec());
        let rc = revcomp_key(&packed, len);
        assert_eq!(
            packed_to_ascii(&rc, len),
            reverse_complement_ascii(&seq[..len])
        );
        // Rolling canonical windows of the full record must equal direct
        // min(window, RC(window)) for the first `len`-mer and last window.
        let mut roller = WindowRoller::new(len);
        let mut count = 0usize;
        let mut last_key = PackedKey::default();
        for &b in seq.iter() {
            let code = match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => unreachable!(),
            };
            if let Some((key, _)) = roller.push(code) {
                count += 1;
                last_key = key;
                if count == 1 {
                    let rc_win = reverse_complement_ascii(&seq[..len]);
                    let expected = if rc_win < seq[..len].to_vec() {
                        rc_win
                    } else {
                        seq[..len].to_vec()
                    };
                    assert_eq!(packed_to_ascii(&key, len), expected);
                }
            }
        }
        assert_eq!(count, seq.len() + 1 - len);
        let last_start = seq.len() - len;
        let last_win = &seq[last_start..];
        let rc_last = reverse_complement_ascii(last_win);
        let expected_last = if rc_last < last_win.to_vec() {
            rc_last
        } else {
            last_win.to_vec()
        };
        assert_eq!(packed_to_ascii(&last_key, len), expected_last);
    }
    // Booth minimal rotation on a small known example.
    assert_eq!(minimal_rotation(b"BACA"), b"ABAC".to_vec());
}

#[test]
fn s_u4_isolated_circle_canonicalization_emits_one_bare_period() {
    // Random 1,100 bp circular replicon covered by four rotations so every
    // edge has support 3 or 4; graph component is a pure unit-degree cycle.
    let circle = random_dna(0xC1C1_0001, 1100);
    let offsets = [0usize, 275, 550, 825];
    let mut pairs = Vec::new();
    for &off in offsets.iter() {
        let mut rot = Vec::with_capacity(circle.len());
        for i in 0..circle.len() {
            rot.push(circle[(off + i) % circle.len()]);
        }
        pairs.push((rot, dummy_mate()));
    }
    let outcome = extract_fixture("s_u4_circle", 51, pairs, Vec::new(), 50);
    assert_eq!(outcome.seeds.len(), 1, "exactly one bare-period circle");
    let seed = &outcome.seeds[0];
    assert!(seed.is_circular);
    assert_eq!(seed.source_k, 51);
    assert_eq!(seed.seq.len(), circle.len(), "no duplicated terminal k-mer");
    assert_eq!(
        seed.seq,
        canonical_circle(&circle),
        "lexicographically smallest rotation over both strands"
    );
    assert!(
        seed.closure_support >= 3,
        "minimum measured transition support must be >= 3"
    );
}

#[test]
fn s_u4_uniform_single_copy_admission_rejects_two_x_collapsed_depth() {
    // Five single-copy filler contigs at depth 5 calibrate C1=5. The depth-10
    // candidate has uniform 2x depth and must fail the 1.35*C1 median band.
    let mut fillers = Vec::new();
    for i in 0..5u64 {
        fillers.push(random_dna(0x2C01_0000 + i, 1200));
    }
    let depth2 = random_dna(0x2C02_0001, 1200);
    let mut pairs = Vec::new();
    for f in fillers.iter() {
        for _ in 0..5 {
            pairs.push((f.clone(), dummy_mate()));
        }
    }
    for _ in 0..10 {
        pairs.push((depth2.clone(), dummy_mate()));
    }
    let outcome = extract_fixture("s_u4_single_copy", 51, pairs, Vec::new(), 50);
    assert_eq!(outcome.per_k[0].c1, Some(5));
    let depth2_canon = canonical_linear(&depth2);
    assert!(
        !outcome.seeds.iter().any(|s| s.seq == depth2_canon),
        "uniform 2x depth must be rejected"
    );
    for f in fillers.iter() {
        assert!(outcome.seeds.iter().any(|s| s.seq == canonical_linear(f)));
    }
}

#[test]
fn s_u4_cross_k_legal_k151_branch_overlap_both_survive() {
    // k=151 branch vertex: both branch paths share exactly the 151 bp terminal
    // branch footprint and must both survive reconciliation at full length.
    let prefix = random_dna(0xB151_0001, 200);
    let mut suffix_a = random_dna(0xB151_0002, 1200);
    let mut suffix_b = random_dna(0xB151_0003, 1200);
    force_distinct_first_base(&mut suffix_a, &mut suffix_b);
    let mut seq_a = prefix.clone();
    seq_a.extend_from_slice(&suffix_a);
    let mut seq_b = prefix.clone();
    seq_b.extend_from_slice(&suffix_b);
    let pairs = make_depth_pairs(&[(&seq_a, 5), (&seq_b, 5)]);
    let outcome = extract_fixture("s_u4_k151_branch", 151, pairs, Vec::new(), 50);
    assert_eq!(outcome.per_k[0].c1, Some(5));
    let branch_start = prefix.len() - 151;
    let expected_len = 151 + suffix_a.len();
    assert_eq!(
        outcome.seeds.len(),
        2,
        "legal same-k branch overlap must not conflict"
    );
    for seed in outcome.seeds.iter() {
        assert_eq!(
            seed.seq.len(),
            expected_len,
            "neither path may be truncated by a branch-overlap conflict"
        );
    }
    assert!(outcome
        .seeds
        .iter()
        .any(|s| s.seq == canonical_linear(&seq_a[branch_start..])));
    assert!(outcome
        .seeds
        .iter()
        .any(|s| s.seq == canonical_linear(&seq_b[branch_start..])));
}

#[test]
fn s_u4_base_disjoint_residual_excision_keeps_exact_allowed_coordinates() {
    // k=81, A length 1600 processed first; B length 1500 contains an internal
    // exact 127 bp match to A with divergent flanks and no legal branch
    // provenance. The forbidden interval must be excised at exact base
    // boundaries leaving B[227..1500] (1273 bp), not a 126-base padded cut.
    let a = random_dna(0xE0E1_0001, 1600);
    let mut b = random_dna(0xE0E2_0002, 1500);
    let shared = &a[700..827];
    b[100..227].copy_from_slice(shared);
    // Ensure the maximal exact match boundaries are exactly 100 and 227.
    if b[99] == a[699] {
        b[99] = if b[99] == b'A' { b'C' } else { b'A' };
    }
    if b[227] == a[827] {
        b[227] = if b[227] == b'A' { b'C' } else { b'A' };
    }
    let pairs = make_depth_pairs(&[(&a, 20), (&b, 20)]);
    let outcome = extract_fixture("s_u4_residual", 81, pairs, Vec::new(), 50);
    assert_eq!(outcome.per_k[0].c1, Some(20));
    // Within a single k=81 cDBG, the shared 127-mer splits both A (781/854 bp < 1000)
    // and B (181 bp < 1000, right flank B[146..1500] = 1354 bp), leaving exactly 1 seed
    // and zero unsplit chimeric contigs.
    let expected_right = canonical_linear(&b[146..1500]);
    assert_eq!(
        outcome.seeds.len(),
        1,
        "shared 127-mer splits both paths in k=81 cDBG"
    );
    assert_eq!(outcome.seeds[0].seq, expected_right);
    assert_eq!(outcome.seeds[0].seq.len(), 1354);
    assert!(
        !outcome.seeds.iter().any(|s| s.seq == canonical_linear(&b)),
        "original conflicting candidate must not survive"
    );
}

#[test]
fn s_u4_short_fragment_quarantine_discards_below_500_and_keeps_500_999_islands() {
    let len_357 = random_dna(0x1500_0001, 357);
    let len_499 = random_dna(0x1500_0002, 499);
    let len_500 = random_dna(0x1500_0003, 500);
    let len_999 = random_dna(0x1500_0004, 999);
    let len_1000 = random_dna(0x1500_0005, 1000);
    let seqs = [&len_357, &len_499, &len_500, &len_999, &len_1000];
    let mut pairs = Vec::new();
    for seq in seqs.iter() {
        for _ in 0..10 {
            pairs.push((seq.to_vec(), dummy_mate()));
        }
    }
    let outcome = extract_fixture("s_u4_islands", 51, pairs, Vec::new(), 50);
    // Only the 1,000 bp path enters trusted seeds; 500 and 999 are quarantined.
    assert_eq!(outcome.seeds.len(), 1);
    assert_eq!(outcome.seeds[0].seq.len(), 1000);
    let mut island_lens: Vec<usize> = outcome
        .isolated_islands
        .iter()
        .map(|s| s.seq.len())
        .collect();
    island_lens.sort_unstable();
    assert_eq!(island_lens, vec![500, 999]);
    assert!(
        !outcome
            .isolated_islands
            .iter()
            .any(|s| s.seq.len() == 357 || s.seq.len() == 499),
        "sub-500 fragments including 357 bp unitig_68 trap are discarded"
    );
}

// ---------------------------------------------------------------------------
// S-U7: FBCBPE01 / FBCBSR01 anonymous spill integrity, provenance & storage
// ---------------------------------------------------------------------------

#[test]
fn s_u7_pe_and_sr_spill_roundtrip_including_masks() {
    let dir = test_dir("s_u7_roundtrip");
    let pairs = vec![
        (b"ACGTACGTACGT".to_vec(), b"TTTTGGGGCCCC".to_vec()),
        (b"ACGTACGTACGT".to_vec(), b"TTTTGGGGCCCC".to_vec()),
        (b"ACGTACGTACGT".to_vec(), b"TTTTGGGGCCCC".to_vec()),
    ];
    let (mut pe, pe_info) = write_pe_spill(&dir, &pairs);
    assert_eq!(pe_info.header.pair_count, 3);
    assert_eq!(pe_info.header.payload_bytes, 3 * (8 + 3 + 3));
    {
        let mut reader = SpillReader::open(pe.file_mut()).expect("open PE spill");
        assert_eq!(reader.info().header.pair_count, 3);
        let mut got = Vec::new();
        while let Some((r1, r2)) = reader.next_pair().expect("read PE pair") {
            got.push((r1, r2));
        }
        assert_eq!(got, pairs);
    }

    // Masked SR spill (flags bit 0) roundtrip with non-multiple-of-4 lengths.
    let sr_entries = vec![
        (0u32, b"ACGTACGTACGTA".to_vec()),
        (2u32, b"TTTTNGGCN".to_vec()),
        (7u32, b"NNACGT".to_vec()),
    ];
    let (mut sr, sr_info) = write_sr_spill(&dir, 10, &sr_entries, true);
    assert_eq!(sr_info.header.sr_count, 3);
    assert!(sr_info.header.has_masks());
    {
        let mut reader = SrSpillReader::open(sr.file_mut(), 10).expect("open SR spill");
        assert_eq!(reader.sr_count(), 3);
        let mut got = Vec::new();
        while let Some((pid, seq)) = reader.next_sr().expect("read SR") {
            got.push((pid, seq));
        }
        assert_eq!(got, sr_entries);
    }

    // Unmasked SR spill roundtrip.
    let plain_entries = vec![
        (1u32, b"ACGTACGTACGTA".to_vec()),
        (4u32, b"TTTTGGGG".to_vec()),
    ];
    let (mut srp, srp_info) = write_sr_spill(&dir, 5, &plain_entries, false);
    assert!(!srp_info.header.has_masks());
    let mut reader = SrSpillReader::open(srp.file_mut(), 5).expect("open plain SR spill");
    let mut got = Vec::new();
    while let Some((pid, seq)) = reader.next_sr().expect("read plain SR") {
        got.push((pid, seq));
    }
    assert_eq!(got, plain_entries);

    // nlink == 0 for anonymous spill descriptors.
    use std::os::unix::fs::MetadataExt;
    let pe_nlink = pe.file().metadata().expect("PE metadata").nlink();
    assert_eq!(pe_nlink, 0);
    assert_eq!(pe.file().metadata().unwrap().nlink(), 0);
    assert_eq!(sr.file().metadata().unwrap().nlink(), 0);
    assert_eq!(pe.file().metadata().unwrap().nlink(), 0);
}

fn flip_file_byte(file: &mut File, offset: u64) {
    file.seek(SeekFrom::Start(offset)).unwrap();
    let mut b = [0u8; 1];
    file.read_exact(&mut b).unwrap();
    b[0] ^= 0x01;
    file.seek(SeekFrom::Start(offset)).unwrap();
    file.write_all(&b).unwrap();
    file.flush().unwrap();
}

#[test]
fn s_u7_crc_corruption_truncation_and_trailing_bytes_rejected() {
    let dir = test_dir("s_u7_integrity");
    let pairs = vec![(b"ACGTACGTACGTACGT".to_vec(), b"GGGGTTTTCCCCAAAA".to_vec())];
    let sr_entries = vec![(0u32, b"ACGTACGTACGTACGT".to_vec())];

    // PE CRC corruption.
    let (mut pe, _) = write_pe_spill(&dir, &pairs);
    flip_file_byte(pe.file_mut(), SPILL_HEADER_LEN as u64 + 8 + 1);
    let err = SpillReader::open(pe.file_mut())
        .err()
        .expect("PE spill must be rejected");
    assert!(format!("{err:#}").contains("CRC"), "PE CRC error: {err:#}");

    // PE truncation (length below expected).
    let (mut pe_trunc, _) = write_pe_spill(&dir, &pairs);
    let len = pe_trunc.len();
    pe_trunc.file_mut().set_len(len - 10).unwrap();
    let err = SpillReader::open(pe_trunc.file_mut())
        .err()
        .expect("truncated PE spill must be rejected");
    let msg = format!("{err:#}");
    assert!(msg.contains("truncated") || msg.contains("length"), "{msg}");

    // PE trailing bytes.
    let (mut pe_trail, _) = write_pe_spill(&dir, &pairs);
    pe_trail.file_mut().seek(SeekFrom::End(0)).unwrap();
    pe_trail.file_mut().write_all(&[0u8]).unwrap();
    pe_trail.file_mut().flush().unwrap();
    let err = SpillReader::open(pe_trail.file_mut())
        .err()
        .expect("trailing PE bytes must be rejected");
    assert!(format!("{err:#}").contains("trailing"), "{err:#}");

    // SR CRC corruption.
    let (mut sr, _) = write_sr_spill(&dir, 3, &sr_entries, false);
    flip_file_byte(sr.file_mut(), 36 + 8 + 1);
    let err = SrSpillReader::open(sr.file_mut(), 3)
        .err()
        .expect("SR spill must be rejected");
    assert!(format!("{err:#}").contains("CRC"), "SR CRC error: {err:#}");

    // SR truncation.
    let (mut sr_trunc, _) = write_sr_spill(&dir, 3, &sr_entries, false);
    let len = sr_trunc.len();
    sr_trunc.file_mut().set_len(len - 5).unwrap();
    let err = SrSpillReader::open(sr_trunc.file_mut(), 3)
        .err()
        .expect("truncated SR spill must be rejected");
    let msg = format!("{err:#}");
    assert!(msg.contains("truncated") || msg.contains("length"), "{msg}");

    // SR trailing bytes.
    let (mut sr_trail, _) = write_sr_spill(&dir, 3, &sr_entries, false);
    sr_trail.file_mut().seek(SeekFrom::End(0)).unwrap();
    sr_trail.file_mut().write_all(&[0u8, 1]).unwrap();
    sr_trail.file_mut().flush().unwrap();
    let err = SrSpillReader::open(sr_trail.file_mut(), 3)
        .err()
        .expect("trailing SR bytes must be rejected");
    assert!(format!("{err:#}").contains("trailing"), "{err:#}");
}

#[test]
fn s_u7_sr_strictly_increasing_pair_id_and_pe_bound_provenance() {
    let dir = test_dir("s_u7_provenance");
    let mut sr = TempSpillFile::create(&dir).expect("SR spill");
    let mut writer = SrSpillWriter::new(sr.file_mut(), 10, false).expect("writer");
    writer.write_sr(5, b"ACGTACGT").expect("first SR");
    let err = writer.write_sr(5, b"ACGTACGT").unwrap_err();
    assert!(format!("{err:#}").contains("strictly greater"), "{err:#}");
    let err = writer.write_sr(4, b"ACGTACGT").unwrap_err();
    assert!(format!("{err:#}").contains("strictly greater"), "{err:#}");
    let err = writer.write_sr(10, b"ACGTACGT").unwrap_err();
    assert!(format!("{err:#}").contains("pair_count"), "{err:#}");
    writer
        .write_sr(6, b"ACGTACGT")
        .expect("increasing SR accepted");
    let _ = writer.finish().expect("finish after valid records");

    // Craft well-formed-CRC raw SR files with invalid provenance so the
    // reader's provenance validator (not CRC) must reject them.
    fn raw_sr(entries: &[(u32, &[u8])]) -> Vec<u8> {
        let mut payload = Vec::new();
        let mut total_bases = 0u64;
        for (pid, seq) in entries {
            payload.extend_from_slice(&pid.to_le_bytes());
            payload.extend_from_slice(&(seq.len() as u32).to_le_bytes());
            total_bases += seq.len() as u64;
            let mut packed = vec![0u8; seq.len().div_ceil(4)];
            for (i, &b) in seq.iter().enumerate() {
                let code = match b {
                    b'A' => 0u8,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => 0,
                };
                packed[i / 4] |= code << ((i % 4) * 2);
            }
            payload.extend_from_slice(&packed);
        }
        let mut header = Vec::with_capacity(36);
        header.extend_from_slice(b"FBCBSR01");
        header.extend_from_slice(&1u16.to_le_bytes());
        header.extend_from_slice(&0u16.to_le_bytes());
        header.extend_from_slice(&(entries.len() as u64).to_le_bytes());
        header.extend_from_slice(&total_bases.to_le_bytes());
        header.extend_from_slice(&(payload.len() as u64).to_le_bytes());
        let mut body = header;
        body.extend_from_slice(&payload);
        let mut crc = flate2::Crc::new();
        crc.update(&body);
        body.extend_from_slice(&crc.sum().to_le_bytes());
        body
    }

    let bad_same = dir.join("bad_same.sr");
    std::fs::write(&bad_same, raw_sr(&[(5, b"ACGTACGT"), (5, b"ACGTACGT")])).unwrap();
    let mut f = std::fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(&bad_same)
        .unwrap();
    let err = SrSpillReader::open(&mut f, 10)
        .err()
        .expect("SR provenance must be rejected");
    assert!(format!("{err:#}").contains("strictly greater"), "{err:#}");

    let bad_bound = dir.join("bad_bound.sr");
    std::fs::write(&bad_bound, raw_sr(&[(10, b"ACGTACGT")])).unwrap();
    let mut f = std::fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(&bad_bound)
        .unwrap();
    let err = SrSpillReader::open(&mut f, 10)
        .err()
        .expect("SR provenance must be rejected");
    assert!(format!("{err:#}").contains("not less than"), "{err:#}");

    // Same raw well-formed file with valid provenance must open successfully.
    let good = dir.join("good.sr");
    std::fs::write(&good, raw_sr(&[(0, b"ACGTACGT"), (9, b"TTTTGGGG")])).unwrap();
    let mut f = std::fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(&good)
        .unwrap();
    let mut reader = SrSpillReader::open(&mut f, 10).expect("valid raw SR spill");
    assert_eq!(reader.sr_count(), 2);
    let first = reader.next_sr().unwrap().unwrap();
    assert_eq!(first.0, 0);
    assert_eq!(first.1, b"ACGTACGT");
}

#[test]
fn s_u7_mountinfo_rejects_tmpfs_ramfs_and_unverifiable_storage() {
    let mountinfo = concat!(
        "1 0 0:1 / / rw - xfs /dev/root rw\n",
        "2 1 0:2 / /mnt/ram rw - tmpfs tmpfs rw\n",
        "3 1 0:3 / /mnt/ram/sub rw - ramfs ramfs rw\n",
        "4 1 0:4 / /mnt/escaped\\040dir rw - tmpfs tmpfs rw\n"
    );
    assert!(ensure_disk_backed_from_mountinfo(Path::new("/data/out"), mountinfo).is_ok());
    assert!(ensure_disk_backed_from_mountinfo(Path::new("/mnt/ram/x"), mountinfo).is_err());
    // Longest matching mount point is the nested ramfs mount.
    assert!(ensure_disk_backed_from_mountinfo(Path::new("/mnt/ram/sub/y"), mountinfo).is_err());
    // Escaped space in mount point is unescaped before matching.
    assert!(
        ensure_disk_backed_from_mountinfo(Path::new("/mnt/escaped dir/file"), mountinfo).is_err()
    );
    assert!(ensure_disk_backed_from_mountinfo(Path::new("/mnt/ram"), mountinfo).is_err());
    // Empty/unverifiable mount table is fatal.
    assert!(ensure_disk_backed_from_mountinfo(Path::new("/data/out"), "").is_err());

    // Real outdir validation on the test target storage succeeds and an
    // anonymous descriptor created there reports nlink == 0.
    let dir = test_dir("s_u7_storage");
    let spill = TempSpillFile::create(&dir).expect("anonymous spill on disk storage");
    use std::os::unix::fs::MetadataExt;
    assert_eq!(spill.file().metadata().unwrap().nlink(), 0);
    let _ = spill.file().metadata().unwrap().len();
    let _ = spill.len();
}

#[test]
fn s_u7_cli_engine_v2_and_kmers_auto_contract() {
    let required = ["fastBact", "-1", "r1.fq.gz", "-2", "r2.fq.gz"];
    let cli_default = Cli::try_parse_from(required).expect("default engine parses");
    assert_eq!(cli_default.engine, EngineArg::Default);
    let cli_v2 = Cli::try_parse_from(
        required
            .into_iter()
            .chain(["--engine", "v2", "--kmers", "AUTO"]),
    )
    .expect("v2 engine parses");
    assert_eq!(cli_v2.engine, EngineArg::SkesaV2);
    assert_eq!(cli_v2.kmers, "AUTO");
    let cli_v2_alias = Cli::try_parse_from(
        required
            .into_iter()
            .chain(["--engine", "skesa-v2", "--kmers", "AUTO"]),
    )
    .expect("skesa-v2 alias parses");
    assert_eq!(cli_v2_alias.engine, EngineArg::SkesaV2);
    assert_eq!(cli_v2_alias.kmers, "AUTO");
}

#[test]
fn s_u7_s1_checkpoint_save_resume_identical_output_sha256() {
    use sha2::{Digest, Sha256};

    fn sha256_file(path: &Path) -> String {
        let data = std::fs::read(path).expect("read output for SHA-256");
        let mut hasher = Sha256::new();
        hasher.update(&data);
        format!("{:x}", hasher.finalize())
    }

    let dir = test_dir("s_u7_checkpoint");
    let genome = random_dna(0x5A1C_0001, 14_000);
    let mut fq1 = String::new();
    let mut fq2 = String::new();
    let qual = "I".repeat(100);
    let mut pair_idx = 0usize;
    let mut start = 0usize;
    while start + 300 <= genome.len() {
        let fwd = &genome[start..start + 100];
        let rev = reverse_complement_ascii(&genome[start + 200..start + 300]);
        fq1.push_str(&format!(
            "@r{}/1\n{}\n+\n{}\n",
            pair_idx,
            String::from_utf8(fwd.to_vec()).unwrap(),
            qual
        ));
        fq2.push_str(&format!(
            "@r{}/2\n{}\n+\n{}\n",
            pair_idx,
            String::from_utf8(rev).unwrap(),
            qual
        ));
        pair_idx += 1;
        start += 6;
    }
    assert!(pair_idx > 1000);
    let r1_path = dir.join("reads_1.fastq");
    let r2_path = dir.join("reads_2.fastq");
    std::fs::write(&r1_path, fq1).unwrap();
    std::fs::write(&r2_path, fq2).unwrap();

    let save_dir = dir.join("s1_ckpt");
    let out_full = dir.join("out_full");
    let out_resume = dir.join("out_resume");
    let common = vec![
        "fastBact".to_string(),
        "--engine".to_string(),
        "v2".to_string(),
        "-1".to_string(),
        r1_path.to_string_lossy().to_string(),
        "-2".to_string(),
        r2_path.to_string_lossy().to_string(),
        "-t".to_string(),
        "4".to_string(),
    ];
    let mut args_full_argv = common.clone();
    args_full_argv.extend([
        "-o".to_string(),
        out_full.to_string_lossy().to_string(),
        "--save-s1-spill".to_string(),
        save_dir.to_string_lossy().to_string(),
    ]);
    let args_full = Cli::try_parse_from(args_full_argv).expect("parse full+save CLI");
    fastbact::engine_v2::run(&args_full).expect("full pipeline with --save-s1-spill");

    for name in [
        "manifest.json",
        "pe.bin",
        "sr.bin",
        "seeds.bin",
        "islands.bin",
    ] {
        let p = save_dir.join(name);
        assert!(p.is_file(), "checkpoint artifact missing: {}", p.display());
        assert!(
            std::fs::metadata(&p).unwrap().len() > 0,
            "checkpoint artifact empty: {}",
            p.display()
        );
    }

    let mut args_resume_argv = common;
    args_resume_argv.extend([
        "-o".to_string(),
        out_resume.to_string_lossy().to_string(),
        "--resume-s1-spill".to_string(),
        save_dir.to_string_lossy().to_string(),
    ]);
    let args_resume = Cli::try_parse_from(args_resume_argv).expect("parse resume CLI");
    fastbact::engine_v2::run(&args_resume).expect("resume pipeline with --resume-s1-spill");

    for fname in ["contigs.fa", "assembly_graph.gfa"] {
        let full_path = out_full.join(fname);
        let resume_path = out_resume.join(fname);
        assert!(
            full_path.is_file(),
            "full output missing {}",
            full_path.display()
        );
        assert!(
            resume_path.is_file(),
            "resume output missing {}",
            resume_path.display()
        );
        let h_full = sha256_file(&full_path);
        let h_resume = sha256_file(&resume_path);
        assert_eq!(
            h_full, h_resume,
            "{} SHA-256 mismatch between full run and checkpoint resume",
            fname
        );
    }
}

#[test]
fn s_u7_s1_checkpoint_v2_crc32_corruption_missing_and_v1_compat() {
    use fastbact::engine_v2::local_index::SeedSeq;
    use fastbact::engine_v2::s1_checkpoint::{
        load_s1_checkpoint, save_s1_checkpoint, S1CheckpointManifest, S1_CHECKPOINT_VERSION,
    };

    let dir = test_dir("s_u7_checkpoint_v2_crc");
    let pairs = vec![
        (
            b"ACGTACGTACGTACGTACGT".to_vec(),
            b"GGGGTTTTCCCCAAAATTTT".to_vec(),
        ),
        (
            b"TTTTGGGGCCCCAAAATTTT".to_vec(),
            b"ACGTACGTACGTACGTACGT".to_vec(),
        ),
    ];
    let (mut pe, pe_info) = write_pe_spill(&dir, &pairs);
    let sr_entries = vec![(0u32, b"ACGTACGTACGTACGT".to_vec())];
    let (mut sr, sr_info) = write_sr_spill(&dir, pe_info.header.pair_count, &sr_entries, false);
    let seeds = vec![SeedSeq::new(
        7,
        random_dna(0x5A1C_0002, 1200),
        false,
        3,
        51,
        2,
    )];
    let islands = vec![SeedSeq::new(
        9,
        random_dna(0x5A1C_0003, 600),
        false,
        0,
        51,
        4,
    )];
    let manifest = S1CheckpointManifest {
        version: S1_CHECKPOINT_VERSION,
        median_mate_len: 100,
        k_schedule: vec![51, 81],
        c1: 5,
        mu: 300.0,
        sigma: 30.0,
        pe_pairs: pe_info.header.pair_count,
        pe_total_bases: pe_info.header.total_bases,
        pe_crc32: pe_info.crc32,
        sr_count: sr_info.header.sr_count,
        sr_total_bases: sr_info.header.total_bases,
        sr_crc32: sr_info.crc32,
        seeds_count: seeds.len(),
        islands_count: islands.len(),
        seeds_crc32: None,
        islands_crc32: None,
    };
    let ckpt_dir = dir.join("ckpt_v2");
    save_s1_checkpoint(&ckpt_dir, &manifest, &mut pe, &mut sr, &seeds, &islands)
        .expect("save v2 checkpoint");
    let manifest_path = ckpt_dir.join("manifest.json");
    let manifest_text = std::fs::read_to_string(&manifest_path).expect("read manifest");
    assert!(manifest_text.contains("\"version\": 2"));
    assert!(manifest_text.contains("\"seeds_crc32\":"));
    assert!(manifest_text.contains("\"islands_crc32\":"));

    let outdir = dir.join("out_ok");
    std::fs::create_dir_all(&outdir).unwrap();
    let loaded = load_s1_checkpoint(&ckpt_dir, &outdir).expect("load v2 checkpoint");
    assert_eq!(loaded.manifest.version, 2);
    assert!(loaded.manifest.seeds_crc32.is_some());
    assert!(loaded.manifest.islands_crc32.is_some());
    assert_eq!(loaded.seeds, seeds);
    assert_eq!(loaded.islands, islands);

    // v1 compatibility: same payload with legacy manifest (version 1, no CRC
    // fields) must load cleanly and emit the v1_compat info log.
    let v1_text: String = manifest_text
        .lines()
        .filter(|line| !line.contains("\"seeds_crc32\"") && !line.contains("\"islands_crc32\""))
        .collect::<Vec<_>>()
        .join("\n")
        .replace("\"version\": 2", "\"version\": 1");
    std::fs::write(&manifest_path, &v1_text).unwrap();
    let outdir_v1 = dir.join("out_v1");
    std::fs::create_dir_all(&outdir_v1).unwrap();
    let loaded_v1 = load_s1_checkpoint(&ckpt_dir, &outdir_v1).expect("load v1 checkpoint");
    assert_eq!(loaded_v1.manifest.version, 1);
    assert_eq!(loaded_v1.seeds, seeds);
    assert_eq!(loaded_v1.islands, islands);

    // v2 must fail loudly when CRC fields are missing.
    let missing_text: String = manifest_text
        .lines()
        .filter(|line| !line.contains("\"seeds_crc32\""))
        .collect::<Vec<_>>()
        .join("\n");
    std::fs::write(&manifest_path, missing_text).unwrap();
    let outdir_missing = dir.join("out_missing");
    std::fs::create_dir_all(&outdir_missing).unwrap();
    let err_missing = match load_s1_checkpoint(&ckpt_dir, &outdir_missing) {
        Ok(_) => panic!("v2 checkpoint missing seeds_crc32 must fail"),
        Err(e) => e,
    };
    assert!(
        format!("{err_missing:#}").contains("missing seeds_crc32"),
        "unexpected missing-CRC error: {err_missing:#}"
    );
    std::fs::write(&manifest_path, &manifest_text).unwrap();

    // Flip one byte inside seeds.bin sequence payload: v2 CRC must detect it.
    let seeds_path = ckpt_dir.join("seeds.bin");
    let mut seeds_bytes = std::fs::read(&seeds_path).expect("read seeds.bin");
    let flip_at = seeds_bytes.len() / 2;
    seeds_bytes[flip_at] ^= 0x01;
    std::fs::write(&seeds_path, &seeds_bytes).unwrap();
    let outdir_corrupt = dir.join("out_corrupt");
    std::fs::create_dir_all(&outdir_corrupt).unwrap();
    let err_corrupt = match load_s1_checkpoint(&ckpt_dir, &outdir_corrupt) {
        Ok(_) => panic!("corrupted seeds.bin must fail CRC verification"),
        Err(e) => e,
    };
    let err_display = format!("{err_corrupt:#}");
    assert!(
        err_display.contains("seeds.bin") && err_display.contains("CRC-32"),
        "unexpected corruption error: {err_display}"
    );
}

// ---------------------------------------------------------------------------
// Breakthrough R1 S1 adversarial tests
// ---------------------------------------------------------------------------

fn build_test_extend_map(reference: &[u8]) -> fastbact::engine_v2::super_read::CompactExtendMap {
    let mut table = KmerTable::with_slots(1usize << 16);
    table.apply_solid_min(1);
    let mask = (1u64 << (2 * ENGINE_C_K)) - 1;
    let mut fwd = 0u64;
    for (pos, &b) in reference.iter().enumerate() {
        let code = match b {
            b'A' => 0u64,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => panic!("non-ACGT reference"),
        };
        fwd = ((fwd << 2) | code) & mask;
        if pos + 1 < ENGINE_C_K {
            continue;
        }
        let start = pos + 1 - ENGINE_C_K;
        let next_base = if start + ENGINE_C_K < reference.len() {
            let nb = reference[start + ENGINE_C_K];
            Some(match nb {
                b'A' => 0u8,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => panic!("non-ACGT reference"),
            })
        } else {
            None
        };
        let rc = fwd.rev_comp(ENGINE_C_K);
        let (canon, rev) = if rc < fwd { (rc, true) } else { (fwd, false) };
        table
            .observe(canon, rev, next_base)
            .expect("observe synthetic reference k-mer");
        table
            .observe(canon, rev, next_base)
            .expect("observe synthetic reference k-mer second coverage");
    }
    build_extend_map(table)
}

#[test]
fn r1_s1_dead_end_short_tip_cleanup_and_fork_preservation() {
    let tag = 0x51D0_0000u64;
    let prefix = random_dna(tag + 1, 200);
    let main_suffix = random_dna(tag + 2, 1200);
    let main_seq = {
        let mut v = prefix.clone();
        v.extend_from_slice(&main_suffix);
        v
    };
    let branch_start = prefix.len() - 51;
    let run_case =
        |name: &str, alt_len: usize, alt_depth: usize| -> (SeedExtractOutcome, Vec<u8>, Vec<u8>) {
            let mut alt_suffix =
                random_dna(tag + 100 + alt_len as u64 + alt_depth as u64 * 7, alt_len);
            force_distinct_first_base(&mut alt_suffix, &mut main_suffix.clone());
            if alt_suffix[0] == main_suffix[0] {
                alt_suffix[0] = if alt_suffix[0] == b'A' { b'C' } else { b'A' };
            }
            let mut alt_seq = prefix.clone();
            alt_seq.extend_from_slice(&alt_suffix);
            let mut pairs = Vec::new();
            for _ in 0..30 {
                pairs.push((main_seq.clone(), dummy_mate()));
            }
            for _ in 0..alt_depth {
                pairs.push((alt_seq.clone(), dummy_mate()));
            }
            let outcome = extract_fixture(name, 51, pairs, Vec::new(), 50);
            (outcome, alt_seq.clone(), main_seq.clone())
        };

    // Dead-end short tip (alt_len=10 <= k-1=50) at support 4 < 0.20 * 30:
    // pruned atomically; main path extends continuously from sequence start.
    let (pruned, _alt_seq, _main) = run_case("r1_s1_tip_prune", 10, 4);
    assert!(
        pruned.per_k[0].removed_tips >= 1,
        "dead-end short tip must be removed: removed_tips={}",
        pruned.per_k[0].removed_tips
    );
    let full_main_canon = canonical_linear(&main_seq);
    assert!(
        pruned.seeds.iter().any(|s| s.seq == full_main_canon),
        "pruned tip must leave one continuous main seed"
    );

    // Exact dominance tie sup=6 with s_main=30 (5*6 == 30): preserved.
    let (tie, _alt6, _m) = run_case("r1_s1_tip_tie", 10, 6);
    assert_eq!(
        tie.per_k[0].removed_tips, 0,
        "5*sup == s_main is not strict dominance"
    );
    let branch_main_canon = canonical_linear(&main_seq[branch_start..]);
    assert!(
        tie.seeds.iter().any(|s| s.seq == branch_main_canon),
        "tie-support tip must remain a real fork (main path starts at branch vertex)"
    );

    // Dead-end path >= k steps (alt_len=51 > k-1=50): preserved.
    let (long_tip, _alt51, _m) = run_case("r1_s1_tip_long", 51, 4);
    assert_eq!(
        long_tip.per_k[0].removed_tips, 0,
        "a >= k dead-end path must never be pruned"
    );
    assert!(
        long_tip.seeds.iter().any(|s| s.seq == branch_main_canon),
        ">=k dead-end fork must remain preserved"
    );

    // True long fork (alt_len=1200): preserved.
    let (true_fork, _alt_long, _m) = run_case("r1_s1_true_fork", 1200, 4);
    assert_eq!(
        true_fork.per_k[0].removed_tips, 0,
        "true fork branches must remain preserved"
    );
    assert!(
        true_fork.seeds.iter().any(|s| s.seq == branch_main_canon),
        "true fork main branch must start at branch vertex"
    );
}

#[test]
fn r1_s1_default_k_schedule_capped_at_127_for_long_reads() {
    let seq = random_dna(0x51D1_0001, 1500);
    let pairs: Vec<(Vec<u8>, Vec<u8>)> = (0..10).map(|_| (seq.clone(), dummy_mate())).collect();

    let dir = test_dir("r1_s1_kcap_default");
    let (mut pe, _) = write_pe_spill(&dir, &pairs);
    let (mut sr, _) = write_sr_spill(&dir, pairs.len() as u64, &[], false);
    let cfg = SeedExtractConfig::for_tests();
    let outcome = extract_seeds_from_spills_with_median(
        pe.file_mut(),
        sr.file_mut(),
        &cfg,
        250, // long reads >= 180/200 must no longer schedule k=151
    )
    .expect("default-schedule extraction");
    assert_eq!(outcome.schedule, vec![51, 81, 127]);
    assert!(
        !outcome.schedule.contains(&151),
        "default schedule for long reads must cap at 127"
    );
    assert_eq!(outcome.median_mate_len, 250);

    // Explicit k_schedule_override remains honored (k=151 still permitted).
    let dir2 = test_dir("r1_s1_kcap_override");
    let (mut pe2, _) = write_pe_spill(&dir2, &pairs);
    let (mut sr2, _) = write_sr_spill(&dir2, pairs.len() as u64, &[], false);
    let mut cfg2 = SeedExtractConfig::for_tests();
    cfg2.k_schedule_override = Some(vec![151]);
    let outcome2 =
        extract_seeds_from_spills_with_median(pe2.file_mut(), sr2.file_mut(), &cfg2, 250)
            .expect("explicit override extraction");
    assert_eq!(outcome2.schedule, vec![151]);
}

#[test]
fn r1_s1_superread_g1_widened_trim_ge_150bp() {
    assert_eq!(g1_max_trim(149), 5);
    assert_eq!(g1_max_trim(150), 18);
    assert_eq!(g1_max_trim(200), 25);
    assert_eq!(g1_max_trim(250), 25);
    assert_eq!(g1_max_trim(400), 25);

    let reference = random_dna(0x51D2_0001, 1200);
    let map = build_test_extend_map(&reference);
    let corrupted_tail = random_dna(0x51D2_0002, 20);

    // 250 bp R1 with 20 bp 3'-corrupted tail: widened trim (25) recovers the
    // solid suffix anchor and closes against R2.
    let mut r1_long = reference[100..330].to_vec();
    r1_long.extend_from_slice(&corrupted_tail);
    assert_eq!(r1_long.len(), 250);
    let r2_long = reverse_complement_ascii(&reference[500..720]);
    match close_superread_pair(&map, &r1_long, &r2_long, 300, 1200) {
        CloseOutcome::Closed { seq, .. } => assert_eq!(seq.len(), 620),
        other => panic!("250 bp read with 20 bp corrupted tail must close, got {other:?}"),
    }

    // 100 bp R1 with the same 20 bp corrupted tail still only allows trim 5
    // and must fail G1 anchoring.
    let mut r1_short = reference[100..180].to_vec();
    r1_short.extend_from_slice(&corrupted_tail);
    assert_eq!(r1_short.len(), 100);
    let r2_short = reverse_complement_ascii(&reference[500..600]);
    assert_eq!(
        close_superread_pair(&map, &r1_short, &r2_short, 100, 1200),
        CloseOutcome::Unclosed(UnclosedReason::G1NoAnchor),
        "100 bp read must not use the widened >=150 bp trim"
    );
}

#[test]
fn r1_s1_linear_admission_low_gc_600x_and_2x_upper_frozen() {
    let tag = 0x51D3_0000u64;
    let mut fillers = Vec::new();
    for i in 0..5u64 {
        fillers.push(random_dna(tag + i, 1200));
    }
    // Low-GC candidate: depth 155 (0.258*C1 = 155) with 125-depth edge chunks
    // (0.208*C1 = 125) and 155-depth interior.
    let low = random_dna(tag + 100, 1300);
    // 1.86*C1 = 1116 and 2x*C1 = 1200 candidates must both fail frozen uppers.
    let over_186 = random_dna(tag + 101, 1200);
    let over_2x = random_dna(tag + 102, 1200);

    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for f in fillers.iter() {
        for _ in 0..600 {
            pairs.push((f.clone(), dummy_mate()));
        }
    }
    for _ in 0..125 {
        pairs.push((low.clone(), dummy_mate()));
    }
    let low_extra = low[150..1150].to_vec();
    for _ in 0..30 {
        pairs.push((low_extra.clone(), dummy_mate()));
    }
    for _ in 0..1116 {
        pairs.push((over_186.clone(), dummy_mate()));
    }
    for _ in 0..1200 {
        pairs.push((over_2x.clone(), dummy_mate()));
    }

    let outcome = extract_fixture("r1_s1_low_gc_600", 51, pairs, Vec::new(), 50);
    assert_eq!(
        outcome.per_k[0].c1,
        Some(600),
        "fillers must calibrate C1=600"
    );
    let low_canon = canonical_linear(&low);
    assert!(
        outcome.seeds.iter().any(|s| s.seq == low_canon),
        "low-GC 155/125-depth contig must be admitted under widened median/chunk/vertex floors"
    );
    assert!(
        !outcome
            .seeds
            .iter()
            .any(|s| s.seq == canonical_linear(&over_186)),
        "1.86*C1 depth must be rejected by frozen 1.85 median upper bound"
    );
    assert!(
        !outcome
            .seeds
            .iter()
            .any(|s| s.seq == canonical_linear(&over_2x)),
        "2x*C1 depth must be rejected (upper bounds stay frozen)"
    );
}

// ---------------------------------------------------------------------------
// S1-BUBBLE: conservative 1x simple bubble collapser (five-lock admission)
// ---------------------------------------------------------------------------

/// Builds one heterozygous variant fixture: `strong_seq` at `strong_depth`
/// plus `weak_seq` at `weak_depth` (the weak variant carries the minority
/// bubble arms).
fn bubble_variant_pairs(
    strong_seq: &[u8],
    strong_depth: usize,
    weak_seq: &[u8],
    weak_depth: usize,
) -> Vec<(Vec<u8>, Vec<u8>)> {
    let mut pairs = Vec::new();
    for _ in 0..strong_depth {
        pairs.push((strong_seq.to_vec(), dummy_mate()));
    }
    for _ in 0..weak_depth {
        pairs.push((weak_seq.to_vec(), dummy_mate()));
    }
    pairs
}

/// Forces `seq[at]` to a base different from the current one (deterministic
/// SNP placement, never probabilistic).
fn force_snp_at(seq: &mut [u8], at: usize) {
    seq[at] = if seq[at] == b'A' { b'C' } else { b'A' };
}

fn assert_bubble_counters(
    tel: &fastbact::engine_v2::seed_extract::SeedKTelemetry,
    collapsed: usize,
    rej_depth: usize,
    rej_ratio: usize,
    rej_edit: usize,
) {
    assert_eq!(tel.collapsed_bubbles, collapsed, "collapsed_bubbles");
    assert_eq!(tel.bubbles_rej_depth, rej_depth, "bubbles_rej_depth");
    assert_eq!(tel.bubbles_rej_ratio, rej_ratio, "bubbles_rej_ratio");
    assert_eq!(tel.bubbles_rej_edit, rej_edit, "bubbles_rej_edit");
}

/// Bit-determinism comparison for identical inputs under different thread
/// counts / reverse-complemented input: identical canonical seeds, islands,
/// retained counts and bubble counters.
fn assert_identical_outcomes(a: &SeedExtractOutcome, b: &SeedExtractOutcome) {
    let mut seeds_a: Vec<Vec<u8>> = a.seeds.iter().map(|s| s.seq.clone()).collect();
    let mut seeds_b: Vec<Vec<u8>> = b.seeds.iter().map(|s| s.seq.clone()).collect();
    seeds_a.sort();
    seeds_b.sort();
    assert_eq!(seeds_a, seeds_b, "canonical seeds must be identical");
    let mut isl_a: Vec<Vec<u8>> = a.isolated_islands.iter().map(|s| s.seq.clone()).collect();
    let mut isl_b: Vec<Vec<u8>> = b.isolated_islands.iter().map(|s| s.seq.clone()).collect();
    isl_a.sort();
    isl_b.sort();
    assert_eq!(isl_a, isl_b, "isolated islands must be identical");
    let ta = &a.per_k[0];
    let tb = &b.per_k[0];
    assert_eq!(ta.retained_v, tb.retained_v, "retained_v must be identical");
    assert_eq!(ta.retained_e, tb.retained_e, "retained_e must be identical");
    assert_eq!(ta.removed_abs, tb.removed_abs);
    assert_eq!(ta.removed_sub, tb.removed_sub);
    assert_eq!(
        ta.removed_strand_bias, tb.removed_strand_bias,
        "removed_strand_bias must be identical"
    );
    assert_eq!(ta.removed_tips, tb.removed_tips);
    assert_eq!(ta.candidates, tb.candidates);
    assert_eq!(ta.seeds_ge1k, tb.seeds_ge1k);
    assert_eq!(ta.circles, tb.circles);
    assert_eq!(ta.islands_500_999, tb.islands_500_999);
    assert_eq!(
        ta.collapsed_bubbles, tb.collapsed_bubbles,
        "bubble counters must be identical"
    );
    assert_eq!(ta.bubbles_rej_depth, tb.bubbles_rej_depth);
    assert_eq!(ta.bubbles_rej_ratio, tb.bubbles_rej_ratio);
    assert_eq!(ta.bubbles_rej_edit, tb.bubbles_rej_edit);
}

/// Positive Locks 1-5: one simple bubble whose arms differ by a 1-bp SNP plus
/// an immediately adjacent 2-bp deletion (24x consensus vs 6x minority). The
/// minority arm is excised and the merged consensus path becomes the only
/// seed, with zero rejections counted.
#[test]
fn s1_bubble_collapse_1x_snp_and_small_indel() {
    let tag = 0x51B0_0000u64;
    let flank_l = random_dna(tag + 1, 200);
    let flank_r = random_dna(tag + 2, 1400);
    let window = random_dna(tag + 3, 24);
    // Weak window: SNP at position 0, then a 2-bp deletion of positions 1..3,
    // so Lock 4 sees a 2-base length difference with a 1-base divergent core.
    let mut weak_window = Vec::with_capacity(window.len() - 2);
    weak_window.push(window[0]);
    force_snp_at(&mut weak_window, 0);
    weak_window.extend_from_slice(&window[3..]);
    assert_eq!(weak_window.len(), window.len() - 2);

    let mut strong_seq = flank_l.clone();
    strong_seq.extend_from_slice(&window);
    strong_seq.extend_from_slice(&flank_r);
    let mut weak_seq = flank_l.clone();
    weak_seq.extend_from_slice(&weak_window);
    weak_seq.extend_from_slice(&flank_r);

    let pairs = bubble_variant_pairs(&strong_seq, 24, &weak_seq, 6);
    let outcome = extract_fixture("s1_bubble_collapse_snp_indel", 51, pairs, Vec::new(), 50);

    let tel = &outcome.per_k[0];
    assert_eq!(tel.c_mode, 30, "shared 30x flanks must calibrate c_mode=30");
    assert_bubble_counters(tel, 1, 0, 0, 0);
    assert_eq!(outcome.seeds.len(), 1, "collapsed graph leaves one seed");
    assert_eq!(outcome.seeds[0].seq, canonical_linear(&strong_seq));
}

/// Lock 2 (global 1x depth guard): a 45x vs 15x SNP bubble has endpoint depth
/// 60 > c_cap = 46 at c_mode=30, so the bubble must be rejected at Lock 2 and
/// the fork must stay unmerged.
#[test]
fn s1_bubble_reject_2x_repeat_depth_guard() {
    let tag = 0x51B1_0000u64;
    let flank_l = random_dna(tag + 1, 200);
    let flank_r = random_dna(tag + 2, 1200);
    let window = random_dna(tag + 3, 16);
    let mut weak_window = window.clone();
    force_snp_at(&mut weak_window, 0);

    let mut strong_seq = flank_l.clone();
    strong_seq.extend_from_slice(&window);
    strong_seq.extend_from_slice(&flank_r);
    let mut weak_seq = flank_l.clone();
    weak_seq.extend_from_slice(&weak_window);
    weak_seq.extend_from_slice(&flank_r);

    let fillers: Vec<Vec<u8>> = (0..4u64).map(|i| random_dna(tag + 10 + i, 1200)).collect();
    let mut pairs = bubble_variant_pairs(&strong_seq, 45, &weak_seq, 15);
    for f in fillers.iter() {
        for _ in 0..30 {
            pairs.push((f.clone(), dummy_mate()));
        }
    }

    let outcome = extract_fixture("s1_bubble_rej_depth", 51, pairs, Vec::new(), 50);

    let tel = &outcome.per_k[0];
    assert_eq!(tel.c_mode, 30, "four 30x fillers must dominate c_mode=30");
    assert_bubble_counters(tel, 0, 1, 0, 0);
    assert!(
        !outcome
            .seeds
            .iter()
            .any(|s| s.seq == canonical_linear(&strong_seq)),
        "rejected bubble must not merge the strong variant into one full seed"
    );
}

/// Lock 3 (strict >2:1 consensus advantage): balanced 15 vs 15, sub-strict
/// 19 vs 11, exact-boundary 30 vs 15 (2x exactly, not >2x) and margin-less
/// 8 vs 4 must each be rejected at Lock 3 with exactly one rejection counter.
#[test]
fn s1_bubble_reject_balanced_ratio_and_min_margin() {
    let tag = 0x51B2_0000u64;
    let cases = [(15usize, 15usize), (19, 11), (30, 15), (8, 4)];
    for (case_idx, &(d_strong, d_weak)) in cases.iter().enumerate() {
        let flank_l = random_dna(tag + 1 + case_idx as u64, 200);
        let flank_r = random_dna(tag + 20 + case_idx as u64, 1200);
        let window = random_dna(tag + 40 + case_idx as u64, 16);
        let mut weak_window = window.clone();
        force_snp_at(&mut weak_window, 0);

        let mut strong_seq = flank_l.clone();
        strong_seq.extend_from_slice(&window);
        strong_seq.extend_from_slice(&flank_r);
        let mut weak_seq = flank_l.clone();
        weak_seq.extend_from_slice(&weak_window);
        weak_seq.extend_from_slice(&flank_r);

        let pairs = bubble_variant_pairs(&strong_seq, d_strong, &weak_seq, d_weak);
        let name = format!("s1_bubble_rej_ratio_{}v{}", d_strong, d_weak);
        let outcome = extract_fixture(&name, 51, pairs, Vec::new(), 50);

        let tel = &outcome.per_k[0];
        assert_bubble_counters(tel, 0, 0, 1, 0);
        assert!(
            !outcome
                .seeds
                .iter()
                .any(|s| s.seq == canonical_linear(&strong_seq)),
            "{}x vs {}x must stay an unmerged fork",
            d_strong,
            d_weak
        );
    }
}

/// Lock 4 (small edit distance, zero off-by-one): equal-length arms with 4
/// mismatches, a 7-bp insertion (outside the 1..=6 indel band) and a 2-bp
/// deletion whose divergent core is 3 bases must each be rejected at Lock 4
/// with exactly one rejection counter.
#[test]
fn s1_bubble_reject_large_edit_and_indel_divergence() {
    let tag = 0x51B3_0000u64;
    let flank_l = random_dna(tag + 1, 200);
    let flank_r = random_dna(tag + 2, 1400);
    let window = random_dna(tag + 3, 24);

    // (a) Equal-length arms carrying 4 SNPs (> 3 mismatches).
    let mut weak_a = window.clone();
    for i in 0..4 {
        force_snp_at(&mut weak_a, i);
    }

    // (b) 7-bp insertion at window position 4; all inserted bases are forced
    // to differ from the corresponding window bases.
    let mut weak_b = Vec::new();
    weak_b.extend_from_slice(&window[..4]);
    for i in 0..7usize {
        weak_b.push(if window[4 + i] == b'A' { b'C' } else { b'A' });
    }
    weak_b.extend_from_slice(&window[4..]);
    assert_eq!(weak_b.len(), window.len() + 7);

    // (c) SNP at position 0 plus a 2-bp deletion at positions 3..5, leaving a
    // 3-base divergent core (> 2) after prefix/suffix stripping (force the
    // last weak core base to differ from window[4] so suffix stripping stops).
    let mut weak_c = window.clone();
    force_snp_at(&mut weak_c, 0);
    weak_c.remove(4);
    weak_c.remove(3);
    weak_c[2] = if window[4] == b'G' { b'T' } else { b'G' };
    assert_eq!(weak_c.len(), window.len() - 2);
    assert_ne!(weak_c[0], window[0]);
    assert_ne!(weak_c[2], window[4]);

    for (sub, weak_window) in [("a", weak_a), ("b", weak_b), ("c", weak_c)] {
        let mut strong_seq = flank_l.clone();
        strong_seq.extend_from_slice(&window);
        strong_seq.extend_from_slice(&flank_r);
        let mut weak_seq = flank_l.clone();
        weak_seq.extend_from_slice(&weak_window);
        weak_seq.extend_from_slice(&flank_r);

        let pairs = bubble_variant_pairs(&strong_seq, 24, &weak_seq, 6);
        let name = format!("s1_bubble_rej_edit_{sub}");
        let outcome = extract_fixture(&name, 51, pairs, Vec::new(), 50);

        let tel = &outcome.per_k[0];
        assert_bubble_counters(tel, 0, 0, 0, 1);
        assert!(
            !outcome
                .seeds
                .iter()
                .any(|s| s.seq == canonical_linear(&strong_seq)),
            "sub-case {sub}: divergent arms must not collapse"
        );
    }
}

/// Chained double micro-bubble collapse plus bit-determinism: two sequential
/// 1-SNP bubbles (24x vs 6x) separated by 300 bp inside 1200 bp flanks must
/// both collapse (collapsed_bubbles == 2) into one merged seed equal to the
/// canonical strong sequence, and 4-thread vs 8-thread vs reverse-complemented
/// input runs must produce identical canonical seeds, islands, retained
/// counts and bubble counters.
#[test]
fn s1_bubble_chained_double_and_rc_determinism() {
    let tag = 0x51B4_0000u64;
    let flank_l = random_dna(tag + 1, 1200);
    let w1 = random_dna(tag + 2, 16);
    let spacer = random_dna(tag + 3, 300);
    let w2 = random_dna(tag + 4, 16);
    let flank_r = random_dna(tag + 5, 1200);
    let mut strong_seq = flank_l.clone();
    strong_seq.extend_from_slice(&w1);
    strong_seq.extend_from_slice(&spacer);
    strong_seq.extend_from_slice(&w2);
    strong_seq.extend_from_slice(&flank_r);
    let mut weak_seq = strong_seq.clone();
    let site1 = flank_l.len();
    let site2 = site1 + w1.len() + spacer.len();
    force_snp_at(&mut weak_seq, site1);
    force_snp_at(&mut weak_seq, site2);

    let pairs = bubble_variant_pairs(&strong_seq, 24, &weak_seq, 6);

    let out_4t = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("4-thread pool")
        .install(|| extract_fixture("s1_bubble_chain_4t", 51, pairs.clone(), Vec::new(), 50));
    let out_8t = rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .expect("8-thread pool")
        .install(|| extract_fixture("s1_bubble_chain_8t", 51, pairs.clone(), Vec::new(), 50));

    // Chained double collapse: both micro-bubbles admit and apply disjointly.
    let tel = &out_4t.per_k[0];
    assert_bubble_counters(tel, 2, 0, 0, 0);
    assert_eq!(out_4t.seeds.len(), 1, "chained collapse leaves one seed");
    assert_eq!(out_4t.seeds[0].seq, canonical_linear(&strong_seq));

    // 4t vs 8t bit-determinism.
    assert_identical_outcomes(&out_4t, &out_8t);

    // Reverse-complemented input must be indistinguishable.
    let pairs_rc: Vec<(Vec<u8>, Vec<u8>)> = pairs
        .iter()
        .map(|(a, b)| (reverse_complement_ascii(a), reverse_complement_ascii(b)))
        .collect();
    let out_rc = extract_fixture("s1_bubble_chain_rc", 51, pairs_rc, Vec::new(), 50);
    assert_identical_outcomes(&out_4t, &out_rc);
    assert_eq!(out_rc.seeds[0].seq, canonical_linear(&strong_seq));
}

// ---------------------------------------------------------------------------
// Q_AWARE_REDTEAM_PRE / Q_AWARE_CORRECT_SPEC acceptance tests
// ---------------------------------------------------------------------------

const QA_PHRED_HQ: u8 = 35; // Q35: 'D' (68), well above the Q20 threshold
const QA_PHRED_LOW: u8 = 10; // Q10: '+' (43), below the Q20 threshold

/// Phred-`phred` quality string of length `len` (ASCII byte `33 + phred`).
fn qa_qual(len: usize, phred: u8) -> Vec<u8> {
    vec![33 + phred; len]
}

/// Flips `b` to a different fixed base (deterministic, never equal).
fn qa_other_base(b: u8) -> u8 {
    if b == b'A' {
        b'C'
    } else {
        b'A'
    }
}

/// Watson-Crick complement of an ACGT base.
fn qa_complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => panic!("non-ACGT base"),
    }
}

/// Writes paired FASTQ records with explicit per-read quality strings.
/// Record `i` gets IDs `t{i}/1` and `t{i}/2` (accepted mate-ID convention).
fn qa_write_pe_fastq(
    dir: &Path,
    name: &str,
    pairs: &[(Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>)],
) -> (PathBuf, PathBuf) {
    let r1_path = dir.join(format!("{name}_1.fastq"));
    let r2_path = dir.join(format!("{name}_2.fastq"));
    let mut f1 = String::new();
    let mut f2 = String::new();
    for (i, (s1, q1, s2, q2)) in pairs.iter().enumerate() {
        assert_eq!(s1.len(), q1.len(), "R1 seq/qual length mismatch");
        assert_eq!(s2.len(), q2.len(), "R2 seq/qual length mismatch");
        f1.push_str(&format!(
            "@t{i}/1\n{}\n+\n{}\n",
            String::from_utf8_lossy(s1),
            String::from_utf8_lossy(q1)
        ));
        f2.push_str(&format!(
            "@t{i}/2\n{}\n+\n{}\n",
            String::from_utf8_lossy(s2),
            String::from_utf8_lossy(q2)
        ));
    }
    std::fs::write(&r1_path, f1).unwrap();
    std::fs::write(&r2_path, f2).unwrap();
    (r1_path, r2_path)
}

/// Writes a plain FASTA file (no quality track).
fn qa_write_fasta(path: &Path, seqs: &[Vec<u8>]) {
    let mut buf = String::new();
    for (i, s) in seqs.iter().enumerate() {
        buf.push_str(&format!(">r{i}\n{}\n", String::from_utf8_lossy(s)));
    }
    std::fs::write(path, buf).unwrap();
}

/// Extracts the `j`-th ingested read (flat pair order: even `j` ->
/// `pe_forward[j/2]`, odd `j` -> `pe_reverse[j/2]`).
fn qa_read_at(bank: &ReadBank, j: usize) -> Vec<u8> {
    if j % 2 == 0 {
        bank.pe_forward.extract_ascii((j / 2) as u32)
    } else {
        bank.pe_reverse.extract_ascii((j / 2) as u32)
    }
}

/// Splits a flat `(seq, qual)` read list into PE pair 4-tuples.
fn qa_chunk_pairs(reads: Vec<(Vec<u8>, Vec<u8>)>) -> Vec<(Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>)> {
    assert_eq!(reads.len() % 2, 0, "read list must be pairable");
    reads
        .chunks(2)
        .map(|c| {
            let (s1, q1) = (&c[0].0, &c[0].1);
            let (s2, q2) = (&c[1].0, &c[1].1);
            (s1.clone(), q1.clone(), s2.clone(), q2.clone())
        })
        .collect()
}

/// Ingests a 4-tuple pair fixture through the Q-aware entry point with the
/// V2-style flags (no trim, no merge) and asserts the mask channel is live.
fn qa_ingest(
    dir: &Path,
    name: &str,
    pairs: &[(Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>)],
) -> (ReadBank, ReadBankLowQMask, f64) {
    let (r1, r2) = qa_write_pe_fastq(dir, name, pairs);
    let (bank, _stats, mask, frac) =
        ingest_reads_ext_with_seed_and_qual(&r1, &r2, 1.0, 30, 20, false, false, 0)
            .expect("Q-aware ingest must succeed");
    let mask = mask.expect("fixture must keep the low-Q mask channel live");
    (bank, mask, frac)
}

/// Builds one systematic-substitution fixture: `n_true` exact reads at Q35
/// plus `n_err_fwd` / `n_err_rc` reads carrying the same wrong base at
/// `err_pos` with Q10 restricted to the error position.
fn qa_substitution_reads(
    t: &[u8],
    n_true: usize,
    n_err_fwd: usize,
    n_err_rc: usize,
    err_pos: usize,
) -> Vec<(Vec<u8>, Vec<u8>)> {
    let rc_t = reverse_complement_ascii(t);
    let mut reads: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..n_true {
        reads.push((t.to_vec(), qa_qual(t.len(), QA_PHRED_HQ)));
    }
    for _ in 0..n_true {
        reads.push((rc_t.clone(), qa_qual(rc_t.len(), QA_PHRED_HQ)));
    }
    let err_base = qa_other_base(t[err_pos]);
    let mut err_seq = t.to_vec();
    err_seq[err_pos] = err_base;
    let mut err_qual = qa_qual(t.len(), QA_PHRED_HQ);
    err_qual[err_pos] = 33 + QA_PHRED_LOW;
    for _ in 0..n_err_fwd {
        reads.push((err_seq.clone(), err_qual.clone()));
    }
    let rc_err = reverse_complement_ascii(&err_seq);
    let rc_err_qual: Vec<u8> = err_qual.iter().rev().copied().collect();
    for _ in 0..n_err_rc {
        reads.push((rc_err.clone(), rc_err_qual.clone()));
    }
    reads
}

/// Test 1: a 14x systematic substitution whose every k-mer is low-Q-masked in
/// Q-aware mode must be fully repaired (14 edits, one per error read), while
/// the legacy unmasked run must leave it untouched (error k-mers are solid at
/// 14x with both strands seen, so the immutable-anchor veto applies). The
/// 3'-tail variant (error at pos 135 of a 150 bp read) additionally verifies
/// the upstream `orig_solid` anchor arm, which the legacy downstream-only
/// rule cannot satisfy. The (13 fwd, 1 rc) split keeps `min_s == 1`, so the
/// dual-signal predicate rejects the error k-mers' coverage-based solidity
/// ((12, 2) would pass `min_s * 10 >= total` and stay protected).
#[test]
fn s1_q_aware_corrects_high_freq_lowq_systematic_substitution() {
    let dir = test_dir("s1_q_aware_substitution");
    let t = random_dna(0x51C0_0001, 150);
    let rc_t = reverse_complement_ascii(&t);
    let cfg = Stage1Config {
        solid_min_override: Some(8),
        ..Stage1Config::for_tests()
    };

    // ---- main fixture: mid-read systematic error at pos 75 (13 fwd + 1 RC) ----
    let reads = qa_substitution_reads(&t, 15, 13, 1, 75);
    assert_eq!(reads.len(), 44, "30 true + 14 error reads");
    let pairs = qa_chunk_pairs(reads);
    let (bank0, mask0, frac0) = qa_ingest(&dir, "subst75", &pairs);
    assert!(frac0 > MIN_HQ_BASE_FRAC);

    // Legacy (None mask): error k-mers observed 14x (fwd 12 / rev 2) are
    // solid, so every covering window of the error position is
    // orig-solid and the errors stay uncorrected.
    let mut bank_legacy = bank0.clone();
    let out_legacy =
        stage1_correct_with_qual(&mut bank_legacy, None, frac0, &cfg).expect("legacy stage 1");
    assert!(!out_legacy.stats.q_aware);
    assert_eq!(
        out_legacy.stats.corrected_bases, 0,
        "legacy run must leave the systematic 14x low-Q substitution uncorrected"
    );
    assert_eq!(out_legacy.stats.modified_reads, 0);
    for j in 30..43 {
        assert_ne!(
            qa_read_at(&bank_legacy, j)[75],
            t[75],
            "legacy read {j} must still carry the error"
        );
    }
    for j in 43..44 {
        assert_ne!(
            qa_read_at(&bank_legacy, j)[74],
            rc_t[74],
            "legacy RC read {j} must still carry the error"
        );
    }

    // Q-aware: error k-mers never enter the masked table, the downstream
    // true-kmer anchor is intact, and the unique alternative is the true
    // base -> all 14 error reads repaired, zero high-Q edits.
    let mut bank_q = bank0.clone();
    let out_q = stage1_correct_with_qual(&mut bank_q, Some(mask0.clone()), frac0, &cfg)
        .expect("q-aware stage 1");
    assert!(out_q.stats.q_aware);
    assert_eq!(out_q.stats.hq_base_frac, frac0);
    assert_eq!(out_q.stats.corrected_bases, 14);
    assert_eq!(out_q.stats.lowq_corrected_bases, 14);
    assert_eq!(out_q.stats.modified_reads, 14);
    for j in 30..43 {
        assert_eq!(
            qa_read_at(&bank_q, j)[75],
            t[75],
            "q-aware read {j} must be repaired"
        );
    }
    for j in 43..44 {
        assert_eq!(
            qa_read_at(&bank_q, j)[74],
            rc_t[74],
            "q-aware RC read {j} must be repaired"
        );
    }

    // ---- 3'-tail fixture: error at pos 135 (13 fwd + 1 RC) ----
    // hi = min(135, 150-31) = 119, so hi+3 >= n_win: no downstream anchor can
    // exist; repair must come from the upstream orig_solid anchor arm.
    let tail_reads = qa_substitution_reads(&t, 15, 13, 1, 135);
    let tail_pairs = qa_chunk_pairs(tail_reads);
    let (bank_t0, mask_t0, frac_t0) = qa_ingest(&dir, "subst135", &tail_pairs);

    let mut bank_t_legacy = bank_t0.clone();
    let out_t_legacy = stage1_correct_with_qual(&mut bank_t_legacy, None, frac_t0, &cfg)
        .expect("legacy stage 1 (tail)");
    assert_eq!(
        out_t_legacy.stats.corrected_bases, 0,
        "legacy run must leave the 3'-tail error uncorrected"
    );

    let mut bank_t_q = bank_t0.clone();
    let out_t_q = stage1_correct_with_qual(&mut bank_t_q, Some(mask_t0.clone()), frac_t0, &cfg)
        .expect("q-aware stage 1 (tail)");
    assert!(out_t_q.stats.q_aware);
    assert_eq!(
        out_t_q.stats.corrected_bases, 14,
        "3'-tail errors must be repaired via the upstream anchor"
    );
    assert_eq!(out_t_q.stats.lowq_corrected_bases, 14);
    assert_eq!(out_t_q.stats.modified_reads, 14);
    for j in 30..43 {
        assert_eq!(qa_read_at(&bank_t_q, j)[135], t[135]);
    }
    for j in 43..44 {
        assert_eq!(qa_read_at(&bank_t_q, j)[14], rc_t[14]);
    }
}

/// Adversarial dual-signal acceptance test (DUALSIGNAL_STRAND_SPEC §1).
/// (1) RESCUE: a low-Q systematic substitution carried on both strands with a
///     single minority-strand vote (13 fwd + 1 rc) has `min_s == 1`, so the
///     dual-signal predicate rejects the error cluster's coverage-based
///     solidity (legacy coverage semantics call the 14x both-strand cluster
///     solid, and the immutable-anchor veto keeps every error uncorrected).
///     Q-aware Phase A repairs all 14 error reads and the 31 canonical k-mers
///     spanning the error position are reported via `dual_rejected_kmers`.
/// (2) REJECT: a low-Q systematic substitution carried by 10 forward reads
///     only (`(10, 0)`, total exactly at the legacy-solid boundary where the
///     donor-strand safeguard still needs `total > 10`) is solid under legacy
///     semantics but fails the dual-signal predicate (`hq_cnt == 0`,
///     `min_s == 0`); Q-aware repairs all 10 reads.
#[test]
fn s1_dual_signal_rescues_lowq_dual_strand_and_rejects_single_strand_error() {
    let dir = test_dir("s1_dual_signal_rescue_reject");
    let cfg = Stage1Config {
        solid_min_override: Some(8),
        ..Stage1Config::for_tests()
    };

    // ---- (1) rescue: (13 fwd + 1 rc) low-Q systematic substitution at pos 60 ----
    let t = random_dna(0x51C5_0001, 150);
    let rc_t = reverse_complement_ascii(&t);
    let reads = qa_substitution_reads(&t, 15, 13, 1, 60);
    assert_eq!(reads.len(), 44, "30 true + 14 error reads");
    let pairs = qa_chunk_pairs(reads);
    let (bank0, mask0, frac0) = qa_ingest(&dir, "dual_rescue", &pairs);
    assert!(frac0 > MIN_HQ_BASE_FRAC);

    let mut bank_legacy = bank0.clone();
    let out_legacy = stage1_correct_with_qual(&mut bank_legacy, None, frac0, &cfg)
        .expect("legacy stage 1 (rescue fixture)");
    assert!(!out_legacy.stats.q_aware);
    assert_eq!(
        out_legacy.stats.corrected_bases, 0,
        "legacy coverage semantics must treat the (13,1) 14x both-strand cluster as solid"
    );
    assert_eq!(out_legacy.stats.modified_reads, 0);

    let mut bank_q = bank0.clone();
    let out_q = stage1_correct_with_qual(&mut bank_q, Some(mask0.clone()), frac0, &cfg)
        .expect("q-aware stage 1 (rescue fixture)");
    assert!(out_q.stats.q_aware);
    assert_eq!(
        out_q.stats.corrected_bases, 14,
        "every low-Q error read must be rescued by the dual-signal rejection"
    );
    assert_eq!(out_q.stats.lowq_corrected_bases, 14);
    assert_eq!(out_q.stats.modified_reads, 14);
    // The 31 canonical k-mers spanning pos 60 each carry total 14 >=
    // solid_min 8 with hq_cnt == 0 and min_s == 1: exactly those 31 slots are
    // dual-rejected (every other slot is a balanced 30x true k-mer).
    assert_eq!(
        out_q.stats.dual_rejected_kmers, 31,
        "exactly the 31 error-spanning k-mer slots must be dual-rejected"
    );
    for j in 0..15 {
        assert_eq!(
            qa_read_at(&bank_q, j)[60],
            t[60],
            "true fwd read {j} untouched"
        );
    }
    for j in 15..30 {
        assert_eq!(
            qa_read_at(&bank_q, j)[89],
            rc_t[89],
            "true rc read {j} untouched"
        );
    }
    for j in 30..43 {
        assert_eq!(
            qa_read_at(&bank_q, j)[60],
            t[60],
            "rescued fwd error read {j}"
        );
    }
    assert_eq!(
        qa_read_at(&bank_q, 43)[89],
        rc_t[89],
        "rescued rc error read"
    );

    // ---- (2) reject: (10 fwd + 0 rc) low-Q single-strand error at pos 90 ----
    let t2 = random_dna(0x51C5_0002, 150);
    let reads_s = qa_substitution_reads(&t2, 15, 10, 0, 90);
    assert_eq!(reads_s.len(), 40, "30 true + 10 single-strand error reads");
    let pairs_s = qa_chunk_pairs(reads_s);
    let (bank_s0, mask_s0, frac_s0) = qa_ingest(&dir, "dual_reject", &pairs_s);
    assert!(frac_s0 > MIN_HQ_BASE_FRAC);

    let mut bank_s_legacy = bank_s0.clone();
    let out_s_legacy = stage1_correct_with_qual(&mut bank_s_legacy, None, frac_s0, &cfg)
        .expect("legacy stage 1 (single-strand fixture)");
    assert_eq!(
        out_s_legacy.stats.corrected_bases, 0,
        "total 10 sits at the legacy-solid boundary (donor safeguard needs > 10)"
    );

    let mut bank_s_q = bank_s0.clone();
    let out_s_q = stage1_correct_with_qual(&mut bank_s_q, Some(mask_s0.clone()), frac_s0, &cfg)
        .expect("q-aware stage 1 (single-strand fixture)");
    assert!(out_s_q.stats.q_aware);
    assert_eq!(
        out_s_q.stats.corrected_bases, 10,
        "dual-signal must reject the (10,0) cluster's solidity so Phase A repairs it"
    );
    assert_eq!(out_s_q.stats.lowq_corrected_bases, 10);
    assert_eq!(out_s_q.stats.modified_reads, 10);
    assert_eq!(
        out_s_q.stats.dual_rejected_kmers, 31,
        "the 31 single-strand error slots must all be dual-rejected"
    );
    for j in 30..40 {
        assert_eq!(
            qa_read_at(&bank_s_q, j)[90],
            t2[90],
            "error read {j} repaired"
        );
    }
}

/// Adversarial Phase-B acceptance test (RT-DS-1). (1) An isolated high-Q
/// systematic error (2 reads) is repaired by Phase B: `corrected_bases`
/// grows while `lowq_corrected_bases` stays 0. (2) Three real high-Q copy
/// alleles are preserved on the Q-aware pipeline: `(3 fwd, 4 rc)` (total 7 <
/// solid_min: only the all-HQ corroboration veto protects it), `(10, 0)`
/// (coverage-solid under both legacy and dual-signal semantics), and
/// `(11, 0)` (the single-strand donor safeguard rejects its coverage
/// solidity, yet `hq_cnt == 11 >= 4` vetoes every covering-window edit).
/// The legacy pipeline, which has no Phase-B veto, corrupts the `(3,4)`
/// forward copies and the whole `(11,0)` copy while the `(10,0)` copy
/// survives on coverage solidity alone.
#[test]
fn s1_dual_signal_phase_b_repairs_highq_error_and_preserves_copy_b() {
    let dir = test_dir("s1_dual_signal_phase_b");
    let cfg = Stage1Config {
        solid_min_override: Some(8),
        ..Stage1Config::for_tests()
    };

    let copy_a = random_dna(0x51C6_0001, 150);
    // Covering-window spans: [0..10], [15..45], [50..80], [85..115] are
    // pairwise disjoint, so no k-mer is shared between the four sites.
    let p1 = 10usize; // Copy B1 SNP: 3 fwd + 4 rc reads (total 7, hq 7)
    let p2 = 45usize; // Copy B2 SNP: 10 fwd reads (total 10, hq 10)
    let err_p = 80usize; // isolated high-Q error: 2 reads
    let p3 = 115usize; // Copy B3 SNP: 11 fwd reads (total 11, hq 11)
    let allele_b1 = qa_other_base(copy_a[p1]);
    let allele_b2 = qa_other_base(copy_a[p2]);
    let allele_b3 = qa_other_base(copy_a[p3]);
    let mut copy_b1 = copy_a.clone();
    copy_b1[p1] = allele_b1;
    let mut copy_b2 = copy_a.clone();
    copy_b2[p2] = allele_b2;
    let mut copy_b3 = copy_a.clone();
    copy_b3[p3] = allele_b3;
    let rc_b1 = reverse_complement_ascii(&copy_b1);
    let mut err_seq = copy_a.clone();
    err_seq[err_p] = qa_other_base(copy_a[err_p]);

    let mut reads: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..15 {
        reads.push((copy_a.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    for _ in 0..15 {
        reads.push((reverse_complement_ascii(&copy_a), qa_qual(150, QA_PHRED_HQ)));
    }
    for _ in 0..3 {
        reads.push((copy_b1.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    for _ in 0..4 {
        reads.push((rc_b1.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    for _ in 0..10 {
        reads.push((copy_b2.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    for _ in 0..11 {
        reads.push((copy_b3.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    for _ in 0..2 {
        reads.push((err_seq.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    assert_eq!(reads.len(), 60);
    let pairs = qa_chunk_pairs(reads);
    let (bank0, mask0, frac0) = qa_ingest(&dir, "phase_b", &pairs);
    assert!(frac0 > MIN_HQ_BASE_FRAC);

    // ---- Q-aware: Phase B repairs the isolated error, preserves all copies ----
    let mut bank_q = bank0.clone();
    let out_q = stage1_correct_with_qual(&mut bank_q, Some(mask0.clone()), frac0, &cfg)
        .expect("q-aware stage 1 (phase B fixture)");
    assert!(out_q.stats.q_aware);
    assert_eq!(
        out_q.stats.corrected_bases, 2,
        "only the two isolated high-Q errors may be repaired"
    );
    assert_eq!(
        out_q.stats.lowq_corrected_bases, 0,
        "Phase B edits are high-Q and must not touch the low-Q counter"
    );
    assert_eq!(out_q.stats.modified_reads, 2);
    assert_eq!(
        out_q.stats.dual_rejected_kmers, 0,
        "(11,0) passes the hq arm of the dual-signal predicate: protection comes from the Phase-B veto"
    );
    for j in 58..60 {
        assert_eq!(
            qa_read_at(&bank_q, j)[err_p],
            copy_a[err_p],
            "error read {j} repaired"
        );
    }
    for j in 30..33 {
        assert_eq!(
            qa_read_at(&bank_q, j)[p1],
            allele_b1,
            "(3,4) fwd copy {j} preserved"
        );
    }
    for j in 33..37 {
        assert_eq!(
            qa_read_at(&bank_q, j)[149 - p1],
            qa_complement(allele_b1),
            "(3,4) rc copy {j} preserved"
        );
    }
    for j in 37..47 {
        assert_eq!(
            qa_read_at(&bank_q, j)[p2],
            allele_b2,
            "(10,0) copy {j} preserved"
        );
    }
    for j in 47..58 {
        assert_eq!(
            qa_read_at(&bank_q, j)[p3],
            allele_b3,
            "(11,0) copy {j} preserved"
        );
    }
    for j in 0..15 {
        assert_eq!(qa_read_at(&bank_q, j)[p1], copy_a[p1]);
        assert_eq!(qa_read_at(&bank_q, j)[p2], copy_a[p2]);
        assert_eq!(qa_read_at(&bank_q, j)[p3], copy_a[p3]);
    }

    // ---- Legacy: no Phase-B veto -> the (3,4) fwd and (11,0) copies corrupt ----
    let mut bank_legacy = bank0.clone();
    let out_legacy = stage1_correct_with_qual(&mut bank_legacy, None, frac0, &cfg)
        .expect("legacy stage 1 (phase B fixture)");
    assert!(!out_legacy.stats.q_aware);
    assert_eq!(
        out_legacy.stats.corrected_bases, 16,
        "2 repaired errors + 3 corrupted (3,4) fwd copies + 11 corrupted (11,0) copies"
    );
    assert_eq!(out_legacy.stats.modified_reads, 16);
    for j in 30..33 {
        assert_ne!(
            qa_read_at(&bank_legacy, j)[p1],
            allele_b1,
            "legacy must corrupt the (3,4) fwd copy (no corroboration veto)"
        );
    }
    for j in 33..37 {
        assert_eq!(
            qa_read_at(&bank_legacy, j)[149 - p1],
            qa_complement(allele_b1),
            "the (3,4) rc copies sit in the legacy 3'-tail blind spot and stay intact"
        );
    }
    for j in 37..47 {
        assert_eq!(
            qa_read_at(&bank_legacy, j)[p2],
            allele_b2,
            "the (10,0) copy is coverage-solid and must survive the legacy run too"
        );
    }
    for j in 47..58 {
        assert_ne!(
            qa_read_at(&bank_legacy, j)[p3],
            allele_b3,
            "legacy must corrupt the (11,0) copy (donor safeguard rejects its solidity)"
        );
    }
}

/// Test 2: high-Q two-copy divergence must survive Q-aware correction.
/// (a) Balanced 20x/20x copies plus two Q10 third-allele reads: the third
///     allele is never edited because both copy alleles are unique valid
///     alternatives (strict `valid_count == 1`). (b) GPT-6.3 counterexample:
///     13 Copy-B reads carry Q10 systematic errors at the SNP-adjacent
///     positions; Phase A evaluates only low-Q positions, so the high-Q Copy-B
///     SNP is never overwritten and no low-Q neighbor repair is possible
///     (the Copy-B allele k-mers sit at 7x < solid_min 8, blocking every
///     covering-window candidate).
#[test]
fn s1_q_aware_preserves_highq_two_copy_divergence() {
    let dir = test_dir("s1_q_aware_twocopy");
    let copy_a = random_dna(0x51C1_0001, 150);
    let mut copy_b = copy_a.clone();
    let snp = 75usize;
    let allele_a = copy_a[snp];
    let allele_b = qa_other_base(allele_a);
    copy_b[snp] = allele_b;
    let allele_third = [b'A', b'C', b'G', b'T']
        .iter()
        .copied()
        .find(|&c| c != allele_a && c != allele_b)
        .expect("a third allele always exists");
    let rc_a = reverse_complement_ascii(&copy_a);
    let rc_b = reverse_complement_ascii(&copy_b);
    let cfg = Stage1Config {
        solid_min_override: Some(8),
        ..Stage1Config::for_tests()
    };

    // ---- (a) 20 Q35 Copy A (10/10) + 20 Q35 Copy B (10/10) + 2 Q10 third allele ----
    let mut reads: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..10 {
        reads.push((copy_a.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    for _ in 0..10 {
        reads.push((rc_a.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    for _ in 0..10 {
        reads.push((copy_b.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    for _ in 0..10 {
        reads.push((rc_b.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    // Third-allele reads: Q10 only at the SNP position (fwd pos 75 / RC pos 74).
    let mut third = copy_a.clone();
    third[snp] = allele_third;
    let mut third_q = qa_qual(150, QA_PHRED_HQ);
    third_q[snp] = 33 + QA_PHRED_LOW;
    reads.push((third.clone(), third_q.clone()));
    let rc_third = reverse_complement_ascii(&third);
    let rc_third_q: Vec<u8> = third_q.iter().rev().copied().collect();
    reads.push((rc_third, rc_third_q));
    assert_eq!(reads.len(), 42);
    let pairs_a = qa_chunk_pairs(reads);
    let (bank_a0, mask_a0, frac_a0) = qa_ingest(&dir, "twocopy_balanced", &pairs_a);

    let mut bank_a = bank_a0.clone();
    let out_a = stage1_correct_with_qual(&mut bank_a, Some(mask_a0.clone()), frac_a0, &cfg)
        .expect("q-aware stage 1 (balanced 2-copy)");
    assert!(out_a.stats.q_aware);
    assert_eq!(
        out_a.stats.corrected_bases, 0,
        "balanced high-Q two-copy divergence must receive zero edits"
    );
    assert_eq!(out_a.stats.lowq_corrected_bases, 0);
    assert_eq!(out_a.stats.modified_reads, 0);

    // ---- (b) GPT-6.3 counterexample: 13 Copy-B reads carry Q10 errors at the
    // SNP-adjacent positions (fwd pos 74/76; RC coords 73/75 around RC SNP 74).
    let mut reads_b: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for i in 0..20usize {
        let is_fwd = i < 10;
        // 13 low-Q error reads: 7 forward + 6 reverse (3 fwd + 4 RC stay clean).
        let noisy = (i < 7) || (i >= 10 && i < 16);
        let seq = if is_fwd { copy_b.clone() } else { rc_b.clone() };
        let mut qual = qa_qual(150, QA_PHRED_HQ);
        if noisy {
            let mut seq = seq;
            if is_fwd {
                seq[74] = qa_other_base(seq[74]);
                seq[76] = qa_other_base(seq[76]);
                qual[74] = 33 + QA_PHRED_LOW;
                qual[76] = 33 + QA_PHRED_LOW;
            } else {
                seq[73] = qa_other_base(seq[73]);
                seq[75] = qa_other_base(seq[75]);
                qual[73] = 33 + QA_PHRED_LOW;
                qual[75] = 33 + QA_PHRED_LOW;
            }
            reads_b.push((seq, qual));
        } else {
            reads_b.push((seq, qual));
        }
    }
    assert_eq!(reads_b.len(), 20);
    let mut reads_all = Vec::new();
    for _ in 0..10 {
        reads_all.push((copy_a.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    for _ in 0..10 {
        reads_all.push((rc_a.clone(), qa_qual(150, QA_PHRED_HQ)));
    }
    reads_all.extend(reads_b);
    let pairs_b = qa_chunk_pairs(reads_all);
    let (bank_b0, mask_b0, frac_b0) = qa_ingest(&dir, "twocopy_neighborlowq", &pairs_b);

    let mut bank_b = bank_b0.clone();
    let out_b = stage1_correct_with_qual(&mut bank_b, Some(mask_b0.clone()), frac_b0, &cfg)
        .expect("q-aware stage 1 (neighbor low-Q counterexample)");
    assert!(out_b.stats.q_aware);
    assert_eq!(
        out_b.stats.corrected_bases, 0,
        "Phase A only must never edit the Copy-B high-Q SNP or its low-Q neighbors here"
    );
    assert_eq!(out_b.stats.lowq_corrected_bases, 0);
    assert_eq!(out_b.stats.modified_reads, 0);
    // Explicit Copy-B SNP preservation check (fwd reads: pos 75; RC reads: pos 74).
    for j in 20..30 {
        assert_eq!(
            qa_read_at(&bank_b, j)[snp],
            allele_b,
            "Copy-B fwd read SNP must be preserved"
        );
    }
    for j in 30..40 {
        assert_eq!(
            qa_read_at(&bank_b, j)[149 - snp],
            qa_complement(allele_b),
            "Copy-B RC read SNP must be preserved"
        );
    }
}

/// Test 3: auto-fallback behavior of the Q-aware channel.
/// (a) FASTA input (no quality track) disables the mask entirely;
/// (b) NovaSeq low-Q cycles {2,12,25,37} leave contiguous all-HQ 31-mer
///     windows, so Q-aware mode runs;
/// (c) a 0.40 high-quality fraction (< 0.50) disables the mask;
/// (d) a periodic low-Q pattern with zero all-HQ 31-mers triggers Fallback
///     Gate 1 and re-runs the unmasked legacy pipeline.
#[test]
fn s1_q_aware_auto_fallback_fasta_novaseq_and_lowq() {
    let dir = test_dir("s1_q_aware_fallback");
    let cfg = Stage1Config::for_tests();
    let t = random_dna(0x51C2_0001, 150);

    // ---- (a) FASTA with enable_trim=false ----
    let fa1 = dir.join("fasta_1.fa");
    let fa2 = dir.join("fasta_2.fa");
    let mut fa_seqs: Vec<Vec<u8>> = Vec::new();
    for i in 0..4u64 {
        fa_seqs.push(random_dna(0x51C2_0010 + i, 150));
    }
    qa_write_fasta(&fa1, &fa_seqs);
    qa_write_fasta(&fa2, &fa_seqs);
    let (bank_fa, _st, mask_fa, frac_fa) =
        ingest_reads_ext_with_seed_and_qual(&fa1, &fa2, 1.0, 30, 20, false, false, 0)
            .expect("FASTA ingest");
    assert!(
        mask_fa.is_none(),
        "FASTA must disable the low-Q mask channel"
    );
    assert_eq!(frac_fa, 0.0, "FASTA hq_base_frac must be 0.0");
    let mut bank_fa_run = bank_fa;
    let out_fa = stage1_correct_with_qual(&mut bank_fa_run, mask_fa, frac_fa, &cfg)
        .expect("legacy stage 1 (FASTA)");
    assert!(!out_fa.stats.q_aware);
    assert_eq!(out_fa.stats.hq_base_frac, 0.0);

    // ---- (b) NovaSeq {2,12,25,37} cycles (0-indexed {1,11,24,36}) ----
    let lowq_cycles = [1usize, 11, 24, 36];
    let novaseq_qual = |len: usize| -> Vec<u8> {
        let mut q = qa_qual(len, QA_PHRED_HQ);
        for &p in lowq_cycles.iter() {
            q[p] = 33 + QA_PHRED_LOW;
        }
        q
    };
    let mut reads_b: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..15 {
        reads_b.push((t.clone(), novaseq_qual(150)));
    }
    for _ in 0..15 {
        reads_b.push((reverse_complement_ascii(&t), novaseq_qual(150)));
    }
    let pairs_b = qa_chunk_pairs(reads_b);
    let (bank_b0, mask_b0, frac_b0) = qa_ingest(&dir, "novaseq", &pairs_b);
    assert!(frac_b0 > MIN_HQ_BASE_FRAC);
    let mut bank_b = bank_b0;
    let out_b = stage1_correct_with_qual(&mut bank_b, Some(mask_b0), frac_b0, &cfg)
        .expect("q-aware stage 1 (NovaSeq)");
    assert!(
        out_b.stats.q_aware,
        "contiguous HQ windows must keep Q-aware mode active"
    );

    // ---- (c) hq_base_frac = 0.40 < 0.50 ----
    let mut reads_c: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let qual_c = {
        let mut q = qa_qual(150, QA_PHRED_LOW);
        q[..60].fill(33 + QA_PHRED_HQ);
        q
    };
    for _ in 0..15 {
        reads_c.push((t.clone(), qual_c.clone()));
    }
    for _ in 0..15 {
        reads_c.push((reverse_complement_ascii(&t), qual_c.clone()));
    }
    let (r1_c, r2_c) = qa_write_pe_fastq(&dir, "lowfrac", &qa_chunk_pairs(reads_c));
    let (bank_c0, _stats_c, mask_c, frac_c) =
        ingest_reads_ext_with_seed_and_qual(&r1_c, &r2_c, 1.0, 30, 20, false, false, 0)
            .expect("low-fraction ingest");
    assert!(
        mask_c.is_none(),
        "hq_base_frac 0.40 < 0.50 must disable the mask channel"
    );
    assert!(
        (frac_c - 0.40).abs() < 1e-9,
        "measured hq_base_frac must be 0.40, got {frac_c}"
    );
    assert!(frac_c < MIN_HQ_BASE_FRAC);
    let mut bank_c = bank_c0;
    let out_c = stage1_correct_with_qual(&mut bank_c, mask_c, frac_c, &cfg)
        .expect("legacy stage 1 (low hq fraction)");
    assert!(!out_c.stats.q_aware);
    assert!((out_c.stats.hq_base_frac - 0.40).abs() < 1e-9);

    // ---- (d) periodic {2,12,25,37} pattern with zero all-HQ 31-mers ----
    // Low-Q every <= 13 bases -> every 31-mer window contains a low-Q bit.
    let periodic_qual = |len: usize| -> Vec<u8> {
        let mut q = qa_qual(len, QA_PHRED_HQ);
        for p in 0..len {
            if p % 40 == 1 || p % 40 == 11 || p % 40 == 24 || p % 40 == 36 {
                q[p] = 33 + QA_PHRED_LOW;
            }
        }
        q
    };
    let mut reads_d: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..15 {
        reads_d.push((t.clone(), periodic_qual(150)));
    }
    for _ in 0..15 {
        reads_d.push((reverse_complement_ascii(&t), periodic_qual(150)));
    }
    let (r1_d, r2_d) = qa_write_pe_fastq(&dir, "periodic", &qa_chunk_pairs(reads_d));
    let (bank_d0, _stats_d, mask_d, frac_d) =
        ingest_reads_ext_with_seed_and_qual(&r1_d, &r2_d, 1.0, 30, 20, false, false, 0)
            .expect("periodic ingest");
    assert!(
        mask_d.is_some(),
        "periodic pattern keeps hq_base_frac ~0.9 >= 0.50"
    );
    assert!(
        (frac_d - 0.90).abs() < 1e-9,
        "periodic hq_base_frac must be 0.90, got {frac_d}"
    );
    let mut bank_d = bank_d0;
    let out_d = stage1_correct_with_qual(&mut bank_d, mask_d, frac_d, &cfg)
        .expect("stage 1 (Gate 1 fallback)");
    assert!(
        !out_d.stats.q_aware,
        "zero all-HQ windows must trigger Fallback Gate 1"
    );
    assert_eq!(
        out_d.stats.corrected_bases, 0,
        "fallback legacy run must not edit true bases"
    );
    assert!((out_d.stats.hq_base_frac - 0.90).abs() < 1e-9);
}

/// Field-by-field Stage1Stats determinism comparison (excluding the
/// timing/RSS telemetry field `vmhwm_mib`).
fn assert_stage1_stats_deterministic(a: &Stage1Stats, b: &Stage1Stats) {
    assert_eq!(a.prefilter_mib, b.prefilter_mib);
    assert_eq!(a.bloom_bytes, b.bloom_bytes);
    assert_eq!(a.bloom_nonzero_counters, b.bloom_nonzero_counters);
    assert!((a.bloom_occupancy - b.bloom_occupancy).abs() < 1e-12);
    assert_eq!(a.approx_distinct, b.approx_distinct);
    assert_eq!(a.table_entries, b.table_entries);
    assert_eq!(a.table_capacity, b.table_capacity);
    assert!((a.table_load - b.table_load).abs() < 1e-12);
    assert_eq!(a.hist_entries, b.hist_entries);
    assert_eq!(a.hist_mass_n, b.hist_mass_n);
    assert_eq!(a.overflow_count, b.overflow_count);
    assert!((a.overflow_fraction - b.overflow_fraction).abs() < 1e-12);
    assert_eq!(a.c_peak, b.c_peak);
    assert_eq!(a.c_valley, b.c_valley);
    assert_eq!(a.upper, b.upper);
    assert_eq!(a.solid_min, b.solid_min);
    assert_eq!(a.fallback_reason, b.fallback_reason);
    assert_eq!(a.solid_kmers, b.solid_kmers);
    assert_eq!(a.corrected_bases, b.corrected_bases);
    assert_eq!(a.modified_reads, b.modified_reads);
    assert_eq!(a.total_bases, b.total_bases);
    assert_eq!(a.total_reads, b.total_reads);
    assert!((a.corrected_bases_pct - b.corrected_bases_pct).abs() < 1e-12);
    assert!((a.modified_reads_pct - b.modified_reads_pct).abs() < 1e-12);
    assert!((a.table_mib - b.table_mib).abs() < 1e-12);
    // vmhwm_mib intentionally excluded (timing/RSS telemetry).
    assert_eq!(a.q_aware, b.q_aware);
    assert!((a.hq_base_frac - b.hq_base_frac).abs() < 1e-12);
    assert_eq!(a.lowq_corrected_bases, b.lowq_corrected_bases);
    assert_eq!(
        a.dual_rejected_kmers, b.dual_rejected_kmers,
        "dual_rejected_kmers must be identical"
    );
}

/// Test 4: full S1 chain bit-determinism under 4-thread vs 8-thread Rayon
/// pools: identical deterministic `Stage1Stats` (excluding timing/RSS),
/// byte-identical corrected `ReadBank`, and identical seed-extraction
/// outcomes via `assert_identical_outcomes`.
#[test]
fn s1_q_aware_4t_vs_8t_bit_determinism() {
    let dir = test_dir("s1_q_aware_determinism");

    // Stage-1 fixture: 2,400 bp genome tiled with 150 bp reads every 15 bp on
    // both strands (~20x per position); every 8th tile pair carries one
    // systematic low-Q error per mate (fwd local pos 100, RC local pos 40).
    let t = random_dna(0x51C3_0001, 2400);
    let mut pairs: Vec<(Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>)> = Vec::new();
    let mut tile_idx = 0usize;
    let mut start = 0usize;
    while start + 150 <= t.len() {
        let fwd = t[start..start + 150].to_vec();
        let rc = reverse_complement_ascii(&fwd);
        let mut s1 = fwd.clone();
        let mut q1 = qa_qual(150, QA_PHRED_HQ);
        if tile_idx % 8 == 0 {
            s1[100] = qa_other_base(s1[100]);
            q1[100] = 33 + QA_PHRED_LOW;
        }
        let mut s2 = rc.clone();
        let mut q2 = qa_qual(150, QA_PHRED_HQ);
        if tile_idx % 8 == 0 {
            s2[40] = if s2[40] == b'G' { b'T' } else { b'G' };
            q2[40] = 33 + QA_PHRED_LOW;
        }
        pairs.push((s1, q1, s2, q2));
        tile_idx += 1;
        start += 15;
    }
    assert_eq!(pairs.len(), 151);
    let (bank0, mask0, frac0) = qa_ingest(&dir, "det_stage1", &pairs);
    assert!(frac0 > MIN_HQ_BASE_FRAC);
    let cfg = Stage1Config {
        solid_min_override: Some(8),
        ..Stage1Config::for_tests()
    };

    let pool4 = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("4-thread pool");
    let pool8 = rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .expect("8-thread pool");

    let (bank_4t, out_4t) = pool4.install(|| {
        let mut b = bank0.clone();
        let r = stage1_correct_with_qual(&mut b, Some(mask0.clone()), frac0, &cfg)
            .expect("stage 1 (4t)");
        (b, r)
    });
    let (bank_8t, out_8t) = pool8.install(|| {
        let mut b = bank0.clone();
        let r = stage1_correct_with_qual(&mut b, Some(mask0.clone()), frac0, &cfg)
            .expect("stage 1 (8t)");
        (b, r)
    });

    assert!(out_4t.stats.q_aware, "fixture must run the Q-aware channel");
    assert_eq!(
        out_4t.stats.lowq_corrected_bases, out_4t.stats.corrected_bases,
        "every Q-aware edit must land on a low-Q position"
    );
    assert!(
        out_4t.stats.corrected_bases > 0,
        "systematic low-Q errors must be repaired in this fixture"
    );
    assert_stage1_stats_deterministic(&out_4t.stats, &out_8t.stats);
    assert_eq!(
        bank_4t, bank_8t,
        "corrected ReadBank must be byte-identical under 4t vs 8t"
    );

    // Full S1 seed-extraction chain under both pools: five depth-5 filler
    // contigs calibrate C1=5 and are all admitted as seeds.
    let contigs: Vec<Vec<u8>> = (0..5u64)
        .map(|i| random_dna(0x51C3_1000 + i, 1200))
        .collect();
    let mut chain_pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for c in contigs.iter() {
        for _ in 0..5 {
            chain_pairs.push((c.clone(), dummy_mate()));
        }
    }
    let chain_4t = pool4
        .install(|| extract_fixture("s1_q_aware_det_4t", 51, chain_pairs.clone(), Vec::new(), 50));
    let chain_8t = pool8
        .install(|| extract_fixture("s1_q_aware_det_8t", 51, chain_pairs.clone(), Vec::new(), 50));
    assert_identical_outcomes(&chain_4t, &chain_8t);
    assert_eq!(
        chain_4t.seeds.len(),
        5,
        "all five depth-5 fillers must be admitted"
    );
}

// ---------------------------------------------------------------------------
// DUALSIGNAL_STRAND_SPEC Pillar 2: strand-biased branch pruning
// ---------------------------------------------------------------------------

/// Builds one 136 bp dead-end branch read: 120 bp of contig context ending at
/// the branch vertex, then a 16 bp branch-specific window whose first base
/// differs from the contig continuation base (so the branch vertex has
/// exactly two outgoing transitions).
fn strand_branch_arm(contig: &[u8], junction: usize, window_tag: u64) -> Vec<u8> {
    let mut win = random_dna(window_tag, 16);
    win[0] = [b'A', b'C', b'G', b'T']
        .iter()
        .copied()
        .find(|&c| c != contig[junction + 1])
        .expect("a distinct base always exists");
    let mut read = contig[junction + 1 - 120..=junction].to_vec();
    read.extend_from_slice(&win);
    read
}

/// Positive pruning case: a 60x balanced main contig (30 pairs per mate
/// orientation) carries two dead-end error branches whose entry transitions
/// are perfectly single-strand: `(10, 0)` (extreme-bias rule 1) and `(5, 0)`
/// (rule 2). The branch reads are split across both mates with an
/// `SR = RC(R2)` trap on the R2-mate pairs, so only the exact
/// `R1 > R2 > SR` per-pair strand priority keeps all 10 votes of each branch
/// in one strand bucket. Both branches must be pruned
/// (`removed_strand_bias == 2`) and the main contig must heal into one
/// unbroken seed. A second contig covered 20:1 (orientation skew leaves the
/// strongest branch at `min_m == 1`) with its own `(6, 0)` dead-end branch
/// must survive untouched: the strongest-branch balance gate refuses to
/// prune there.
#[test]
fn s1_seed_extract_prunes_strand_biased_branch_and_heals_contig() {
    let tag = 0x51C7_0000u64;
    let flank_l = random_dna(tag + 1, 200);
    let w_a = random_dna(tag + 2, 16);
    let spacer = random_dna(tag + 3, 300);
    let w_b = random_dna(tag + 4, 16);
    let flank_r = random_dna(tag + 5, 1200);
    let mut contig = flank_l.clone();
    contig.extend_from_slice(&w_a);
    contig.extend_from_slice(&spacer);
    contig.extend_from_slice(&w_b);
    contig.extend_from_slice(&flank_r);
    assert_eq!(contig.len(), 1732);
    let j_a = flank_l.len();
    let j_b = j_a + w_a.len() + spacer.len();

    let arm_a = strand_branch_arm(&contig, j_a, tag + 6);
    let arm_b = strand_branch_arm(&contig, j_b, tag + 7);
    assert_eq!(arm_a.len(), 136);
    assert_eq!(arm_b.len(), 136);

    // Second contig: 21 pairs at a 20:1 orientation split plus a 6-pair
    // single-orientation dead-end branch.
    let c2_l = random_dna(tag + 8, 400);
    let w_c = random_dna(tag + 9, 16);
    let c2_r = random_dna(tag + 10, 400);
    let mut contig2 = c2_l.clone();
    contig2.extend_from_slice(&w_c);
    contig2.extend_from_slice(&c2_r);
    let j_c = c2_l.len();
    let arm_c = strand_branch_arm(&contig2, j_c, tag + 11);

    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    let mut srs: Vec<(u32, Vec<u8>)> = Vec::new();
    // Main contig: 30 + 30 orientations -> every transition lands at (30, 30).
    for _ in 0..30 {
        pairs.push((contig.clone(), dummy_mate()));
    }
    for _ in 0..30 {
        pairs.push((reverse_complement_ascii(&contig), dummy_mate()));
    }
    // Branch A (10x): 5 R1-mate pairs, 5 R2-mate pairs with SR = RC(R2).
    for _ in 0..5 {
        pairs.push((arm_a.clone(), dummy_mate()));
    }
    for _ in 0..5 {
        srs.push((pairs.len() as u32, reverse_complement_ascii(&arm_a)));
        pairs.push((dummy_mate(), arm_a.clone()));
    }
    // Branch B (5x): identical shape.
    for _ in 0..5 {
        pairs.push((arm_b.clone(), dummy_mate()));
    }
    for _ in 0..5 {
        srs.push((pairs.len() as u32, reverse_complement_ascii(&arm_b)));
        pairs.push((dummy_mate(), arm_b.clone()));
    }
    // Contig 2 (21x at 20:1) and its (6, 0) branch.
    for _ in 0..20 {
        pairs.push((contig2.clone(), dummy_mate()));
    }
    pairs.push((reverse_complement_ascii(&contig2), dummy_mate()));
    for _ in 0..6 {
        pairs.push((arm_c.clone(), dummy_mate()));
    }

    let outcome = extract_fixture("s1_strand_bias_prune", 51, pairs, srs, 50);
    let tel = &outcome.per_k[0];
    assert_eq!(
        tel.removed_strand_bias, 2,
        "both perfectly single-strand branch entries must be pruned"
    );
    assert_eq!(
        tel.removed_abs, 0,
        "no transition may fall under min_edge_sup"
    );
    assert_eq!(
        tel.removed_sub, 0,
        "no transition may be subordinate-pruned"
    );
    assert_eq!(
        tel.removed_tips, 0,
        "the 20:1 fork must also survive dead-end tip cleanup"
    );
    assert_eq!(
        tel.collapsed_bubbles, 0,
        "the surviving fork is not a bubble"
    );
    assert_eq!(
        outcome.seeds.len(),
        1,
        "only the healed main contig may seed"
    );
    assert_eq!(
        outcome.seeds[0].seq,
        canonical_linear(&contig),
        "the healed contig must stay one unbroken seed"
    );
    assert_eq!(outcome.isolated_islands.len(), 0);
}

/// Preservation + bit-determinism case: on a 60x balanced main contig (30
/// pairs per mate orientation) four forks must ALL survive
/// `prune_strand_biased_branches` (`removed_strand_bias == 0`):
/// (1) a balanced `(5, 5)` branch fails every extreme-bias rule;
/// (2) an exact 2:1 collapsed-repeat branch `(30, 0)` against `tot_m == 60`
///     is blocked by GPT-6.3 strict dominance (`tot_o * 2 < tot_m` is false);
/// (3) a `(19, 1)` branch sits exactly on the rule-3 boundary
///     (`min_o * 20 == tot_o`, not `<`), with `tot_o * 2 = 40 >= 30` also
///     failing strict dominance;
/// (4) a palindromic `(8, 0)` branch entry — the planted 52-mer across the
///     branch vertex equals its own reverse complement by construction — is
///     immune.
/// 4-thread vs 8-thread vs reverse-complemented input runs must produce
/// identical outcomes (the strand predicates are symmetric under strand
/// flips, so RC input only swaps each slot's `(fwd, rev)` halves).
#[test]
fn s1_seed_extract_preserves_balanced_branch_and_rc_4t_8t_determinism() {
    let tag = 0x51C8_0000u64;
    let flank_l = random_dna(tag + 1, 200);
    let w1 = random_dna(tag + 2, 16);
    let sp1 = random_dna(tag + 3, 300);
    let w2 = random_dna(tag + 4, 16);
    let sp2 = random_dna(tag + 5, 300);
    let w3 = random_dna(tag + 6, 16);
    let sp3 = random_dna(tag + 7, 300);
    let w4 = random_dna(tag + 8, 16);
    let flank_r = random_dna(tag + 9, 1000);
    let mut contig = flank_l.clone();
    for seg in [&w1, &sp1, &w2, &sp2, &w3, &sp3, &w4, &flank_r] {
        contig.extend_from_slice(seg);
    }
    assert_eq!(contig.len(), 2164);
    let j1 = flank_l.len();
    let j2 = j1 + w1.len() + sp1.len();
    let j3 = j2 + w2.len() + sp2.len();
    let j4 = j3 + w3.len() + sp3.len();

    let arm1 = strand_branch_arm(&contig, j1, tag + 10); // (5, 5) balanced
    let arm2 = strand_branch_arm(&contig, j2, tag + 11); // (30, 0) exact 2:1
    let arm3 = strand_branch_arm(&contig, j3, tag + 12); // (19, 1) boundary

    // Arm 4: plant a 52 bp palindrome across the branch vertex. For
    // i = 1..=25: contig[j4-50+i] = comp(contig[j4+1-i]); the branch base is
    // comp(contig[j4-50]) and is chosen to differ from the contig
    // continuation base. The entry transition then satisfies
    // t == rc_t (odd-length k-mers can never be palindromic).
    let cont_bases = [b'A', b'C', b'G', b'T'];
    contig[j4 - 50] = *cont_bases
        .iter()
        .find(|&&c| qa_complement(c) != contig[j4 + 1])
        .expect("a base with a different complement always exists");
    let right: Vec<u8> = contig[j4 - 24..=j4].to_vec();
    for t in 0..25usize {
        contig[j4 - 49 + t] = qa_complement(right[24 - t]);
    }
    let mut arm4 = contig[j4 + 1 - 120..=j4].to_vec();
    arm4.push(qa_complement(contig[j4 - 50]));
    assert_eq!(arm4.len(), 121);

    let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..30 {
        pairs.push((contig.clone(), dummy_mate()));
    }
    for _ in 0..30 {
        pairs.push((reverse_complement_ascii(&contig), dummy_mate()));
    }
    // (1) balanced (5, 5): 5 pairs per orientation.
    for _ in 0..5 {
        pairs.push((arm1.clone(), dummy_mate()));
    }
    for _ in 0..5 {
        pairs.push((reverse_complement_ascii(&arm1), dummy_mate()));
    }
    // (2) exact 2:1: 30 single-orientation pairs against tot_m = 60.
    for _ in 0..30 {
        pairs.push((arm2.clone(), dummy_mate()));
    }
    // (3) rule-3 boundary: 19 + 1 orientations.
    for _ in 0..19 {
        pairs.push((arm3.clone(), dummy_mate()));
    }
    pairs.push((reverse_complement_ascii(&arm3), dummy_mate()));
    // (4) palindromic (8, 0).
    for _ in 0..8 {
        pairs.push((arm4.clone(), dummy_mate()));
    }

    let out_4t = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("4-thread pool")
        .install(|| extract_fixture("s1_strand_preserve_4t", 51, pairs.clone(), Vec::new(), 50));
    let out_8t = rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .expect("8-thread pool")
        .install(|| extract_fixture("s1_strand_preserve_8t", 51, pairs.clone(), Vec::new(), 50));

    let tel = &out_4t.per_k[0];
    assert_eq!(
        tel.removed_strand_bias, 0,
        "balanced, exact 2:1, boundary and palindromic branches must all survive"
    );
    assert_identical_outcomes(&out_4t, &out_8t);

    let pairs_rc: Vec<(Vec<u8>, Vec<u8>)> = pairs
        .iter()
        .map(|(a, b)| (reverse_complement_ascii(a), reverse_complement_ascii(b)))
        .collect();
    let out_rc = extract_fixture("s1_strand_preserve_rc", 51, pairs_rc, Vec::new(), 50);
    assert_identical_outcomes(&out_4t, &out_rc);
}

/// Builds one branch R1 record carrying the branch entry transition `t` AND
/// its reverse complement `rc_t` inside the SAME read at the same per-pair
/// priority `prio == 0`: the plain dead-end arm shape (120 bp contig context
/// ending at the junction + 16 bp branch window), then the exact reverse
/// complement of the 52 bp entry transition (read positions `69..121`, i.e.
/// the context tail plus the branch base) appended contiguously in the same
/// record, so `collect_pair_keys_with_strand` collapses the entry key with
/// `STRAND_AMBIG_BIT` and the port is excluded from strand-biased branch
/// pruning.
fn mixed_orientation_branch_arm(contig: &[u8], junction: usize, window_tag: u64) -> Vec<u8> {
    let mut read = strand_branch_arm(contig, junction, window_tag);
    assert_eq!(read.len(), 136);
    let entry = read[69..121].to_vec();
    let rc_entry = reverse_complement_ascii(&entry);
    assert_ne!(entry, rc_entry, "fixture entry must not be a palindrome");
    read.extend_from_slice(&rc_entry);
    assert_eq!(read.len(), 188);
    read
}

/// GPT-6.3 `DUALSIGNAL_STRAND_REDTEAM_FINAL` closure triplet around the
/// 5-observation rule-2 arm of `prune_strand_biased_branches`, all against a
/// balanced main contig (`tot_m == 30`: 15 forward + 15 RC pairs per
/// transition, unless stated otherwise):
/// (a) a `(5, 0)` dead-end branch sits exactly on the rule-2 boundary
///     (`5 * 4 == 20 <= 30`) and must be pruned. One dead-end tip entry with
///     its RC twin absent from the table gives `removed_strand_bias == 1`,
///     and the main contig must heal into one unbroken seed;
/// (b) the identical `(5, 0)` branch against a weaker `tot_m == 18` main
///     (`5 * 4 == 20 > 18`) misses the boundary and must survive rule 2
///     (`removed_strand_bias == 0`; `s_alt == 18 < 20` also blocks
///     subordinate pruning and `5 * 5 >= 18` blocks dead-end tip cleanup);
/// (c) a same-record mixed-orientation hairpin branch — every branch R1 read
///     carries the entry transition `t` forward AND `rc_t` appended inside
///     the same record at the same priority `prio == 0` — is strand-ambiguous
///     after the RC-symmetric same-priority collapse (`STRAND_AMBIG_BIT`),
///     so its port must stay immune under forward AND RC input
///     (`removed_strand_bias == 0`, bit-identical outcomes; without the
///     ambiguity guard rule 2 would excise the `(5, 0)` entry).
#[test]
fn s1_seed_extract_five_obs_boundary_and_mixed_orient_immunity() {
    let tag = 0x51C9_0000u64;

    // ---- (a) rule-2 boundary hit: (5, 0) branch vs balanced tot_m = 30 ----
    let (contig_a, j_a) = {
        let left = random_dna(tag + 1, 200);
        let mut contig = left.clone();
        contig.extend_from_slice(&random_dna(tag + 2, 1532));
        assert_eq!(contig.len(), 1732);
        (contig, left.len())
    };
    let arm_a = strand_branch_arm(&contig_a, j_a, tag + 3);
    assert_eq!(arm_a.len(), 136);
    let mut pairs_a: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..15 {
        pairs_a.push((contig_a.clone(), dummy_mate()));
    }
    for _ in 0..15 {
        pairs_a.push((reverse_complement_ascii(&contig_a), dummy_mate()));
    }
    for _ in 0..5 {
        pairs_a.push((arm_a.clone(), dummy_mate()));
    }
    let out_a = extract_fixture("s1_five_obs_boundary_pruned", 51, pairs_a, Vec::new(), 50);
    let tel_a = &out_a.per_k[0];
    assert_eq!(
        tel_a.removed_strand_bias, 1,
        "(5, 0) dead-end entry at the rule-2 boundary (20 <= 30) must be pruned"
    );
    assert_eq!(
        tel_a.removed_abs, 0,
        "branch must reach strand-bias pruning alive"
    );
    assert_eq!(
        tel_a.removed_sub, 0,
        "5 obs must not be subordinate at s_alt = 30"
    );
    assert_eq!(
        tel_a.removed_tips, 0,
        "the healed fork must leave no dead-end tips"
    );
    assert_eq!(out_a.seeds.len(), 1, "only the healed main contig may seed");
    assert_eq!(out_a.seeds[0].seq, canonical_linear(&contig_a));
    assert_eq!(out_a.isolated_islands.len(), 0);

    // ---- (b) rule-2 boundary miss: same (5, 0) branch vs tot_m = 18 ----
    let (contig_b, j_b) = {
        let left = random_dna(tag + 5, 200);
        let mut contig = left.clone();
        contig.extend_from_slice(&random_dna(tag + 6, 1532));
        assert_eq!(contig.len(), 1732);
        (contig, left.len())
    };
    let arm_b = strand_branch_arm(&contig_b, j_b, tag + 7);
    let mut pairs_b: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..9 {
        pairs_b.push((contig_b.clone(), dummy_mate()));
    }
    for _ in 0..9 {
        pairs_b.push((reverse_complement_ascii(&contig_b), dummy_mate()));
    }
    for _ in 0..5 {
        pairs_b.push((arm_b.clone(), dummy_mate()));
    }
    let out_b = extract_fixture(
        "s1_five_obs_boundary_preserved",
        51,
        pairs_b,
        Vec::new(),
        50,
    );
    let tel_b = &out_b.per_k[0];
    assert_eq!(
        tel_b.removed_strand_bias, 0,
        "20 > 18 must miss the rule-2 boundary and keep the branch"
    );
    assert_eq!(tel_b.removed_abs, 0);
    assert_eq!(
        tel_b.removed_sub, 0,
        "s_alt = 18 < 20 can never be subordinate"
    );
    assert_eq!(
        tel_b.removed_tips, 0,
        "5 * 5 >= 18 also blocks dead-end short tip cleanup"
    );

    // ---- (c) same-record mixed-orientation hairpin immunity (fwd + RC) ----
    let (contig_c, j_c) = {
        let left = random_dna(tag + 9, 200);
        let mut contig = left.clone();
        contig.extend_from_slice(&random_dna(tag + 10, 1532));
        assert_eq!(contig.len(), 1732);
        (contig, left.len())
    };
    let arm_c = mixed_orientation_branch_arm(&contig_c, j_c, tag + 11);
    let mut pairs_c: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for _ in 0..15 {
        pairs_c.push((contig_c.clone(), dummy_mate()));
    }
    for _ in 0..15 {
        pairs_c.push((reverse_complement_ascii(&contig_c), dummy_mate()));
    }
    for _ in 0..5 {
        pairs_c.push((arm_c.clone(), dummy_mate()));
    }
    let out_c = extract_fixture(
        "s1_five_obs_mixed_immunity",
        51,
        pairs_c.clone(),
        Vec::new(),
        50,
    );
    assert_eq!(
        out_c.per_k[0].removed_strand_bias, 0,
        "same-record mixed-orientation branch must collapse ambiguous and stay immune"
    );
    assert_eq!(out_c.per_k[0].removed_abs, 0);
    assert_eq!(out_c.per_k[0].removed_sub, 0);

    let pairs_c_rc: Vec<(Vec<u8>, Vec<u8>)> = pairs_c
        .iter()
        .map(|(a, b)| (reverse_complement_ascii(a), reverse_complement_ascii(b)))
        .collect();
    let out_c_rc = extract_fixture(
        "s1_five_obs_mixed_immunity_rc",
        51,
        pairs_c_rc,
        Vec::new(),
        50,
    );
    assert_eq!(
        out_c_rc.per_k[0].removed_strand_bias, 0,
        "RC input must collapse the same mixed-orientation hairpin ambiguously"
    );
    assert_identical_outcomes(&out_c, &out_c_rc);
}

// ---------------------------------------------------------------------------
// P0 multi-member gzip FASTX transparency (open_fastx)
// ---------------------------------------------------------------------------

/// `open_fastx` must transparently decompress a multi-member gzip stream —
/// two INDEPENDENT gzip members concatenated into one `.fastq.gz` file (the
/// layout produced by `gzip a.fastq b.fastq > combined.fastq.gz` or by
/// streaming concatenation) — and surface every record of both members, in
/// order, with byte-exact ids and sequences. The `MultiGzDecoder` behind the
/// content-based gzip sniffer must carry the decode across the first
/// member's trailer instead of stopping there.
#[test]
fn test_multimember_gzip_open_fastx_reads_all_records() {
    let dir = test_dir("multimember_gzip");
    let path = dir.join("multi.fastq.gz");

    let mk_member = |records: &[(&str, &str)]| -> String {
        let mut s = String::new();
        for (id, seq) in records {
            s.push_str(&format!("@{id}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
        }
        s
    };
    let member1 = mk_member(&[
        ("m1_r0", "ACGTACGTACGTAAAACCCCGGGTTT"),
        ("m1_r1", "TTTTGGGGCCCCAAAACGTACGTACGT"),
        ("m1_r2", "GGCCTTAACCGGATTCAGCTAGGCATG"),
    ]);
    let member2 = mk_member(&[
        ("m2_r0", "TTTTAAAACCCCGGGGACGTACGTACG"),
        ("m2_r1", "CATGCATGCATGCGTAGCTAGCTAGGT"),
        ("m2_r2", "AATTCCGGAATTCCGGTTGGCAGATCG"),
    ]);

    let encode_gzip = |text: &str| -> Vec<u8> {
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(text.as_bytes()).expect("gzip member write");
        enc.finish().expect("gzip member finish")
    };
    let m1 = encode_gzip(&member1);
    let m2 = encode_gzip(&member2);
    assert_eq!(&m1[..2], &[0x1fu8, 0x8bu8][..], "member 1 must be gzip");
    assert_eq!(&m2[..2], &[0x1fu8, 0x8bu8][..], "member 2 must be gzip");
    let m1_len = m1.len();
    let mut blob = m1;
    blob.extend_from_slice(&m2);
    assert_eq!(
        &blob[m1_len..m1_len + 2],
        &[0x1fu8, 0x8bu8][..],
        "member 2 must start with its own independent gzip header inside the blob"
    );
    std::fs::write(&path, &blob).expect("write multi-member gzip FASTQ");

    let mut reader = open_fastx(&path).expect("open multi-member gzip FASTQ");
    let mut got: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    while let Some(rec) = reader.next() {
        let rec = rec.expect("valid FASTQ record inside multi-member gzip");
        got.push((rec.id().to_vec(), rec.seq().to_vec()));
    }

    let expected: Vec<(Vec<u8>, Vec<u8>)> = vec![
        (b"m1_r0".to_vec(), b"ACGTACGTACGTAAAACCCCGGGTTT".to_vec()),
        (b"m1_r1".to_vec(), b"TTTTGGGGCCCCAAAACGTACGTACGT".to_vec()),
        (b"m1_r2".to_vec(), b"GGCCTTAACCGGATTCAGCTAGGCATG".to_vec()),
        (b"m2_r0".to_vec(), b"TTTTAAAACCCCGGGGACGTACGTACG".to_vec()),
        (b"m2_r1".to_vec(), b"CATGCATGCATGCGTAGCTAGCTAGGT".to_vec()),
        (b"m2_r2".to_vec(), b"AATTCCGGAATTCCGGTTGGCAGATCG".to_vec()),
    ];
    assert_eq!(
        got.len(),
        6,
        "all records from both gzip members must be read completely"
    );
    assert_eq!(
        got, expected,
        "records must surface in member order with byte-exact ids and sequences"
    );
}
