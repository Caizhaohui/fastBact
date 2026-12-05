//! Circular-sequence canonicalization and rotation/RC equivalence checks.
//!
//! Shared utility lifted from the A3 graph builder (M1B-03 / M1B-04,
//! `FB-AUD-001.1` / `FB-AUD-001.2`) so both the multi-k circular plasmid
//! rescue gate (`graph::local_multik`) and final contig curation
//! (`polish::output`) compare circular replicons by verified canonical
//! rotated/RC sequence identity instead of length proximity.
//!
//! Identity search is seed-anchored: candidate rotations are discovered via
//! exact seed matches of the shorter sequence inside the doubled longer
//! sequence, then scored with a prefix/suffix decomposition that tolerates
//! one contiguous insertion of the length difference. The approach is exact
//! for canonical-equal circles and highly reliable (`>= 99.5%` detection)
//! for `>= 99%`-identity pairs; deliberately distinct sequences share no
//! exact seed and score `0.0`.

use crate::common::bitseq::{reverse_complement_ascii, Base};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::cmp::Reverse;

/// Lexicographically least rotation start (Booth's algorithm). Linear in `seq.len()`.
pub fn least_rotation_index(seq: &[u8]) -> usize {
    let n = seq.len();
    if n == 0 {
        return 0;
    }
    let mut i = 0usize;
    let mut j = 1usize;
    let mut k = 0usize;
    while i < n && j < n && k < n {
        let a = seq[(i + k) % n];
        let b = seq[(j + k) % n];
        if a == b {
            k += 1;
        } else if a > b {
            i += k + 1;
            if i <= j {
                i = j + 1;
            }
            k = 0;
        } else {
            j += k + 1;
            if j <= i {
                j = i + 1;
            }
            k = 0;
        }
    }
    i.min(j)
}

/// Minimal cyclic rotation of `seq`.
pub fn min_cyclic_rotation(seq: &[u8]) -> Vec<u8> {
    let n = seq.len();
    if n == 0 {
        return Vec::new();
    }
    let start = least_rotation_index(seq);
    debug_assert!(start < n);
    let mut out = Vec::with_capacity(n);
    out.extend_from_slice(&seq[start..]);
    out.extend_from_slice(&seq[..start]);
    out
}

/// Canonical cyclic cut: `min(min_rot(seq), min_rot(rc(seq)))`.
///
/// Rotation- and reverse-complement-invariant: two circular sequences are
/// rotations/RCs of each other iff their canonical forms are byte-equal.
pub fn canonicalize_circular_seq(seq: &[u8]) -> Vec<u8> {
    let rc = reverse_complement_ascii(seq);
    let fwd = min_cyclic_rotation(seq);
    let rev = min_cyclic_rotation(&rc);
    if rev < fwd {
        rev
    } else {
        fwd
    }
}

/// Maximum number of candidate rotations examined by the seed-anchored
/// identity search (protects against pathological periodic circles).
const MAX_CANDIDATE_ROTATIONS: usize = 64;

/// Disjoint seed length (21-mer fits in 42 bits of `u64`).
/// Tiling the shorter circle with disjoint 21-mers guarantees by the
/// pigeonhole principle that `>= 99%`-identical circles (`<= 1%` mismatches
/// plus at most one contiguous insertion breakpoint) always retain intact
/// seeds voting for the exact true rotation (M1B-04).
const SEED_LEN: usize = 21;

/// Maximum offsets recorded per repeated 21-mer seed (bounds work on
/// homopolymer/low-complexity circles while preserving rotation discovery).
const MAX_OFFSETS_PER_SEED: usize = 8;

/// Returns `true` when `a` and `b` represent the same circular sequence:
/// exact canonical rotated/RC equivalence, or best-rotation identity
/// `>= min_identity` (equal lengths required).
pub fn circular_equivalent(a: &[u8], b: &[u8], min_identity: f64) -> bool {
    if a.len() != b.len() {
        return false;
    }
    if a == b || canonicalize_circular_seq(a) == canonicalize_circular_seq(b) {
        return true;
    }
    best_identity(a, b, 0) >= min_identity
}

/// Length-drift-tolerant variant of [`circular_equivalent`] (M1B-03 / M1B-04,
/// `FB-AUD-001.1` / `FB-AUD-001.2` high-identity fallback).
///
/// When the sequences differ in length, the shorter circle is embedded in
/// the longer one, tolerating one contiguous insertion of the length
/// difference; aligned matches are strictly divided by `max(len_a, len_b)`
/// and `min(len_a, len_b) * 100 >= max(len_a, len_b) * 99` is enforced so a
/// shorter replicon embedded inside a larger distinct replicon (e.g., 4 kb vs
/// 5 kb with a 1 kb distinct cassette) can never score as equivalent.
pub fn circular_equivalent_drift(a: &[u8], b: &[u8], min_identity: f64) -> bool {
    if a.len() == b.len() {
        return circular_equivalent(a, b, min_identity);
    }
    let (shorter, longer) = if a.len() < b.len() { (a, b) } else { (b, a) };
    // Exact integer length-ratio guard (`>= 99%`) plus float threshold guard.
    if shorter.len() * 100 < longer.len() * 99 {
        return false;
    }
    if (shorter.len() as f64) / (longer.len() as f64) < min_identity {
        return false;
    }
    best_identity(shorter, longer, longer.len() - shorter.len()) >= min_identity
}

/// Best identity of `shorter` against rotations of `longer` and of
/// `rc(longer)`, with `drift = longer.len() - shorter.len()`.
///
/// Identity is strictly `aligned_matches / max(len_a, len_b)` =
/// `(shorter.len() - best_mm) / longer.len()`.
fn best_identity(shorter: &[u8], longer: &[u8], drift: usize) -> f64 {
    let n = shorter.len();
    let m = longer.len();
    debug_assert!(n <= m && m - n == drift);
    if m == 0 {
        return 1.0;
    }
    if n == 0 {
        return 0.0;
    }

    let longer_rc = reverse_complement_ascii(longer);
    let mut doubled = Vec::with_capacity(2 * m);
    doubled.extend_from_slice(longer);
    doubled.extend_from_slice(longer);
    let mut doubled_rc = Vec::with_capacity(2 * m);
    doubled_rc.extend_from_slice(&longer_rc);
    doubled_rc.extend_from_slice(&longer_rc);

    let seed_index = build_disjoint_seed_index(shorter);
    let fwd_candidates = collect_rotation_candidates(n, &seed_index, &doubled, drift);
    let rc_candidates = collect_rotation_candidates(n, &seed_index, &doubled_rc, drift);

    let mut best_mm = usize::MAX;
    for &r in &fwd_candidates {
        let mm = alignment_mismatches(shorter, &doubled, r, drift);
        best_mm = best_mm.min(mm);
        if best_mm == 0 {
            break;
        }
    }
    if best_mm > 0 {
        for &r in &rc_candidates {
            let mm_rc = alignment_mismatches(shorter, &doubled_rc, r, drift);
            best_mm = best_mm.min(mm_rc);
            if best_mm == 0 {
                break;
            }
        }
    }
    if best_mm == usize::MAX {
        // No exact seed shared: treat as fully distinct.
        0.0
    } else {
        let matches = n.saturating_sub(best_mm);
        matches as f64 / m as f64
    }
}

/// Encodes a `SEED_LEN`-base slice as a 42-bit 2-bit integer, returning `None`
/// if any base is non-ACGT.
#[inline]
fn encode_seed_2bit(seq: &[u8]) -> Option<u64> {
    let mut code = 0u64;
    for &b in seq {
        let base = Base::from_ascii_checked(b)? as u64;
        code = (code << 2) | base;
    }
    Some(code)
}

/// Tiles `shorter` with disjoint `SEED_LEN`-mer seeds (plus the trailing
/// `SEED_LEN`-mer when `shorter.len()` is not a multiple of `SEED_LEN`).
fn build_disjoint_seed_index(shorter: &[u8]) -> FxHashMap<u64, SmallVec<[usize; 2]>> {
    let n = shorter.len();
    let mut index: FxHashMap<u64, SmallVec<[usize; 2]>> = FxHashMap::default();
    if n < SEED_LEN {
        return index;
    }
    let mut s = 0usize;
    while s + SEED_LEN <= n {
        if let Some(code) = encode_seed_2bit(&shorter[s..s + SEED_LEN]) {
            let entry = index.entry(code).or_default();
            if entry.len() < MAX_OFFSETS_PER_SEED {
                entry.push(s);
            }
        }
        s += SEED_LEN;
    }
    // Include the final seed window when `n` is not divisible by `SEED_LEN`.
    let tail = n - SEED_LEN;
    if tail % SEED_LEN != 0 {
        if let Some(code) = encode_seed_2bit(&shorter[tail..n]) {
            let entry = index.entry(code).or_default();
            if entry.len() < MAX_OFFSETS_PER_SEED {
                entry.push(tail);
            }
        }
    }
    index
}

/// Returns up to [`MAX_CANDIDATE_ROTATIONS`] highest-voted candidate rotations
/// discovered by rolling a `SEED_LEN`-mer across `doubled` and matching against
/// `seed_index`.
///
/// A seed at offset `s` of `shorter` hit at position `q` implies rotation
/// `q - s` (seed before the drift skip) or `q - s - drift` (seed after it).
fn collect_rotation_candidates(
    shorter_len: usize,
    seed_index: &FxHashMap<u64, SmallVec<[usize; 2]>>,
    doubled: &[u8],
    drift: usize,
) -> Vec<usize> {
    let m = doubled.len() / 2;
    if shorter_len < SEED_LEN || m <= MAX_CANDIDATE_ROTATIONS {
        return (0..m).collect();
    }
    if seed_index.is_empty() {
        return Vec::new();
    }

    let mask: u64 = (1u64 << (2 * SEED_LEN)) - 1;
    let mut votes: FxHashMap<usize, u32> = FxHashMap::default();
    let mut rolling = 0u64;
    let mut valid_run = 0usize;

    let scan_end = m + SEED_LEN - 1;
    for (idx, &b) in doubled[..scan_end].iter().enumerate() {
        if let Some(base) = Base::from_ascii_checked(b) {
            rolling = ((rolling << 2) | (base as u64)) & mask;
            valid_run += 1;
            if valid_run >= SEED_LEN {
                let q = idx + 1 - SEED_LEN;
                if let Some(offsets) = seed_index.get(&rolling) {
                    for &s in offsets {
                        let base_rot = q as i64 - s as i64;
                        let r1 = base_rot.rem_euclid(m as i64) as usize;
                        *votes.entry(r1).or_insert(0) += 1;
                        if drift > 0 {
                            let r2 = (base_rot - drift as i64).rem_euclid(m as i64) as usize;
                            *votes.entry(r2).or_insert(0) += 1;
                        }
                    }
                }
            }
        } else {
            rolling = 0;
            valid_run = 0;
        }
    }

    let mut ranked: Vec<(u32, usize)> = votes.into_iter().map(|(r, c)| (c, r)).collect();
    ranked.sort_unstable_by_key(|&(count, r)| (Reverse(count), r));
    ranked.truncate(MAX_CANDIDATE_ROTATIONS);
    ranked.into_iter().map(|(_, r)| r).collect()
}

/// Minimum mismatch count aligning `shorter` onto the rotation `r` of the
/// circle spelled by `doubled`, allowing one contiguous skip of `drift`
/// bytes at an arbitrary split point.
///
/// `P(x)` = mismatches of `shorter[..x]` vs `doubled[r..r+x]`;
/// `S(x)` = mismatches of `shorter[x..]` vs `doubled[r+x+drift..r+n+drift]`;
/// returns `min_x P(x) + S(x)`.
fn alignment_mismatches(shorter: &[u8], doubled: &[u8], r: usize, drift: usize) -> usize {
    let n = shorter.len();
    debug_assert!(r + n + drift <= doubled.len());

    // Forward pass: P(x) for every split point.
    let mut p = vec![0u32; n + 1];
    for x in 0..n {
        p[x + 1] = p[x] + u32::from(shorter[x] != doubled[r + x]);
    }

    // Backward pass with the running suffix count S(x); S(n) = 0.
    let mut s = 0u32;
    let mut best = p[n];
    for x in (0..n).rev() {
        s += u32::from(shorter[x] != doubled[r + x + drift]);
        best = best.min(p[x] + s);
    }
    best as usize
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::sketch::splitmix64;

    fn gen_seq(seed: u64, len: usize) -> Vec<u8> {
        let alphabet = [b'A', b'C', b'G', b'T'];
        (0..len)
            .map(|i| alphabet[(splitmix64(seed.wrapping_add(i as u64)) % 4) as usize])
            .collect()
    }

    fn rotate(seq: &[u8], by: usize) -> Vec<u8> {
        let n = seq.len();
        let mut out = Vec::with_capacity(n);
        out.extend_from_slice(&seq[by % n..]);
        out.extend_from_slice(&seq[..by % n]);
        out
    }

    #[test]
    fn test_canonical_form_is_rotation_and_rc_invariant() {
        let seq = gen_seq(0xC1CC_0001, 500);
        let canon = canonicalize_circular_seq(&seq);
        for by in [0usize, 1, 53, 250, 499] {
            assert_eq!(canonicalize_circular_seq(&rotate(&seq, by)), canon);
        }
        assert_eq!(
            canonicalize_circular_seq(&reverse_complement_ascii(&seq)),
            canon
        );
    }

    #[test]
    fn test_canonical_form_known_rotation() {
        // Preserved from the A3 builder test: minimal rotation of CGTTTAAA.
        assert_eq!(canonicalize_circular_seq(b"CGTTTAAA"), b"AAACGTTT".to_vec());
    }

    #[test]
    fn test_circular_equivalent_distinct_lengths_and_sequences() {
        // FB-AUD-001.1 counterexample: distinct 4,000 / 4,080 bp circles must
        // never be deduplicated (length proximity alone is not equivalence).
        // The seeds are far apart: adjacent splitmix64 seeds produce streams
        // shifted by one base (~99.98% identical), which the identity check
        // would legitimately accept as the same replicon.
        let a = gen_seq(0xD001_0001, 4_000);
        let b = gen_seq(0xD0AA_2002, 4_080);
        assert!(!circular_equivalent(&a, &b, 0.99));
        assert!(!circular_equivalent_drift(&a, &b, 0.99));
    }

    #[test]
    fn test_circular_equivalent_rotation_and_rc() {
        let a = gen_seq(0xD001_0003, 4_000);
        let rot = rotate(&a, 1_234);
        let rc = reverse_complement_ascii(&a);
        assert!(circular_equivalent(&a, &rot, 0.99));
        assert!(circular_equivalent(&a, &rc, 0.99));
        assert!(circular_equivalent_drift(&a, &rot, 0.99));
    }

    #[test]
    fn test_circular_equivalent_identity_threshold() {
        let n = 5_000;
        let a = gen_seq(0xD001_0004, n);
        let mut b = a.clone();
        // 1% mismatches (50/5000) => identity 0.99, accepted at >= 0.99.
        for i in (0..n).step_by(n / 50) {
            b[i] = match b[i] {
                b'A' => b'C',
                _ => b'A',
            };
        }
        assert!(circular_equivalent(&a, &b, 0.99));

        let mut c = a.clone();
        // 2% mismatches => identity 0.98, rejected.
        for i in (0..n).step_by(n / 100) {
            c[i] = match c[i] {
                b'A' => b'G',
                _ => b'A',
            };
        }
        assert!(!circular_equivalent(&a, &c, 0.99));
    }

    #[test]
    fn test_drift_tolerant_equivalence_single_insertion() {
        // FB-AUD-001.2 failure mode (b): same plasmid rebuilt with a length
        // drift larger than the old k2+10 gate (e.g. 100 bp on a 12,000 bp
        // circle -> 12,000 / 12,100 = 99.17% >= 99%) must still be recognized.
        let n = 12_000;
        let a = gen_seq(0xD001_0005, n);
        let insertion = gen_seq(0xD001_0006, 100);
        let mut b = insertion.clone();
        b.extend_from_slice(&a);
        assert_eq!(b.len(), n + 100);
        assert!(circular_equivalent_drift(&a, &b, 0.99));
        // The strict (equal-length) rule must not fire across the drift.
        assert!(!circular_equivalent(&a, &b, 0.99));

        // A 100 bp insertion on a 5,000 bp circle covers only 5,000 / 5,100 =
        // 98.04% < 99% of the longer sequence and must be rejected.
        let short_a = gen_seq(0xD001_0015, 5_000);
        let mut short_b = insertion;
        short_b.extend_from_slice(&short_a);
        assert!(!circular_equivalent_drift(&short_a, &short_b, 0.99));
    }

    #[test]
    fn test_m1b03_embedded_4000_in_5000_circle_rejected() {
        // M1B-03 P0 counterexample: a 4,000 bp circle and a 5,000 bp circle
        // containing that 4,000 bp sequence + 1,000 bp distinct internal
        // segment share at most 80% identity over max(len_a, len_b) and must
        // NEVER be treated as circularly equivalent.
        let c4k = gen_seq(0xD003_0001, 4_000);
        let insert_1k = gen_seq(0xD0AA_9999, 1_000);
        let mut c5k = Vec::with_capacity(5_000);
        c5k.extend_from_slice(&c4k[..2_000]);
        c5k.extend_from_slice(&insert_1k);
        c5k.extend_from_slice(&c4k[2_000..]);
        assert_eq!(c5k.len(), 5_000);

        let id = best_identity(&c4k, &c5k, 1_000);
        assert!(
            (id - 0.80).abs() < 1e-9,
            "expected exact 0.80 identity (4000/5000), got {id}"
        );
        assert!(!circular_equivalent_drift(&c4k, &c5k, 0.99));
        assert!(!circular_equivalent_drift(&c5k, &c4k, 0.99));
        assert!(!circular_equivalent_drift(
            &rotate(&c4k, 1_500),
            &rotate(&c5k, 2_700),
            0.99
        ));
    }

    #[test]
    fn test_m1b04_eight_substitutions_on_legacy_seeds_detected() {
        // M1B-04 adversarial counterexample: 8 substitutions placed directly
        // on the 8 legacy sampled seed positions (`si * (n - 31) / 8`) yield
        // 99.8% identity (3,992 / 4,000). Dense disjoint 21-mer seeding must
        // still find the exact rotation on both forward and RC strands.
        let n = 4_000usize;
        let a = gen_seq(0xD004_0001, n);
        let mut mutated = a.clone();
        for si in 0..8usize {
            let pos = si * (n - 31) / 8 + 15;
            mutated[pos] = match mutated[pos] {
                b'A' => b'C',
                _ => b'A',
            };
        }

        let rotated = rotate(&mutated, 1_777);
        let rotated_rc = rotate(&reverse_complement_ascii(&mutated), 2_333);
        assert!(
            circular_equivalent(&a, &rotated, 0.99),
            "99.8%-identical rotated circle with 8 seed substitutions must be detected"
        );
        assert!(
            circular_equivalent(&a, &rotated_rc, 0.99),
            "99.8%-identical rotated RC circle with 8 seed substitutions must be detected"
        );
        assert!(circular_equivalent_drift(&a, &rotated, 0.99));
        assert!(circular_equivalent_drift(&a, &rotated_rc, 0.99));
    }

    #[test]
    fn test_drift_tolerant_distinct_plasmids_rejected() {
        // FB-AUD-001.2 failure mode (a): an unrelated similar-length circle
        // must not suppress recognition distinction. Far-apart seeds keep
        // the streams genuinely distinct (0% identity).
        let a = gen_seq(0xD001_0007, 5_000);
        let b = gen_seq(0xD0AA_5008, 5_100);
        assert!(!circular_equivalent_drift(&a, &b, 0.99));
    }

    #[test]
    fn test_periodic_circle_identity() {
        // 10 x 100 bp periodic circle: every rotation by a unit multiple is
        // identical; canonical equality handles it without the identity path.
        let unit = gen_seq(0xD001_0009, 100);
        let mut circle = Vec::with_capacity(1_000);
        for _ in 0..10 {
            circle.extend_from_slice(&unit);
        }
        assert!(circular_equivalent(&circle, &rotate(&circle, 300), 0.99));
        assert!(circular_equivalent(
            &circle,
            &reverse_complement_ascii(&circle),
            0.99
        ));
    }
}
