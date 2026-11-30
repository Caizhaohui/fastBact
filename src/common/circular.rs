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

use crate::common::bitseq::reverse_complement_ascii;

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

/// Number of seed positions sampled from the shorter sequence.
const NUM_SEEDS: usize = 8;

/// Nominal seed length; clamped for short circles.
const SEED_LEN: usize = 31;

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

/// Length-drift-tolerant variant of [`circular_equivalent`] (M1B-04,
/// `FB-AUD-001.2` high-identity fallback).
///
/// When the sequences differ in length, the shorter circle is embedded in
/// the longer one, tolerating one contiguous insertion of the length
/// difference; identity is measured over the shorter sequence.
pub fn circular_equivalent_drift(a: &[u8], b: &[u8], min_identity: f64) -> bool {
    if a.len() == b.len() {
        return circular_equivalent(a, b, min_identity);
    }
    let (shorter, longer) = if a.len() < b.len() { (a, b) } else { (b, a) };
    best_identity(shorter, longer, longer.len() - shorter.len()) >= min_identity
}

/// Best identity of `shorter` against rotations of `longer` and of
/// `rc(longer)`, with `drift = longer.len() - shorter.len()`.
fn best_identity(shorter: &[u8], longer: &[u8], drift: usize) -> f64 {
    let n = shorter.len();
    let m = longer.len();
    debug_assert!(n <= m && m - n == drift);
    if n == 0 {
        return 1.0;
    }

    let longer_rc = reverse_complement_ascii(longer);
    let mut doubled = Vec::with_capacity(2 * m);
    doubled.extend_from_slice(longer);
    doubled.extend_from_slice(longer);
    let mut doubled_rc = Vec::with_capacity(2 * m);
    doubled_rc.extend_from_slice(&longer_rc);
    doubled_rc.extend_from_slice(&longer_rc);

    let mut candidates = Vec::new();
    collect_rotation_candidates(shorter, &doubled, drift, &mut candidates);
    collect_rotation_candidates(shorter, &doubled_rc, drift, &mut candidates);
    candidates.sort_unstable();
    candidates.dedup();

    let mut best_mm = usize::MAX;
    for &r in &candidates {
        let mm = alignment_mismatches(shorter, &doubled, r, drift);
        best_mm = best_mm.min(mm);
        let mm_rc = alignment_mismatches(shorter, &doubled_rc, r, drift);
        best_mm = best_mm.min(mm_rc);
        if best_mm == 0 {
            break;
        }
    }
    if best_mm == usize::MAX {
        // No exact seed shared: treat as fully distinct.
        0.0
    } else {
        1.0 - (best_mm as f64 / n as f64)
    }
}

/// Appends candidate rotations discovered by matching seeds of `shorter`
/// inside `doubled` (the doubled target circle).
///
/// A seed at offset `s` of `shorter` hit at position `q` implies rotation
/// `q - s` (seed before the drift skip) or `q - s - drift` (seed after it).
fn collect_rotation_candidates(shorter: &[u8], doubled: &[u8], drift: usize, out: &mut Vec<usize>) {
    let n = shorter.len();
    let m = doubled.len() / 2;
    let seed_len = SEED_LEN.min(n / NUM_SEEDS).max(1);
    for si in 0..NUM_SEEDS {
        let s = si * (n - seed_len) / NUM_SEEDS;
        let seed = &shorter[s..s + seed_len];
        for q in 0..m {
            if &doubled[q..q + seed_len] == seed {
                let base = q as i64 - s as i64;
                let r1 = base.rem_euclid(m as i64) as usize;
                out.push(r1);
                if drift > 0 {
                    let r2 = (base - drift as i64).rem_euclid(m as i64) as usize;
                    out.push(r2);
                }
                if out.len() >= MAX_CANDIDATE_ROTATIONS {
                    return;
                }
            }
        }
    }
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
    use crate::common::bitseq::reverse_complement_ascii;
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
        // drift larger than the old k2+10 gate must still be recognized.
        let n = 5_000;
        let a = gen_seq(0xD001_0005, n);
        let insertion = gen_seq(0xD001_0006, 100);
        let mut b = insertion.clone();
        b.extend_from_slice(&a);
        assert_eq!(b.len(), n + 100);
        assert!(circular_equivalent_drift(&a, &b, 0.99));
        // The strict (equal-length) rule must not fire across the drift.
        assert!(!circular_equivalent(&a, &b, 0.99));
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
