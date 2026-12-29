//! Clean-room high-k conservative seed extraction (SKESA_V2_SPEC_V1_1 §2).
//!
//! This module is completely independent of the legacy graph/resolver code.
//! It consumes validated anonymous PE (`FBCBPE01`) and Super-Read
//! (`FBCBSR01`) spills, runs a two-pass 1 GiB two-bit counting Bloom prefilter
//! with an exact resident high-k counting graph, applies the immutable-count
//! noise filter, extracts shared-k-base branch-vertex linear paths and
//! isolated circles, calibrates single-copy depth C1(k), applies exact linear
//! admission, cross-k reconciliation with base-disjoint residual excision, and
//! quarantines 500..=999 bp isolated islands.

use crate::common::bitseq::{
    is_acgt_ascii, reverse_complement_ascii, ASCII_TO_2BIT, TWO_BIT_TO_ASCII,
};
use crate::common::sketch::splitmix64;
use crate::skesa_v2::spill::{SpillReader, SrSpillReader};
use crate::skesa_v2::vmhwm_mib;
use anyhow::{bail, ensure, Context, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};
use std::fs::File;
use std::sync::atomic::{AtomicU8, AtomicUsize, Ordering as AtomicOrdering};
use std::sync::Arc;
use std::time::Instant;
use tracing::info;

/// Maximum bases representable in a `PackedKey` (5 x 64 bits = 320 bits).
pub const PACKED_KEY_MAX_BASES: usize = 160;
/// Trusted linear seed minimum length.
pub const MIN_SEED_LEN: usize = 1000;
/// Isolated island reserve minimum length (500..=999 bp).
pub const MIN_ISLAND_LEN: usize = 500;
/// Production Bloom filter size (1 GiB of packed 2-bit counters).
pub const DEFAULT_BLOOM_BYTES: usize = 1usize << 30;
/// Production minimum distinct eligible vertices for C1(k) calibration.
pub const DEFAULT_MIN_CALIB_VERTICES: usize = 10_000;
/// Production resident exact-table cap per key kind (2^23 * 44 B ~= 352 MiB;
/// two kinds together stay within the < 0.8 GiB resident exact graph budget).
pub const DEFAULT_MAX_EXACT_SLOTS_PER_KIND: usize = 1usize << 24;
/// Key-kind domain separation for the counting Bloom filter.
pub const KEY_KIND_VERTEX: u8 = 0;
pub const KEY_KIND_TRANSITION: u8 = 1;

// ---------------------------------------------------------------------------
// Packed exact k-mer keys ([u64; 5], up to 160 bases, low bits significant)
// ---------------------------------------------------------------------------

/// Exact packed canonical k-mer key. The first base occupies the highest
/// significant 2 bits of the low `2 * len` bit field; unused high bits are
/// always zero. Hash collisions are always resolved by full-key equality.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct PackedKey {
    pub w: [u64; 5],
}

impl PackedKey {
    #[inline]
    pub const fn zero() -> Self {
        Self { w: [0; 5] }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.w == [0; 5]
    }

    #[inline]
    pub fn shift_left2_or(&mut self, code: u8) {
        let mut carry = (code & 3) as u64;
        for limb in self.w.iter_mut() {
            let next = *limb >> 62;
            *limb = (*limb << 2) | carry;
            carry = next;
        }
    }

    #[inline]
    pub fn shift_right2(&mut self) {
        let mut carry = 0u64;
        for i in (0..5).rev() {
            let v = self.w[i];
            self.w[i] = (v >> 2) | (carry << 62);
            carry = v & 3;
        }
    }

    #[inline]
    pub fn shift_right2_copy(&self) -> Self {
        let mut out = *self;
        out.shift_right2();
        out
    }

    #[inline]
    pub fn shift_left_by(&mut self, bits: u32) {
        if bits == 0 {
            return;
        }
        let word_shift = (bits / 64) as usize;
        let bit_shift = bits % 64;
        let mut out = [0u64; 5];
        for i in 0..5usize {
            let src = self.w[i];
            if src == 0 {
                continue;
            }
            let dst = i + word_shift;
            if dst < 5 {
                out[dst] |= src << bit_shift;
                if bit_shift != 0 && dst + 1 < 5 {
                    out[dst + 1] |= src >> (64 - bit_shift);
                }
            }
        }
        self.w = out;
    }

    /// Sets the two bits belonging to a base at global bit position `bitpos`
    /// (always even, so the pair never crosses a limb boundary).
    #[inline]
    pub fn set_base_at_bitpos(&mut self, bitpos: usize, code: u8) {
        let word_idx = bitpos / 64;
        let shift = bitpos % 64;
        debug_assert!(word_idx < 5 && shift + 2 <= 64);
        let mask = 3u64 << shift;
        self.w[word_idx] = (self.w[word_idx] & !mask) | (((code & 3) as u64) << shift);
    }

    #[inline]
    pub fn low_base(&self) -> u8 {
        (self.w[0] & 3) as u8
    }

    #[inline]
    pub fn mask_to_bits(&mut self, len_bases: usize) {
        let total_bits = len_bases * 2;
        let full_words = total_bits / 64;
        let rem = total_bits % 64;
        if rem > 0 {
            if full_words < 5 {
                self.w[full_words] &= (1u64 << rem) - 1;
                for limb in self.w.iter_mut().skip(full_words + 1) {
                    *limb = 0;
                }
            }
        } else {
            for limb in self.w.iter_mut().skip(full_words.min(5)) {
                *limb = 0;
            }
        }
    }

    #[inline]
    pub fn masked_copy(&self, len_bases: usize) -> Self {
        let mut out = *self;
        out.mask_to_bits(len_bases);
        out
    }
}

impl Ord for PackedKey {
    fn cmp(&self, other: &Self) -> Ordering {
        for i in (0..5).rev() {
            let c = self.w[i].cmp(&other.w[i]);
            if c != Ordering::Equal {
                return c;
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for PackedKey {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Reverses the order of 2-bit groups in a 64-bit word (32 bases).
#[inline]
fn reverse_group_order64(mut x: u64) -> u64 {
    // Full 64-bit reversal.
    x = x.swap_bytes();
    x = ((x & 0x0f0f_0f0f_0f0f_0f0f) << 4) | ((x >> 4) & 0x0f0f_0f0f_0f0f_0f0f);
    x = ((x & 0x3333_3333_3333_3333) << 2) | ((x >> 2) & 0x3333_3333_3333_3333);
    x = ((x & 0x5555_5555_5555_5555) << 1) | ((x >> 1) & 0x5555_5555_5555_5555);
    // Bit reversal also reversed bits inside each 2-bit group; swap them back.
    ((x & 0x5555_5555_5555_5555) << 1) | ((x >> 1) & 0x5555_5555_5555_5555)
}

/// Reverse complement of an exact packed key.
pub fn revcomp_key(key: &PackedKey, len_bases: usize) -> PackedKey {
    debug_assert!(len_bases <= PACKED_KEY_MAX_BASES);
    let total_bits = len_bases * 2;
    if total_bits == 0 {
        return PackedKey::zero();
    }
    let nwords = (total_bits + 63) / 64;
    let pad = nwords * 64 - total_bits;
    let mut shifted = key.masked_copy(len_bases);
    if pad > 0 {
        shifted.shift_left_by(pad as u32);
    }
    let mut out = PackedKey::zero();
    for j in 0..nwords {
        let src = shifted.w[nwords - 1 - j];
        out.w[j] = !reverse_group_order64(src);
    }
    out.mask_to_bits(len_bases);
    out
}

/// Canonicalizes `raw` and reports whether `raw` itself is the reverse
/// complement of the canonical form (`raw_is_rc = true`).
#[inline]
pub fn canonicalize_key(raw: &PackedKey, len_bases: usize) -> (PackedKey, bool) {
    let rc = revcomp_key(raw, len_bases);
    if rc < *raw {
        (rc, true)
    } else {
        (*raw, false)
    }
}

/// Rolling exact k-mer window for a fixed length `L <= 152`.
pub struct WindowRoller {
    len: usize,
    m: usize,
    f: PackedKey,
    rc: PackedKey,
}

impl WindowRoller {
    pub fn new(len: usize) -> Self {
        debug_assert!(len >= 1 && len <= PACKED_KEY_MAX_BASES);
        Self {
            len,
            m: 0,
            f: PackedKey::zero(),
            rc: PackedKey::zero(),
        }
    }

    #[inline]
    pub fn reset(&mut self) {
        self.m = 0;
        self.f = PackedKey::zero();
        self.rc = PackedKey::zero();
    }

    /// Pushes one 2-bit base; returns `(canonical_key, raw_is_rc)` once the
    /// window is full. Non-ACGT bases must be handled by calling `reset`.
    #[inline]
    pub fn push(&mut self, code: u8) -> Option<(PackedKey, bool)> {
        let c = code & 3;
        if self.m < self.len {
            self.f.shift_left2_or(c);
            self.rc.set_base_at_bitpos(2 * self.m, 3 - c);
            self.m += 1;
            if self.m == self.len {
                if self.rc < self.f {
                    Some((self.rc, true))
                } else {
                    Some((self.f, false))
                }
            } else {
                None
            }
        } else {
            self.f.shift_left2_or(c);
            self.f.mask_to_bits(self.len);
            self.rc.shift_right2();
            self.rc.set_base_at_bitpos(2 * (self.len - 1), 3 - c);
            self.rc.mask_to_bits(self.len);
            if self.rc < self.f {
                Some((self.rc, true))
            } else {
                Some((self.f, false))
            }
        }
    }
}

/// Decodes a packed key into ASCII bases (length `len_bases`).
pub fn packed_to_ascii(key: &PackedKey, len_bases: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(len_bases);
    for i in 0..len_bases {
        let idx = len_bases - 1 - i;
        let bitpos = 2 * idx;
        let wi = bitpos / 64;
        let sh = bitpos % 64;
        let code = ((key.w[wi] >> sh) & 3) as usize;
        out.push(TWO_BIT_TO_ASCII[code]);
    }
    out
}

// ---------------------------------------------------------------------------
// 1 GiB two-bit saturating counting Bloom filter (test-friendly constructor)
// ---------------------------------------------------------------------------

const BLOOM_DOMAIN_SEED: u64 = 0x51C3_A7E2_9B4D_6F08;
const BLOOM_SALT1: u64 = 0x9E37_79B9_7F4A_7C15;
const BLOOM_SALT2: u64 = 0xC2B2_AE3D_27D4_EB4F;
const BLOOM_SALT3: u64 = 0x1656_67B1_9E37_79F9;

/// Shared hash-position computation for both the sequential and atomic
/// counting Bloom filters. Deterministic and independent of thread count.
#[inline]
fn bloom_positions(counter_mask: usize, key: &PackedKey, len_bases: usize, kind: u8) -> [usize; 3] {
    let mut h = splitmix64(
        BLOOM_DOMAIN_SEED
            ^ ((len_bases as u64) << 8)
            ^ (kind as u64)
            ^ (BLOOM_SALT1.wrapping_mul(0x9e37_79b9_7f4a_7c15)),
    );
    for &word in key.w.iter() {
        h = splitmix64(h ^ word.wrapping_mul(0x9e37_79b9_7f4a_7c15));
    }
    let mask = counter_mask;
    let p0 = (splitmix64(h ^ BLOOM_SALT1) as usize) & mask;
    let mut p1 = (splitmix64(h ^ BLOOM_SALT2) as usize) & mask;
    while p1 == p0 {
        p1 = (p1 + 1) & mask;
    }
    let mut p2 = (splitmix64(h ^ BLOOM_SALT3) as usize) & mask;
    while p2 == p0 || p2 == p1 {
        p2 = (p2 + 1) & mask;
    }
    [p0, p1, p2]
}

/// Packed 2-bit saturating counting Bloom filter (4 counters per byte).
pub struct CountingBloom2Bit {
    counters: Vec<u8>,
    counter_mask: usize,
    nonzero: usize,
}

impl CountingBloom2Bit {
    /// Allocates at most `bytes` bytes (rounded down to a power-of-two number
    /// of 2-bit counters, minimum 1,024 counters). The production default is
    /// exactly 1 GiB (`2^32` counters).
    pub fn try_with_bytes(bytes: usize) -> Result<Self> {
        let wanted_bytes = bytes.max(1);
        let wanted_counters = wanted_bytes
            .checked_mul(4)
            .context("Bloom counter size overflow")?;
        let counters_pow2 = if wanted_counters.is_power_of_two() {
            wanted_counters
        } else {
            if wanted_counters == 0 {
                1024
            } else {
                1usize << (usize::BITS - 1 - wanted_counters.leading_zeros())
            }
        };
        let counter_count = counters_pow2.max(1024);
        let byte_len = counter_count / 4;
        let mut v: Vec<u8> = Vec::new();
        v.try_reserve_exact(byte_len)
            .map_err(|e| anyhow::anyhow!("ResourceLimit: counting Bloom allocation failed: {e}"))?;
        v.resize(byte_len, 0);
        Ok(Self {
            counters: v,
            counter_mask: counter_count - 1,
            nonzero: 0,
        })
    }

    #[inline]
    pub fn bytes(&self) -> usize {
        self.counters.len()
    }

    #[inline]
    pub fn counter_count(&self) -> usize {
        self.counter_mask + 1
    }

    #[inline]
    pub fn nonzero_counters(&self) -> usize {
        self.nonzero
    }

    #[inline]
    pub fn occupancy(&self) -> f64 {
        self.nonzero as f64 / self.counter_count() as f64
    }

    #[inline]
    fn positions(&self, key: &PackedKey, len_bases: usize, kind: u8) -> [usize; 3] {
        bloom_positions(self.counter_mask, key, len_bases, kind)
    }

    #[inline]
    fn get_counter(&self, idx: usize) -> u8 {
        (self.counters[idx >> 2] >> ((idx & 3) * 2)) & 3
    }

    #[inline]
    fn inc_counter(&mut self, idx: usize) -> bool {
        let byte_idx = idx >> 2;
        let shift = (idx & 3) * 2;
        let cur = (self.counters[byte_idx] >> shift) & 3;
        let was_zero = cur == 0;
        if cur < 3 {
            let next = cur + 1;
            self.counters[byte_idx] = (self.counters[byte_idx] & !(3u8 << shift)) | (next << shift);
        }
        if was_zero {
            self.nonzero += 1;
        }
        was_zero
    }

    /// Increments the three distinct hash positions once each (saturating at
    /// 3). Returns true when all three counters were zero before the update.
    pub fn increment(&mut self, key: &PackedKey, len_bases: usize, kind: u8) -> bool {
        let [a, b, c] = self.positions(key, len_bases, kind);
        let was_new =
            self.get_counter(a) == 0 && self.get_counter(b) == 0 && self.get_counter(c) == 0;
        for pos in [a, b, c] {
            self.inc_counter(pos);
        }
        was_new
    }

    /// Increments the three distinct hash positions once each (saturating at
    /// 3). Returns true on the transition where the minimum counter moves from
    /// 1 to 2 (estimates distinct `s >= 2` candidates for exact-table sizing).
    pub fn increment_est_ge2(&mut self, key: &PackedKey, len_bases: usize, kind: u8) -> bool {
        let [a, b, c] = self.positions(key, len_bases, kind);
        let min_before = self
            .get_counter(a)
            .min(self.get_counter(b))
            .min(self.get_counter(c));
        for pos in [a, b, c] {
            self.inc_counter(pos);
        }
        min_before == 1
    }

    /// Admission predicate: all three addressed counters are >= 2.
    #[inline]
    pub fn passes(&self, key: &PackedKey, len_bases: usize, kind: u8) -> bool {
        let [a, b, c] = self.positions(key, len_bases, kind);
        self.get_counter(a) >= 2 && self.get_counter(b) >= 2 && self.get_counter(c) >= 2
    }
}

#[inline]
fn atomic_inc_counter(counters: &[AtomicU8], idx: usize) {
    let byte_idx = idx >> 2;
    let shift = (idx & 3) * 2;
    let cell = &counters[byte_idx];
    let mut byte = cell.load(AtomicOrdering::Relaxed);
    loop {
        let cur = (byte >> shift) & 3;
        if cur >= 3 {
            return;
        }
        let next = cur + 1;
        let new_byte = (byte & !(3u8 << shift)) | (next << shift);
        match cell.compare_exchange_weak(
            byte,
            new_byte,
            AtomicOrdering::Relaxed,
            AtomicOrdering::Relaxed,
        ) {
            Ok(_) => return,
            Err(actual) => byte = actual,
        }
    }
}

/// `T2_SPEC` §1.3: dynamic high-occupancy Bloom admission gate. When the
/// Pass-1 two-bit counter occupancy exceeds this fraction, false-positive
/// pressure is high enough that the Pass-2 admission floor rises so the
/// candidate set (and RSS) shrinks. The 9-strain S3 historical maximum is
/// `bloom_occ = 0.127149 <= 0.15` (gate never fires there); heavily loaded
/// runs such as `SRR1515967` (`0.244574`) flip the gate to `min_count = 3`.
pub const HIGH_BLOOM_OCC_THRESHOLD: f64 = 0.15;

/// Pure threshold function (`T2_SPEC` §1.3): a Bloom occupancy strictly
/// above [`HIGH_BLOOM_OCC_THRESHOLD`] requires all three addressed 2-bit
/// counters to be `>= 3` (`min_count = 3`); otherwise the legacy `>= 2`
/// floor applies.
#[inline]
pub fn choose_min_bloom_count(bloom_occ: f64) -> u8 {
    if bloom_occ > HIGH_BLOOM_OCC_THRESHOLD {
        3
    } else {
        2
    }
}

/// Parallel-updated variant of [`CountingBloom2Bit`]. The saturating 2-bit
/// counter increments commute, so the final counters are bit-identical to the
/// sequential insertion order; only the per-thread update schedule varies.
struct AtomicCountingBloom2Bit {
    counters: Vec<AtomicU8>,
    counter_mask: usize,
}

impl AtomicCountingBloom2Bit {
    fn try_with_bytes(bytes: usize) -> Result<Self> {
        let wanted_bytes = bytes.max(1);
        let wanted_counters = wanted_bytes
            .checked_mul(4)
            .context("Bloom counter size overflow")?;
        let counters_pow2 = if wanted_counters.is_power_of_two() {
            wanted_counters
        } else if wanted_counters == 0 {
            1024
        } else {
            1usize << (usize::BITS - 1 - wanted_counters.leading_zeros())
        };
        let counter_count = counters_pow2.max(1024);
        let byte_len = counter_count / 4;
        let mut v: Vec<AtomicU8> = Vec::new();
        v.try_reserve_exact(byte_len)
            .map_err(|e| anyhow::anyhow!("ResourceLimit: counting Bloom allocation failed: {e}"))?;
        v.resize_with(byte_len, || AtomicU8::new(0));
        Ok(Self {
            counters: v,
            counter_mask: counter_count - 1,
        })
    }

    #[inline]
    fn counter_count(&self) -> usize {
        self.counter_mask + 1
    }

    #[inline]
    fn get_counter(&self, idx: usize) -> u8 {
        (self.counters[idx >> 2].load(AtomicOrdering::Relaxed) >> ((idx & 3) * 2)) & 3
    }

    #[inline]
    fn increment_parallel(&self, key: &PackedKey, len_bases: usize, kind: u8) {
        let [a, b, c] = bloom_positions(self.counter_mask, key, len_bases, kind);
        atomic_inc_counter(&self.counters, a);
        atomic_inc_counter(&self.counters, b);
        atomic_inc_counter(&self.counters, c);
    }

    /// Admission predicate with a dynamic floor (`T2_SPEC` §1.3): all three
    /// addressed counters must be `>= min_count`.
    #[inline]
    fn passes_min(&self, key: &PackedKey, len_bases: usize, kind: u8, min_count: u8) -> bool {
        let [a, b, c] = bloom_positions(self.counter_mask, key, len_bases, kind);
        self.get_counter(a) >= min_count
            && self.get_counter(b) >= min_count
            && self.get_counter(c) >= min_count
    }

    /// Legacy admission predicate: all three addressed counters are >= 2
    /// (delegates to [`Self::passes_min`] with `min_count = 2`).
    #[inline]
    fn passes(&self, key: &PackedKey, len_bases: usize, kind: u8) -> bool {
        self.passes_min(key, len_bases, kind, 2)
    }

    fn nonzero_count_parallel(&self) -> usize {
        self.counters
            .par_chunks(1 << 20)
            .map(|chunk| {
                let mut n = 0usize;
                for cell in chunk {
                    let v = cell.load(AtomicOrdering::Relaxed);
                    n += ((v & 3) != 0) as usize;
                    n += (((v >> 2) & 3) != 0) as usize;
                    n += (((v >> 4) & 3) != 0) as usize;
                    n += (((v >> 6) & 3) != 0) as usize;
                }
                n
            })
            .sum()
    }

    #[inline]
    fn occupancy(&self, nonzero: usize) -> f64 {
        nonzero as f64 / self.counter_count() as f64
    }
}

// ---------------------------------------------------------------------------
// Resident exact counting table (keys + checked u32 exact counts)
// ---------------------------------------------------------------------------

fn hash_packed_key(key: &PackedKey, salt: u64) -> u64 {
    let mut h = splitmix64(salt);
    for &word in key.w.iter() {
        h = splitmix64(h ^ word.wrapping_mul(0x9e37_79b9_7f4a_7c15));
    }
    h
}

/// Pass-2 exact-table byte budget (`T2_SPEC` §1.1): `1_800 MiB` (~1.758 GiB)
/// leaves a `<= 3.5 GiB` peak RSS envelope together with the `1.0 GiB` Bloom
/// filter and scratch buffers. Every Pass-2 shard table reserves
/// `capacity * 44` bytes (40 B key + 4 B count per slot) from the per-round
/// [`ExactTableBudget`]; a bounded `grow_double()` swaps the reservation for
/// the doubled one, so the outstanding account always tracks the transient
/// rehash footprint plus the net extra resident bytes.
const PASS2_EXACT_BUDGET_BYTES: usize = 1_800 * 1024 * 1024;

/// Merge-phase exact-table budget (`T2_SPEC` §1.1): the `1.0 GiB` Bloom
/// filter is dropped before the canonical shard merges, so the per-round
/// budget ceiling widens from [`PASS2_EXACT_BUDGET_BYTES`] to `2_600 MiB`
/// for the merge buffers plus the merged tables.
const MERGE_EXACT_BUDGET_BYTES: usize = 2_600 * 1024 * 1024;

/// Per-`k`-round exact-table byte budget (`T2_SPEC` §1.1). Pass 2 shard
/// tables and the canonical merge share one `Arc<ExactTableBudget>`: `used`
/// tracks the total outstanding reservation bytes and `cap` is widened from
/// [`PASS2_EXACT_BUDGET_BYTES`] to [`MERGE_EXACT_BUDGET_BYTES`] right after
/// the Bloom filter is dropped and before `build_exact_from_shards` runs.
/// Because every byte is acquired through an RAII [`BudgetReservation`], the
/// mathematical invariant is `used() == 0` once all tables and reservations
/// of the round are dropped — constructor failures, early returns and panics
/// included, with zero double-credit windows.
struct ExactTableBudget {
    used: AtomicUsize,
    cap: AtomicUsize,
}

impl ExactTableBudget {
    fn new(cap: usize) -> Self {
        Self {
            used: AtomicUsize::new(0),
            cap: AtomicUsize::new(cap),
        }
    }

    #[inline]
    fn used(&self) -> usize {
        self.used.load(AtomicOrdering::Acquire)
    }

    /// Widens the ceiling. Called from the single-threaded phase transition
    /// in `process_k` (after `drop(bloom)`, before the shard merges start);
    /// widening is monotonic and never invalidates outstanding reservations.
    fn set_cap(&self, cap: usize) {
        debug_assert!(cap >= self.cap.load(AtomicOrdering::Acquire));
        self.cap.store(cap, AtomicOrdering::Release);
    }

    /// Credits `bytes` back. Called from [`BudgetReservation::drop`] only,
    /// exactly once per acquired reservation.
    fn release(&self, bytes: usize) {
        let prev = self.used.fetch_sub(bytes, AtomicOrdering::AcqRel);
        debug_assert!(prev >= bytes, "exact-table budget release underflow");
    }
}

/// RAII byte reservation against an [`ExactTableBudget`] (`T2_SPEC` §1.1):
/// acquisition is an atomic check-and-debit that fails cleanly with
/// `ResourceLimit` when the budget is exhausted, and `Drop` credits the
/// bytes back exactly once. Ownership is moved (never copied) on transfer —
/// e.g. `ExactCountTable::grow_double()` swaps `self.reservation` over to
/// the new guard, which drops the old guard and releases the old-capacity
/// bytes at precisely that point.
struct BudgetReservation {
    budget: Arc<ExactTableBudget>,
    bytes: usize,
}

impl BudgetReservation {
    /// Atomically debits `bytes` from `budget`'s remaining allowance. The
    /// CAS loop guarantees that even concurrent multi-shard acquisitions can
    /// never silently exceed the budget (no over-commit, no rollback
    /// window). On success the returned guard holds the debit until it is
    /// dropped; on failure the budget is left completely untouched.
    fn try_acquire(budget: &Arc<ExactTableBudget>, bytes: usize) -> Result<Self> {
        let mut cur = budget.used.load(AtomicOrdering::Acquire);
        loop {
            let cap = budget.cap.load(AtomicOrdering::Acquire);
            let next = cur
                .checked_add(bytes)
                .filter(|&total| total <= cap)
                .ok_or_else(|| {
                    anyhow::anyhow!(
                        "ResourceLimit: exact-table byte budget exhausted: {} of {} bytes reserved, {} bytes requested",
                        cur,
                        cap,
                        bytes
                    )
                })?;
            match budget.used.compare_exchange_weak(
                cur,
                next,
                AtomicOrdering::AcqRel,
                AtomicOrdering::Acquire,
            ) {
                Ok(_) => {
                    return Ok(Self {
                        budget: Arc::clone(budget),
                        bytes,
                    })
                }
                Err(actual) => cur = actual,
            }
        }
    }
}

impl Drop for BudgetReservation {
    fn drop(&mut self) {
        self.budget.release(self.bytes);
    }
}

struct ExactCountTable {
    keys: Vec<PackedKey>,
    counts: Vec<u32>,
    mask: usize,
    len: usize,
    salt: u64,
    /// DUALSIGNAL_STRAND_SPEC §2: when true (transition tables), each `counts`
    /// slot packs the per-strand pair as `(rev_cnt << 16) | fwd_cnt` so the
    /// exact strand split costs zero additional RAM. Vertex tables stay
    /// unpacked (`strand_packed == false`, raw u32 total counts).
    strand_packed: bool,
    /// Bounded-growth ceiling. `grow_double()` may double the capacity up to
    /// this power-of-two cap. Callers that construct with
    /// `max_cap == initial_cap` pin a strict fixed-capacity table, preserving
    /// the legacy fixed-cap behavior bit-for-bit.
    max_cap: usize,
    /// Number of bounded `grow_double()` rehashes performed on this table
    /// (telemetry: `[SKESA_V2_SEED_K] rehash_count`).
    rehash_count: u32,
    /// `T2_SPEC` §1.1: RAII byte reservation against the per-round
    /// [`ExactTableBudget`], exactly covering `keys.len() * 44` bytes.
    /// Dropping the table drops the guard, which credits the bytes back;
    /// `grow_double()` swaps the guard over to the doubled reservation so a
    /// live table always holds exactly one reservation.
    reservation: Option<BudgetReservation>,
}

impl ExactCountTable {
    /// `T2_SPEC` §1.1: bounded-growth constructor used by the Pass 2
    /// per-shard tables and by the canonical merged table. The table starts
    /// at `initial_cap` and may double via `grow_double()` up to `max_cap`
    /// (power of two); `max_cap == initial_cap` pins a strict fixed-capacity
    /// table whose 85% admission ceiling is final. The RAII
    /// [`BudgetReservation`] for `initial_cap * 44` bytes is acquired BEFORE
    /// the arrays are reserved: budget exhaustion fails immediately, and a
    /// physical allocation failure drops the live guard automatically,
    /// crediting the bytes back before the error propagates (RAII rollback,
    /// zero double-release).
    fn try_new_bounded_with_budget(
        initial_cap: usize,
        max_cap: usize,
        salt: u64,
        strand_packed: bool,
        budget: &Arc<ExactTableBudget>,
    ) -> Result<Self> {
        ensure!(
            initial_cap >= 2 && initial_cap.is_power_of_two(),
            "exact table capacity {} must be a power of two >= 2",
            initial_cap
        );
        ensure!(
            max_cap >= initial_cap && max_cap.is_power_of_two(),
            "bounded exact table max_cap {} must be a power of two >= initial cap {}",
            max_cap,
            initial_cap
        );
        // Acquire the reservation FIRST: if this fails (budget exhausted) no
        // memory was touched; if the array allocation below fails, the guard
        // is still a plain local binding and `Drop` releases the debit on
        // the early error return.
        let reservation = BudgetReservation::try_acquire(budget, initial_cap.saturating_mul(44))?;
        let mut keys: Vec<PackedKey> = Vec::new();
        keys.try_reserve_exact(initial_cap).map_err(|e| {
            anyhow::anyhow!("ResourceLimit: exact key table allocation failed: {e}")
        })?;
        keys.resize(initial_cap, PackedKey::zero());
        let mut counts: Vec<u32> = Vec::new();
        counts.try_reserve_exact(initial_cap).map_err(|e| {
            anyhow::anyhow!("ResourceLimit: exact count table allocation failed: {e}")
        })?;
        counts.resize(initial_cap, 0);
        Ok(Self {
            keys,
            counts,
            mask: initial_cap - 1,
            len: 0,
            salt,
            strand_packed,
            max_cap,
            rehash_count: 0,
            reservation: Some(reservation),
        })
    }

    /// `T2_SPEC` §1.1: bounded doubling rehash. Acquires the doubled RAII
    /// reservation (`new_cap * 44` bytes) from the table's own budget BEFORE
    /// allocating, rehashes every occupied entry into the doubled table
    /// preserving the raw `u32` word verbatim (`(rev << 16) | fwd` for
    /// packed strand tables), swaps the arrays in, drops the old arrays
    /// immediately, and finally swaps `self.reservation` over to the new
    /// guard — that assignment drops the old guard exactly once, crediting
    /// `old_cap * 44` bytes at precisely that point (no double-release). The
    /// CALLER must re-probe its pending key with the NEW `self.mask`
    /// afterwards (never reuse the old slot index).
    fn grow_double(&mut self) -> Result<()> {
        let old_cap = self.keys.len();
        let new_cap = old_cap
            .checked_mul(2)
            .context("ResourceLimit: exact table capacity overflow")?;
        ensure!(
            new_cap <= self.max_cap && new_cap.is_power_of_two(),
            "ResourceLimit: exact table cannot grow beyond bounded max_cap {}",
            self.max_cap
        );
        let budget = Arc::clone(
            &self
                .reservation
                .as_ref()
                .ok_or_else(|| {
                    anyhow::anyhow!(
                        "internal error: bounded exact table grow without a budget reservation"
                    )
                })?
                .budget,
        );
        // Acquire the doubled reservation BEFORE allocating; on budget
        // exhaustion the table (and its live reservation) is untouched.
        let new_res = BudgetReservation::try_acquire(&budget, new_cap.saturating_mul(44))?;
        // Allocate the doubled arrays with the budget already accounted;
        // if the physical allocation fails, `new_res` drops automatically
        // here and credits the bytes back before the error propagates.
        let mut new_keys: Vec<PackedKey> = Vec::new();
        let mut new_counts: Vec<u32> = Vec::new();
        let allocated = (|| -> Result<()> {
            new_keys.try_reserve_exact(new_cap).map_err(|e| {
                anyhow::anyhow!("ResourceLimit: exact key table allocation failed: {e}")
            })?;
            new_keys.resize(new_cap, PackedKey::zero());
            new_counts.try_reserve_exact(new_cap).map_err(|e| {
                anyhow::anyhow!("ResourceLimit: exact count table allocation failed: {e}")
            })?;
            new_counts.resize(new_cap, 0);
            Ok(())
        })();
        if let Err(e) = allocated {
            return Err(e);
        }
        // Rehash occupied entries verbatim: the raw u32 word (packed
        // `(rev << 16) | fwd` for transition tables) is copied unchanged.
        let new_mask = new_cap - 1;
        for slot in 0..old_cap {
            let raw = self.counts[slot];
            if raw != 0 {
                let key = self.keys[slot];
                let mut idx = (hash_packed_key(&key, self.salt) as usize) & new_mask;
                while new_counts[idx] != 0 {
                    idx = (idx + 1) & new_mask;
                }
                new_keys[idx] = key;
                new_counts[idx] = raw;
            }
        }
        // Swap the doubled arrays in and drop the old ones immediately so
        // the transient (old + new) footprint ends right here.
        let old_keys = std::mem::replace(&mut self.keys, new_keys);
        let old_counts = std::mem::replace(&mut self.counts, new_counts);
        self.mask = new_mask;
        self.rehash_count = self.rehash_count.wrapping_add(1);
        drop(old_keys);
        drop(old_counts);
        // Swap the reservation guards: the assignment drops the OLD guard
        // exactly once, crediting `old_cap * 44` bytes; the new guard stays
        // live with the table until its own `Drop`.
        self.reservation = Some(new_res);
        Ok(())
    }

    #[inline]
    fn capacity(&self) -> usize {
        self.keys.len()
    }

    #[inline]
    fn len(&self) -> usize {
        self.len
    }

    /// Total support count at `slot`. For strand-packed tables this is the
    /// sum of both packed u16 halves (identical to the unpacked total).
    #[inline]
    fn count_at(&self, slot: usize) -> u32 {
        let raw = self.counts[slot];
        if self.strand_packed {
            (raw & 0xFFFF) + (raw >> 16)
        } else {
            raw
        }
    }

    /// Per-strand `(fwd_cnt, rev_cnt)` split at `slot` (packed tables only).
    #[inline]
    fn strand_counts_at(&self, slot: usize) -> (u16, u16) {
        debug_assert!(self.strand_packed);
        let raw = self.counts[slot];
        ((raw & 0xFFFF) as u16, (raw >> 16) as u16)
    }

    #[inline]
    fn key_at(&self, slot: usize) -> PackedKey {
        self.keys[slot]
    }

    fn find(&self, key: &PackedKey) -> Option<usize> {
        let mut idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
        loop {
            let c = self.counts[idx];
            if c == 0 {
                return None;
            }
            if self.keys[idx] == *key {
                return Some(idx);
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn increment(&mut self, key: &PackedKey) -> Result<()> {
        let mut idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
        loop {
            let c = self.counts[idx];
            if c == 0 {
                if (self.len + 1) * 100 > self.keys.len() * 85 {
                    // P0_HIGHK_FIX_SPEC §1: bounded grow instead of a hard
                    // bail when the table still has doubling headroom.
                    if self.max_cap > self.keys.len() {
                        self.grow_double()?;
                        // Re-probe the pending key with the NEW mask (the
                        // old slot index is meaningless after the rehash).
                        idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
                        continue;
                    }
                    bail!(
                        "ResourceLimit: exact high-k table occupancy {}/{} exceeds 85% admission ceiling",
                        self.len + 1,
                        self.keys.len()
                    );
                }
                self.keys[idx] = *key;
                self.counts[idx] = 1;
                self.len += 1;
                return Ok(());
            }
            if self.keys[idx] == *key {
                let next = c
                    .checked_add(1)
                    .context("ResourceLimit: exact u32 k-mer support count overflow")?;
                self.counts[idx] = next;
                return Ok(());
            }
            idx = (idx + 1) & self.mask;
        }
    }

    /// Strand-aware increment for packed transition tables: attributes the
    /// observation to the forward (`is_rev == false`) or reverse
    /// (`is_rev == true`) u16 half with `u16::saturating_add`, never mutating
    /// a packed slot through a plain whole-word `+= 1`.
    fn increment_strand(&mut self, key: &PackedKey, is_rev: bool) -> Result<()> {
        debug_assert!(self.strand_packed);
        let mut idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
        loop {
            let c = self.counts[idx];
            if c == 0 {
                if (self.len + 1) * 100 > self.keys.len() * 85 {
                    // P0_HIGHK_FIX_SPEC §1: bounded grow instead of a hard
                    // bail when the table still has doubling headroom.
                    if self.max_cap > self.keys.len() {
                        self.grow_double()?;
                        // Re-probe the pending key with the NEW mask (the
                        // old slot index is meaningless after the rehash).
                        idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
                        continue;
                    }
                    bail!(
                        "ResourceLimit: exact high-k table occupancy {}/{} exceeds 85% admission ceiling",
                        self.len + 1,
                        self.keys.len()
                    );
                }
                self.keys[idx] = *key;
                self.counts[idx] = if is_rev { 1u32 << 16 } else { 1u32 };
                self.len += 1;
                return Ok(());
            }
            if self.keys[idx] == *key {
                let (fwd, rev) = ((c & 0xFFFF) as u16, (c >> 16) as u16);
                let (nf, nr) = if is_rev {
                    (fwd, rev.saturating_add(1))
                } else {
                    (fwd.saturating_add(1), rev)
                };
                self.counts[idx] = (nf as u32) | ((nr as u32) << 16);
                return Ok(());
            }
            idx = (idx + 1) & self.mask;
        }
    }

    /// Inserts a pre-aggregated `(key, raw_count)` pair in deterministic
    /// sorted-key order. Used to rebuild the canonical exact table after
    /// parallel sharded counting; the raw word is copied verbatim so packed
    /// `(fwd << 16) | rev` strand pairs survive the shard merge unchanged.
    fn insert_known_raw(&mut self, key: &PackedKey, raw: u32) -> Result<()> {
        ensure!(raw > 0, "exact table insert_known_raw rejects zero count");
        let mut idx = (hash_packed_key(key, self.salt) as usize) & self.mask;
        loop {
            let c = self.counts[idx];
            if c == 0 {
                if (self.len + 1) * 100 > self.keys.len() * 85 {
                    bail!(
                        "ResourceLimit: exact high-k table occupancy {}/{} exceeds 85% admission ceiling",
                        self.len + 1,
                        self.keys.len()
                    );
                }
                self.keys[idx] = *key;
                self.counts[idx] = raw;
                self.len += 1;
                return Ok(());
            }
            if self.keys[idx] == *key {
                bail!("internal error: duplicate key during deterministic exact-table rebuild");
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Deterministic fixed exact-table capacity (power of two up to the configured
/// resident cap). Using a fixed capacity independent of scheduling makes the
/// final canonical table layout and all downstream graph traversal order
/// 100% bit-reproducible across 4t vs 8t runs.
fn deterministic_exact_capacity(max_slots: usize) -> Result<usize> {
    ensure!(
        max_slots >= 1024,
        "ResourceLimit: max_exact_slots_per_kind {} below 1024-slot minimum",
        max_slots
    );
    if max_slots.is_power_of_two() {
        Ok(max_slots)
    } else {
        Ok(1usize << (usize::BITS - 1 - max_slots.leading_zeros()))
    }
}

fn choose_shard_bits() -> u32 {
    let threads = rayon::current_num_threads().max(1).min(8);
    usize::BITS - 1 - (threads as usize).leading_zeros()
}

#[inline]
fn shard_index(key: &PackedKey, shard_bits: u32) -> usize {
    if shard_bits == 0 {
        return 0;
    }
    let mut x = key.w[0]
        ^ key.w[1].rotate_left(17)
        ^ key.w[2].rotate_left(34)
        ^ key.w[3].rotate_left(51)
        ^ key.w[4].rotate_left(23);
    x = splitmix64(x);
    (x >> (64 - shard_bits)) as usize
}

/// Byte footprint of one drained `(PackedKey, u32)` merge entry (48 B).
const MERGE_ENTRY_BYTES: usize = std::mem::size_of::<(PackedKey, u32)>();

/// `[RT-ON-1]` settlement arithmetic for one packed `(rev << 16) | fwd`
/// strand word (`T2_SPEC` §1.2): merge `ambig_n` strand-ambiguous votes by
/// filling the forward u16 half up to saturation first and spilling the
/// remainder into the reverse half. Order-independent and 100% RC-symmetric:
/// the resulting `count_at` equals `min(sat16(F) + sat16(R) + ambig_n,
/// 131_070)` no matter when the ambiguous votes arrived.
#[inline]
fn settle_raw_ambig(raw: u32, ambig_n: u32) -> u32 {
    let (mut fwd, mut rev) = ((raw & 0xFFFF) as u32, (raw >> 16) as u32);
    let take_fwd = ambig_n.min((u16::MAX as u32) - fwd);
    fwd += take_fwd;
    let rem = ambig_n - take_fwd;
    let take_rev = rem.min((u16::MAX as u32) - rev);
    rev += take_rev;
    fwd | (rev << 16)
}

/// Deterministic canonical shard merge (`T2_SPEC` §1.1/§1.2). Drains every
/// shard into one entry list (dropping each shard immediately after its
/// drain, which releases its RAII reservation), unifies the optional
/// strand-ambiguous vote counts into the same entry list, sizes the merged
/// capacity from the complete union, sorts the union ONCE in canonical key
/// order, and rebuilds the merged table via `insert_known_raw` in that
/// order. `budget` is the per-`k`-round [`ExactTableBudget`] shared with
/// Pass 2; its ceiling must already have been widened to
/// [`MERGE_EXACT_BUDGET_BYTES`] (the Bloom filter is dropped before this
/// runs). The merge buffer holds its own [`BudgetReservation`] until the
/// merged table is built, and the merged table carries its own reservation
/// afterwards.
fn build_exact_from_shards(
    shards: Vec<ExactCountTable>,
    total_cap: usize,
    salt: u64,
    ambig_counts: Option<&FxHashMap<PackedKey, u32>>,
    budget: &Arc<ExactTableBudget>,
) -> Result<ExactCountTable> {
    // Preserve the strand-packing mode of the input shards so packed
    // `(fwd << 16) | rev` transition counts stay packed after the merge.
    let strand_packed = shards.first().map(|t| t.strand_packed).unwrap_or(false);
    debug_assert!(
        ambig_counts.is_none() || strand_packed,
        "ambiguous vote settlement applies to strand-packed transition tables only"
    );
    // Upper bound of the merged union BEFORE draining: shard ownership is
    // disjoint so every shard entry is unique, and at most all ambiguous
    // keys are pure (absent from the shards). Reserving this bound up front
    // guarantees the entries buffer never grows implicitly (no unbilled
    // reallocation) and fails cleanly on insufficiency.
    let shard_entries: usize = shards.iter().map(|t| t.len()).sum();
    let ambig_bound = ambig_counts.map(|m| m.len()).unwrap_or(0);
    let union_bound = shard_entries.saturating_add(ambig_bound);
    // RAII merge-buffer reservation (`T2_SPEC` §1.1): acquired BEFORE the
    // physical allocation and held until the merged table is built; a failed
    // `try_reserve_exact` drops the live guard automatically on the early
    // return, crediting the bytes back.
    let entries_res =
        BudgetReservation::try_acquire(budget, union_bound.saturating_mul(MERGE_ENTRY_BYTES))?;
    let mut entries: Vec<(PackedKey, u32)> = Vec::new();
    entries
        .try_reserve_exact(union_bound)
        .map_err(|e| anyhow::anyhow!("ResourceLimit: exact merge allocation failed: {e}"))?;
    for table in shards.into_iter() {
        for slot in 0..table.capacity() {
            let c = table.counts[slot];
            if c > 0 {
                entries.push((table.keys[slot], c));
            }
        }
        // Drop each shard immediately after draining: the shard's RAII
        // reservation is released right here, before the merged table is
        // allocated.
        drop(table);
    }
    // `T2_SPEC` §1.2: unify the strand-ambiguous votes into the drained
    // entries BEFORE sizing the merged capacity. One O(n) pass resolves the
    // (tiny) ambiguous key set against the entries; keys found are settled
    // in place, keys absent are pure-ambiguous and appended with their
    // settled word. Keys with a zero ambiguous count are no-ops.
    if let Some(ambig) = ambig_counts {
        let mut hit_idx: FxHashMap<PackedKey, usize> = FxHashMap::default();
        for (i, e) in entries.iter().enumerate() {
            if ambig.contains_key(&e.0) {
                hit_idx.insert(e.0, i);
            }
        }
        for (key, ambig_n) in ambig.iter() {
            if *ambig_n == 0 {
                continue;
            }
            match hit_idx.get(key) {
                Some(&i) => entries[i].1 = settle_raw_ambig(entries[i].1, *ambig_n),
                None => entries.push((*key, settle_raw_ambig(0, *ambig_n))),
            }
        }
    }
    // `T2_SPEC` §1.2: the complete union — including pure-ambiguous keys! —
    // sizes the merged capacity. Canonical `merged_cap`, a pure function of
    // `(total_cap, total_entries)` and therefore independent of the shard
    // count (4t vs 8t) and scheduling: start at `total_cap` and take exactly
    // one doubling step iff the union would exceed the 85% admission ceiling
    // of the base capacity. Because every shard holds at most 85% of its own
    // (bounded, at most doubled) capacity, the merged table after one
    // doubling step always admits every entry.
    let total_entries = entries.len();
    let mut merged_cap = total_cap;
    if total_entries * 100 > total_cap * 85 {
        merged_cap = total_cap * 2;
    }
    // Deterministic canonical merge order independent of shard count and
    // schedule: ONE sort over the complete union (shard entries + pure
    // ambiguous keys). This is the `[RT-P0-1]` Blocker-B collision zero-drift
    // fix: colliding keys always enter the merged table in sorted-key order,
    // so slot assignment can no longer swap between runs or drift from the
    // sorted `insert_known_raw` baseline.
    entries.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    // The merged table (44 B/slot) is budget-reserved via the shared
    // `ExactTableBudget` before allocation and built at strict fixed
    // `merged_cap` capacity (`max_cap == merged_cap`: the 85% admission
    // ceiling is final), returning `ResourceLimit` cleanly when
    // insufficient.
    let mut table = ExactCountTable::try_new_bounded_with_budget(
        merged_cap,
        merged_cap,
        salt,
        strand_packed,
        budget,
    )?;
    for (key, raw) in entries.into_iter() {
        table.insert_known_raw(&key, raw)?;
    }
    // `T2_SPEC` §1.1: release the merge-buffer reservation now that the
    // merged table is built.
    drop(entries_res);
    Ok(table)
}

// ---------------------------------------------------------------------------
// Pair streaming and per-pair canonical key deduplication
// ---------------------------------------------------------------------------

/// Pairs read sequentially per spill batch (~6 MiB of raw ASCII sequence).
const PAIR_BATCH_SIZE: usize = 16_384;
/// Pairs processed per parallel wave.
const PAR_WAVE_PAIRS: usize = 2048;
/// Pairs scanned sequentially by one rayon task inside a wave.
const PAR_CHUNK_PAIRS: usize = 64;
/// Preallocated chunk result slots (2048 / 64).
const PAR_CHUNK_SLOTS: usize = PAR_WAVE_PAIRS / PAR_CHUNK_PAIRS;

#[derive(Default)]
struct PairRecord {
    r1: Vec<u8>,
    r2: Vec<u8>,
    sr: Vec<u8>,
    has_sr: bool,
}

/// Streaming batch reader for validated `FBCBPE01` / `FBCBSR01` spills.
/// Reuses per-pair decode buffers across batches to avoid per-pair heap
/// allocation in the hot path.
struct PairBatchReader<'a> {
    pe: SpillReader<'a>,
    sr: SrSpillReader<'a>,
    pair_count: u64,
    next_pair_idx: u64,
    sr_pair_id: u32,
    sr_buf: Vec<u8>,
    has_sr: bool,
}

impl<'a> PairBatchReader<'a> {
    fn open(pe_file: &'a mut File, sr_file: &'a mut File) -> Result<Self> {
        let pe = SpillReader::open(pe_file).context("failed to open validated PE spill")?;
        let pair_count = pe.pair_count();
        ensure!(
            pair_count <= (u32::MAX as u64) + 1,
            "PE pair_count {} overflows u32 pair_id provenance",
            pair_count
        );
        let mut sr = SrSpillReader::open(sr_file, pair_count)
            .context("failed to open validated SR spill")?;
        let mut sr_buf: Vec<u8> = Vec::with_capacity(512);
        let mut sr_pair_id: u32 = 0;
        let has_sr = sr.next_sr_into(&mut sr_pair_id, &mut sr_buf)?;
        Ok(Self {
            pe,
            sr,
            pair_count,
            next_pair_idx: 0,
            sr_pair_id,
            sr_buf,
            has_sr,
        })
    }

    fn fill_batch(&mut self, batch: &mut [PairRecord]) -> Result<usize> {
        let mut filled = 0usize;
        while filled < batch.len() && self.next_pair_idx < self.pair_count {
            let pair_idx = self.next_pair_idx;
            let pair_id = pair_idx as u32;
            let rec = &mut batch[filled];
            let more = self
                .pe
                .next_pair_into(&mut rec.r1, &mut rec.r2)
                .with_context(|| format!("failed to decode PE pair {}", pair_idx))?;
            ensure!(
                more,
                "PE spill ended before declared pair_count {}",
                self.pair_count
            );
            let matched_sr = self.has_sr && self.sr_pair_id == pair_id;
            if self.has_sr && self.sr_pair_id < pair_id {
                bail!(
                    "SR provenance order violation at PE pair {}: unmatched SR pair_id {}",
                    pair_id,
                    self.sr_pair_id
                );
            }
            rec.has_sr = matched_sr;
            if matched_sr {
                std::mem::swap(&mut rec.sr, &mut self.sr_buf);
                self.has_sr = self
                    .sr
                    .next_sr_into(&mut self.sr_pair_id, &mut self.sr_buf)?;
            }
            self.next_pair_idx += 1;
            filled += 1;
        }
        Ok(filled)
    }

    fn finish(&mut self) -> Result<()> {
        ensure!(
            !self.has_sr,
            "SR spill has unmatched record with pair_id {} beyond PE pair_count {}",
            self.sr_pair_id,
            self.pair_count
        );
        let mut tmp1 = Vec::new();
        let mut tmp2 = Vec::new();
        ensure!(
            !self.pe.next_pair_into(&mut tmp1, &mut tmp2)?,
            "PE spill unexpectedly yielded extra record beyond declared count"
        );
        Ok(())
    }
}

#[inline]
fn scan_record_keys(
    seq: &[u8],
    rollers: &mut (WindowRoller, WindowRoller),
    verts: &mut Vec<PackedKey>,
    trans: &mut Vec<PackedKey>,
) {
    rollers.0.reset();
    rollers.1.reset();
    for &b in seq {
        if !is_acgt_ascii(b) {
            rollers.0.reset();
            rollers.1.reset();
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        if let Some((key, _)) = rollers.0.push(code) {
            verts.push(key);
        }
        if let Some((key, _)) = rollers.1.push(code) {
            trans.push(key);
        }
    }
}

fn collect_pair_keys(
    r1: &[u8],
    r2: &[u8],
    sr: Option<&[u8]>,
    k: usize,
    verts: &mut Vec<PackedKey>,
    trans: &mut Vec<PackedKey>,
) {
    verts.clear();
    trans.clear();
    let mut rollers = (WindowRoller::new(k), WindowRoller::new(k + 1));
    scan_record_keys(r1, &mut rollers, verts, trans);
    scan_record_keys(r2, &mut rollers, verts, trans);
    if let Some(s) = sr {
        scan_record_keys(s, &mut rollers, verts, trans);
    }
    verts.sort_unstable();
    verts.dedup();
    trans.sort_unstable();
    trans.dedup();
}

/// Set on a collapsed transition tag when BOTH physical orientations
/// (`raw_is_rc == 0/1`) of the same canonical `(k+1)`-mer occur at the same
/// per-pair priority inside one pair (GPT-6.3 RC-symmetry closure item 1,
/// DUALSIGNAL_STRAND_REDTEAM_FINAL). An ambiguous tag still contributes
/// exactly one `count_at` vote per pair; its slot is only excluded from
/// strand-biased branch pruning, because neither strand attribution is
/// trustworthy. Priorities are `0..=2`, so bits `0..=6` stay reserved for
/// `(prio << 1) | raw_is_rc` and bit 7 is always free.
const STRAND_AMBIG_BIT: u8 = 0x80;

/// Pass 2 variant of [`collect_pair_keys`]: tags every transition observation
/// with `(prio << 1) | raw_is_rc` where `prio` is `0` for R1, `1` for R2 and
/// `2` for SR. Sorting by the full `(key, tag)` pair and collapsing each
/// same-key group onto its lowest tag keeps the exact `R1 > R2 > SR` per-pair
/// priority, so a super-read that happens to equal `RC(R2)` can never flip
/// R2's physical strand attribution (DUALSIGNAL_STRAND_SPEC §2).
fn scan_record_keys_stranded(
    seq: &[u8],
    prio: u8,
    rollers: &mut (WindowRoller, WindowRoller),
    verts: &mut Vec<PackedKey>,
    trans: &mut Vec<(PackedKey, u8)>,
) {
    rollers.0.reset();
    rollers.1.reset();
    for &b in seq {
        if !is_acgt_ascii(b) {
            rollers.0.reset();
            rollers.1.reset();
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        if let Some((key, _)) = rollers.0.push(code) {
            verts.push(key);
        }
        if let Some((key, raw_is_rc)) = rollers.1.push(code) {
            trans.push((key, (prio << 1) | (raw_is_rc as u8)));
        }
    }
}

/// Per-pair collapse of the `(prio << 1) | raw_is_rc` strand tags: each
/// same-key group keeps only its lowest `prio = tag >> 1`, and when BOTH
/// physical orientations (`raw_is_rc == 0/1`) occur at that same priority
/// inside the pair, the collapsed tag carries [`STRAND_AMBIG_BIT`]
/// (GPT-6.3 RC-symmetry closure item 1 of DUALSIGNAL_STRAND_REDTEAM_FINAL).
/// Exactly one observation per key per pair survives, so downstream
/// `count_at` votes are 100% preserved.
fn collect_pair_keys_with_strand(
    r1: &[u8],
    r2: &[u8],
    sr: Option<&[u8]>,
    k: usize,
    verts: &mut Vec<PackedKey>,
    trans: &mut Vec<(PackedKey, u8)>,
) {
    verts.clear();
    trans.clear();
    let mut rollers = (WindowRoller::new(k), WindowRoller::new(k + 1));
    scan_record_keys_stranded(r1, 0, &mut rollers, verts, trans);
    scan_record_keys_stranded(r2, 1, &mut rollers, verts, trans);
    if let Some(s) = sr {
        scan_record_keys_stranded(s, 2, &mut rollers, verts, trans);
    }
    verts.sort_unstable();
    verts.dedup();
    trans.sort_unstable();
    // In-place RC-symmetric same-priority collapse: the sorted tag order lets
    // one forward pass rewrite each same-key group onto its lowest priority,
    // flagging mixed forward/RC observations with `STRAND_AMBIG_BIT`.
    let mut write = 0usize;
    let mut read = 0usize;
    while read < trans.len() {
        let key = trans[read].0;
        let mut end = read + 1;
        while end < trans.len() && trans[end].0 == key {
            end += 1;
        }
        let lo = (trans[read].1 >> 1) << 1;
        let hi = lo | 1;
        let mut saw_fwd = false;
        let mut saw_rc = false;
        for &(group_key, tag) in &trans[read..end] {
            debug_assert_eq!(group_key, key);
            if tag == lo {
                saw_fwd = true;
            } else if tag == hi {
                saw_rc = true;
            }
        }
        let tag = if saw_fwd && saw_rc {
            lo | STRAND_AMBIG_BIT
        } else if saw_rc {
            hi
        } else {
            lo
        };
        trans[write] = (key, tag);
        write += 1;
        read = end;
    }
    trans.truncate(write);
}

struct WorkerScratch {
    verts: Vec<PackedKey>,
    trans: Vec<PackedKey>,
}

impl WorkerScratch {
    fn new() -> Self {
        Self {
            verts: Vec::with_capacity(1024),
            trans: Vec::with_capacity(1024),
        }
    }
}

/// Pass 2 scratch: transition keys carry the `(prio << 1) | raw_is_rc` strand
/// tag produced by `collect_pair_keys_with_strand`.
struct WorkerScratchStranded {
    verts: Vec<PackedKey>,
    trans: Vec<(PackedKey, u8)>,
}

impl WorkerScratchStranded {
    fn new() -> Self {
        Self {
            verts: Vec::with_capacity(1024),
            trans: Vec::with_capacity(1024),
        }
    }
}

struct ChunkShardKeys {
    verts: Vec<Vec<PackedKey>>,
    trans: Vec<Vec<(PackedKey, u8)>>,
}

impl ChunkShardKeys {
    fn new(shards: usize) -> Self {
        Self {
            verts: (0..shards).map(|_| Vec::new()).collect(),
            trans: (0..shards).map(|_| Vec::new()).collect(),
        }
    }

    fn clear(&mut self) {
        for v in self.verts.iter_mut() {
            v.clear();
        }
        for v in self.trans.iter_mut() {
            v.clear();
        }
    }
}

/// Pass 1: parallel per-pair canonical key scan with lock-free atomic
/// saturating counter updates on the single 1 GiB counting Bloom filter.
/// Final counter values are order-independent (commutative increments).
fn stream_pair_key_batches_bloom(
    pe_file: &mut File,
    sr_file: &mut File,
    k: usize,
    bloom: &AtomicCountingBloom2Bit,
) -> Result<u64> {
    let mut reader = PairBatchReader::open(pe_file, sr_file)?;
    let pair_count = reader.pair_count;
    let batch_cap = (pair_count.min(PAIR_BATCH_SIZE as u64) as usize).max(1);
    let mut records: Vec<PairRecord> = (0..batch_cap).map(|_| PairRecord::default()).collect();
    loop {
        let n = reader.fill_batch(&mut records)?;
        if n == 0 {
            break;
        }
        for wave in records[..n].chunks(PAR_WAVE_PAIRS) {
            wave.par_chunks(PAR_CHUNK_PAIRS)
                .for_each_init(WorkerScratch::new, |scratch, chunk| {
                    for rec in chunk {
                        let sr = if rec.has_sr {
                            Some(rec.sr.as_slice())
                        } else {
                            None
                        };
                        collect_pair_keys(
                            &rec.r1,
                            &rec.r2,
                            sr,
                            k,
                            &mut scratch.verts,
                            &mut scratch.trans,
                        );
                        for key in scratch.verts.iter() {
                            bloom.increment_parallel(key, k, KEY_KIND_VERTEX);
                        }
                        for key in scratch.trans.iter() {
                            bloom.increment_parallel(key, k + 1, KEY_KIND_TRANSITION);
                        }
                    }
                });
        }
    }
    reader.finish()?;
    Ok(pair_count)
}

/// Pass 2: parallel per-pair key scan routed by shard hash, then one
/// thread-private exact counting table per shard (disjoint key ownership).
/// Final exact counts are merged in canonical key order for bit-reproducibility.
/// Returns the pair count plus the per-shard-merged strand-ambiguous
/// transition vote counts as a `PackedKey -> u32` map (`[RT-ON-1]`,
/// `T2_SPEC` §1.2): same-priority forward/RC mixes collapsed by
/// [`collect_pair_keys_with_strand`] carry [`STRAND_AMBIG_BIT`] and are
/// counted per key here instead of feeding a biased forward/reverse vote
/// into the shard table, so [`build_exact_from_shards`] can settle them
/// order-independently and RC-symmetrically inside the unified sorted merge.
fn stream_pair_key_batches_exact(
    pe_file: &mut File,
    sr_file: &mut File,
    k: usize,
    bloom: &AtomicCountingBloom2Bit,
    shard_bits: u32,
    vtables: &mut [ExactCountTable],
    ttables: &mut [ExactCountTable],
    min_bloom_count: u8,
) -> Result<(u64, FxHashMap<PackedKey, u32>)> {
    let shards = vtables.len();
    let mut reader = PairBatchReader::open(pe_file, sr_file)?;
    let pair_count = reader.pair_count;
    let batch_cap = (pair_count.min(PAIR_BATCH_SIZE as u64) as usize).max(1);
    let mut records: Vec<PairRecord> = (0..batch_cap).map(|_| PairRecord::default()).collect();
    let mut chunk_outputs: Vec<ChunkShardKeys> = (0..PAR_CHUNK_SLOTS)
        .map(|_| ChunkShardKeys::new(shards))
        .collect();
    // Per-shard strand-ambiguous transition vote counts (tiny: 0..a few keys
    // per bacterial genome). Shard ownership is disjoint, so the parallel
    // fill is race-free without any locking.
    let mut ambig_count_shards: Vec<FxHashMap<PackedKey, u32>> =
        (0..shards).map(|_| FxHashMap::default()).collect();
    loop {
        let n = reader.fill_batch(&mut records)?;
        if n == 0 {
            break;
        }
        for wave in records[..n].chunks(PAR_WAVE_PAIRS) {
            let n_chunks = wave.len().div_ceil(PAR_CHUNK_PAIRS);
            let outs = &mut chunk_outputs[..n_chunks];
            wave.par_chunks(PAR_CHUNK_PAIRS)
                .zip(outs.par_iter_mut())
                .for_each_init(WorkerScratchStranded::new, |scratch, (chunk, out)| {
                    out.clear();
                    for rec in chunk {
                        let sr = if rec.has_sr {
                            Some(rec.sr.as_slice())
                        } else {
                            None
                        };
                        collect_pair_keys_with_strand(
                            &rec.r1,
                            &rec.r2,
                            sr,
                            k,
                            &mut scratch.verts,
                            &mut scratch.trans,
                        );
                        for &key in scratch.verts.iter() {
                            let s = shard_index(&key, shard_bits);
                            out.verts[s].push(key);
                        }
                        for &(key, tag) in scratch.trans.iter() {
                            let s = shard_index(&key, shard_bits);
                            out.trans[s].push((key, tag));
                        }
                    }
                });
            let outs_ref: &[ChunkShardKeys] = &*outs;
            vtables
                .par_iter_mut()
                .zip(ttables.par_iter_mut())
                .zip(ambig_count_shards.par_iter_mut())
                .enumerate()
                .try_for_each(|(s, ((vt, tt), ambig))| -> Result<()> {
                    for out in outs_ref.iter() {
                        for &key in out.verts[s].iter() {
                            if bloom.passes_min(&key, k, KEY_KIND_VERTEX, min_bloom_count) {
                                vt.increment(&key)?;
                            }
                        }
                        for &(key, tag) in out.trans[s].iter() {
                            if bloom.passes_min(&key, k + 1, KEY_KIND_TRANSITION, min_bloom_count) {
                                if (tag & STRAND_AMBIG_BIT) != 0 {
                                    // `[RT-ON-1]` (P0_HIGHK_FIX_SPEC §2): an
                                    // ambiguous observation must NOT feed a
                                    // biased forward/reverse vote into the
                                    // table; it is deferred into the per-key
                                    // ambiguous count and settled once,
                                    // canonically, after the shard merge.
                                    let cnt = ambig.entry(key).or_insert(0u32);
                                    *cnt = cnt.saturating_add(1);
                                } else {
                                    // Exact R1 > R2 > SR per-pair priority
                                    // (applied in
                                    // `collect_pair_keys_with_strand`)
                                    // decides the physical strand bit
                                    // carried in `tag`.
                                    tt.increment_strand(&key, (tag & 1) != 0)?;
                                }
                            }
                        }
                    }
                    Ok(())
                })?;
        }
    }
    reader.finish()?;
    // Canonical merge of the per-shard ambiguous vote counts: shard ownership
    // is already disjoint (each key lives in exactly one shard), but summing
    // keeps the merged counts canonical under any future re-sharding. The
    // map is unified into the merged exact table by
    // [`build_exact_from_shards`] (`T2_SPEC` §1.2).
    let mut ambig_counts: FxHashMap<PackedKey, u32> = FxHashMap::default();
    for map in ambig_count_shards {
        for (key, n) in map {
            let cnt = ambig_counts.entry(key).or_insert(0u32);
            *cnt = cnt.saturating_add(n);
        }
    }
    Ok((pair_count, ambig_counts))
}

// ---------------------------------------------------------------------------
// Immutable-count noise filter calibration (§2.3)
// ---------------------------------------------------------------------------

/// Result of histrogram-calibrated immutable-count noise filtering.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NoiseCalibration {
    pub c_mode: u32,
    pub valley: u32,
    pub upper_floor: u32,
    pub min_edge_sup: u32,
    pub fallback_reason: Option<&'static str>,
    pub hist_mass_n: u64,
    pub overflow_count: u64,
}

fn five_bin_means(hist: &[u64; 4096]) -> (Vec<u128>, Vec<u128>) {
    let mut d_sum = vec![0u128; 4096];
    let mut d_cnt = vec![0u128; 4096];
    for c in 2..=4094usize {
        let lo = c.saturating_sub(2).max(2);
        let hi = (c + 2).min(4094);
        let mut sum = 0u128;
        for v in lo..=hi {
            sum = sum.saturating_add(hist[v] as u128);
        }
        d_sum[c] = sum;
        d_cnt[c] = (hi - lo + 1) as u128;
    }
    (d_sum, d_cnt)
}

/// Calibrates `C_mode(k)`, raw first valley `V_k`, `U_k` and
/// `min_edge_sup(k)` from the exact transition support histogram.
///
/// `U_k = 2` for ultra-low-depth datasets (`C_mode < 30`, protecting 10-25x
/// data), otherwise `U_k = max(3, floor(0.10 * C_mode))`.  Then
/// `min_edge_sup(k) = clamp(V_k, 2, U_k)`.
pub fn calibrate_noise_histogram(hist: &[u64; 4096]) -> NoiseCalibration {
    let mut n_u128 = 0u128;
    for &v in hist[2..=4094].iter() {
        n_u128 = n_u128.saturating_add(v as u128);
    }
    let overflow_count = hist[4095];
    let f_u128 = overflow_count as u128;
    let denom = n_u128.saturating_add(f_u128);

    let mut c_mode = 0usize;
    let mut best_weight = 0u128;
    for c in 3..=4094usize {
        let weight = (hist[c] as u128).saturating_mul(c as u128);
        if weight > best_weight {
            best_weight = weight;
            c_mode = c;
        }
    }

    let upper_floor = if c_mode < 30 {
        2u32
    } else {
        (c_mode / 10).max(3) as u32
    };

    let fallback = |reason: &'static str, valley: u32| NoiseCalibration {
        c_mode: c_mode as u32,
        valley,
        upper_floor,
        min_edge_sup: valley.clamp(2, upper_floor.max(2)),
        fallback_reason: Some(reason),
        hist_mass_n: u64::try_from(n_u128).unwrap_or(u64::MAX),
        overflow_count,
    };

    if n_u128 == 0 && overflow_count == 0 {
        return fallback("EMPTY", 2);
    }
    if denom > 0 && 10u128.saturating_mul(f_u128) > 9u128.saturating_mul(denom) {
        return fallback("OVERFLOW_DOMINATED", 2);
    }
    if n_u128 < 1000 || c_mode < 8 || hist[c_mode] < 10 {
        return fallback("INSUFFICIENT", 2);
    }

    let (d_sum, d_cnt) = five_bin_means(hist);
    let d_gt = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) > d_sum[b].saturating_mul(d_cnt[a])
    };
    let d_eq = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) == d_sum[b].saturating_mul(d_cnt[a])
    };
    let d_lt = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) < d_sum[b].saturating_mul(d_cnt[a])
    };

    let flat_end = 64usize.min(c_mode);
    let mut min_idx = 2usize;
    let mut max_idx = 2usize;
    for c in 3..=flat_end {
        if d_lt(c, min_idx) {
            min_idx = c;
        }
        if d_gt(c, max_idx) {
            max_idx = c;
        }
    }
    let is_flat = if d_sum[max_idx] == 0 {
        true
    } else {
        let smax = d_sum[max_idx];
        let cmax = d_cnt[max_idx];
        let smin = d_sum[min_idx];
        let cmin = d_cnt[min_idx];
        let diff_num = smax
            .saturating_mul(cmin)
            .saturating_sub(smin.saturating_mul(cmax));
        let lhs = 100u128.saturating_mul(diff_num);
        let rhs = 5u128.saturating_mul(smax).saturating_mul(cmin);
        lhs <= rhs
    };
    if is_flat {
        return fallback("FLAT", 2);
    }

    let scan_end = 32usize.min(c_mode.saturating_sub(1));
    let mut found: Option<usize> = None;
    if scan_end >= 3 {
        for c in 3..=scan_end {
            if !d_gt(c - 1, c) {
                continue;
            }
            let mut j = c;
            while j + 1 < c_mode && d_eq(j + 1, c) {
                j += 1;
            }
            if j + 1 < 4096 && d_gt(j + 1, c) && d_lt(c, 2) {
                found = Some(c);
                break;
            }
        }
    }
    match found {
        Some(v) => {
            let valley = v as u32;
            NoiseCalibration {
                c_mode: c_mode as u32,
                valley,
                upper_floor,
                min_edge_sup: valley.clamp(2, upper_floor.max(2)),
                fallback_reason: None,
                hist_mass_n: u64::try_from(n_u128).unwrap_or(u64::MAX),
                overflow_count,
            }
        }
        None => fallback("NO_VALLEY", 2),
    }
}

/// Subordinate-port predicate (§2.3) using integer arithmetic.
#[inline]
pub fn is_subordinate_edge(support: u32, s_alt: u32) -> bool {
    if s_alt < 20 {
        return false;
    }
    if support <= 2 {
        return true;
    }
    (support as u128) * 100 <= 3u128 * (s_alt as u128)
}

// ---------------------------------------------------------------------------
// Public configuration / outcome types
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SeedExtractConfig {
    pub bloom_bytes: usize,
    pub min_calib_vertices: usize,
    pub max_exact_slots_per_kind: usize,
    /// Test-only schedule override. `None` uses the frozen production schedule
    /// `[51, 81, 127]` (capped at k=127).
    pub k_schedule_override: Option<Vec<usize>>,
}

impl Default for SeedExtractConfig {
    fn default() -> Self {
        Self {
            bloom_bytes: DEFAULT_BLOOM_BYTES,
            min_calib_vertices: DEFAULT_MIN_CALIB_VERTICES,
            max_exact_slots_per_kind: DEFAULT_MAX_EXACT_SLOTS_PER_KIND,
            k_schedule_override: None,
        }
    }
}

impl SeedExtractConfig {
    pub fn for_tests() -> Self {
        Self {
            bloom_bytes: 4 * 1024 * 1024,
            min_calib_vertices: 50,
            max_exact_slots_per_kind: 1usize << 20,
            k_schedule_override: None,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SeedRecord {
    pub seq: Vec<u8>,
    pub is_circular: bool,
    pub source_k: usize,
    pub closure_support: u32,
}

#[derive(Clone, Debug, Default)]
pub struct SeedKTelemetry {
    pub k: usize,
    pub bloom_occ: f64,
    pub bloom_nonzero: usize,
    pub candidates: usize,
    pub exact_singletons_removed: usize,
    pub retained_v: usize,
    pub retained_e: usize,
    pub c_mode: u32,
    pub valley: u32,
    pub min_edge_sup: u32,
    pub noise_fallback: Option<&'static str>,
    pub removed_abs: usize,
    pub removed_sub: usize,
    pub removed_strand_bias: usize,
    pub removed_tips: usize,
    pub c1: Option<u32>,
    pub calib_vertices: usize,
    pub calib_ok: bool,
    pub seeds_ge1k: usize,
    pub circles: usize,
    pub islands_500_999: usize,
    pub collapsed_bubbles: usize,
    pub bubbles_rej_depth: usize,
    pub bubbles_rej_ratio: usize,
    pub bubbles_rej_edit: usize,
    /// Final merged transition-table capacity (`P0_HIGHK_FIX_SPEC` §1
    /// telemetry; after canonical `merged_cap` doubling).
    pub table_cap_final: usize,
    /// Total bounded `grow_double()` rehashes across all vertex + transition
    /// Pass 2 shards.
    pub rehash_count: u64,
}

#[derive(Clone, Debug)]
pub struct SeedExtractOutcome {
    pub schedule: Vec<usize>,
    pub median_mate_len: usize,
    pub seeds: Vec<SeedRecord>,
    pub isolated_islands: Vec<SeedRecord>,
    pub per_k: Vec<SeedKTelemetry>,
}

// ---------------------------------------------------------------------------
// Internal candidate representation and admission / extraction helpers
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct Candidate {
    k: usize,
    seq: Vec<u8>,
    depth: Vec<u32>,
    c1: u32,
    is_circle: bool,
    closure_support: u32,
    start_branch: Option<PackedKey>,
    end_branch: Option<PackedKey>,
    source_path_id: u64,
    source_start: usize,
    source_end: usize,
}

#[derive(Clone, Debug)]
struct RawPath {
    seq: Vec<u8>,
    start_branch: Option<PackedKey>,
    end_branch: Option<PackedKey>,
    source_path_id: u64,
}

fn lower_median_copy(values: &[u32]) -> u32 {
    if values.is_empty() {
        return 0;
    }
    let mut tmp = values.to_vec();
    let idx = (tmp.len() - 1) / 2;
    let (_, med, _) = tmp.select_nth_unstable(idx);
    *med
}

fn linear_admission(seq_len: usize, depth: &[u32], k: usize, c1: u32, min_len: usize) -> bool {
    if seq_len < min_len || c1 == 0 || depth.len() != seq_len + 1 - k {
        return false;
    }
    if depth.is_empty() || depth.iter().any(|&d| d == 0) {
        return false;
    }
    let c1_128 = c1 as u128;

    let n = depth.len();
    let med = lower_median_copy(depth) as u128;
    // Overall median in [med_lo_100/100, 1.85] * C1. The lower bound keeps the
    // classic 0.45 * C1 floor but relaxes it to at most the larger of 15x and
    // 0.25 * C1, so low-GC contigs with globally depressed coverage still pass
    // while 2x collapsed repeats remain strictly rejected.
    let med_lo_100 = (45 * c1_128).min(1500u128.max(25 * c1_128));
    if med * 100 < med_lo_100 || med * 100 > 185 * c1_128 {
        return false;
    }

    // 100-vertex chunk lower bound: classic 0.35 * C1 relaxed to at most the
    // larger of 12x and 0.20 * C1 for low-GC depth skew.
    let blk_lo_100 = (35 * c1_128).min(1200u128.max(20 * c1_128));
    // Require >= 85% of nonoverlapping 100-vertex interior blocks to have
    // lower-median in [blk_lo_100/100, 1.95] * C1, so localized end-taper or short GC
    // dips never discard an entire branch-free chromosome seed.
    let margin = (k / 2).min(n / 4);
    let inner = if n > 2 * margin + 100 {
        &depth[margin..n - margin]
    } else {
        depth
    };
    if inner.len() >= 100 {
        let mut total_blocks = 0usize;
        let mut ok_blocks = 0usize;
        for chunk in inner.chunks(100) {
            if chunk.len() < 50 {
                continue;
            }
            total_blocks += 1;
            let bm = lower_median_copy(chunk) as u128;
            if bm * 100 >= blk_lo_100 && bm * 100 <= 195 * c1_128 {
                ok_blocks += 1;
            }
        }
        if total_blocks > 0 && (ok_blocks as u128) * 100 < 85u128 * (total_blocks as u128) {
            return false;
        }
    }

    // >= 80% of vertices in [vtx_lo_100/100, 2.25] * C1. The vertex lower bound
    // never exceeds the chunk bound, so low-GC 600x contigs sitting at
    // 0.22-0.24 * C1 do not fail the 80% vertex gate while the upper bound
    // stays strictly frozen.
    let vtx_lo_100 = blk_lo_100.min(25 * c1_128);
    let mut within = 0usize;
    for &d in depth {
        let d = d as u128;
        if d * 100 >= vtx_lo_100 && d * 100 <= 225 * c1_128 {
            within += 1;
        }
    }
    if (within as u128) * 100 < 80u128 * (n as u128) {
        return false;
    }
    true
}

// ---------------------------------------------------------------------------
// Minimal rotation (Booth) for circular sequences
// ---------------------------------------------------------------------------

pub fn minimal_rotation(s: &[u8]) -> Vec<u8> {
    let n = s.len();
    if n == 0 {
        return Vec::new();
    }
    let mut i = 0usize;
    let mut j = 1usize;
    let mut k = 0usize;
    while i < n && j < n && k < n {
        let a = s[(i + k) % n];
        let b = s[(j + k) % n];
        if a == b {
            k += 1;
            continue;
        }
        if a > b {
            i = i + k + 1;
            if i <= j {
                i = j + 1;
            }
        } else {
            j = j + k + 1;
            if j <= i {
                j = i + 1;
            }
        }
        k = 0;
    }
    let start = i.min(j) % n;
    (0..n).map(|x| s[(start + x) % n]).collect()
}

fn circle_blocks_ok(depths: &[u32], component_median: u32) -> bool {
    let n = depths.len();
    if n < 100 {
        return false;
    }
    let mut sorted: Vec<u32> = depths[..100].to_vec();
    sorted.sort_unstable();
    let check = |m: u32| -> bool {
        let m = m as u64;
        let cm = component_median as u64;
        m * 2 >= cm && m * 2 <= 3 * cm
    };
    if !check(sorted[49]) {
        return false;
    }
    for start in 1..n {
        let old = depths[start - 1];
        let Ok(pos) = sorted.binary_search(&old) else {
            return false;
        };
        sorted.remove(pos);
        let newv = depths[(start + 99) % n];
        let ins = sorted.binary_search(&newv).unwrap_or_else(|e| e);
        sorted.insert(ins, newv);
        if !check(sorted[49]) {
            return false;
        }
    }
    true
}

// Graph bit helpers
#[inline]
fn bit_get(words: &[u64], idx: usize) -> bool {
    (words[idx >> 6] >> (idx & 63)) & 1 != 0
}

#[inline]
fn bit_set(words: &mut [u64], idx: usize) {
    words[idx >> 6] |= 1u64 << (idx & 63);
}

#[inline]
fn flip_state(state: u32) -> u32 {
    state ^ 1
}

struct TransitionPorts {
    state_p: u32,
    state_s: u32,
    palindromic: bool,
}

/// Typed classification of transition-port decode failures.
///
/// `MissingVertex` marks a port key absent from the exact vertex table
/// (skippable in the `min_bloom_count > 2` noise-filter passes); `Invariant`
/// marks a graph invariant breach (slot out of range / vertex depth < 2) and
/// must always propagate as a hard error.
#[derive(Debug, PartialEq, Eq)]
enum TransitionPortError {
    MissingVertex(&'static str),
    Invariant(&'static str),
}

impl TransitionPortError {
    /// Exact legacy error string, preserved verbatim for the `anyhow`
    /// delegation path in [`decode_transition_ports`].
    fn message(&self) -> &'static str {
        match self {
            TransitionPortError::MissingVertex(msg) => msg,
            TransitionPortError::Invariant(msg) => msg,
        }
    }
}

/// Typed variant of [`decode_transition_ports`]: distinguishes a missing
/// endpoint vertex (skippable noise) from an invariant breach (hard error).
fn decode_transition_ports_typed(
    tkey: &PackedKey,
    k: usize,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
) -> std::result::Result<TransitionPorts, TransitionPortError> {
    let prefix = tkey.shift_right2_copy();
    let suffix = tkey.masked_copy(k);
    let comp_b = 3 - tkey.low_base();
    let rc_p = revcomp_key(&prefix, k);
    let rc_s = {
        let mut r = rc_p.shift_right2_copy();
        r.set_base_at_bitpos(2 * (k - 1), comp_b);
        r.mask_to_bits(k);
        r
    };
    let (canon_p, orient_p) = if rc_p < prefix {
        (rc_p, 1u32)
    } else {
        (prefix, 0u32)
    };
    let (canon_s, orient_s) = if rc_s < suffix {
        (rc_s, 1u32)
    } else {
        (suffix, 0u32)
    };
    let slot_p = vtable
        .find(&canon_p)
        .ok_or(TransitionPortError::MissingVertex(
            "internal graph inconsistency: missing prefix vertex",
        ))?;
    let vid_p = *slot_to_vid
        .get(slot_p)
        .ok_or(TransitionPortError::Invariant(
            "internal graph inconsistency: prefix slot out of range",
        ))?;
    if vid_p == u32::MAX {
        return Err(TransitionPortError::Invariant(
            "internal graph inconsistency: prefix vertex has depth < 2",
        ));
    }
    let slot_s = vtable
        .find(&canon_s)
        .ok_or(TransitionPortError::MissingVertex(
            "internal graph inconsistency: missing suffix vertex",
        ))?;
    let vid_s = *slot_to_vid
        .get(slot_s)
        .ok_or(TransitionPortError::Invariant(
            "internal graph inconsistency: suffix slot out of range",
        ))?;
    if vid_s == u32::MAX {
        return Err(TransitionPortError::Invariant(
            "internal graph inconsistency: suffix vertex has depth < 2",
        ));
    }
    let mut rc_t = rc_p;
    rc_t.set_base_at_bitpos(2 * k, comp_b);
    rc_t.mask_to_bits(k + 1);
    let palindromic = *tkey == rc_t;
    Ok(TransitionPorts {
        state_p: vid_p * 2 + orient_p,
        state_s: vid_s * 2 + orient_s,
        palindromic,
    })
}

fn decode_transition_ports(
    tkey: &PackedKey,
    k: usize,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
) -> Result<TransitionPorts> {
    decode_transition_ports_typed(tkey, k, vtable, slot_to_vid)
        .map_err(|e| anyhow::anyhow!("{}", e.message()))
}

struct OrientedEdge {
    slot: usize,
    next_state: u32,
    next_kmer: PackedKey,
    next_rc: PackedKey,
    /// True when the raw (k+1)-mer equals its own reverse complement
    /// (`t == rc_t`); palindromic transitions are their own twin port and are
    /// never eligible for strand-biased branch pruning.
    palindromic: bool,
}

#[allow(clippy::too_many_arguments)]
fn oriented_out_edge(
    current_kmer: &PackedKey,
    current_rc: &PackedKey,
    k: usize,
    base: u8,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    removed: &[u64],
) -> Result<Option<OrientedEdge>> {
    let mut t = *current_kmer;
    t.shift_left2_or(base);
    t.mask_to_bits(k + 1);
    let comp_b = 3 - base;
    let mut rc_t = *current_rc;
    rc_t.set_base_at_bitpos(2 * k, comp_b);
    rc_t.mask_to_bits(k + 1);
    let canon_t = if rc_t < t { rc_t } else { t };
    let palindromic = t == rc_t;
    let Some(slot) = ttable.find(&canon_t) else {
        return Ok(None);
    };
    if ttable.count_at(slot) < 2 || bit_get(removed, slot) {
        return Ok(None);
    }
    // Next suffix k-mer is the low k bases of t; its RC is derivable from rcK.
    let next_kmer = t.masked_copy(k);
    let mut next_rc = current_rc.shift_right2_copy();
    next_rc.set_base_at_bitpos(2 * (k - 1), comp_b);
    next_rc.mask_to_bits(k);
    let (canon_s, orient_s) = if next_rc < next_kmer {
        (next_rc, 1u32)
    } else {
        (next_kmer, 0u32)
    };
    let Some(vslot) = vtable.find(&canon_s) else {
        bail!("internal graph inconsistency: transition suffix vertex missing");
    };
    let vid = *slot_to_vid
        .get(vslot)
        .ok_or_else(|| anyhow::anyhow!("internal graph inconsistency: suffix slot out of range"))?;
    ensure!(
        vid != u32::MAX,
        "internal graph inconsistency: suffix vertex depth < 2"
    );
    Ok(Some(OrientedEdge {
        slot,
        next_state: vid * 2 + orient_s,
        next_kmer,
        next_rc,
        palindromic,
    }))
}

fn canonicalize_seq(
    seq: Vec<u8>,
    start_branch: Option<PackedKey>,
    end_branch: Option<PackedKey>,
) -> (Vec<u8>, Option<PackedKey>, Option<PackedKey>) {
    let rc = reverse_complement_ascii(&seq);
    if rc < seq {
        (rc, end_branch, start_branch)
    } else {
        (seq, start_branch, end_branch)
    }
}

fn for_each_canonical_kmer<F: FnMut(PackedKey)>(seq: &[u8], k: usize, mut f: F) {
    let mut roller = WindowRoller::new(k);
    for &b in seq.iter() {
        if !is_acgt_ascii(b) {
            roller.reset();
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        if let Some((key, _)) = roller.push(code) {
            f(key);
        }
    }
}

fn canonical_kmers_unique(seq: &[u8], k: usize) -> bool {
    let mut seen: FxHashSet<PackedKey> = FxHashSet::default();
    let mut roller = WindowRoller::new(k);
    let mut windows = 0usize;
    for &b in seq.iter() {
        if !is_acgt_ascii(b) {
            roller.reset();
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        if let Some((key, _)) = roller.push(code) {
            windows += 1;
            if !seen.insert(key) {
                return false;
            }
        }
    }
    seq.len() >= k && windows == seq.len() + 1 - k
}

/// Builds the ordered vertex-depth array for `seq` from `vtable` while
/// simultaneously rejecting any repeated canonical k-mer via dense stamps.
fn depth_and_unique_for_seq(
    seq: &[u8],
    k: usize,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    visit_marks: &mut [u32],
    visit_gen: &mut u32,
) -> Result<Option<Vec<u32>>> {
    if seq.len() < k {
        return Ok(None);
    }
    *visit_gen = visit_gen.wrapping_add(1);
    if *visit_gen == 0 {
        visit_marks.fill(0);
        *visit_gen = 1;
    }
    let gen = *visit_gen;
    let mut depth = Vec::with_capacity(seq.len() + 1 - k);
    let mut roller = WindowRoller::new(k);
    let mut failed = false;
    for &b in seq.iter() {
        if !is_acgt_ascii(b) {
            roller.reset();
            failed = true;
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        if let Some((key, _)) = roller.push(code) {
            if failed {
                return Ok(None);
            }
            let Some(slot) = vtable.find(&key) else {
                return Ok(None);
            };
            let vid = slot_to_vid[slot];
            if vid == u32::MAX {
                return Ok(None);
            }
            let idx = vid as usize;
            if idx >= visit_marks.len() || visit_marks[idx] == gen {
                return Ok(None);
            }
            visit_marks[idx] = gen;
            depth.push(vtable.count_at(slot));
        }
    }
    if failed || depth.len() != seq.len() + 1 - k {
        return Ok(None);
    }
    Ok(Some(depth))
}

// ---------------------------------------------------------------------------
// Per-k extraction
// ---------------------------------------------------------------------------

struct PerKProcessed {
    telemetry: SeedKTelemetry,
    candidates: Vec<Candidate>,
    islands: Vec<SeedRecord>,
}

#[allow(clippy::too_many_arguments)]
fn walk_linear_path(
    k: usize,
    start_vid: u32,
    initial_base: u8,
    kmer0: PackedKey,
    rc0: PackedKey,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    vid_slot: &[u32],
    removed: &[u64],
    consumed: &mut [u64],
    outdeg: &[u8],
    indeg: &[u8],
    visit_marks: &mut [u32],
    visit_generation: &mut u32,
) -> Result<RawPath> {
    *visit_generation = visit_generation.wrapping_add(1);
    if *visit_generation == 0 {
        visit_marks.fill(0);
        *visit_generation = 1;
    }
    let stamp = *visit_generation;
    let start_key = vtable.key_at(vid_slot[start_vid as usize] as usize);
    let mut seq = packed_to_ascii(&kmer0, k);
    visit_marks[start_vid as usize] = stamp;

    let mut state: u32;
    let mut cur_kmer = kmer0;
    let mut cur_rc = rc0;
    let mut next_base = Some(initial_base);
    let mut end_nonunit = false;
    let mut end_vid = start_vid;

    loop {
        let (base, edge) = if let Some(b) = next_base.take() {
            match oriented_out_edge(
                &cur_kmer,
                &cur_rc,
                k,
                b,
                ttable,
                vtable,
                slot_to_vid,
                removed,
            )? {
                Some(e) => (b, e),
                None => break,
            }
        } else {
            let mut found: Option<(u8, OrientedEdge)> = None;
            for b in 0..4u8 {
                if let Some(e) = oriented_out_edge(
                    &cur_kmer,
                    &cur_rc,
                    k,
                    b,
                    ttable,
                    vtable,
                    slot_to_vid,
                    removed,
                )? {
                    if found.is_some() {
                        bail!("internal graph inconsistency: unit-degree vertex has >1 surviving outgoing transition");
                    }
                    found = Some((b, e));
                }
            }
            match found {
                Some(x) => x,
                None => break,
            }
        };

        if bit_get(consumed, edge.slot) {
            break;
        }
        let next_vid = edge.next_state / 2;
        if visit_marks[next_vid as usize] == stamp {
            // Forbidden repeated internal vertex: stop without traversing.
            break;
        }
        bit_set(consumed, edge.slot);
        seq.push(TWO_BIT_TO_ASCII[base as usize]);
        visit_marks[next_vid as usize] = stamp;
        state = edge.next_state;
        end_vid = next_vid;
        cur_kmer = edge.next_kmer;
        cur_rc = edge.next_rc;
        if indeg[state as usize] != 1 || outdeg[state as usize] != 1 {
            end_nonunit = true;
            break;
        }
    }

    let end_branch = if end_nonunit {
        Some(vtable.key_at(vid_slot[end_vid as usize] as usize))
    } else {
        None
    };
    let _ = vid_slot;
    Ok(RawPath {
        seq,
        start_branch: Some(start_key),
        end_branch,
        source_path_id: 0,
    })
}

/// Strand-biased branch pruning (DUALSIGNAL_STRAND_SPEC §2 / GPT-6.3
/// REDTEAM_PRE amendments): at every canonically-ordered branch port with two
/// or more surviving outgoing transitions, a non-palindromic strongest branch
/// whose weaker strand still carries `min_m >= 3` and `min_m * 4 >= tot_m`
/// may excise strictly dominated, extremely single-strand-biased minority
/// branches. All decisions read the immutable current `removed` mask; accepted
/// slots are collected in `sb_removed` and applied atomically with canonical
/// dedup, so 4t == 8t bit-determinism is preserved.
///
/// GPT-6.3 RC-symmetry closure: a port whose strongest branch, or whose
/// candidate minority branch, carries a strand-ambiguous tag (same-priority
/// forward/RC mix, tracked in `ambig_slots`) is skipped entirely, so a
/// mixed-signal transition can neither anchor nor be excised by a strand
/// dominance decision under either input orientation.
#[allow(clippy::too_many_arguments)]
fn prune_strand_biased_branches(
    k: usize,
    noise: &NoiseCalibration,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    vid_slot: &[u32],
    ambig_slots: &FxHashSet<usize>,
    removed: &mut [u64],
    outdeg: &mut [u8],
    indeg: &mut [u8],
    used_vertex: &mut [bool],
    retained_e: &mut usize,
    retained_v: &mut usize,
) -> Result<usize> {
    let num_vertices = used_vertex.len();
    let bit_words = removed.len();
    let mut vid_order: Vec<u32> = (0..num_vertices as u32).collect();
    vid_order.sort_by_key(|&v| vtable.key_at(vid_slot[v as usize] as usize));
    let mut sb_removed: Vec<u64> = vec![0u64; bit_words];
    let mut removed_strand_bias = 0usize;

    // GPT-6.3 repeat-depth safeguard: only trust the C1/C_mode calibration
    // (and its 1.55x repeat ceiling) when the histogram calibration itself is
    // reliable; otherwise pure strand-bias geometry decides.
    let calib_reliable = noise.c_mode >= 10
        && !matches!(
            noise.fallback_reason,
            Some("EMPTY" | "OVERFLOW_DOMINATED" | "FLAT" | "INSUFFICIENT")
        );
    let c_cap: u64 = (noise.c_mode as u64 * 155) / 100;

    for vid in vid_order {
        for orient in 0..2u32 {
            let si = (vid * 2 + orient) as usize;
            if outdeg[si] < 2 {
                continue;
            }
            let canon_key = vtable.key_at(vid_slot[vid as usize] as usize);
            let rc_key = revcomp_key(&canon_key, k);
            let (kmer0, rc0) = if orient == 0 {
                (canon_key, rc_key)
            } else {
                (rc_key, canon_key)
            };
            // Surviving outgoing edges in base order (ties keep lowest base).
            let mut edges: Vec<OrientedEdge> = Vec::new();
            for b in 0..4u8 {
                if let Some(edge) =
                    oriented_out_edge(&kmer0, &rc0, k, b, ttable, vtable, slot_to_vid, removed)?
                {
                    edges.push(edge);
                }
            }
            if edges.len() < 2 {
                continue;
            }
            let mut main_idx = 0usize;
            for (i, edge) in edges.iter().enumerate() {
                if ttable.count_at(edge.slot) > ttable.count_at(edges[main_idx].slot) {
                    main_idx = i;
                }
            }
            if edges[main_idx].palindromic {
                continue;
            }
            if ambig_slots.contains(&edges[main_idx].slot) {
                continue;
            }
            let (f_m, r_m) = ttable.strand_counts_at(edges[main_idx].slot);
            let tot_m = f_m as u64 + r_m as u64;
            let min_m = f_m.min(r_m) as u64;
            if !(min_m >= 3 && min_m * 4 >= tot_m) {
                continue;
            }
            let d_u = vtable.count_at(vid_slot[vid as usize] as usize) as u64;
            if calib_reliable && d_u > c_cap {
                continue;
            }
            for (oi, e_other) in edges.iter().enumerate() {
                if oi == main_idx || e_other.slot == edges[main_idx].slot {
                    continue;
                }
                if e_other.palindromic {
                    continue;
                }
                if ambig_slots.contains(&e_other.slot) {
                    continue;
                }
                let (f_o, r_o) = ttable.strand_counts_at(e_other.slot);
                let tot_o = f_o as u64 + r_o as u64;
                let min_o = f_o.min(r_o) as u64;
                // GPT-6.3 strict dominance: a strict (not exact) 2:1 minority
                // is required, so exact 2:1 collapsed repeats survive.
                if tot_o * 2 >= tot_m {
                    continue;
                }
                if calib_reliable && tot_m + tot_o > c_cap {
                    continue;
                }
                let biased = (min_o == 0 && tot_o >= 6)
                    || (min_o == 0 && tot_o == 5 && tot_o * 4 <= tot_m)
                    || (min_o <= 1 && tot_o >= 12 && min_o * 20 < tot_o);
                if biased {
                    bit_set(&mut sb_removed, e_other.slot);
                }
            }
        }
    }

    // Atomic apply with canonical dedup: each newly removed transition slot
    // decrements `retained_e` exactly once (`recompute_degrees_and_vertices`
    // only refreshes `retained_v`).
    for slot in 0..ttable.capacity() {
        if bit_get(&sb_removed, slot) && !bit_get(removed, slot) {
            bit_set(removed, slot);
            *retained_e = (*retained_e).saturating_sub(1);
            removed_strand_bias += 1;
        }
    }
    if removed_strand_bias > 0 {
        recompute_degrees_and_vertices(
            k,
            ttable,
            vtable,
            slot_to_vid,
            removed,
            outdeg,
            indeg,
            used_vertex,
            retained_v,
        )?;
    }
    Ok(removed_strand_bias)
}

/// Four-lock dead-end short tip cleanup (§1.1 of BREAKTHROUGH_R1_SPEC):
/// Canonically ordered vertex scan with simultaneous immutable marking, dual
/// orientations, strict dominance (`5 * sup < s_main`), strict dead-end walk
/// bounded by `k - 1` steps without crossing merges/cycles/forks, and atomic
/// removal into `removed` followed by degree/vertex recomputation.
#[allow(clippy::too_many_arguments)]
fn prune_dead_end_short_tips(
    k: usize,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    vid_slot: &[u32],
    removed: &mut [u64],
    outdeg: &mut [u8],
    indeg: &mut [u8],
    used_vertex: &mut [bool],
    retained_e: &mut usize,
    retained_v: &mut usize,
) -> Result<usize> {
    let num_vertices = used_vertex.len();
    let bit_words = removed.len();
    let mut vid_order: Vec<u32> = (0..num_vertices as u32).collect();
    vid_order.sort_by_key(|&v| vtable.key_at(vid_slot[v as usize] as usize));
    let mut tip_removed: Vec<u64> = vec![0u64; bit_words];
    let mut removed_tips = 0usize;

    for vid in vid_order {
        for orient in 0..2u32 {
            let si = (vid * 2 + orient) as usize;
            if outdeg[si] < 2 {
                continue;
            }
            let canon_key = vtable.key_at(vid_slot[vid as usize] as usize);
            let rc_key = revcomp_key(&canon_key, k);
            let (kmer0, rc0) = if orient == 0 {
                (canon_key, rc_key)
            } else {
                (rc_key, canon_key)
            };
            let mut branches: Vec<OrientedEdge> = Vec::new();
            let mut s_main = 0u32;
            for b in 0..4u8 {
                if let Some(edge) =
                    oriented_out_edge(&kmer0, &rc0, k, b, ttable, vtable, slot_to_vid, removed)?
                {
                    let sup = ttable.count_at(edge.slot);
                    if sup > s_main {
                        s_main = sup;
                    }
                    branches.push(edge);
                }
            }
            for e0 in branches {
                let sup = ttable.count_at(e0.slot);
                // Lock 1: strict dominance in exact integer form
                // (`sup < 0.20 * s_main && s_main >= 5 * sup`).
                if 5u64 * (sup as u64) >= (s_main as u64) {
                    continue;
                }
                let mut branch_slots: Vec<usize> = vec![e0.slot];
                let mut cur_state = e0.next_state;
                let mut cur_kmer = e0.next_kmer;
                let mut cur_rc = e0.next_rc;
                let mut steps = 1usize;
                let mut seen_vids: FxHashSet<u32> = FxHashSet::default();
                seen_vids.insert(vid);
                // Lock 2 & 3: strict dead-end path within <= k - 1 steps,
                // never crossing a merge, cycle, fork, or >= k path.
                let accepted = loop {
                    let cs = cur_state as usize;
                    if indeg[cs] != 1 {
                        break false;
                    }
                    if !seen_vids.insert(cur_state / 2) {
                        break false;
                    }
                    let od = outdeg[cs];
                    if od == 0 {
                        break true;
                    }
                    if od >= 2 || steps == k - 1 {
                        break false;
                    }
                    let mut next_edge: Option<OrientedEdge> = None;
                    for b in 0..4u8 {
                        if let Some(edge) = oriented_out_edge(
                            &cur_kmer,
                            &cur_rc,
                            k,
                            b,
                            ttable,
                            vtable,
                            slot_to_vid,
                            removed,
                        )? {
                            if next_edge.is_some() {
                                next_edge = None;
                                break;
                            }
                            next_edge = Some(edge);
                        }
                    }
                    let Some(edge) = next_edge else {
                        break false;
                    };
                    branch_slots.push(edge.slot);
                    cur_state = edge.next_state;
                    cur_kmer = edge.next_kmer;
                    cur_rc = edge.next_rc;
                    steps += 1;
                };
                if accepted {
                    // Lock 4: atomic removal of the complete dead-end path.
                    for slot in branch_slots.into_iter() {
                        bit_set(&mut tip_removed, slot);
                    }
                    removed_tips += 1;
                }
            }
        }
    }

    // Atomically OR accepted tips into the global removal mask.
    for slot in 0..ttable.capacity() {
        if bit_get(&tip_removed, slot) && !bit_get(removed, slot) {
            bit_set(removed, slot);
            *retained_e = (*retained_e).saturating_sub(1);
        }
    }
    recompute_degrees_and_vertices(
        k,
        ttable,
        vtable,
        slot_to_vid,
        removed,
        outdeg,
        indeg,
        used_vertex,
        retained_v,
    )?;
    Ok(removed_tips)
}

/// Shared single-pass recomputation of oriented degrees, used-vertex flags and
/// the retained-vertex counter from the current `removed` transition mask.
/// Used by `process_k`, `prune_dead_end_short_tips` and
/// `collapse_simple_1x_bubbles` so every graph-mutation path applies identical
/// degree/vertex semantics (including the non-palindromic twin ports).
#[allow(clippy::too_many_arguments)]
fn recompute_degrees_and_vertices(
    k: usize,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    removed: &[u64],
    outdeg: &mut [u8],
    indeg: &mut [u8],
    used_vertex: &mut [bool],
    retained_v: &mut usize,
) -> Result<()> {
    outdeg.fill(0);
    indeg.fill(0);
    used_vertex.fill(false);
    for slot in 0..ttable.capacity() {
        let s = ttable.count_at(slot);
        if s < 2 || bit_get(removed, slot) {
            continue;
        }
        let tkey = ttable.key_at(slot);
        let ports = decode_transition_ports(&tkey, k, vtable, slot_to_vid)?;
        let sp = ports.state_p as usize;
        let ss = ports.state_s as usize;
        outdeg[sp] = outdeg[sp].saturating_add(1);
        indeg[ss] = indeg[ss].saturating_add(1);
        used_vertex[sp / 2] = true;
        used_vertex[ss / 2] = true;
        if !ports.palindromic {
            let twin_p = flip_state(ports.state_s) as usize;
            let twin_s = flip_state(ports.state_p) as usize;
            outdeg[twin_p] = outdeg[twin_p].saturating_add(1);
            indeg[twin_s] = indeg[twin_s].saturating_add(1);
        }
    }
    *retained_v = used_vertex.iter().filter(|&&b| b).count();
    Ok(())
}

// ---------------------------------------------------------------------------
// Conservative 1x simple bubble collapse (S1-BUBBLE, five-lock admission)
// ---------------------------------------------------------------------------

/// Aggregate per-call counters for `collapse_simple_1x_bubbles`.
struct BubbleStats {
    collapsed: usize,
    rej_depth: usize,
    rej_ratio: usize,
    rej_edit: usize,
}

/// One walked bubble arm: terminal oriented state plus the traversed
/// transition slots, raw 2-bit transition bases, and internal vertex ids.
struct BubbleArmWalk {
    end_state: u32,
    slots: Vec<usize>,
    seq: Vec<u8>,
    internal_vids: Vec<u32>,
}

/// Compact accepted-bubble candidate retained until the canonical apply phase.
struct BubbleCandidate {
    canon_key: (u32, u32),
    u_vid: u32,
    v_vid: u32,
    strong_slots: Vec<usize>,
    weak_slots: Vec<usize>,
    strong_internal_vids: Vec<u32>,
    weak_internal_vids: Vec<u32>,
}

/// Walks one bubble arm starting from the first oriented edge leaving the
/// branch vertex (`steps` counts the first edge as step 1). Returns `None`
/// when the arm fails to converge within `k + 32` strictly 1-in/1-out steps.
#[allow(clippy::too_many_arguments)]
fn walk_bubble_arm(
    k: usize,
    first_base: u8,
    first_edge: OrientedEdge,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    removed: &[u64],
    outdeg: &[u8],
    indeg: &[u8],
) -> Result<Option<BubbleArmWalk>> {
    let mut slots = vec![first_edge.slot];
    let mut seq = vec![first_base];
    let mut internal_vids: Vec<u32> = Vec::new();
    let mut cur_state = first_edge.next_state;
    let mut cur_kmer = first_edge.next_kmer;
    let mut cur_rc = first_edge.next_rc;
    let mut steps = 1usize;
    loop {
        let cs = cur_state as usize;
        if indeg[cs] != 1 || outdeg[cs] != 1 {
            return Ok(Some(BubbleArmWalk {
                end_state: cur_state,
                slots,
                seq,
                internal_vids,
            }));
        }
        if steps == k + 32 {
            return Ok(None);
        }
        internal_vids.push(cur_state / 2);
        let mut next: Option<OrientedEdge> = None;
        let mut next_base = 0u8;
        for b in 0..4u8 {
            if let Some(edge) = oriented_out_edge(
                &cur_kmer,
                &cur_rc,
                k,
                b,
                ttable,
                vtable,
                slot_to_vid,
                removed,
            )? {
                if next.is_some() {
                    next = None;
                    break;
                }
                next = Some(edge);
                next_base = b;
            }
        }
        let Some(edge) = next else {
            return Ok(None);
        };
        slots.push(edge.slot);
        seq.push(next_base);
        cur_state = edge.next_state;
        cur_kmer = edge.next_kmer;
        cur_rc = edge.next_rc;
        steps += 1;
    }
}

/// Collapses conservative 1x simple bubbles: two near-identical sequence arms
/// between one shared branch vertex and one shared merge vertex, with the
/// minority arm far below the consensus arm support. Five-lock admission per
/// `S1_BUBBLE_SPEC.md`:
///
/// 1. Simple topology: `outdeg(u) == 2`, both arms run over strictly
///    1-in/1-out internal vertices and converge on the same merge state with
///    `indeg(v) == 2` within `k + 32` steps, all canonical vertices/slots
///    pairwise distinct; RC-dual dedup right after this lock.
/// 2. Global 1x depth guard: endpoint depths and the sum of arm medians must
///    stay within `1.55 * C_mode`.
/// 3. Strict >2:1 consensus advantage of lower-median arm support with an
///    absolute +5 margin and strong-arm minimum >= `min_edge_sup`.
/// 4. Small edit distance on raw 2-bit transition bases: equal lengths need
///    <= 3 mismatches; indels of 1..=6 bases need <= 2 divergent core bases
///    after common prefix/suffix stripping (suffix capped at `min_len - pref`).
/// 5. Canonical sort and conflict-free atomic weak-arm excision, followed by
///    a single degree/vertex recomputation when anything collapsed.
#[allow(clippy::too_many_arguments)]
fn collapse_simple_1x_bubbles(
    k: usize,
    noise: &NoiseCalibration,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    vid_slot: &[u32],
    removed: &mut [u64],
    outdeg: &mut [u8],
    indeg: &mut [u8],
    used_vertex: &mut [bool],
    retained_e: &mut usize,
    retained_v: &mut usize,
) -> Result<BubbleStats> {
    let mut stats = BubbleStats {
        collapsed: 0,
        rej_depth: 0,
        rej_ratio: 0,
        rej_edit: 0,
    };
    let num_vertices = used_vertex.len();
    let mut vid_order: Vec<u32> = (0..num_vertices as u32).collect();
    vid_order.sort_by_key(|&v| vtable.key_at(vid_slot[v as usize] as usize));

    let mut accepted: Vec<BubbleCandidate> = Vec::new();
    let mut seen_bubbles: FxHashSet<(u32, u32)> = FxHashSet::default();

    for &vid in vid_order.iter() {
        for orient in 0..2u32 {
            let u_state = vid * 2 + orient;
            if outdeg[u_state as usize] != 2 {
                continue;
            }
            let canon_key = vtable.key_at(vid_slot[vid as usize] as usize);
            let rc_key = revcomp_key(&canon_key, k);
            let (kmer0, rc0) = if orient == 0 {
                (canon_key, rc_key)
            } else {
                (rc_key, canon_key)
            };
            // Exactly two alive out-edges from the oriented branch state.
            let mut edges: Vec<(u8, OrientedEdge)> = Vec::with_capacity(2);
            for b in 0..4u8 {
                if let Some(edge) =
                    oriented_out_edge(&kmer0, &rc0, k, b, ttable, vtable, slot_to_vid, removed)?
                {
                    edges.push((b, edge));
                }
            }
            if edges.len() != 2 {
                continue;
            }
            let (b0, e0) = edges.swap_remove(0);
            let (b1, e1) = edges.swap_remove(0);
            let Some(arm0) = walk_bubble_arm(
                k,
                b0,
                e0,
                ttable,
                vtable,
                slot_to_vid,
                removed,
                outdeg,
                indeg,
            )?
            else {
                continue;
            };
            let Some(arm1) = walk_bubble_arm(
                k,
                b1,
                e1,
                ttable,
                vtable,
                slot_to_vid,
                removed,
                outdeg,
                indeg,
            )?
            else {
                continue;
            };

            // ---- Lock 1: shared merge state, distinct endpoints, and
            //      pairwise-distinct canonical vertices and slots.
            let v_state = arm0.end_state;
            if arm1.end_state != v_state {
                continue;
            }
            if indeg[v_state as usize] != 2 {
                continue;
            }
            let u_vid = vid;
            let v_vid = v_state / 2;
            if u_vid == v_vid {
                continue;
            }
            let mut vid_set: FxHashSet<u32> = FxHashSet::default();
            vid_set.insert(u_vid);
            vid_set.insert(v_vid);
            let mut distinct = true;
            for internal in arm0.internal_vids.iter().chain(arm1.internal_vids.iter()) {
                if !vid_set.insert(*internal) {
                    distinct = false;
                    break;
                }
            }
            if !distinct {
                continue;
            }
            let mut slot_set: FxHashSet<usize> = FxHashSet::default();
            for slot in arm0.slots.iter().chain(arm1.slots.iter()) {
                if !slot_set.insert(*slot) {
                    distinct = false;
                    break;
                }
            }
            if !distinct {
                continue;
            }
            // RC-dual dedup: the reverse-complement scan of the same bubble is
            // suppressed immediately after Lock 1, so every Lock 2-5 decision
            // and counter stays unique per canonical bubble per iteration.
            let canon_pair = (
                u_state.min(flip_state(v_state)),
                u_state.max(flip_state(v_state)),
            );
            if !seen_bubbles.insert(canon_pair) {
                continue;
            }

            // ---- Lock 2: global 1x depth guard.
            let c_cap: u64 = (noise.c_mode as u64 * 155) / 100;
            let d_u = vtable.count_at(vid_slot[u_vid as usize] as usize) as u64;
            let d_v = vtable.count_at(vid_slot[v_vid as usize] as usize) as u64;
            let sups0: Vec<u32> = arm0.slots.iter().map(|&s| ttable.count_at(s)).collect();
            let sups1: Vec<u32> = arm1.slots.iter().map(|&s| ttable.count_at(s)).collect();
            let med0 = lower_median_copy(&sups0) as u64;
            let med1 = lower_median_copy(&sups1) as u64;
            if d_u > c_cap || d_v > c_cap || med0 + med1 > c_cap {
                stats.rej_depth += 1;
                continue;
            }

            // ---- Lock 3: strict >2:1 consensus advantage. Arm medians use ALL
            //      traversed transition supports; the strong-arm minimum too.
            let min0 = *sups0.iter().min().unwrap_or(&0) as u64;
            let min1 = *sups1.iter().min().unwrap_or(&0) as u64;
            let (strong, weak, med_strong, med_weak, min_strong) = if med0 > med1 {
                (&arm0, &arm1, med0, med1, min0)
            } else if med1 > med0 {
                (&arm1, &arm0, med1, med0, min1)
            } else if arm0.seq <= arm1.seq {
                (&arm0, &arm1, med0, med1, min0)
            } else {
                (&arm1, &arm0, med1, med0, min1)
            };
            if !(med_strong > 2 * med_weak
                && med_strong >= med_weak + 5
                && min_strong >= noise.min_edge_sup as u64)
            {
                stats.rej_ratio += 1;
                continue;
            }

            // ---- Lock 4: small edit distance on raw 2-bit transition bases
            //      (no len-k slicing; arms may differ in length by 1..=6).
            let seq1 = &strong.seq;
            let seq2 = &weak.seq;
            let l1 = seq1.len();
            let l2 = seq2.len();
            let edit_ok = if l1 == l2 {
                seq1.iter().zip(seq2.iter()).filter(|(a, b)| a != b).count() <= 3
            } else {
                let diff = l1.abs_diff(l2);
                if (1..=6).contains(&diff) {
                    let min_len = l1.min(l2);
                    let mut pref = 0usize;
                    while pref < min_len && seq1[pref] == seq2[pref] {
                        pref += 1;
                    }
                    let mut suff = 0usize;
                    while suff < min_len - pref && seq1[l1 - 1 - suff] == seq2[l2 - 1 - suff] {
                        suff += 1;
                    }
                    min_len - pref - suff <= 2
                } else {
                    false
                }
            };
            if !edit_ok {
                stats.rej_edit += 1;
                continue;
            }

            // ---- Lock 5 candidate (compact form; applied canonically below).
            accepted.push(BubbleCandidate {
                canon_key: canon_pair,
                u_vid,
                v_vid,
                strong_slots: strong.slots.clone(),
                weak_slots: weak.slots.clone(),
                strong_internal_vids: strong.internal_vids.clone(),
                weak_internal_vids: weak.internal_vids.clone(),
            });
        }
    }

    if !accepted.is_empty() {
        // Canonical apply order for bit-determinism: sort by the canonical
        // vertex keys and orientations of the dedup pair.
        accepted.sort_by(|a, b| {
            (
                vtable.key_at(vid_slot[(a.canon_key.0 / 2) as usize] as usize),
                a.canon_key.0 & 1,
                vtable.key_at(vid_slot[(a.canon_key.1 / 2) as usize] as usize),
                a.canon_key.1 & 1,
            )
                .cmp(&(
                    vtable.key_at(vid_slot[(b.canon_key.0 / 2) as usize] as usize),
                    b.canon_key.0 & 1,
                    vtable.key_at(vid_slot[(b.canon_key.1 / 2) as usize] as usize),
                    b.canon_key.1 & 1,
                ))
        });
        let mut dead_vids: FxHashSet<u32> = FxHashSet::default();
        for cand in accepted.iter() {
            let mut conflict = false;
            for slot in cand.strong_slots.iter().chain(cand.weak_slots.iter()) {
                if bit_get(removed, *slot) {
                    conflict = true;
                    break;
                }
            }
            if !conflict {
                let endpoints = std::iter::once(cand.u_vid).chain(std::iter::once(cand.v_vid));
                for v in endpoints
                    .chain(cand.strong_internal_vids.iter().copied())
                    .chain(cand.weak_internal_vids.iter().copied())
                {
                    if dead_vids.contains(&v) {
                        conflict = true;
                        break;
                    }
                }
            }
            if conflict {
                continue;
            }
            // Atomic weak-arm excision: only minority-arm transitions leave
            // the graph; the consensus arm and both endpoints stay intact.
            for slot in cand.weak_slots.iter() {
                if !bit_get(removed, *slot) {
                    bit_set(removed, *slot);
                    *retained_e = (*retained_e).saturating_sub(1);
                }
            }
            for v in cand.weak_internal_vids.iter() {
                dead_vids.insert(*v);
            }
            stats.collapsed += 1;
        }
        drop(dead_vids);
    }
    // Release scan bookkeeping before recomputing graph degrees.
    drop(accepted);
    drop(seen_bubbles);

    if stats.collapsed > 0 {
        recompute_degrees_and_vertices(
            k,
            ttable,
            vtable,
            slot_to_vid,
            removed,
            outdeg,
            indeg,
            used_vertex,
            retained_v,
        )?;
    }
    Ok(stats)
}

fn process_k(
    pe_file: &mut File,
    sr_file: &mut File,
    k: usize,
    cfg: &SeedExtractConfig,
) -> Result<PerKProcessed> {
    ensure!(
        k >= 3 && k % 2 == 1 && k + 1 <= PACKED_KEY_MAX_BASES,
        "invalid seed extraction k={} (must be odd >=3 and k+1 <= {})",
        k,
        PACKED_KEY_MAX_BASES
    );

    let t_total = Instant::now();

    // ---------------- Pass 1: fresh two-bit counting Bloom prefilter ----------------
    let t_pass1 = Instant::now();
    let bloom = AtomicCountingBloom2Bit::try_with_bytes(cfg.bloom_bytes)?;
    stream_pair_key_batches_bloom(pe_file, sr_file, k, &bloom)?;
    let bloom_nonzero = bloom.nonzero_count_parallel();
    let bloom_occ = bloom.occupancy(bloom_nonzero);
    let pass1_ms = t_pass1.elapsed().as_millis() as u64;

    // ---------------- Pass 2: exact counting against frozen Bloom ----------------
    let t_pass2 = Instant::now();
    // `T2_SPEC` §1.3: dynamic high-occupancy Bloom admission gate — the
    // floor rises to 3 when the Pass-1 occupancy is strictly above
    // [`HIGH_BLOOM_OCC_THRESHOLD`], shrinking the candidate set (and RSS).
    let min_bloom_count = choose_min_bloom_count(bloom_occ);
    let vcap = deterministic_exact_capacity(cfg.max_exact_slots_per_kind)?;
    let tcap = vcap;
    let shard_bits = choose_shard_bits();
    let shard_count = 1usize << shard_bits;
    let local_cap = vcap / shard_count;
    ensure!(
        local_cap >= 1024 && local_cap.is_power_of_two(),
        "ResourceLimit: exact shard capacity {} invalid for {} shards",
        local_cap,
        shard_count
    );
    // Per-round exact-table budget (`T2_SPEC` §1.1): the Pass 2 shard tables
    // and the canonical merge share one RAII-accounted budget, guaranteeing
    // `used() == 0` once every table and reservation of this `k` round is
    // dropped.
    let exact_budget = Arc::new(ExactTableBudget::new(PASS2_EXACT_BUDGET_BYTES));
    // Per-shard tables use bounded growth (`T2_SPEC` §1.1): each shard may
    // double its capacity once (`local_cap -> local_cap * 2`) under the
    // per-round budget instead of failing the whole run at the 85% admission
    // ceiling.
    let mut vtables: Vec<ExactCountTable> = (0..shard_count)
        .map(|_| {
            ExactCountTable::try_new_bounded_with_budget(
                local_cap,
                local_cap * 2,
                0x1111_2222_3333_4444,
                false,
                &exact_budget,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let mut ttables: Vec<ExactCountTable> = (0..shard_count)
        .map(|_| {
            ExactCountTable::try_new_bounded_with_budget(
                local_cap,
                local_cap * 2,
                0x5555_6666_7777_8888,
                true,
                &exact_budget,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let (_, ambig_counts) = stream_pair_key_batches_exact(
        pe_file,
        sr_file,
        k,
        &bloom,
        shard_bits,
        &mut vtables,
        &mut ttables,
        min_bloom_count,
    )?;
    // Capture the bounded-growth rehash telemetry before the shards are
    // drained and dropped by `build_exact_from_shards` (vertex + transition
    // shards, both key kinds).
    let rehash_count_total: u64 = vtables
        .iter()
        .chain(ttables.iter())
        .map(|t| t.rehash_count as u64)
        .sum();
    // Drop the Bloom filter before merging sharded exact entries; with the
    // `1.0 GiB` filter gone, widen the shared budget to the merge-phase
    // allowance (`T2_SPEC` §1.1).
    drop(bloom);
    exact_budget.set_cap(MERGE_EXACT_BUDGET_BYTES);
    let vtable =
        build_exact_from_shards(vtables, vcap, 0x1111_2222_3333_4444, None, &exact_budget)?;
    // `[RT-ON-1]` (`T2_SPEC` §1.2): the deferred strand-ambiguous votes are
    // unified into the transition merge itself — in-place settlement for
    // keys with non-ambiguous observations, canonical sorted insertion for
    // pure-ambiguous keys — so the merged table is order-independent,
    // RC-symmetric (`count_at == min(sat16(F) + sat16(R) + A, 131_070)`) and
    // bit-identical to the sorted baseline.
    let ttable = build_exact_from_shards(
        ttables,
        tcap,
        0x5555_6666_7777_8888,
        Some(&ambig_counts),
        &exact_budget,
    )?;
    let table_cap_final = ttable.capacity();
    // GPT-6.3 RC-symmetry closure item 1: map the merged strand-ambiguous
    // transition keys to their canonical slots. Keeping the ambiguity KEY
    // set out of the Pass-2 shard tables (only settled counts enter the
    // merged table) leaves every slot at 0 extra bytes while still letting
    // strand dominance decisions skip RC-symmetric mixed-signal ports.
    let ambig_keys: Vec<PackedKey> = ambig_counts.keys().copied().collect();
    let ambig_slots: FxHashSet<usize> = ambig_keys
        .iter()
        .filter_map(|key| ttable.find(key))
        .collect();
    let pass2_ms = t_pass2.elapsed().as_millis() as u64;

    let t_graph = Instant::now();
    let exact_candidates_count = vtable.len() + ttable.len();
    let mut exact_singletons_removed = 0usize;
    for slot in 0..vtable.capacity() {
        if vtable.count_at(slot) == 1 {
            exact_singletons_removed += 1;
        }
    }
    for slot in 0..ttable.capacity() {
        if ttable.count_at(slot) == 1 {
            exact_singletons_removed += 1;
        }
    }

    // ---------------- Histogram and immutable-count noise calibration ----------------
    let edge_floor = min_bloom_count as u32;
    let mut hist = [0u64; 4096];
    for slot in 0..ttable.capacity() {
        let c = ttable.count_at(slot);
        if c >= edge_floor {
            let bin = (c as usize).min(4095);
            hist[bin] = hist[bin].saturating_add(1);
        }
    }
    let noise = calibrate_noise_histogram(&hist);

    // Dense vertex ids for entries with exact d(v) >= 2.
    let mut slot_to_vid: Vec<u32> = vec![u32::MAX; vtable.capacity()];
    let mut vid_slot: Vec<u32> = Vec::new();
    for slot in 0..vtable.capacity() {
        if vtable.count_at(slot) >= 2 {
            let vid = u32::try_from(vid_slot.len())
                .context("ResourceLimit: high-k vertex count overflows u32")?;
            slot_to_vid[slot] = vid;
            vid_slot.push(slot as u32);
        }
    }
    let num_vertices = vid_slot.len();
    let num_states = num_vertices
        .checked_mul(2)
        .context("ResourceLimit: oriented vertex-state count overflow")?;

    // First pass: departure-port maximum support (covers arrival ports via twin).
    let mut top1: Vec<u32> = vec![0u32; num_states];
    for slot in 0..ttable.capacity() {
        let s = ttable.count_at(slot);
        if s < edge_floor {
            continue;
        }
        let tkey = ttable.key_at(slot);
        let ports = if min_bloom_count > 2 {
            match decode_transition_ports_typed(&tkey, k, &vtable, &slot_to_vid) {
                Ok(p) => p,
                Err(TransitionPortError::MissingVertex(_)) => continue,
                Err(TransitionPortError::Invariant(msg)) => return Err(anyhow::anyhow!("{}", msg)),
            }
        } else {
            decode_transition_ports(&tkey, k, &vtable, &slot_to_vid)?
        };
        let sp = ports.state_p as usize;
        if s > top1[sp] {
            top1[sp] = s;
        }
        let twin_dep = flip_state(ports.state_s) as usize;
        if s > top1[twin_dep] {
            top1[twin_dep] = s;
        }
    }

    // Second pass: simultaneous immutable-count removal mask.
    let bit_words = (ttable.capacity() + 63) / 64;
    let mut removed: Vec<u64> = vec![0u64; bit_words];
    let mut consumed: Vec<u64> = vec![0u64; bit_words];
    let mut removed_abs = 0usize;
    let mut removed_sub = 0usize;
    let mut retained_e = 0usize;
    for slot in 0..ttable.capacity() {
        let s = ttable.count_at(slot);
        if s < 2 {
            continue;
        }
        if s < edge_floor {
            removed_abs += 1;
            bit_set(&mut removed, slot);
            continue;
        }
        let tkey = ttable.key_at(slot);
        let ports = if min_bloom_count > 2 {
            match decode_transition_ports_typed(&tkey, k, &vtable, &slot_to_vid) {
                Ok(p) => p,
                Err(TransitionPortError::MissingVertex(_)) => {
                    removed_abs += 1;
                    bit_set(&mut removed, slot);
                    continue;
                }
                Err(TransitionPortError::Invariant(msg)) => return Err(anyhow::anyhow!("{}", msg)),
            }
        } else {
            decode_transition_ports(&tkey, k, &vtable, &slot_to_vid)?
        };
        let s_alt = top1[ports.state_p as usize].max(top1[flip_state(ports.state_s) as usize]);
        let abs_pred = s < noise.min_edge_sup;
        let sub_pred = is_subordinate_edge(s, s_alt);
        if abs_pred {
            removed_abs += 1;
        }
        if sub_pred {
            removed_sub += 1;
        }
        if abs_pred || sub_pred {
            bit_set(&mut removed, slot);
        } else {
            retained_e += 1;
        }
    }
    drop(top1);

    // Degrees once after applying the complete removal mask.
    let mut outdeg: Vec<u8> = vec![0u8; num_states];
    let mut indeg: Vec<u8> = vec![0u8; num_states];
    let mut used_vertex: Vec<bool> = vec![false; num_vertices];
    let mut retained_v = 0usize;
    recompute_degrees_and_vertices(
        k,
        &ttable,
        &vtable,
        &slot_to_vid,
        &removed,
        &mut outdeg,
        &mut indeg,
        &mut used_vertex,
        &mut retained_v,
    )?;

    // ---------------- Strand-biased branch pruning ----------------
    // Runs on the immutable-count graph right after the abs/sub removal mask
    // and its initial degree recomputation, before dead-end tip cleanup, so
    // strand-skewed erroneous branches are excised while balanced (or exact
    // 2:1 / calibration-overflowing) branches stay untouched.
    let removed_strand_bias = prune_strand_biased_branches(
        k,
        &noise,
        &ttable,
        &vtable,
        &slot_to_vid,
        &vid_slot,
        &ambig_slots,
        &mut removed,
        &mut outdeg,
        &mut indeg,
        &mut used_vertex,
        &mut retained_e,
        &mut retained_v,
    )?;

    // ---------------- Four-lock dead-end short tip cleanup ----------------
    // Simultaneous immutable-count marking: all branches see the original
    // `removed` mask, and accepted tips are collected in `tip_removed` before
    // being OR-ed into `removed` atomically. Canonical key order guarantees
    // 4t == 8t determinism.
    let mut removed_tips = prune_dead_end_short_tips(
        k,
        &ttable,
        &vtable,
        &slot_to_vid,
        &vid_slot,
        &mut removed,
        &mut outdeg,
        &mut indeg,
        &mut used_vertex,
        &mut retained_e,
        &mut retained_v,
    )?;

    // ---------------- Conservative 1x simple bubble collapse ----------------
    // Five-lock admission (topology + RC-dual dedup, global 1x depth guard,
    // strict >2:1 consensus advantage, small edit distance, canonical
    // conflict-free apply). At most two collapse/prune rounds; collapsed
    // bubbles are summed across executed iterations, while the
    // bubbles_rej_depth / bubbles_rej_ratio / bubbles_rej_edit counters hold
    // the LAST iteration's unique per-canonical-bubble rejection counts
    // (overwritten, not summed): each iteration re-derives the same canonical
    // rejections from the current post-prune graph, so accumulating them
    // across rounds would double-count identical rejections.
    let mut collapsed_bubbles = 0usize;
    let mut bubbles_rej_depth = 0usize;
    let mut bubbles_rej_ratio = 0usize;
    let mut bubbles_rej_edit = 0usize;
    if noise.c_mode >= 10
        && !matches!(
            noise.fallback_reason,
            Some("EMPTY" | "OVERFLOW_DOMINATED" | "FLAT" | "INSUFFICIENT")
        )
    {
        for _iter in 0..2 {
            let stats = collapse_simple_1x_bubbles(
                k,
                &noise,
                &ttable,
                &vtable,
                &slot_to_vid,
                &vid_slot,
                &mut removed,
                &mut outdeg,
                &mut indeg,
                &mut used_vertex,
                &mut retained_e,
                &mut retained_v,
            )?;
            collapsed_bubbles += stats.collapsed;
            // Last-iteration unique rejection counts (assignment, not +=):
            // each round re-derives the canonical rejections, so summing
            // across rounds would double-count them.
            bubbles_rej_depth = stats.rej_depth;
            bubbles_rej_ratio = stats.rej_ratio;
            bubbles_rej_edit = stats.rej_edit;
            if stats.collapsed == 0 {
                break;
            }
            removed_tips += prune_dead_end_short_tips(
                k,
                &ttable,
                &vtable,
                &slot_to_vid,
                &vid_slot,
                &mut removed,
                &mut outdeg,
                &mut indeg,
                &mut used_vertex,
                &mut retained_e,
                &mut retained_v,
            )?;
        }
    }

    // ---------------- Linear path extraction (shared k-base branch vertices) ----------------
    let mut raw_paths: Vec<RawPath> = Vec::new();
    let mut visit_marks: Vec<u32> = vec![0u32; num_vertices];
    let mut visit_gen: u32 = 0;
    let mut path_id_counter: u64 = 0;

    for vid in 0..num_vertices {
        for orient in 0..2u32 {
            let si = ((vid as u32) * 2 + orient) as usize;
            if indeg[si] == 1 && outdeg[si] == 1 {
                continue;
            }
            if outdeg[si] == 0 {
                continue;
            }
            let canon_key = vtable.key_at(vid_slot[vid] as usize);
            let rc_key = revcomp_key(&canon_key, k);
            let (kmer0, rc0) = if orient == 0 {
                (canon_key, rc_key)
            } else {
                (rc_key, canon_key)
            };
            for b in 0..4u8 {
                let Some(edge) = oriented_out_edge(
                    &kmer0,
                    &rc0,
                    k,
                    b,
                    &ttable,
                    &vtable,
                    &slot_to_vid,
                    &removed,
                )?
                else {
                    continue;
                };
                if bit_get(&consumed, edge.slot) {
                    continue;
                }
                let mut raw = walk_linear_path(
                    k,
                    vid as u32,
                    b,
                    kmer0,
                    rc0,
                    &ttable,
                    &vtable,
                    &slot_to_vid,
                    &vid_slot,
                    &removed,
                    &mut consumed,
                    &outdeg,
                    &indeg,
                    &mut visit_marks,
                    &mut visit_gen,
                )?;
                if raw.seq.len() < MIN_ISLAND_LEN {
                    continue;
                }
                let (seq, sb, eb) = canonicalize_seq(raw.seq, raw.start_branch, raw.end_branch);
                raw.seq = seq;
                raw.start_branch = sb;
                raw.end_branch = eb;
                raw.source_path_id = path_id_counter;
                path_id_counter += 1;
                raw_paths.push(raw);
            }
        }
    }

    // ---------------- Isolated circle extraction ----------------
    let mut circles: Vec<(Vec<u8>, u32)> = Vec::new();
    for slot in 0..ttable.capacity() {
        let s0 = ttable.count_at(slot);
        if s0 < 2 || bit_get(&removed, slot) || bit_get(&consumed, slot) {
            continue;
        }
        let tkey = ttable.key_at(slot);
        let ports = decode_transition_ports(&tkey, k, &vtable, &slot_to_vid)?;
        let state0 = ports.state_p;
        let canon_key = vtable.key_at(vid_slot[(state0 / 2) as usize] as usize);
        let rc_key = revcomp_key(&canon_key, k);
        let (start_k, start_rc) = if state0 % 2 == 0 {
            (canon_key, rc_key)
        } else {
            (rc_key, canon_key)
        };
        let mut cur_kmer = start_k;
        let mut cur_rc = start_rc;
        let mut state = state0;
        let mut seq = packed_to_ascii(&start_k, k);
        let mut depths: Vec<u32> = Vec::new();
        let mut collected: Vec<usize> = Vec::new();
        let mut seen_states: FxHashMap<u32, usize> = FxHashMap::default();
        let mut min_sup = u32::MAX;
        let mut valid = true;
        let mut closed = false;

        loop {
            if seen_states.contains_key(&state) {
                valid = false;
                break;
            }
            seen_states.insert(state, depths.len());
            let vid = (state / 2) as usize;
            depths.push(vtable.count_at(vid_slot[vid] as usize));
            if indeg[state as usize] != 1 || outdeg[state as usize] != 1 {
                valid = false;
                break;
            }
            let mut found: Option<(u8, OrientedEdge)> = None;
            for b in 0..4u8 {
                if let Some(e) = oriented_out_edge(
                    &cur_kmer,
                    &cur_rc,
                    k,
                    b,
                    &ttable,
                    &vtable,
                    &slot_to_vid,
                    &removed,
                )? {
                    if found.is_some() {
                        valid = false;
                        break;
                    }
                    found = Some((b, e));
                }
            }
            if !valid {
                break;
            }
            let Some((b, edge)) = found else {
                valid = false;
                break;
            };
            if bit_get(&consumed, edge.slot) {
                valid = false;
                break;
            }
            collected.push(edge.slot);
            min_sup = min_sup.min(ttable.count_at(edge.slot));
            seq.push(TWO_BIT_TO_ASCII[b as usize]);
            if edge.next_state == state0 {
                closed = true;
                break;
            }
            state = edge.next_state;
            cur_kmer = edge.next_kmer;
            cur_rc = edge.next_rc;
        }

        // Mark all physical transitions of this closed component consumed.
        for &cslot in &collected {
            bit_set(&mut consumed, cslot);
        }
        if !closed || !valid {
            continue;
        }
        let period_len = collected.len();
        if depths.len() != period_len || period_len < MIN_SEED_LEN {
            continue;
        }
        if min_sup < 3 {
            continue;
        }
        let comp_med = lower_median_copy(&depths);
        if comp_med == 0 || !circle_blocks_ok(&depths, comp_med) {
            continue;
        }
        let bare = seq[..period_len].to_vec();
        let rc_bare = reverse_complement_ascii(&bare);
        let rot_a = minimal_rotation(&bare);
        let rot_b = minimal_rotation(&rc_bare);
        let canonical_bare = if rot_a <= rot_b { rot_a } else { rot_b };
        circles.push((canonical_bare, min_sup));
    }

    // Release transition-table structures before calibration/admission; only
    // the exact vertex-depth table is retained as the resident graph.
    drop(ttable);
    drop(removed);
    drop(consumed);
    drop(outdeg);
    drop(indeg);
    drop(used_vertex);

    // ---------------- C1 calibration from linear paths >= 1000 bp ----------------
    let mut eligible: Vec<bool> = vec![false; num_vertices];
    for p in raw_paths.iter() {
        if p.seq.len() >= MIN_SEED_LEN {
            for_each_canonical_kmer(&p.seq, k, |key| {
                if let Some(slot) = vtable.find(&key) {
                    let vid = slot_to_vid[slot];
                    if vid != u32::MAX {
                        eligible[vid as usize] = true;
                    }
                }
            });
        }
    }
    let mut depth_weights: BTreeMap<u32, u128> = BTreeMap::new();
    let mut total_weight = 0u128;
    let mut calib_vertices = 0usize;
    for (vid, &is_elig) in eligible.iter().enumerate() {
        if !is_elig {
            continue;
        }
        let depth = vtable.count_at(vid_slot[vid] as usize);
        if depth == 0 {
            continue;
        }
        calib_vertices += 1;
        total_weight = total_weight.saturating_add(depth as u128);
        *depth_weights.entry(depth).or_insert(0) += depth as u128;
    }
    let mut c1: Option<u32> = None;
    let mut calib_ok = false;
    if calib_vertices >= cfg.min_calib_vertices && total_weight > 0 {
        let target = (total_weight + 1) / 2;
        let mut cumulative = 0u128;
        let mut weighted_median = 0u32;
        for (&depth, &weight) in depth_weights.iter() {
            cumulative = cumulative.saturating_add(weight);
            if cumulative >= target {
                weighted_median = depth;
                break;
            }
        }
        if weighted_median >= 5 {
            c1 = Some(weighted_median);
            calib_ok = true;
        }
    }
    drop(eligible);
    drop(depth_weights);
    drop(vid_slot);

    // ---------------- Admission and island quarantine ----------------
    let mut candidates: Vec<Candidate> = Vec::new();
    let mut islands: Vec<SeedRecord> = Vec::new();
    let mut seen_marks: Vec<u32> = vec![0u32; num_vertices];
    let mut seen_gen: u32 = visit_gen;
    let mut seeds_ge1k = 0usize;
    let mut islands_count = 0usize;

    if let Some(c1_val) = c1 {
        if calib_ok {
            for p in raw_paths.into_iter() {
                let len = p.seq.len();
                if len >= MIN_ISLAND_LEN {
                    let Some(depth) = depth_and_unique_for_seq(
                        &p.seq,
                        k,
                        &vtable,
                        &slot_to_vid,
                        &mut seen_marks,
                        &mut seen_gen,
                    )?
                    else {
                        continue;
                    };
                    if len >= MIN_SEED_LEN {
                        if linear_admission(len, &depth, k, c1_val, MIN_SEED_LEN) {
                            seeds_ge1k += 1;
                            candidates.push(Candidate {
                                k,
                                seq: p.seq,
                                depth,
                                c1: c1_val,
                                is_circle: false,
                                closure_support: 0,
                                start_branch: p.start_branch,
                                end_branch: p.end_branch,
                                source_path_id: p.source_path_id,
                                source_start: 0,
                                source_end: len,
                            });
                        }
                    } else if linear_admission(len, &depth, k, c1_val, MIN_ISLAND_LEN) {
                        islands_count += 1;
                        islands.push(SeedRecord {
                            seq: p.seq,
                            is_circular: false,
                            source_k: k,
                            closure_support: 0,
                        });
                    }
                }
            }
        }
    }

    let mut circle_count = 0usize;
    for (circle_seq, closure_support) in circles.into_iter() {
        circle_count += 1;
        candidates.push(Candidate {
            k,
            seq: circle_seq,
            depth: Vec::new(),
            c1: 0,
            is_circle: true,
            closure_support,
            start_branch: None,
            end_branch: None,
            source_path_id: path_id_counter,
            source_start: 0,
            source_end: 0,
        });
        path_id_counter += 1;
    }

    let c1_telemetry = c1.unwrap_or(0);
    let telemetry = SeedKTelemetry {
        k,
        bloom_occ,
        bloom_nonzero,
        candidates: exact_candidates_count,
        exact_singletons_removed,
        retained_v,
        retained_e,
        c_mode: noise.c_mode,
        valley: noise.valley,
        min_edge_sup: noise.min_edge_sup,
        noise_fallback: noise.fallback_reason,
        removed_abs,
        removed_sub,
        removed_strand_bias,
        removed_tips,
        c1,
        calib_vertices,
        calib_ok,
        seeds_ge1k,
        circles: circle_count,
        islands_500_999: islands_count,
        collapsed_bubbles,
        bubbles_rej_depth,
        bubbles_rej_ratio,
        bubbles_rej_edit,
        table_cap_final,
        rehash_count: rehash_count_total,
    };
    let vmhwm = vmhwm_mib();
    let graph_ms = t_graph.elapsed().as_millis() as u64;
    let total_ms = t_total.elapsed().as_millis() as u64;
    info!(
        "[SKESA_V2_SEED_K] k={} bloom_occ={:.6} min_bloom_count={} candidates={} retained_v={} retained_e={} c_mode={} valley={} min_edge_sup={} removed_abs={} removed_sub={} removed_strand_bias={} removed_tips={} c1={} seeds_ge1k={} circles={} islands_500_999={} vmhwm_mib={:.1} bloom_nonzero={} exact_singletons_removed={} fallback={} calib_ok={} calib_vertices={} pass1_ms={} pass2_ms={} graph_ms={} total_ms={} collapsed_bubbles={} bubbles_rej_depth={} bubbles_rej_ratio={} bubbles_rej_edit={} table_cap_final={} rehash_count={}",
        k,
        telemetry.bloom_occ,
        min_bloom_count,
        telemetry.candidates,
        telemetry.retained_v,
        telemetry.retained_e,
        telemetry.c_mode,
        telemetry.valley,
        telemetry.min_edge_sup,
        telemetry.removed_abs,
        telemetry.removed_sub,
        telemetry.removed_strand_bias,
        telemetry.removed_tips,
        c1_telemetry,
        telemetry.seeds_ge1k,
        telemetry.circles,
        telemetry.islands_500_999,
        vmhwm,
        telemetry.bloom_nonzero,
        telemetry.exact_singletons_removed,
        telemetry.noise_fallback.unwrap_or("NONE"),
        telemetry.calib_ok,
        telemetry.calib_vertices,
        pass1_ms,
        pass2_ms,
        graph_ms,
        total_ms,
        telemetry.collapsed_bubbles,
        telemetry.bubbles_rej_depth,
        telemetry.bubbles_rej_ratio,
        telemetry.bubbles_rej_edit,
        telemetry.table_cap_final,
        telemetry.rehash_count,
    );

    // Explicitly release per-k graph structures before returning.
    drop(slot_to_vid);
    drop(visit_marks);
    drop(seen_marks);
    drop(vtable);

    Ok(PerKProcessed {
        telemetry,
        candidates,
        islands,
    })
}

// ---------------------------------------------------------------------------
// Cross-k reconciliation (§2.8)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct Accepted {
    k: usize,
    seq: Vec<u8>,
    is_circle: bool,
    closure_support: u32,
    start_branch: Option<PackedKey>,
    end_branch: Option<PackedKey>,
}

#[derive(Clone, Copy, Debug)]
struct Occurrence {
    acc_id: u32,
    pos: u32,
    orient: u8,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct DiagKey {
    acc_id: u32,
    dir: u8,
    delta: i64,
}

struct Pending {
    cand: Candidate,
    uid: u64,
}

impl PartialEq for Pending {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Pending {}
impl PartialOrd for Pending {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Pending {
    fn cmp(&self, other: &Self) -> Ordering {
        // BinaryHeap max-heap pops the highest-priority candidate first.
        self.cand
            .k
            .cmp(&other.cand.k)
            .then_with(|| self.cand.seq.len().cmp(&other.cand.seq.len()))
            .then_with(|| other.cand.seq.cmp(&self.cand.seq))
            .then_with(|| other.cand.source_path_id.cmp(&self.cand.source_path_id))
            .then_with(|| other.cand.source_start.cmp(&self.cand.source_start))
            .then_with(|| other.cand.source_end.cmp(&self.cand.source_end))
            .then_with(|| other.uid.cmp(&self.uid))
    }
}

#[inline]
fn comp_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

fn add_accepted(
    accepted: &mut Vec<Accepted>,
    index: &mut FxHashMap<PackedKey, Vec<Occurrence>>,
    cand: Candidate,
) -> Result<()> {
    let acc_id = u32::try_from(accepted.len())
        .context("ResourceLimit: accepted seed count overflows u32")?;
    let seq_len = cand.seq.len();
    ensure!(seq_len >= 127, "seed candidate shorter than 127 bp");
    if cand.is_circle {
        let mut roller = WindowRoller::new(127);
        let mut i = 0usize;
        let count = seq_len + 126;
        while i < count {
            let b = cand.seq[i % seq_len];
            if !is_acgt_ascii(b) {
                roller.reset();
            } else {
                let code = ASCII_TO_2BIT[b as usize];
                if let Some((key, raw_is_rc)) = roller.push(code) {
                    let start = i + 1 - 127;
                    if start < seq_len {
                        let pos = u32::try_from(start)
                            .context("SR/circle occurrence position overflows u32")?;
                        index.entry(key).or_default().push(Occurrence {
                            acc_id,
                            pos,
                            orient: if raw_is_rc { 1 } else { 0 },
                        });
                    }
                }
            }
            i += 1;
        }
    } else {
        let mut roller = WindowRoller::new(127);
        for (i, &b) in cand.seq.iter().enumerate() {
            if !is_acgt_ascii(b) {
                roller.reset();
            } else {
                let code = ASCII_TO_2BIT[b as usize];
                if let Some((key, raw_is_rc)) = roller.push(code) {
                    let start = i + 1 - 127;
                    let pos =
                        u32::try_from(start).context("linear occurrence position overflows u32")?;
                    index.entry(key).or_default().push(Occurrence {
                        acc_id,
                        pos,
                        orient: if raw_is_rc { 1 } else { 0 },
                    });
                }
            }
        }
    }
    accepted.push(Accepted {
        k: cand.k,
        seq: cand.seq,
        is_circle: cand.is_circle,
        closure_support: cand.closure_support,
        start_branch: cand.start_branch,
        end_branch: cand.end_branch,
    });
    Ok(())
}

#[inline]
fn accepted_base(acc: &Accepted, dir: u8, delta: i64, x: usize) -> Option<u8> {
    let l = acc.seq.len();
    if !acc.is_circle {
        let s = x as i64 + delta;
        if s < 0 || s >= l as i64 {
            return None;
        }
        let su = s as usize;
        if dir == 0 {
            Some(acc.seq[su])
        } else {
            Some(comp_base(acc.seq[l - 1 - su]))
        }
    } else {
        let lm = l as i64;
        let s = (x as i64 + delta).rem_euclid(lm) as usize;
        if dir == 0 {
            Some(acc.seq[s])
        } else {
            let idx = (lm - 1 - s as i64).rem_euclid(lm) as usize;
            Some(comp_base(acc.seq[idx]))
        }
    }
}

fn extend_match(
    new_seq: &[u8],
    acc: &Accepted,
    dir: u8,
    delta: i64,
    mut a: usize,
    mut b: usize,
) -> (usize, usize) {
    let n = new_seq.len();
    while a > 0 {
        match accepted_base(acc, dir, delta, a - 1) {
            Some(ch) if ch == new_seq[a - 1] => a -= 1,
            _ => break,
        }
    }
    while b < n {
        match accepted_base(acc, dir, delta, b) {
            Some(ch) if ch == new_seq[b] => b += 1,
            _ => break,
        }
    }
    (a, b)
}

fn subtract_legal_overlap(
    new_cand: &Candidate,
    acc: &Accepted,
    dir: u8,
    delta: i64,
    n0: usize,
    n1: usize,
    forbidden: &mut Vec<(usize, usize)>,
) {
    let mut exempt: Vec<(usize, usize)> = Vec::new();
    if !new_cand.is_circle && !acc.is_circle && new_cand.k == acc.k {
        let k = new_cand.k;
        let ln = new_cand.seq.len();
        let la = acc.seq.len();
        let mut new_fp: Vec<(usize, usize, PackedKey)> = Vec::with_capacity(2);
        if k <= ln {
            if let Some(key) = new_cand.start_branch {
                new_fp.push((0, k, key));
            }
            if let Some(key) = new_cand.end_branch {
                new_fp.push((ln - k, ln, key));
            }
        }
        let mut s_fp: Vec<(usize, usize, PackedKey)> = Vec::with_capacity(2);
        if k <= la {
            if dir == 0 {
                if let Some(key) = acc.start_branch {
                    s_fp.push((0, k, key));
                }
                if let Some(key) = acc.end_branch {
                    s_fp.push((la - k, la, key));
                }
            } else {
                if let Some(key) = acc.end_branch {
                    s_fp.push((0, k, key));
                }
                if let Some(key) = acc.start_branch {
                    s_fp.push((la - k, la, key));
                }
            }
        }
        for &(nf0, nf1, nkey) in new_fp.iter() {
            for &(sf0, sf1, skey) in s_fp.iter() {
                if nkey != skey {
                    continue;
                }
                let map0 = sf0 as i64 - delta;
                let map1 = sf1 as i64 - delta;
                let l_i = (nf0 as i64).max(map0).max(n0 as i64);
                let r_i = (nf1 as i64).min(map1).min(n1 as i64);
                if l_i < r_i {
                    let l = l_i as usize;
                    let r = r_i as usize;
                    if r - l <= k {
                        exempt.push((l, r));
                    }
                }
            }
        }
    }
    if exempt.is_empty() {
        forbidden.push((n0, n1));
        return;
    }
    exempt.sort_unstable();
    let mut merged: Vec<(usize, usize)> = Vec::new();
    for (l, r) in exempt {
        if l >= r {
            continue;
        }
        if let Some(last) = merged.last_mut() {
            if l <= last.1 {
                if r > last.1 {
                    last.1 = r;
                }
                continue;
            }
        }
        merged.push((l, r));
    }
    let mut cur = n0;
    for (el, er) in merged {
        if er <= cur || el >= n1 {
            continue;
        }
        let cut_end = er.min(n1);
        if el > cur {
            forbidden.push((cur, el.min(n1)));
        }
        if cut_end > cur {
            cur = cut_end;
        }
        if cur >= n1 {
            break;
        }
    }
    if cur < n1 {
        forbidden.push((cur, n1));
    }
}

fn make_residual(parent: &Candidate, l: usize, r: usize) -> Candidate {
    let orig_len = parent.seq.len();
    let mut seq = parent.seq[l..r].to_vec();
    let depth_start = l;
    let depth_end = r - parent.k + 1;
    let mut depth = parent.depth[depth_start..depth_end].to_vec();
    let mut sb = if l == 0 { parent.start_branch } else { None };
    let mut eb = if r == orig_len {
        parent.end_branch
    } else {
        None
    };
    let mut source_start = parent.source_start + l;
    let mut source_end = parent.source_start + r;
    let rc = reverse_complement_ascii(&seq);
    if rc < seq {
        seq = rc;
        depth.reverse();
        std::mem::swap(&mut sb, &mut eb);
        let new_start = parent.source_start + (orig_len - r);
        let new_end = parent.source_start + (orig_len - l);
        source_start = new_start;
        source_end = new_end;
    }
    Candidate {
        k: parent.k,
        seq,
        depth,
        c1: parent.c1,
        is_circle: false,
        closure_support: 0,
        start_branch: sb,
        end_branch: eb,
        source_path_id: parent.source_path_id,
        source_start,
        source_end,
    }
}

fn reconcile_candidates(
    initial: Vec<Candidate>,
    islands: &mut Vec<SeedRecord>,
) -> Result<Vec<SeedRecord>> {
    let mut heap: BinaryHeap<Pending> = BinaryHeap::with_capacity(initial.len());
    let mut uid_counter: u64 = 0;
    for cand in initial {
        heap.push(Pending {
            cand,
            uid: uid_counter,
        });
        uid_counter += 1;
    }
    let mut accepted: Vec<Accepted> = Vec::new();
    let mut occ_index: FxHashMap<PackedKey, Vec<Occurrence>> = FxHashMap::default();
    let mut groups: FxHashMap<DiagKey, Vec<(usize, usize)>> = FxHashMap::default();
    let mut forbidden: Vec<(usize, usize)> = Vec::new();

    while let Some(pending) = heap.pop() {
        let cand = pending.cand;
        if cand.is_circle {
            let seq_len = cand.seq.len();
            let mut roller = WindowRoller::new(127);
            let mut conflict = false;
            for i in 0..(seq_len + 126) {
                let b = cand.seq[i % seq_len];
                if !is_acgt_ascii(b) {
                    roller.reset();
                } else {
                    let code = ASCII_TO_2BIT[b as usize];
                    if let Some((key, _)) = roller.push(code) {
                        let start = i + 1 - 127;
                        if start < seq_len && occ_index.contains_key(&key) {
                            conflict = true;
                            break;
                        }
                    }
                }
            }
            if conflict {
                continue;
            }
            add_accepted(&mut accepted, &mut occ_index, cand)?;
            continue;
        }

        // Linear candidate: collect all exact 127-mer anchor diagonal runs.
        groups.clear();
        forbidden.clear();
        let seq_len = cand.seq.len();
        let mut roller = WindowRoller::new(127);
        for i in 0..seq_len {
            let b = cand.seq[i];
            if !is_acgt_ascii(b) {
                roller.reset();
                continue;
            }
            let code = ASCII_TO_2BIT[b as usize];
            let Some((key, raw_is_rc)) = roller.push(code) else {
                continue;
            };
            let Some(occs) = occ_index.get(&key) else {
                continue;
            };
            let start = i + 1 - 127;
            let new_orient = if raw_is_rc { 1u8 } else { 0u8 };
            for occ in occs.iter() {
                let acc = &accepted[occ.acc_id as usize];
                let dir = new_orient ^ occ.orient;
                let acc_len = acc.seq.len();
                let delta: i64 = if !acc.is_circle {
                    let p_s = if dir == 0 {
                        occ.pos as i64
                    } else {
                        acc_len as i64 - 127 - occ.pos as i64
                    };
                    p_s - start as i64
                } else {
                    let lm = acc_len as i64;
                    let p_s = if dir == 0 {
                        occ.pos as i64
                    } else {
                        (lm - 127 - occ.pos as i64).rem_euclid(lm)
                    };
                    (p_s - start as i64).rem_euclid(lm)
                };
                let dkey = DiagKey {
                    acc_id: occ.acc_id,
                    dir,
                    delta,
                };
                let entry = groups.entry(dkey).or_default();
                if let Some(last) = entry.last_mut() {
                    if start <= last.1 {
                        if start + 127 > last.1 {
                            last.1 = start + 127;
                        }
                        continue;
                    }
                }
                entry.push((start, start + 127));
            }
        }

        for (dkey, runs) in groups.iter() {
            let acc = &accepted[dkey.acc_id as usize];
            for &(a, b) in runs.iter() {
                let (n0, n1) = extend_match(&cand.seq, acc, dkey.dir, dkey.delta, a, b);
                subtract_legal_overlap(&cand, acc, dkey.dir, dkey.delta, n0, n1, &mut forbidden);
            }
        }

        if forbidden.is_empty() {
            add_accepted(&mut accepted, &mut occ_index, cand)?;
            continue;
        }

        forbidden.sort_unstable_by_key(|&(a, b)| (a, b));
        let mut merged: Vec<(usize, usize)> = Vec::new();
        for (a, b) in forbidden.drain(..) {
            if a >= b {
                continue;
            }
            if let Some(last) = merged.last_mut() {
                if a <= last.1 {
                    if b > last.1 {
                        last.1 = b;
                    }
                    continue;
                }
            }
            merged.push((a, b));
        }

        // Residual components of [0, L) \ union(forbidden).
        let mut residuals: Vec<(usize, usize)> = Vec::new();
        let mut cursor = 0usize;
        for (a, b) in merged.into_iter() {
            let a = a.min(seq_len);
            let b = b.min(seq_len);
            if a > cursor {
                residuals.push((cursor, a));
            }
            if b > cursor {
                cursor = b;
            }
            if cursor >= seq_len {
                break;
            }
        }
        if cursor < seq_len {
            residuals.push((cursor, seq_len));
        }

        for (l, r) in residuals {
            let rlen = r.saturating_sub(l);
            if rlen < MIN_ISLAND_LEN || rlen < cand.k {
                continue;
            }
            let rcand = make_residual(&cand, l, r);
            let clen = rcand.seq.len();
            if !canonical_kmers_unique(&rcand.seq, rcand.k) {
                continue;
            }
            if clen >= MIN_SEED_LEN {
                if linear_admission(clen, &rcand.depth, rcand.k, rcand.c1, MIN_SEED_LEN) {
                    heap.push(Pending {
                        cand: rcand,
                        uid: uid_counter,
                    });
                    uid_counter += 1;
                }
            } else if clen >= MIN_ISLAND_LEN
                && linear_admission(clen, &rcand.depth, rcand.k, rcand.c1, MIN_ISLAND_LEN)
            {
                islands.push(SeedRecord {
                    seq: rcand.seq,
                    is_circular: false,
                    source_k: rcand.k,
                    closure_support: 0,
                });
            }
        }
    }

    let mut out = Vec::with_capacity(accepted.len());
    for acc in accepted {
        out.push(SeedRecord {
            seq: acc.seq,
            is_circular: acc.is_circle,
            source_k: acc.k,
            closure_support: acc.closure_support,
        });
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Public driver
// ---------------------------------------------------------------------------

fn measure_median_mate_len(pe_file: &mut File) -> Result<usize> {
    let mut reader = SpillReader::open(pe_file)?;
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    let mut lengths: Vec<usize> = Vec::new();
    loop {
        if !reader.next_pair_into(&mut r1, &mut r2)? {
            break;
        }
        lengths.push(r1.len());
        lengths.push(r2.len());
    }
    if lengths.is_empty() {
        return Ok(0);
    }
    lengths.sort_unstable();
    Ok(lengths[(lengths.len() - 1) / 2])
}

/// Production entry point: computes median mate length from the validated PE
/// spill and extracts trusted seeds/circles and isolated islands.
pub fn extract_seeds_from_spills(
    pe_file: &mut File,
    sr_file: &mut File,
    cfg: &SeedExtractConfig,
) -> Result<SeedExtractOutcome> {
    let median_mate_len = measure_median_mate_len(pe_file)?;
    extract_seeds_from_spills_with_median(pe_file, sr_file, cfg, median_mate_len)
}

/// Entry point with a precomputed median corrected individual-mate length
/// (used by the V2 driver which already owns the corrected bank lengths).
pub fn extract_seeds_from_spills_with_median(
    pe_file: &mut File,
    sr_file: &mut File,
    cfg: &SeedExtractConfig,
    median_mate_len: usize,
) -> Result<SeedExtractOutcome> {
    let schedule = match &cfg.k_schedule_override {
        Some(v) => {
            ensure!(
                !v.is_empty(),
                "seed extraction k schedule override is empty"
            );
            v.clone()
        }
        None => vec![51usize, 81, 127],
    };
    for &k in schedule.iter() {
        ensure!(
            k >= 3 && k % 2 == 1 && k + 1 <= PACKED_KEY_MAX_BASES,
            "invalid scheduled k={} (must be odd >=3 and k+1 <= {})",
            k,
            PACKED_KEY_MAX_BASES
        );
    }

    let mut per_k: Vec<SeedKTelemetry> = Vec::with_capacity(schedule.len());
    let mut all_candidates: Vec<Candidate> = Vec::new();
    let mut islands: Vec<SeedRecord> = Vec::new();
    for &k in schedule.iter() {
        let processed = process_k(pe_file, sr_file, k, cfg)?;
        per_k.push(processed.telemetry);
        all_candidates.extend(processed.candidates);
        islands.extend(processed.islands);
    }

    let seeds = reconcile_candidates(all_candidates, &mut islands)?;
    if seeds.is_empty() {
        bail!(
            "NoTrustedSeeds: no k in schedule {:?} produced an eligible trusted linear seed or verified circle",
            schedule
        );
    }
    Ok(SeedExtractOutcome {
        schedule,
        median_mate_len,
        seeds,
        isolated_islands: islands,
        per_k,
    })
}

// ---------------------------------------------------------------------------
// Unit tests: packed strand counters and deterministic shard merge
// ---------------------------------------------------------------------------

/// Generous per-test exact-table budget: the small tables used in the unit
/// tests below never exhaust the merge-phase allowance, while every
/// reservation stays fully accounted so the tests can assert the `T2_SPEC`
/// §1.1 RAII invariant `budget.used() == 0` after dropping their tables.
#[cfg(test)]
fn test_budget() -> Arc<ExactTableBudget> {
    Arc::new(ExactTableBudget::new(MERGE_EXACT_BUDGET_BYTES))
}

#[cfg(test)]
mod packed_strand_tests {
    use super::*;

    /// S1 closure regression: the packed `(fwd: u16, rev: u16)` strand split
    /// of `ExactCountTable` must saturate independently per half (zero carry
    /// bleed between the u16 halves), keep `count_at` equal to the exact sum
    /// of both halves at saturation, and survive the deterministic
    /// `build_exact_from_shards` merge with `strand_packed == true` and
    /// verbatim packed raw words.
    #[test]
    fn s1_packed_strand_counts_saturation_and_shard_merge() -> Result<()> {
        let salt = 0x5555_6666_7777_8888u64;
        let key_fwd = PackedKey {
            w: [0x0123_4567_89AB_CDEF, 0x1111_1111_1111_1111, 2, 3, 4],
        };
        let key_sat = PackedKey {
            w: [0x0FED_CBA9_8765_4321, 0xCCCC_CCCC_CCCC_CCCC, 5, 6, 7],
        };

        // (a) Reverse-only initialization: `(0, 1)` with `count_at == 1`.
        let budget = test_budget();
        let mut tt = ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
        tt.increment_strand(&key_fwd, true)?;
        let slot = tt.find(&key_fwd).expect("reverse-initialized slot");
        assert_eq!(tt.strand_counts_at(slot), (0, 1));
        assert_eq!(tt.count_at(slot), 1);

        // (b) Forward half saturates at `u16::MAX` with zero carry bleed into
        //     the reverse half.
        for _ in 0..u16::MAX as u32 {
            tt.increment_strand(&key_fwd, false)?;
        }
        assert_eq!(tt.strand_counts_at(slot), (u16::MAX, 1));
        tt.increment_strand(&key_fwd, false)?;
        assert_eq!(
            tt.strand_counts_at(slot),
            (u16::MAX, 1),
            "forward saturation must not bleed into the reverse half"
        );
        assert_eq!(tt.count_at(slot), 65_536);

        // (c) Reverse half saturates too: `(u16::MAX, u16::MAX)` with
        //     `count_at == 131_070` (no whole-word u32 wraparound).
        for _ in 0..(u16::MAX as u32 - 1) {
            tt.increment_strand(&key_fwd, true)?;
        }
        assert_eq!(tt.strand_counts_at(slot), (u16::MAX, u16::MAX));
        tt.increment_strand(&key_fwd, true)?;
        assert_eq!(
            tt.strand_counts_at(slot),
            (u16::MAX, u16::MAX),
            "reverse saturation must freeze both halves"
        );
        assert_eq!(tt.count_at(slot), 131_070);

        // (d) Deterministic shard merge preserves `strand_packed == true` and
        //     the verbatim packed raw counts, including a fully saturated slot
        //     inserted via `insert_known_raw`.
        let mut shard_a =
            ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
        shard_a.increment_strand(&key_fwd, false)?;
        shard_a.increment_strand(&key_fwd, false)?;
        shard_a.increment_strand(&key_fwd, true)?;
        shard_a.increment_strand(&key_fwd, true)?;
        shard_a.increment_strand(&key_fwd, true)?;
        let mut shard_b =
            ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
        shard_b.insert_known_raw(&key_sat, ((u16::MAX as u32) << 16) | (u16::MAX as u32))?;

        let merged = build_exact_from_shards(vec![shard_a, shard_b], 1024, salt, None, &budget)?;
        assert!(merged.strand_packed, "merge must preserve strand packing");
        let merged_fwd = merged.find(&key_fwd).expect("fwd key merged");
        assert_eq!(merged.strand_counts_at(merged_fwd), (2, 3));
        assert_eq!(merged.count_at(merged_fwd), 5);
        let merged_sat = merged.find(&key_sat).expect("saturated key merged");
        assert_eq!(merged.strand_counts_at(merged_sat), (u16::MAX, u16::MAX));
        assert_eq!(merged.count_at(merged_sat), 131_070);

        // RAII hygiene: dropping every surviving table must return the
        // shared test budget to zero (`shard_a`/`shard_b` were moved into
        // the merge and released inside `build_exact_from_shards`).
        drop(merged);
        drop(tt);
        assert_eq!(budget.used(), 0, "all reservations must be released");
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// T2 unit tests (`T2_SPEC` §2): RAII per-round exact-table budget, unified
// sorted-merge collision zero drift, dynamic high-occupancy Bloom gate
// ---------------------------------------------------------------------------

#[cfg(test)]
mod t2_stage1_tests {
    use super::*;

    /// Deterministic distinct-key factory: key `i` packs a bijective mix of
    /// `i` into word 0 (odd multiplier) plus a fixed nonzero suffix, so keys
    /// never collide as values and never hash-start on the zero key.
    fn distinct_key(i: u64) -> PackedKey {
        PackedKey {
            w: [
                i.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1,
                0x1234_5678_9ABC_DEF0 ^ i,
                0x0F1E_2D3C_4B5A_6978,
                0,
                0,
            ],
        }
    }

    /// Brute-force search for two keys whose `hash_packed_key` start slots
    /// collide at `cap` under `salt`. `Ord` on `PackedKey` compares limbs
    /// from `w[4]` down to `w[0]`; with every limb but `w[0]` fixed, the
    /// smaller `w[0]` decides which key sorts first, so the returned pair is
    /// always `(k_small, k_large)` with `k_small < k_large`.
    fn colliding_pair(salt: u64, cap: usize) -> (PackedKey, PackedKey) {
        let mask = cap - 1;
        let mut first_w0 = vec![0u64; cap];
        let mut occupied = vec![false; cap];
        for i in 1..=1_000_000u64 {
            let w0 = i.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
            let key = PackedKey {
                w: [w0, 0x0F1E_2D3C_4B5A_6978, 0xA5A5_5A5A_A5A5_5A5A, 0, 0],
            };
            let slot = (hash_packed_key(&key, salt) as usize) & mask;
            if occupied[slot] {
                let other = PackedKey {
                    w: [
                        first_w0[slot],
                        0x0F1E_2D3C_4B5A_6978,
                        0xA5A5_5A5A_A5A5_5A5A,
                        0,
                        0,
                    ],
                };
                let (k_small, k_large) = if other < key {
                    (other, key)
                } else {
                    (key, other)
                };
                return (k_small, k_large);
            }
            occupied[slot] = true;
            first_w0[slot] = w0;
        }
        panic!("no colliding key pair found for salt {salt:#x} at cap {cap}");
    }

    /// `T2_SPEC` §2.1: the per-`k`-round RAII budget must return to
    /// `used() == 0` after every round's tables and standalone reservations
    /// are dropped — across two sequential rounds, one bounded
    /// `grow_double()` per round, and a mid-round merge-buffer reservation —
    /// an over-budget initial acquisition must fail with `ResourceLimit`
    /// without leaving any partial debit, and a budget-exhausted grow must
    /// leave exactly the surviving table's reservation until it is dropped.
    #[test]
    fn test_exact_table_raii_budget_cross_k_zero_leak() -> Result<()> {
        // One 1024-slot table costs `1024 * 44 = 45_056` bytes; growing to
        // 2048 slots transiently holds both arrays (`45_056 + 90_112`), so a
        // `160 KiB` ceiling comfortably admits a full round.
        const TABLE1: usize = 1024 * 44;
        const TABLE2: usize = 2048 * 44;
        assert_eq!(TABLE1, 45_056);
        assert_eq!(TABLE2, 90_112);
        let budget = Arc::new(ExactTableBudget::new(160 * 1024));

        for round in 0..2u32 {
            let salt = if round == 0 {
                0x0BAD_C0DE_D00D_F00Du64
            } else {
                0x5EED_5EED_5EED_5EEDu64
            };
            let strand_packed = round == 1;
            let mut table = ExactCountTable::try_new_bounded_with_budget(
                1024,
                2048,
                salt,
                strand_packed,
                &budget,
            )?;
            assert_eq!(budget.used(), TABLE1, "round {round}: initial reservation");

            // 870 distinct keys stay inside the initial capacity; the 871st
            // triggers exactly one bounded 1024 -> 2048 grow.
            for i in 0..870u64 {
                table.increment(&distinct_key(i))?;
            }
            assert_eq!(table.capacity(), 1024);
            assert_eq!(budget.used(), TABLE1, "round {round}: no grow yet");
            table.increment(&distinct_key(870))?;
            assert_eq!(table.capacity(), 2048, "round {round}: one bounded grow");
            assert_eq!(table.len(), 871);
            // The grow swapped the old guard for the new one exactly once:
            // the outstanding account is exactly the doubled table.
            assert_eq!(
                budget.used(),
                TABLE2,
                "round {round}: doubled reservation only (old guard dropped exactly once)"
            );
            let slot871 = table
                .find(&distinct_key(870))
                .expect("pending key must be findable after the grow");
            assert_eq!(table.count_at(slot871), 1);

            // A standalone merge-buffer reservation on the same budget.
            let entries_res = BudgetReservation::try_acquire(&budget, TABLE1)?;
            assert_eq!(
                budget.used(),
                TABLE2 + TABLE1,
                "round {round}: merge buffer held"
            );
            drop(entries_res);
            assert_eq!(
                budget.used(),
                TABLE2,
                "round {round}: merge buffer released"
            );

            drop(table);
            assert_eq!(
                budget.used(),
                0,
                "round {round}: table drop must release every byte"
            );
        }

        // Over-budget initial acquisition fails cleanly with `ResourceLimit`
        // and leaves zero partial debit (RAII rollback on the failed path).
        let tiny = Arc::new(ExactTableBudget::new(TABLE1 - 1));
        let err = ExactCountTable::try_new_bounded_with_budget(
            1024,
            2048,
            0x0BAD_C0DE_D00D_F00Du64,
            false,
            &tiny,
        )
        .err()
        .expect("initial acquisition beyond the budget must fail");
        let msg = format!("{err:#}");
        assert!(msg.contains("ResourceLimit"), "unexpected error: {msg}");
        assert_eq!(tiny.used(), 0, "failed acquisition must not debit");

        // Budget-exhausted grow: the pending increment fails with
        // `ResourceLimit`, the table (holding exactly its own reservation)
        // survives, and dropping it returns the budget to zero.
        let exact = Arc::new(ExactTableBudget::new(TABLE1));
        let mut table = ExactCountTable::try_new_bounded_with_budget(
            1024,
            2048,
            0x0BAD_C0DE_D00D_F00Du64,
            false,
            &exact,
        )?;
        for i in 0..870u64 {
            table.increment(&distinct_key(100_000 + i))?;
        }
        let err = table
            .increment(&distinct_key(200_000))
            .err()
            .expect("grow beyond the budget must fail");
        let msg = format!("{err:#}");
        assert!(msg.contains("ResourceLimit"), "unexpected error: {msg}");
        assert_eq!(table.capacity(), 1024, "failed grow must not resize");
        assert_eq!(
            table.len(),
            870,
            "failed grow must not insert the pending key"
        );
        assert_eq!(
            exact.used(),
            TABLE1,
            "failed grow must leave exactly the table reservation"
        );
        drop(table);
        assert_eq!(
            exact.used(),
            0,
            "failed-grow table must still release cleanly"
        );
        Ok(())
    }

    /// `T2_SPEC` §2.2: a colliding (smaller pure-ambiguous, larger normal)
    /// key pair must produce a merged layout that is 100% slot-by-slot equal
    /// to the sorted `insert_known_raw` baseline — the unified single-sort
    /// merge eliminates the `[RT-P0-1]` Blocker-B collision slot swap — and
    /// a single pure-ambiguous key must push an 870/1024 union over the 85%
    /// ceiling into the canonical 871/1024 -> 2048 doubling.
    #[test]
    fn test_non_overflow_collision_zero_drift_with_pure_ambig() -> Result<()> {
        let budget = test_budget();
        let salt = 0xC01D_C01D_C01D_C01Du64;
        let cap = 1024usize;
        let (k_small, k_large) = colliding_pair(salt, cap);
        // Precondition: the pair genuinely starts at the same slot and the
        // smaller key sorts first.
        assert_eq!(
            (hash_packed_key(&k_small, salt) as usize) & (cap - 1),
            (hash_packed_key(&k_large, salt) as usize) & (cap - 1),
            "search must produce a same-start-slot collision pair"
        );
        assert!(k_small < k_large);

        // Baseline: insert both keys in canonical sorted order via
        // `insert_known_raw` — the smaller key is pure-ambiguous, so its
        // settled word is `settle_raw_ambig(0, A)`; the larger key carries a
        // normal `(rev << 16) | fwd` strand word.
        let ambig_a = 7u32;
        let large_raw = 3u32 | (2u32 << 16);
        let mut baseline =
            ExactCountTable::try_new_bounded_with_budget(cap, cap, salt, true, &budget)?;
        baseline.insert_known_raw(&k_small, settle_raw_ambig(0, ambig_a))?;
        baseline.insert_known_raw(&k_large, large_raw)?;
        assert_eq!(baseline.len(), 2);
        let s_small = baseline.find(&k_small).expect("small key in baseline");
        let s_large = baseline.find(&k_large).expect("large key in baseline");
        assert_eq!(baseline.counts[s_small], settle_raw_ambig(0, ambig_a));
        assert_eq!(baseline.counts[s_large], large_raw);
        // The colliding keys occupy the shared start slot and its probe
        // successor — exactly the drift-sensitive configuration.
        assert_eq!(
            s_small,
            (hash_packed_key(&k_small, salt) as usize) & (cap - 1)
        );
        assert_ne!(s_large, s_small);

        // Merged path: the larger key enters a shard as a normal strand key
        // (so the drain order puts it first), the smaller key is
        // pure-ambiguous and arrives only via `ambig_counts` — the exact
        // configuration that used to swap the collision slots.
        let mut shard =
            ExactCountTable::try_new_bounded_with_budget(cap, cap, salt, true, &budget)?;
        shard.increment_strand(&k_large, false)?;
        shard.increment_strand(&k_large, false)?;
        shard.increment_strand(&k_large, false)?;
        shard.increment_strand(&k_large, true)?;
        shard.increment_strand(&k_large, true)?;
        assert_eq!(
            shard.strand_counts_at(shard.find(&k_large).expect("large key in shard")),
            (3, 2)
        );
        let mut ambig_counts: FxHashMap<PackedKey, u32> = FxHashMap::default();
        ambig_counts.insert(k_small, ambig_a);
        let merged = build_exact_from_shards(vec![shard], cap, salt, Some(&ambig_counts), &budget)?;
        assert_eq!(merged.len(), 2);
        assert_eq!(
            merged.capacity(),
            cap,
            "2-entry union must not double merged_cap"
        );
        assert_eq!(
            merged.keys, baseline.keys,
            "slot layout must be slot-by-slot identical to the sorted baseline"
        );
        assert_eq!(
            merged.counts, baseline.counts,
            "counts must be slot-by-slot identical to the sorted baseline"
        );

        // Pure-ambig ceiling crossing: 870 normal keys + 1 pure-ambiguous key
        // form an 871-entry union > 85% of 1024, so the canonical merged_cap
        // must double to 2048 and admit every key.
        let mut shards: Vec<ExactCountTable> = (0..2usize)
            .map(|_| ExactCountTable::try_new_bounded_with_budget(512, 1024, salt, true, &budget))
            .collect::<Result<Vec<_>>>()?;
        for i in 0..870u64 {
            shards[(i % 2) as usize].increment_strand(&distinct_key(50_000 + i), (i % 3) == 0)?;
        }
        let k_pure = distinct_key(999_999);
        let mut ambig2: FxHashMap<PackedKey, u32> = FxHashMap::default();
        ambig2.insert(k_pure, 5u32);
        let merged2 = build_exact_from_shards(shards, cap, salt, Some(&ambig2), &budget)?;
        assert_eq!(merged2.len(), 871);
        assert_eq!(
            merged2.capacity(),
            2048,
            "871-entry union must double the canonical merged_cap"
        );
        let s_pure = merged2
            .find(&k_pure)
            .expect("pure-ambiguous key must be merged in");
        assert_eq!(merged2.strand_counts_at(s_pure), (5, 0));
        assert_eq!(merged2.count_at(s_pure), 5);

        // Slot-by-slot equality with the fully sorted baseline table at the
        // doubled capacity.
        let mut baseline2 =
            ExactCountTable::try_new_bounded_with_budget(2048, 2048, salt, true, &budget)?;
        let mut union: Vec<(PackedKey, u32)> = Vec::with_capacity(871);
        for i in 0..870u64 {
            let raw = if (i % 3) == 0 { 1u32 << 16 } else { 1u32 };
            union.push((distinct_key(50_000 + i), raw));
        }
        union.push((k_pure, settle_raw_ambig(0, 5)));
        union.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        for (key, raw) in union {
            baseline2.insert_known_raw(&key, raw)?;
        }
        assert_eq!(
            merged2.keys, baseline2.keys,
            "doubled merge layout must equal the sorted baseline"
        );
        assert_eq!(merged2.counts, baseline2.counts);

        // RAII hygiene across the whole test.
        drop(merged2);
        drop(baseline2);
        drop(merged);
        drop(baseline);
        assert_eq!(budget.used(), 0, "every reservation must be released");
        Ok(())
    }

    /// `T2_SPEC` §2.3: the dynamic high-occupancy Bloom gate — threshold
    /// comparisons are strict (`0.150000` stays on the legacy floor), and
    /// `passes_min` accepts exactly the counters at or above its floor while
    /// `passes()` delegates to `min_count = 2`.
    #[test]
    fn test_bloom_passes_min_threshold_and_high_occ_gate() -> Result<()> {
        assert_eq!(choose_min_bloom_count(0.149_999), 2);
        assert_eq!(choose_min_bloom_count(HIGH_BLOOM_OCC_THRESHOLD), 2);
        assert_eq!(choose_min_bloom_count(0.150_001), 3);
        assert_eq!(
            choose_min_bloom_count(0.127_149),
            2,
            "9-strain S3 historical maximum must stay on the legacy floor"
        );
        assert_eq!(
            choose_min_bloom_count(0.244_574),
            3,
            "SRR1515967-like occupancy must tighten the gate"
        );

        let bloom = AtomicCountingBloom2Bit::try_with_bytes(4096)?;
        let key = PackedKey {
            w: [0x0123_4567_89AB_CDEF, 0x1111_1111_1111_1111, 2, 3, 4],
        };
        // Zero observations: both floors reject.
        assert!(!bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 2));
        assert!(!bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 3));
        // Two increments: every addressed counter sits at 2 -> the legacy
        // floor passes, the tightened floor rejects.
        bloom.increment_parallel(&key, 31, KEY_KIND_VERTEX);
        bloom.increment_parallel(&key, 31, KEY_KIND_VERTEX);
        assert!(bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 2));
        assert!(
            bloom.passes(&key, 31, KEY_KIND_VERTEX),
            "passes() must delegate to min_count = 2"
        );
        assert!(!bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 3));
        // Third increment: every addressed counter saturates at 3 -> both
        // floors pass.
        bloom.increment_parallel(&key, 31, KEY_KIND_VERTEX);
        assert!(bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 2));
        assert!(bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 3));
        Ok(())
    }

    /// Vote kinds used to replay a per-shard observation stream exactly the
    /// way `stream_pair_key_batches_exact` + the `build_exact_from_shards`
    /// unified settlement process one shard: `Fwd` / `Rev` observations go
    /// through `increment_strand`, `Ambig` observations are deferred into
    /// the ambiguous count and settled inside the canonical merge.
    #[derive(Clone, Copy)]
    enum VotePlan {
        Fwd,
        Rev,
        Ambig,
    }

    fn run_ambig_plan(
        votes: &[VotePlan],
        salt: u64,
        key: &PackedKey,
        budget: &Arc<ExactTableBudget>,
    ) -> Result<ExactCountTable> {
        let mut shard =
            ExactCountTable::try_new_bounded_with_budget(1024, 2048, salt, true, budget)?;
        let mut ambig: FxHashMap<PackedKey, u32> = FxHashMap::default();
        for v in votes {
            match *v {
                VotePlan::Fwd => shard.increment_strand(key, false)?,
                VotePlan::Rev => shard.increment_strand(key, true)?,
                VotePlan::Ambig => {
                    // `[RT-ON-1]`: ambiguous observations never feed a biased
                    // forward/reverse vote into the shard table; they are
                    // deferred to the unified merge settlement.
                    let cnt = ambig.entry(*key).or_insert(0u32);
                    *cnt = cnt.saturating_add(1);
                }
            }
        }
        build_exact_from_shards(vec![shard], 1024, salt, Some(&ambig), budget)
    }

    /// `[RT-ON-1]` (`T2_SPEC` §1.2): ambiguous vote settlement must satisfy
    /// `count_at == min(sat16(F) + sat16(R) + A, 131_070)` for ambiguous
    /// votes arriving first / middle / last / at multiple points, for
    /// forward-saturated, reverse-saturated, dual-saturated and
    /// ambiguous-only keys, and must be 100% RC-symmetric under a global
    /// strand swap.
    #[test]
    fn test_rt_on_1_ambig_saturation_order_independent_rc_symmetric() -> Result<()> {
        const SAT: u32 = u16::MAX as u32;
        const TOTAL_SAT: u32 = 131_070;
        let salt = 0x4242_4242_4242_4242u64;
        let budget = test_budget();
        let key = PackedKey {
            w: [0xDEAD_BEEF_CAFE_F00D, 0x0123_4567_89AB_CDEF, 5, 6, 7],
        };

        // Ambiguous votes first / middle / last / sprinkled at multiple
        // points between forward and reverse observations.
        let plans = |f: u32, r: u32, a: u32| -> Vec<Vec<VotePlan>> {
            let mut first = Vec::new();
            for _ in 0..a {
                first.push(VotePlan::Ambig);
            }
            for _ in 0..f {
                first.push(VotePlan::Fwd);
            }
            for _ in 0..r {
                first.push(VotePlan::Rev);
            }
            let mut middle = Vec::new();
            let f_lo = f / 2;
            for _ in 0..f_lo {
                middle.push(VotePlan::Fwd);
            }
            for _ in 0..a {
                middle.push(VotePlan::Ambig);
            }
            for _ in 0..(f - f_lo) {
                middle.push(VotePlan::Fwd);
            }
            for _ in 0..r {
                middle.push(VotePlan::Rev);
            }
            let mut last = Vec::new();
            for _ in 0..f {
                last.push(VotePlan::Fwd);
            }
            for _ in 0..r {
                last.push(VotePlan::Rev);
            }
            for _ in 0..a {
                last.push(VotePlan::Ambig);
            }
            let mut sprinkled = Vec::with_capacity((f + r + a) as usize);
            let (mut fi, mut ri, mut ai) = (0u32, 0u32, 0u32);
            while fi < f || ri < r || ai < a {
                if fi < f {
                    sprinkled.push(VotePlan::Fwd);
                    fi += 1;
                }
                if ai < a {
                    sprinkled.push(VotePlan::Ambig);
                    ai += 1;
                }
                if ri < r {
                    sprinkled.push(VotePlan::Rev);
                    ri += 1;
                }
            }
            vec![first, middle, last, sprinkled]
        };

        // Settled-half expectation: fill the forward half up to saturation,
        // then spill the remainder into the reverse half (verbatim
        // `T2_SPEC` §1.2 arithmetic, identical to `settle_raw_ambig`).
        let expected = |f: u32, r: u32, a: u32| -> (u16, u16) {
            let fwd0 = f.min(SAT);
            let rev0 = r.min(SAT);
            let take_fwd = a.min(SAT - fwd0);
            let fwd = (fwd0 + take_fwd) as u16;
            let rem = a - take_fwd;
            let rev = (rev0 + rem.min(SAT - rev0)) as u16;
            (fwd, rev)
        };

        let cases: Vec<(u32, u32, u32)> = vec![
            (700, 300, 0),           // no ambiguity: raw word unchanged
            (700, 300, 5),           // ambiguous votes fit in the forward half
            (65_535, 0, 5),          // forward-saturated: spill to reverse
            (65_535, 65_535, 10),    // dual-saturated: count pinned at 131_070
            (100, 200, 65_400),      // large ambiguous block, no spill needed
            (60_000, 5_000, 10_000), // forward fills to 65_535, spill follows
            (0, 0, 5),               // ambiguous-only key (merge-insert path)
            (0, 0, 70_000),          // ambiguous-only key beyond u16::MAX
        ];

        for &(f, r, a) in cases.iter() {
            let (exp_fwd, exp_rev) = expected(f, r, a);
            let exp_total = (f.min(SAT) + r.min(SAT) + a).min(TOTAL_SAT);
            for (pi, plan) in plans(f, r, a).into_iter().enumerate() {
                let tt = run_ambig_plan(&plan, salt, &key, &budget)?;
                let slot = tt
                    .find(&key)
                    .unwrap_or_else(|| panic!("case ({f},{r},{a}) plan {pi}: key must be present"));
                assert_eq!(
                    tt.strand_counts_at(slot),
                    (exp_fwd, exp_rev),
                    "case ({f},{r},{a}) plan {pi}: settled strand halves must be order-independent"
                );
                assert_eq!(
                    tt.count_at(slot),
                    exp_total,
                    "case ({f},{r},{a}) plan {pi}: count_at must equal \
                     min(sat16(F) + sat16(R) + A, 131_070)"
                );
            }
        }

        // RC symmetry: swapping the strand of every observation must leave
        // `count_at` unchanged in every case.
        for &(f, r, a) in cases.iter() {
            let plan_fwd = plans(f, r, a).remove(0);
            let plan_rc = plans(r, f, a).remove(0);
            let tt_fwd = run_ambig_plan(&plan_fwd, salt, &key, &budget)?;
            let tt_rc = run_ambig_plan(&plan_rc, salt, &key, &budget)?;
            let slot_fwd = tt_fwd.find(&key).expect("forward key present");
            let slot_rc = tt_rc.find(&key).expect("rc-swapped key present");
            assert_eq!(
                tt_fwd.count_at(slot_fwd),
                tt_rc.count_at(slot_rc),
                "case ({f},{r},{a}): count_at must be RC-symmetric"
            );
            let (exp_fwd_rc, exp_rev_rc) = expected(r, f, a);
            assert_eq!(
                tt_rc.strand_counts_at(slot_rc),
                (exp_fwd_rc, exp_rev_rc),
                "case ({f},{r},{a}): rc-swapped halves must equal the swapped expectation"
            );
        }

        assert_eq!(
            budget.used(),
            0,
            "every merged table must release its reservation"
        );
        Ok(())
    }

    /// `T2_SPEC` §1.1 regression: bounded `grow_double()` behavior (870/871
    /// triggers 1024 -> 2048; 1740/1741 rejects at `max_cap` with
    /// `ResourceLimit`), duplicate-key stability, packed raw-word fidelity
    /// across rehash, non-overflow baseline layout stability, canonical
    /// `merged_cap` doubling and 4-shard vs 8-shard skewed merge
    /// bit-identicality.
    #[test]
    fn test_exact_table_bounded_grow_and_determinism() -> Result<()> {
        let salt = 0x0BAD_C0DE_D00D_F00Du64;
        let budget = test_budget();

        // ---- (a) 870 distinct keys fit at cap 1024 without growth and
        //         without any extra budget debit ----
        let mut tt =
            ExactCountTable::try_new_bounded_with_budget(1024, 2048, salt, false, &budget)?;
        for i in 0..870u64 {
            tt.increment(&distinct_key(i))?;
        }
        assert_eq!(tt.len, 870);
        assert_eq!(tt.capacity(), 1024);
        assert_eq!(tt.rehash_count, 0);
        assert_eq!(
            budget.used(),
            1024 * 44,
            "filling without hitting the ceiling must not change the reservation"
        );

        // ---- (b) the 871st distinct key triggers exactly one bounded
        //         1024 -> 2048 grow and the pending key is re-probed with
        //         the new mask ----
        let k871 = distinct_key(870);
        tt.increment(&k871)?;
        assert_eq!(tt.capacity(), 2048, "870/871 must trigger one bounded grow");
        assert_eq!(tt.rehash_count, 1);
        assert_eq!(tt.len, 871);
        let slot871 = tt
            .find(&k871)
            .expect("pending key must be findable after the grow (new-mask re-probe)");
        assert_eq!(tt.count_at(slot871), 1);
        assert_eq!(
            budget.used(),
            2048 * 44,
            "net outstanding reservation after one grow must be new_cap * 44 \
             (reserve new_cap * 44, old guard dropped exactly once)"
        );

        // ---- (c) duplicate keys after growth: exact u32 count bump, no
        //         growth, no duplicate entries ----
        let k0 = distinct_key(0);
        tt.increment(&k0)?;
        let slot0 = tt.find(&k0).expect("key 0 must survive the rehash");
        assert_eq!(tt.count_at(slot0), 2);
        assert_eq!(tt.len, 871);
        assert_eq!(tt.rehash_count, 1, "duplicate increments must not grow");

        // ---- (d) every pre-grow key keeps its exact count after the
        //         rehash (raw-word verbatim rehash invariant) ----
        for i in 0..871u64 {
            let key = distinct_key(i);
            let slot = tt
                .find(&key)
                .unwrap_or_else(|| panic!("key {i} lost across the bounded rehash"));
            let expected = if i == 0 { 2 } else { 1 };
            assert_eq!(tt.count_at(slot), expected);
        }

        // ---- (e) 1740 fits (after growth); the 1741st key is rejected at
        //         max_cap with ResourceLimit and nothing changes ----
        let mut tt2 =
            ExactCountTable::try_new_bounded_with_budget(1024, 2048, salt, false, &budget)?;
        for i in 0..1740u64 {
            tt2.increment(&distinct_key(i))?;
        }
        assert_eq!(tt2.capacity(), 2048);
        assert_eq!(tt2.rehash_count, 1);
        assert_eq!(tt2.len, 1740);
        let err = tt2
            .increment(&distinct_key(1740))
            .err()
            .expect("1741st key must be rejected at max_cap 2048");
        let msg = format!("{err:#}");
        assert!(msg.contains("ResourceLimit"), "unexpected error: {msg}");
        assert_eq!(tt2.len, 1740, "rejected insert must not count");
        assert_eq!(tt2.capacity(), 2048, "rejected insert must not grow");
        assert_eq!(tt2.rehash_count, 1);

        // ---- (f) packed raw u32 word fidelity across growth ----
        let salt_p = 0x5151_5151_5151_5151u64;
        let mut tp =
            ExactCountTable::try_new_bounded_with_budget(1024, 2048, salt_p, true, &budget)?;
        let key_p = PackedKey {
            w: [0xA5A5_5A5A_C3C3_3C3C, 7, 8, 9, 10],
        };
        for _ in 0..700 {
            tp.increment_strand(&key_p, false)?;
        }
        for _ in 0..300 {
            tp.increment_strand(&key_p, true)?;
        }
        let slot_p = tp.find(&key_p).expect("packed key present");
        assert_eq!(tp.strand_counts_at(slot_p), (700, 300));
        // Force the bounded grow with distinct filler keys.
        for i in 0..870u64 {
            tp.increment(&distinct_key(10_000 + i))?;
        }
        assert_eq!(tp.capacity(), 2048);
        assert_eq!(tp.rehash_count, 1);
        let slot_p2 = tp.find(&key_p).expect("packed key survives the rehash");
        assert_eq!(
            tp.strand_counts_at(slot_p2),
            (700, 300),
            "packed (fwd << 16) | rev word must be rehashed verbatim"
        );
        assert_eq!(tp.count_at(slot_p2), 1000);

        // ---- (g) non-overflow baseline layout unchanged: a bounded table
        //         that never hits the ceiling is bit-identical to the strict
        //         fixed-capacity table ----
        let mut fixed =
            ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, false, &budget)?;
        let mut bounded =
            ExactCountTable::try_new_bounded_with_budget(1024, 2048, salt, false, &budget)?;
        for i in 0..800u64 {
            let key = distinct_key(20_000 + i);
            fixed.increment(&key)?;
            bounded.increment(&key)?;
        }
        assert_eq!(fixed.keys, bounded.keys, "identical slot layout");
        assert_eq!(fixed.counts, bounded.counts, "identical counts layout");
        assert_eq!(fixed.len, bounded.len);

        // ---- (h) 4-shard vs 8-shard skewed merge bit-identicality: the
        //         same 500-key set in two deliberately different skewed
        //         per-shard distributions merges bit-identically ----
        let key_set: Vec<PackedKey> = (0..500u64).map(distinct_key).collect();
        let mut shards4: Vec<ExactCountTable> = (0..4usize)
            .map(|_| ExactCountTable::try_new_bounded_with_budget(256, 512, salt, false, &budget))
            .collect::<Result<Vec<_>>>()?;
        let dist4 = [200usize, 150, 100, 50];
        {
            let mut idx = 0usize;
            for (s, &n) in dist4.iter().enumerate() {
                for _ in 0..n {
                    shards4[s].increment(&key_set[idx])?;
                    idx += 1;
                }
            }
            assert_eq!(idx, 500);
        }
        let mut shards8: Vec<ExactCountTable> = (0..8usize)
            .map(|_| ExactCountTable::try_new_bounded_with_budget(128, 256, salt, false, &budget))
            .collect::<Result<Vec<_>>>()?;
        let dist8 = [85usize, 80, 75, 70, 65, 60, 50, 15];
        {
            let mut idx = 0usize;
            for (s, &n) in dist8.iter().enumerate() {
                for _ in 0..n {
                    shards8[s].increment(&key_set[idx])?;
                    idx += 1;
                }
            }
            assert_eq!(idx, 500);
        }
        let merged4 = build_exact_from_shards(shards4, 1024, salt, None, &budget)?;
        let merged8 = build_exact_from_shards(shards8, 1024, salt, None, &budget)?;
        assert_eq!(
            merged4.capacity(),
            1024,
            "500 entries <= 85% of 1024: merged_cap must not double"
        );
        assert_eq!(
            merged4.keys, merged8.keys,
            "4-shard vs 8-shard skewed merge layouts must be bit-identical"
        );
        assert_eq!(merged4.counts, merged8.counts);

        // ---- (i) canonical merged_cap doubling: 900 entries > 85% of
        //         total_cap 1024 must double merged_cap to 2048 for both
        //         shardings with bit-identical layouts ----
        let key_set2: Vec<PackedKey> = (0..900u64).map(distinct_key).collect();
        let mut shards4b: Vec<ExactCountTable> = (0..4usize)
            .map(|_| ExactCountTable::try_new_bounded_with_budget(256, 512, salt, false, &budget))
            .collect::<Result<Vec<_>>>()?;
        let dist4b = [300usize, 250, 200, 150];
        {
            let mut idx = 0usize;
            for (s, &n) in dist4b.iter().enumerate() {
                for _ in 0..n {
                    shards4b[s].increment(&key_set2[idx])?;
                    idx += 1;
                }
            }
            assert_eq!(idx, 900);
        }
        let mut shards8b: Vec<ExactCountTable> = (0..8usize)
            .map(|_| ExactCountTable::try_new_bounded_with_budget(128, 256, salt, false, &budget))
            .collect::<Result<Vec<_>>>()?;
        let dist8b = [120usize, 120, 120, 120, 115, 105, 100, 100];
        {
            let mut idx = 0usize;
            for (s, &n) in dist8b.iter().enumerate() {
                for _ in 0..n {
                    shards8b[s].increment(&key_set2[idx])?;
                    idx += 1;
                }
            }
            assert_eq!(idx, 900);
        }
        let merged4b = build_exact_from_shards(shards4b, 1024, salt, None, &budget)?;
        let merged8b = build_exact_from_shards(shards8b, 1024, salt, None, &budget)?;
        assert_eq!(
            merged4b.capacity(),
            2048,
            "900 > 85% of 1024 must double the canonical merged_cap"
        );
        assert_eq!(merged4b.len, 900);
        assert_eq!(
            merged4b.keys, merged8b.keys,
            "doubled merged layouts must be bit-identical across shardings"
        );
        assert_eq!(merged4b.counts, merged8b.counts);

        // RAII hygiene across the whole test.
        drop(merged4b);
        drop(merged8b);
        drop(merged4);
        drop(merged8);
        drop(bounded);
        drop(fixed);
        drop(tp);
        drop(tt2);
        drop(tt);
        assert_eq!(budget.used(), 0, "every reservation must be released");
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Unit tests: typed transition-port decode (`MissingVertex` vs `Invariant`)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod transition_port_tests {
    use super::*;

    /// Deterministic non-palindromic (k+1)-mer: bases `TCTCTC` packed into
    /// word 0 (12 bits, all higher limbs zero).
    fn transition_test_key() -> PackedKey {
        PackedKey {
            w: [0b11_01_11_01_11_01, 0, 0, 0, 0],
        }
    }

    /// Canonical (min(key, revcomp)) prefix and suffix k-mers, derived with
    /// the exact same bit arithmetic as [`decode_transition_ports_typed`].
    fn canonical_ports(k: usize) -> (PackedKey, PackedKey) {
        let tkey = transition_test_key();
        let prefix = tkey.shift_right2_copy();
        let suffix = tkey.masked_copy(k);
        let comp_b = 3 - tkey.low_base();
        let rc_p = revcomp_key(&prefix, k);
        let rc_s = {
            let mut r = rc_p.shift_right2_copy();
            r.set_base_at_bitpos(2 * (k - 1), comp_b);
            r.mask_to_bits(k);
            r
        };
        let canon_p = if rc_p < prefix { rc_p } else { prefix };
        let canon_s = if rc_s < suffix { rc_s } else { suffix };
        (canon_p, canon_s)
    }

    /// S1 closure regression: `decode_transition_ports_typed` must classify a
    /// missing endpoint vertex (the `SRR1515967` failure mode) as skippable
    /// `MissingVertex`, while slot-range breaches and depth < 2 vertices stay
    /// hard `Invariant` errors that propagate and are never swallowed.
    #[test]
    fn test_decode_transition_ports_typed_missing_vertex_vs_invariant() -> Result<()> {
        let k = 5usize;
        let salt = 0x5555_6666_7777_8888u64;
        let budget = test_budget();
        let tkey = transition_test_key();
        let (canon_p, canon_s) = canonical_ports(k);
        assert_ne!(
            canon_p, canon_s,
            "test key must yield distinct port vertices"
        );

        // (a) Missing prefix vertex: empty vtable, empty `slot_to_vid`.
        {
            let vtable =
                ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
            let err = match decode_transition_ports_typed(&tkey, k, &vtable, &[]) {
                Ok(_) => panic!("empty vtable must miss the prefix vertex"),
                Err(e) => e,
            };
            assert_eq!(
                err,
                TransitionPortError::MissingVertex(
                    "internal graph inconsistency: missing prefix vertex"
                )
            );
            assert_eq!(
                err.message(),
                "internal graph inconsistency: missing prefix vertex"
            );
        }

        // (b) Missing suffix vertex: prefix vertex present and mapped to a
        //     valid id, suffix key absent from the vtable.
        {
            let mut vtable =
                ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
            vtable.insert_known_raw(&canon_p, 2)?;
            let slot_to_vid = vec![0u32; vtable.capacity()];
            let err = match decode_transition_ports_typed(&tkey, k, &vtable, &slot_to_vid) {
                Ok(_) => panic!("vtable without the suffix vertex must miss it"),
                Err(e) => e,
            };
            assert_eq!(
                err,
                TransitionPortError::MissingVertex(
                    "internal graph inconsistency: missing suffix vertex"
                )
            );
            assert_eq!(
                err.message(),
                "internal graph inconsistency: missing suffix vertex"
            );
        }

        // (c) Slot out of range: both vertices present, `slot_to_vid`
        //     truncated -> hard `Invariant`, never a skippable classification.
        {
            let mut vtable =
                ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
            vtable.insert_known_raw(&canon_p, 2)?;
            vtable.insert_known_raw(&canon_s, 2)?;
            let err = match decode_transition_ports_typed(&tkey, k, &vtable, &[]) {
                Ok(_) => panic!("truncated slot_to_vid must breach the range invariant"),
                Err(e) => e,
            };
            assert_eq!(
                err,
                TransitionPortError::Invariant(
                    "internal graph inconsistency: prefix slot out of range"
                )
            );
            assert_eq!(
                err.message(),
                "internal graph inconsistency: prefix slot out of range"
            );
        }

        // (d) depth < 2: both vertices present, every slot mapped to
        //     `u32::MAX` -> hard `Invariant`, never a skippable classification.
        {
            let mut vtable =
                ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
            vtable.insert_known_raw(&canon_p, 2)?;
            vtable.insert_known_raw(&canon_s, 2)?;
            let slot_to_vid = vec![u32::MAX; vtable.capacity()];
            let err = match decode_transition_ports_typed(&tkey, k, &vtable, &slot_to_vid) {
                Ok(_) => panic!("u32::MAX vertex id must breach the depth invariant"),
                Err(e) => e,
            };
            assert_eq!(
                err,
                TransitionPortError::Invariant(
                    "internal graph inconsistency: prefix vertex has depth < 2"
                )
            );
            assert_eq!(
                err.message(),
                "internal graph inconsistency: prefix vertex has depth < 2"
            );
        }

        // (e) Symmetric suffix depth < 2: prefix mapped to a valid id, suffix
        //     slot left at `u32::MAX`.
        {
            let mut vtable =
                ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
            vtable.insert_known_raw(&canon_p, 2)?;
            vtable.insert_known_raw(&canon_s, 2)?;
            let slot_p = vtable.find(&canon_p).expect("prefix vertex slot");
            let mut slot_to_vid = vec![u32::MAX; vtable.capacity()];
            slot_to_vid[slot_p] = 0;
            let err = match decode_transition_ports_typed(&tkey, k, &vtable, &slot_to_vid) {
                Ok(_) => panic!("suffix u32::MAX vertex id must breach the depth invariant"),
                Err(e) => e,
            };
            assert_eq!(
                err,
                TransitionPortError::Invariant(
                    "internal graph inconsistency: suffix vertex has depth < 2"
                )
            );
            assert_eq!(
                err.message(),
                "internal graph inconsistency: suffix vertex has depth < 2"
            );
        }

        // RAII hygiene: every test table was dropped at the end of its block,
        // so the shared test budget must be back to zero.
        assert_eq!(budget.used(), 0, "all reservations must be released");
        Ok(())
    }
}
