//! Route-C-Probe Stage 1: compact k=31 read error correction.
//!
//! HYBRID_CB_SPEC §2.2 (Bug 2) revision:
//! - Pass 1 streams every k=31 window through a fixed 1 GiB packed 2-bit
//!   counting Bloom filter with three deterministic distinct hash positions.
//!   Admission requires all three counters to be >= 2.
//! - Pass 2 uses a fixed-capacity, non-doubling `KmerTable` (default `2^26`
//!   16-byte slots, max load 70%).  Capacity exhaustion is rejected explicitly
//!   and there is no `grow()`.  The Bloom filter is dropped before correction.
//! - The adaptive solid threshold is the first error-descent valley of the
//!   radius-2 smoothed coverage histogram, with exact-rational predicates,
//!   explicit fallback reasons, strict exclusion of H[0]/H[1]/H[4095], and
//!   the RT-11 `upper = clamp(floor((12*peak+50)/100), 3, 32)` bound.
//!
//! Correction is anchor-and-extend: a base supported by an already-solid
//! original 31-mer is never overwritten, and a non-solid base is changed only
//! when exactly one substitution makes every covering k-mer plus the next
//! three downstream k-mers solid.
//!
//! DUALSIGNAL_STRAND_SPEC §1 revision:
//! - `KmerSlot` packs a saturating all-HQ corroboration counter `hq_cnt`
//!   into its former tail padding (layout stays exactly 16 bytes).
//! - The Q-aware pipeline scans every ACGT 31-mer window in Passes 1-2 and
//!   enables dual-signal solidity (`set_dual_signal(true)`): above the
//!   coverage threshold, a slot is solid only when its all-HQ corroboration
//!   count or its balanced two-strand support passes `passes_dual_signal`.
//! - Pass 3 Phase B repairs isolated high-Q errors under a downstream-only
//!   immutable anchor plus the `is_phase_b_vetoed` all-HQ corroboration veto.

use crate::common::bitseq::{is_acgt_ascii, BitSeqArena, ReadBank, ASCII_TO_2BIT};
use crate::common::kmer::splitmix64;
use crate::ingest::trim_merge::{ArenaLowQBits, ReadBankLowQMask};
use std::fmt;
use std::mem::size_of;
use tracing::info;

/// k-mer size for the Route-C-Probe prefilter/table/extend map.
pub const ENGINE_C_K: usize = 31;

const OCCUPIED_BIT: u64 = 1u64 << 63;
const KMER_MASK_31: u64 = (1u64 << (2 * ENGINE_C_K)) - 1;
/// Maximum extra bases trimmed inward from a read end when looking for a solid
/// G1 anchor.
pub const G1_MAX_TRIM: usize = 5;

/// Production counting Bloom filter size: fixed 1 GiB.
pub const DEFAULT_BLOOM_BYTES: usize = 1usize << 30;
/// Production fixed `KmerTable` capacity: `2^26` slots x 16 bytes = 1 GiB.
pub const DEFAULT_KMER_TABLE_SLOTS: usize = 1usize << 26;
/// Coverage histogram bins `0..=4095`; bin 4095 is the overflow bin.
pub const HIST_BINS: usize = 4096;
/// Highest histogram bin index (overflow bin).
pub const HIST_MAX: usize = HIST_BINS - 1;

const BLOOM_SALT2: u64 = 0x9E37_79B9_7F4A_7C15;
const BLOOM_SALT3: u64 = 0xC2B2_AE3D_27D4_EB4F;

/// Errors returned by the bounded Stage-1 correction machinery.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum KmerCorrectError {
    /// A fallible allocation failed before work started.
    AllocationFailed(String),
    /// `KmerTable` reached its fixed 70% load ceiling before insertion.
    TableCapacityExhausted { capacity: usize, max_entries: usize },
}

impl fmt::Display for KmerCorrectError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            KmerCorrectError::AllocationFailed(msg) => {
                write!(f, "skesa_v2 allocation failed: {msg}")
            }
            KmerCorrectError::TableCapacityExhausted {
                capacity,
                max_entries,
            } => write!(
                f,
                "KmerTable capacity exhausted: fixed capacity={} slots, max load=70% ({}) entries; refusing unbounded growth",
                capacity, max_entries
            ),
        }
    }
}

impl std::error::Error for KmerCorrectError {}

/// Configuration for Stage 1 correction.
#[derive(Clone, Debug)]
pub struct Stage1Config {
    /// Counting Bloom byte size. Production default is fixed at 1 GiB.
    pub bloom_bytes: usize,
    /// Fixed `KmerTable` slot count. Production default is `2^26`.
    pub table_slots: usize,
    /// Optional hard override of the adaptive solid threshold. When `Some`,
    /// the value is applied (via `apply_solid_min`) before `solid_kmers` is
    /// counted, before Fallback Gate 2 is evaluated, and before the table is
    /// returned; `None` keeps the histogram-derived threshold.
    pub solid_min_override: Option<u16>,
}

impl Default for Stage1Config {
    fn default() -> Self {
        Self {
            bloom_bytes: DEFAULT_BLOOM_BYTES,
            table_slots: DEFAULT_KMER_TABLE_SLOTS,
            solid_min_override: None,
        }
    }
}

impl Stage1Config {
    /// Small-footprint configuration for unit tests and tiny fixtures.
    pub fn for_tests() -> Self {
        Self {
            bloom_bytes: 4 * 1024 * 1024,
            table_slots: 1 << 16,
            solid_min_override: None,
        }
    }
}

/// Result of estimating `solid_min` from the coverage histogram.
#[derive(Clone, Debug, PartialEq)]
pub struct ThresholdEstimate {
    /// Total occupied table entries counted into the histogram (all bins).
    pub hist_entries: u64,
    /// N = sum(H[2..=4094]).
    pub mass_n: u64,
    /// F = H[4095] (overflow bin).
    pub overflow_count: u64,
    /// F / (N + F), zero when N + F == 0.
    pub overflow_fraction: f64,
    /// Lowest argmax(c * H[c]) over c = 3..=4094, or 0 when absent.
    pub c_peak: usize,
    /// First qualified valley coverage, or 0 when fallback/no valley.
    pub c_valley: usize,
    /// RT-11 upper bound: clamp(floor((12*peak+50)/100), 3, 32).
    pub upper: usize,
    /// Selected solid threshold (3 on every fallback).
    pub solid_min: u16,
    /// Explicit fallback reason, or None when the first-valley threshold won.
    pub fallback_reason: Option<&'static str>,
    /// H[peak] count.
    pub h_peak: u64,
}

/// Summary statistics emitted by Stage 1.
#[derive(Clone, Debug, Default)]
pub struct Stage1Stats {
    pub prefilter_mib: usize,
    pub bloom_bytes: usize,
    pub bloom_nonzero_counters: usize,
    pub bloom_occupancy: f64,
    pub approx_distinct: u64,
    pub table_entries: usize,
    pub table_capacity: usize,
    pub table_load: f64,
    pub hist_entries: u64,
    pub hist_mass_n: u64,
    pub overflow_count: u64,
    pub overflow_fraction: f64,
    pub c_peak: usize,
    pub c_valley: usize,
    pub upper: usize,
    pub solid_min: u16,
    pub fallback_reason: Option<&'static str>,
    pub solid_kmers: usize,
    pub corrected_bases: usize,
    pub modified_reads: usize,
    pub total_bases: usize,
    pub total_reads: usize,
    pub corrected_bases_pct: f64,
    pub modified_reads_pct: f64,
    pub table_mib: f64,
    pub vmhwm_mib: f64,
    /// True when the Q-aware low-Q-first correction channel ran (no fallback).
    pub q_aware: bool,
    /// Global high-quality base fraction measured at ingest (`0.0` when the
    /// quality channel was unavailable).
    pub hq_base_frac: f64,
    /// Bases corrected at low-Q (`Q < 20`) positions by the Q-aware channel.
    pub lowq_corrected_bases: usize,
    /// Occupied k-mer slots meeting the coverage threshold but rejected by
    /// the dual-signal strand predicate (`0` on legacy/fallback pipelines).
    pub dual_rejected_kmers: usize,
}

/// Fixed counting Bloom filter with packed 2-bit saturating counters.
///
/// Three deterministic distinct hash positions are incremented per observed
/// k-mer.  A k-mer is admitted to Pass 2 only when all three counters are
/// >= 2.  The default production allocation is exactly 1 GiB (4 counters per
/// byte, `2^32` counters); `try_with_bytes` provides a small test constructor.
pub struct CountingBloom {
    counters: Vec<u8>,
    mask: usize,
    nonzero_counters: usize,
    byte_len: usize,
}

impl CountingBloom {
    /// Allocates the fixed 1 GiB production Bloom filter.
    pub fn try_new_default() -> Result<Self, KmerCorrectError> {
        Self::try_with_bytes(DEFAULT_BLOOM_BYTES)
    }

    /// Allocates a power-of-two-counter-count Bloom filter of at most `bytes`
    /// bytes (rounded down to a whole power-of-two 2-bit counter table, with a
    /// 1024-counter minimum).  Used by tests to avoid allocating 1 GiB.
    pub fn try_with_bytes(bytes: usize) -> Result<Self, KmerCorrectError> {
        let wanted_counters = bytes.max(1).checked_mul(4).ok_or_else(|| {
            KmerCorrectError::AllocationFailed("bloom counter size overflow".into())
        })?;
        let cap = if wanted_counters.is_power_of_two() {
            wanted_counters
        } else {
            1usize << (usize::BITS - 1 - wanted_counters.leading_zeros())
        };
        let cap = cap.max(1024);
        let byte_len = cap / 4;
        let mut counters = Vec::new();
        counters.try_reserve_exact(byte_len).map_err(|e| {
            KmerCorrectError::AllocationFailed(format!(
                "counting Bloom try_reserve_exact({} bytes) failed: {}",
                byte_len, e
            ))
        })?;
        counters.resize(byte_len, 0);
        Ok(Self {
            counters,
            mask: cap - 1,
            nonzero_counters: 0,
            byte_len,
        })
    }

    #[inline]
    pub fn bytes(&self) -> usize {
        self.byte_len
    }

    #[inline]
    pub fn counter_count(&self) -> usize {
        self.mask + 1
    }

    #[inline]
    pub fn nonzero_counters(&self) -> usize {
        self.nonzero_counters
    }

    #[inline]
    pub fn occupancy(&self) -> f64 {
        if self.counter_count() == 0 {
            0.0
        } else {
            self.nonzero_counters as f64 / self.counter_count() as f64
        }
    }

    #[inline]
    fn positions(&self, key: u64) -> [usize; 3] {
        let mask = self.mask;
        let a = (splitmix64(key) as usize) & mask;
        let mut b = (splitmix64(key ^ BLOOM_SALT2) as usize) & mask;
        if b == a {
            b = (b + 1) & mask;
        }
        let mut c = (splitmix64(key ^ BLOOM_SALT3) as usize) & mask;
        while c == a || c == b {
            c = (c + 1) & mask;
        }
        [a, b, c]
    }

    #[inline]
    fn get_counter(counters: &[u8], idx: usize) -> u8 {
        let byte = counters[idx >> 2];
        (byte >> ((idx & 3) * 2)) & 0b11
    }

    #[inline]
    fn increment_counter(counters: &mut [u8], idx: usize) -> bool {
        let byte_idx = idx >> 2;
        let shift = (idx & 3) * 2;
        let cur = (counters[byte_idx] >> shift) & 0b11;
        let became_nonzero = cur == 0;
        if cur < 3 {
            let next = cur + 1;
            counters[byte_idx] = (counters[byte_idx] & !(0b11u8 << shift)) | (next << shift);
        }
        became_nonzero
    }

    /// Increments all three positions (saturating at 3).  Returns true when
    /// all three counters were zero before the increment.
    pub fn increment(&mut self, key: u64) -> bool {
        let [a, b, c] = self.positions(key);
        let was_new = Self::get_counter(&self.counters, a) == 0
            && Self::get_counter(&self.counters, b) == 0
            && Self::get_counter(&self.counters, c) == 0;
        for idx in [a, b, c] {
            if Self::increment_counter(&mut self.counters, idx) {
                self.nonzero_counters += 1;
            }
        }
        was_new
    }

    /// Admission predicate: all three counters must be >= 2.
    #[inline]
    pub fn passes(&self, key: u64) -> bool {
        let [a, b, c] = self.positions(key);
        Self::get_counter(&self.counters, a) >= 2
            && Self::get_counter(&self.counters, b) >= 2
            && Self::get_counter(&self.counters, c) >= 2
    }
}

/// One open-addressed table entry. `key_occ` stores the canonical k-mer in its
/// low 62 bits and `OCCUPIED_BIT` in bit 63. `hq_cnt` is the dual-signal
/// all-HQ corroboration counter, packed into the former 3-byte tail padding
/// (layout stays exactly 16 bytes).
#[derive(Clone, Copy, Debug)]
pub(crate) struct KmerSlot {
    key_occ: u64,
    fwd_cov: u16,
    rev_cov: u16,
    /// Saturating count of observations whose whole 31-mer window carried no
    /// low-Q base (all-HQ corroboration; used by `passes_dual_signal`).
    hq_cnt: u16,
    adj_mask: u8,
    // 1 byte of tail padding remains; `size_of::<KmerSlot>() == 16`.
}

const _: () = assert!(size_of::<KmerSlot>() == 16);

impl KmerSlot {
    const EMPTY: KmerSlot = KmerSlot {
        key_occ: 0,
        fwd_cov: 0,
        rev_cov: 0,
        hq_cnt: 0,
        adj_mask: 0,
    };

    #[inline]
    fn is_occupied(&self) -> bool {
        self.key_occ & OCCUPIED_BIT != 0
    }

    #[inline]
    pub(crate) fn key(&self) -> u64 {
        self.key_occ & !OCCUPIED_BIT
    }

    #[inline]
    pub(crate) fn total_cov(&self) -> u16 {
        self.fwd_cov.saturating_add(self.rev_cov)
    }

    #[inline]
    pub(crate) fn adj_mask(&self) -> u8 {
        self.adj_mask
    }
}

/// Fixed-capacity, non-doubling Pass-2 table of canonical u64 k=31 k-mers.
///
/// Production capacity is `2^26` 16-byte slots (1 GiB) with a 70% maximum
/// load.  There is intentionally no `grow()` or replacement table; exhaustion
/// returns `KmerCorrectError::TableCapacityExhausted`.
pub struct KmerTable {
    slots: Vec<KmerSlot>,
    len: usize,
    solid_min: u16,
    /// Dual-signal solidity switch (`false` = legacy semantics). Enabled via
    /// [`KmerTable::set_dual_signal`] before solid-kmer counting in the
    /// Q-aware pipeline, so `super_read.rs` inherits identical solidity
    /// semantics without touching that frozen module.
    dual_signal: bool,
}

impl KmerTable {
    /// Allocates the fixed production table (`2^26` slots).
    pub fn try_new_fixed() -> Result<Self, KmerCorrectError> {
        Self::try_with_slots(DEFAULT_KMER_TABLE_SLOTS)
    }

    /// Fallible constructor for a fixed-capacity table with `slots` rounded up
    /// to a power of two (minimum 2).
    pub fn try_with_slots(slots: usize) -> Result<Self, KmerCorrectError> {
        let cap = slots.max(2).next_power_of_two();
        let mut v = Vec::new();
        v.try_reserve_exact(cap).map_err(|e| {
            KmerCorrectError::AllocationFailed(format!(
                "KmerTable try_reserve_exact({} slots) failed: {}",
                cap, e
            ))
        })?;
        v.resize(cap, KmerSlot::EMPTY);
        Ok(Self {
            slots: v,
            len: 0,
            solid_min: 3,
            dual_signal: false,
        })
    }

    /// Small/infallible constructor intended for tests.
    pub fn with_slots(slots: usize) -> Self {
        Self::try_with_slots(slots).expect("test-sized KmerTable allocation must succeed")
    }

    #[inline]
    pub fn capacity(&self) -> usize {
        self.slots.len()
    }

    #[inline]
    pub fn max_entries(&self) -> usize {
        self.slots.len().saturating_mul(7) / 10
    }

    #[inline]
    pub fn load_factor(&self) -> f64 {
        if self.slots.is_empty() {
            0.0
        } else {
            self.len as f64 / self.slots.len() as f64
        }
    }

    #[inline]
    fn hash_slot(key: u64, mask: usize) -> usize {
        (splitmix64(key) as usize) & mask
    }

    fn find_slot(&self, key: u64) -> Option<usize> {
        let mask = self.slots.len() - 1;
        let mut idx = Self::hash_slot(key, mask);
        loop {
            let slot = &self.slots[idx];
            if !slot.is_occupied() {
                return None;
            }
            if slot.key() == key {
                return Some(idx);
            }
            idx = (idx + 1) & mask;
        }
    }

    /// Finds an existing slot or the empty insertion slot, rejecting insertion
    /// explicitly when the 70% load ceiling would be exceeded.
    fn find_or_insert_slot(&self, key: u64) -> Result<(usize, bool), KmerCorrectError> {
        let mask = self.slots.len() - 1;
        let mut idx = Self::hash_slot(key, mask);
        loop {
            let slot = &self.slots[idx];
            if !slot.is_occupied() {
                let max_entries = self.max_entries();
                if self.len >= max_entries {
                    return Err(KmerCorrectError::TableCapacityExhausted {
                        capacity: self.slots.len(),
                        max_entries,
                    });
                }
                return Ok((idx, true));
            }
            if slot.key() == key {
                return Ok((idx, false));
            }
            idx = (idx + 1) & mask;
        }
    }

    /// Observes one k-mer occurrence.  Fails explicitly if a new key would
    /// exceed the fixed 70% load ceiling.
    pub fn observe(
        &mut self,
        canonical_key: u64,
        is_reverse: bool,
        next_base: Option<u8>,
    ) -> Result<(), KmerCorrectError> {
        self.observe_with_qual(canonical_key, is_reverse, next_base, false)
    }

    /// Q-aware observation: identical `fwd_cov`/`rev_cov`/`adj_mask`
    /// bookkeeping to [`KmerTable::observe`], plus a saturating increment of
    /// the all-HQ corroboration counter `hq_cnt` when `is_all_hq` is true
    /// (the whole 31-mer window carried no low-Q base).  Fails explicitly if
    /// a new key would exceed the fixed 70% load ceiling.
    pub fn observe_with_qual(
        &mut self,
        canonical_key: u64,
        is_reverse: bool,
        next_base: Option<u8>,
        is_all_hq: bool,
    ) -> Result<(), KmerCorrectError> {
        let (idx, newly_occupied) = self.find_or_insert_slot(canonical_key)?;
        {
            let slot = &mut self.slots[idx];
            if newly_occupied {
                slot.key_occ = canonical_key | OCCUPIED_BIT;
                slot.fwd_cov = 0;
                slot.rev_cov = 0;
                slot.hq_cnt = 0;
                slot.adj_mask = 0;
            }
            if is_all_hq {
                slot.hq_cnt = slot.hq_cnt.saturating_add(1);
            }
            if is_reverse {
                slot.rev_cov = slot.rev_cov.saturating_add(1);
                if let Some(b) = next_base {
                    slot.adj_mask |= ((1u8 << (b & 3)) & 0x0F) << 4;
                }
            } else {
                slot.fwd_cov = slot.fwd_cov.saturating_add(1);
                if let Some(b) = next_base {
                    slot.adj_mask |= (1u8 << (b & 3)) & 0x0F;
                }
            }
        }
        if newly_occupied {
            self.len += 1;
        }
        Ok(())
    }

    /// Builds the 4096-bin exact coverage histogram, clamping overflow to 4095.
    pub fn coverage_histogram(&self) -> [u64; HIST_BINS] {
        let mut hist = [0u64; HIST_BINS];
        for slot in self.iter_occupied() {
            let cov = slot.total_cov() as usize;
            hist[cov.min(HIST_MAX)] = hist[cov.min(HIST_MAX)].saturating_add(1);
        }
        hist
    }

    #[inline]
    pub fn apply_solid_min(&mut self, solid_min: u16) {
        self.solid_min = solid_min;
    }

    /// Enables or disables dual-signal solidity. When enabled,
    /// [`KmerTable::slot_is_solid`] and [`KmerTable::is_solid_kmer`]
    /// additionally require the dual-signal predicate
    /// ([`KmerTable::passes_dual_signal`]); when disabled, legacy coverage
    /// semantics apply (default, and on every legacy/fallback pipeline).
    pub(crate) fn set_dual_signal(&mut self, enabled: bool) {
        self.dual_signal = enabled;
    }

    /// Dual-signal predicate (RT-DS-1, u32 arithmetic): a slot passes when it
    /// carries at least `hq_solid_min = max(solid_min / 2, 2)` all-HQ
    /// observations, or when both strands hold `>= 2` observations and the
    /// weaker strand reaches at least 10% of the total coverage.
    #[inline]
    fn passes_dual_signal(slot: &KmerSlot, solid_min: u16) -> bool {
        let total_u32 = (slot.fwd_cov as u32) + (slot.rev_cov as u32);
        let min_s = slot.fwd_cov.min(slot.rev_cov) as u32;
        let hq_solid_min = (solid_min / 2).max(2) as u32;
        (slot.hq_cnt as u32) >= hq_solid_min || (min_s >= 2 && min_s * 10 >= total_u32)
    }

    /// Phase B corroboration veto (RT-DS-1): true when the canonical slot of
    /// `kmer` carries at least `max(solid_min / 2, 2)` all-HQ observations.
    /// Deliberately independent of strand balance so true strand-biased
    /// high-Q alleles such as `(fwd=3, rev=4, hq=7)`, `(10, 0, 10)` and
    /// `(11, 0, 11)` are protected from high-Q edits while singleton high-Q
    /// errors remain repairable.
    pub(crate) fn is_phase_b_vetoed(&self, kmer: u64, solid_min: u16) -> bool {
        let rc = crate::common::kmer::KmerInt::rev_comp(&kmer, ENGINE_C_K);
        let canonical = kmer.min(rc);
        match self.lookup_slot(canonical) {
            Some(slot) => slot.hq_cnt >= (solid_min / 2).max(2),
            None => false,
        }
    }

    /// Counts occupied slots whose total coverage reaches the table's solid
    /// threshold but which fail the dual-signal predicate (telemetry only;
    /// meaningful only once `set_dual_signal(true)` is active).
    pub(crate) fn count_dual_rejected(&self) -> usize {
        self.iter_occupied()
            .filter(|slot| {
                let total_u32 = (slot.fwd_cov as u32) + (slot.rev_cov as u32);
                total_u32 >= self.solid_min as u32
                    && !Self::passes_dual_signal(slot, self.solid_min)
            })
            .count()
    }

    /// Recomputes the adaptive threshold from the exact coverage histogram.
    pub fn derive_solid_min(&mut self) -> ThresholdEstimate {
        let hist = self.coverage_histogram();
        let estimate = estimate_solid_min_from_hist(&hist);
        self.solid_min = estimate.solid_min;
        estimate
    }

    #[inline]
    fn is_solid_slot(slot: &KmerSlot, solid_min: u16, dual_signal: bool) -> bool {
        let total_u32 = (slot.fwd_cov as u32) + (slot.rev_cov as u32);
        if total_u32 < solid_min as u32 {
            return false;
        }
        // Donor strand safeguard: above coverage 10 both strands must be seen.
        if total_u32 > 10 && (slot.fwd_cov == 0 || slot.rev_cov == 0) {
            return false;
        }
        if !dual_signal {
            return true;
        }
        Self::passes_dual_signal(slot, solid_min)
    }

    #[inline]
    fn lookup_slot(&self, key: u64) -> Option<&KmerSlot> {
        self.find_slot(key).map(|idx| &self.slots[idx])
    }

    /// Tests whether a raw (either-strand) k-mer value is solid.
    #[inline]
    pub fn is_solid_kmer(&self, kmer: u64) -> bool {
        let rc = crate::common::kmer::KmerInt::rev_comp(&kmer, ENGINE_C_K);
        let canonical = kmer.min(rc);
        match self.lookup_slot(canonical) {
            Some(slot) => Self::is_solid_slot(slot, self.solid_min, self.dual_signal),
            None => false,
        }
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub fn solid_min(&self) -> u16 {
        self.solid_min
    }

    pub fn table_mib(&self) -> f64 {
        (self.slots.len() * size_of::<KmerSlot>()) as f64 / (1024.0 * 1024.0)
    }

    /// Iterates occupied slots (used by Stage 2 direct map construction).
    pub(crate) fn iter_occupied(&self) -> impl Iterator<Item = &KmerSlot> {
        self.slots.iter().filter(|s| s.is_occupied())
    }

    pub(crate) fn slot_is_solid(&self, slot: &KmerSlot) -> bool {
        Self::is_solid_slot(slot, self.solid_min, self.dual_signal)
    }
}

/// Result of Stage 1: correction statistics plus the compact exact table that
/// Stage 2 compresses into a read-only `CompactExtendMap`.
pub struct Stage1Outcome {
    pub table: KmerTable,
    pub stats: Stage1Stats,
}

/// Exact-rational first-valley threshold estimator (HYBRID_CB_SPEC §2.2).
///
/// `H[0]`, `H[1]`, and overflow `H[4095]` are strictly ignored during
/// estimation.  `D[c]` is the radius-2 mean of `H[max(2,c-2)..=min(4094,c+2)]`
/// and all comparisons use exact u128 cross-multiplication.
pub fn estimate_solid_min_from_hist(hist: &[u64; HIST_BINS]) -> ThresholdEstimate {
    let mut hist_entries_u128: u128 = 0;
    for &v in hist.iter() {
        hist_entries_u128 = hist_entries_u128.saturating_add(v as u128);
    }
    let mut n_u128: u128 = 0;
    for &v in hist[2..=HIST_MAX - 1].iter() {
        n_u128 = n_u128.saturating_add(v as u128);
    }
    let overflow_count = hist[HIST_MAX];
    let f_u128 = overflow_count as u128;
    let denom = n_u128.saturating_add(f_u128);
    let overflow_fraction = if denom == 0 {
        0.0
    } else {
        f_u128 as f64 / denom as f64
    };
    let hist_entries = u64::try_from(hist_entries_u128).unwrap_or(u64::MAX);
    let mass_n = u64::try_from(n_u128).unwrap_or(u64::MAX);

    // D[c] = mean(H[max(2,c-2)..=min(4094,c+2)]) as exact numerator/denominator.
    let mut d_sum = [0u128; HIST_BINS];
    let mut d_cnt = [0u128; HIST_BINS];
    for c in 2..=HIST_MAX - 1 {
        let lo = c.saturating_sub(2).max(2);
        let hi = (c + 2).min(HIST_MAX - 1);
        let mut sum: u128 = 0;
        for v in lo..=hi {
            sum = sum.saturating_add(hist[v] as u128);
        }
        d_sum[c] = sum;
        d_cnt[c] = (hi - lo + 1) as u128;
    }

    let d_gt = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) > d_sum[b].saturating_mul(d_cnt[a])
    };
    let d_eq = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) == d_sum[b].saturating_mul(d_cnt[a])
    };
    let d_lt = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) < d_sum[b].saturating_mul(d_cnt[a])
    };

    // Peak = lowest argmax(c * H[c]) over c = 3..=4094 (overflow ignored).
    let mut c_peak = 0usize;
    let mut best_weight: u128 = 0;
    for c in 3..=HIST_MAX - 1 {
        let weight = (hist[c] as u128).saturating_mul(c as u128);
        if weight > best_weight {
            best_weight = weight;
            c_peak = c;
        }
    }
    let h_peak = hist[c_peak];

    let upper_for = |peak: usize| -> usize {
        let raw = (12u128.saturating_mul(peak as u128) + 50) / 100;
        let raw = usize::try_from(raw).unwrap_or(usize::MAX);
        raw.clamp(3, 32)
    };
    let upper = upper_for(c_peak);

    let fallback = |reason: &'static str, c_valley: usize, upper: usize| -> ThresholdEstimate {
        ThresholdEstimate {
            hist_entries,
            mass_n,
            overflow_count,
            overflow_fraction,
            c_peak,
            c_valley,
            upper,
            solid_min: 3,
            fallback_reason: Some(reason),
            h_peak,
        }
    };

    // Ordered fallback predicates.
    if n_u128 == 0 && overflow_count == 0 {
        return fallback("EMPTY", 0, upper);
    }
    if 10u128.saturating_mul(f_u128) > 9u128.saturating_mul(n_u128.saturating_add(f_u128)) {
        return fallback("OVERFLOW_DOMINATED", 0, upper);
    }
    if n_u128 < 1000 || c_peak < 8 || h_peak < 10 {
        return fallback("INSUFFICIENT", 0, upper);
    }

    // FLAT over c = 2..=min(64, peak).
    let flat_end = 64usize.min(c_peak);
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
    let max_is_zero = d_sum[max_idx] == 0;
    let is_flat = if max_is_zero {
        true
    } else {
        let smax = d_sum[max_idx];
        let cmax = d_cnt[max_idx];
        let smin = d_sum[min_idx];
        let cmin = d_cnt[min_idx];
        // 100*(Dmax - Dmin) <= 5*Dmax, exact after multiplying by cmax*cmin.
        let diff_num = smax
            .saturating_mul(cmin)
            .saturating_sub(smin.saturating_mul(cmax));
        let lhs = 100u128.saturating_mul(diff_num);
        let rhs = 5u128.saturating_mul(smax).saturating_mul(cmin);
        lhs <= rhs
    };
    if is_flat {
        return fallback("FLAT", 0, upper);
    }

    // First-valley scan: c = 3..=min(32, peak-1), strictly first match.
    let scan_end = 32usize.min(c_peak.saturating_sub(1));
    let mut found_valley: Option<usize> = None;
    if scan_end >= 3 {
        for c in 3..=scan_end {
            if !d_gt(c - 1, c) {
                continue;
            }
            // Maximal plateau endpoint j below peak with D[c..=j] == D[c].
            let mut j = c;
            while j + 1 < c_peak && d_eq(j + 1, c) {
                j += 1;
            }
            if d_gt(j + 1, c) && d_lt(c, 2) {
                found_valley = Some(c);
                break;
            }
        }
    }

    match found_valley {
        Some(c_valley) => {
            let solid_min = c_valley.clamp(3, upper) as u16;
            ThresholdEstimate {
                hist_entries,
                mass_n,
                overflow_count,
                overflow_fraction,
                c_peak,
                c_valley,
                upper,
                solid_min,
                fallback_reason: None,
                h_peak,
            }
        }
        None => fallback("NO_VALLEY", 0, upper),
    }
}

#[inline]
fn canonical_with_orientation(fwd: u64) -> (u64, bool) {
    let rc = crate::common::kmer::KmerInt::rev_comp(&fwd, ENGINE_C_K);
    if rc < fwd {
        (rc, true)
    } else {
        (fwd, false)
    }
}

/// Streams every read in the bank, calling `visitor` with (canonical key,
/// is_reverse, next base 2-bit code if present).
fn for_each_kmer<F: FnMut(u64, bool, Option<u8>)>(bank: &ReadBank, mut visitor: F) {
    let mut buf: Vec<u8> = Vec::with_capacity(512);
    let mut process_arena = |arena: &BitSeqArena, visitor: &mut F| {
        for id in 0..arena.len() as u32 {
            let len = arena.get_len(id) as usize;
            if len < ENGINE_C_K {
                continue;
            }
            arena.extract_ascii_into(id, &mut buf);
            let mut fwd = 0u64;
            let mut valid_run = 0usize;
            for (pos, &b) in buf.iter().enumerate() {
                if !is_acgt_ascii(b) {
                    fwd = 0;
                    valid_run = 0;
                    continue;
                }
                fwd = ((fwd << 2) | (ASCII_TO_2BIT[b as usize] as u64)) & KMER_MASK_31;
                valid_run += 1;
                if valid_run < ENGINE_C_K {
                    continue;
                }
                let start = pos + 1 - ENGINE_C_K;
                let next_base = if start + ENGINE_C_K < buf.len() {
                    let nb = buf[start + ENGINE_C_K];
                    if is_acgt_ascii(nb) {
                        Some(ASCII_TO_2BIT[nb as usize])
                    } else {
                        None
                    }
                } else {
                    None
                };
                let (canon, rev) = canonical_with_orientation(fwd);
                visitor(canon, rev, next_base);
            }
        }
    };

    process_arena(&bank.merged_reads, &mut visitor);
    process_arena(&bank.pe_forward, &mut visitor);
    process_arena(&bank.pe_reverse, &mut visitor);
}

/// Q-aware variant of [`for_each_kmer`]: streams every ACGT k=31 window of
/// the bank under the low-Q mask.
///
/// For **every** ACGT k=31 window (masked or not) `visitor` is called once
/// with `(canonical key, is_reverse, next base, all_hq)`, where `all_hq` is
/// true iff the window contains no `low_q` bit.  This is a full ACGT scan:
/// windows containing low-Q bases are **not** skipped, and the next base is
/// suppressed only when the base at `start + ENGINE_C_K` is non-ACGT (low-Q
/// boundary bases no longer suppress `next_base`).  The caller uses `all_hq`
/// to track `total_kmer_windows` vs `hq_kmer_windows` (Fallback Gate 1) and
/// feeds the per-k-mer all-HQ corroboration counter via
/// [`KmerTable::observe_with_qual`].
fn for_each_kmer_q_aware<F>(bank: &ReadBank, mask: &ReadBankLowQMask, mut visitor: F)
where
    F: FnMut(u64, bool, Option<u8>, bool),
{
    let mut buf: Vec<u8> = Vec::with_capacity(512);
    let mut process_arena = |arena: &BitSeqArena, bits: &ArenaLowQBits, visitor: &mut F| {
        for id in 0..arena.len() as u32 {
            let len = arena.get_len(id) as usize;
            if len < ENGINE_C_K {
                continue;
            }
            arena.extract_ascii_into(id, &mut buf);
            let bit_base = arena.offsets[id as usize] as usize;
            let mut fwd = 0u64;
            let mut valid_run = 0usize;
            // Number of low-Q bases inside the current trailing window of the
            // last K ACGT positions (sliding count, O(1) per window).
            let mut lowq_in_cur = 0u32;
            for (pos, &b) in buf.iter().enumerate() {
                if !is_acgt_ascii(b) {
                    fwd = 0;
                    valid_run = 0;
                    lowq_in_cur = 0;
                    continue;
                }
                if bits.is_low_q(bit_base + pos) {
                    lowq_in_cur += 1;
                }
                fwd = ((fwd << 2) | (ASCII_TO_2BIT[b as usize] as u64)) & KMER_MASK_31;
                valid_run += 1;
                if valid_run > ENGINE_C_K {
                    // The base dropping out of the trailing K-window.
                    if bits.is_low_q(bit_base + pos - ENGINE_C_K) {
                        lowq_in_cur -= 1;
                    }
                }
                if valid_run < ENGINE_C_K {
                    continue;
                }
                let start = pos + 1 - ENGINE_C_K;
                let all_hq = lowq_in_cur == 0;
                let next_base = if start + ENGINE_C_K < buf.len() {
                    let nb = buf[start + ENGINE_C_K];
                    if is_acgt_ascii(nb) {
                        Some(ASCII_TO_2BIT[nb as usize])
                    } else {
                        None
                    }
                } else {
                    None
                };
                let (canon, rev) = canonical_with_orientation(fwd);
                visitor(canon, rev, next_base, all_hq);
            }
        }
    };

    process_arena(&bank.merged_reads, &mask.merged_reads, &mut visitor);
    process_arena(&bank.pe_forward, &mask.pe_forward, &mut visitor);
    process_arena(&bank.pe_reverse, &mask.pe_reverse, &mut visitor);
}

fn compute_forward_kmers(seq: &[u8], out: &mut Vec<u64>) {
    let n_win = seq.len() + 1 - ENGINE_C_K;
    out.clear();
    out.resize(n_win, 0u64);
    let mut fwd = 0u64;
    for &b in &seq[..ENGINE_C_K] {
        fwd = (fwd << 2) | (ASCII_TO_2BIT[b as usize] as u64);
    }
    out[0] = fwd;
    for s in 1..n_win {
        let b = ASCII_TO_2BIT[seq[s + ENGINE_C_K - 1] as usize] as u64;
        fwd = ((fwd << 2) | b) & KMER_MASK_31;
        out[s] = fwd;
    }
}

/// Returns `Some(code)` when exactly one alternative 2-bit substitution at
/// base `p` makes every covering k-mer window `[lo..=hi]` solid.
#[inline]
fn unique_valid_substitution(
    table: &KmerTable,
    seq: &[u8],
    fwd_kmers: &[u64],
    p: usize,
    lo: usize,
    hi: usize,
) -> Option<u8> {
    let cur_code = ASCII_TO_2BIT[seq[p] as usize];
    let mut valid_count = 0u8;
    let mut valid_code = 0u8;
    for cand in 0..4u8 {
        if cand == cur_code {
            continue;
        }
        let mut ok = true;
        for s in lo..=hi {
            let shift = 2 * (ENGINE_C_K - 1 - (p - s));
            let clear = !(3u64 << shift);
            let x = (fwd_kmers[s] & clear) | ((cand as u64) << shift);
            if !table.is_solid_kmer(x) {
                ok = false;
                break;
            }
        }
        if ok {
            valid_count += 1;
            valid_code = cand;
            if valid_count > 1 {
                break;
            }
        }
    }
    if valid_count == 1 {
        Some(valid_code)
    } else {
        None
    }
}

/// Applies the accepted substitution at base `p`: writes the ASCII base,
/// updates the rolling forward k-mers, and marks the covering windows solid.
#[inline]
fn apply_substitution(
    seq: &mut [u8],
    fwd_kmers: &mut [u64],
    solid_arr: &mut [bool],
    p: usize,
    lo: usize,
    hi: usize,
    code: u8,
) {
    seq[p] = crate::common::bitseq::TWO_BIT_TO_ASCII[code as usize];
    for s in lo..=hi {
        let shift = 2 * (ENGINE_C_K - 1 - (p - s));
        let clear = !(3u64 << shift);
        fwd_kmers[s] = (fwd_kmers[s] & clear) | ((code as u64) << shift);
        solid_arr[s] = true;
    }
}

fn correct_arena(
    arena: &mut BitSeqArena,
    table: &KmerTable,
    arena_mask: Option<&ArenaLowQBits>,
    corrected_bases: &mut usize,
    lowq_corrected_bases: &mut usize,
    modified_reads: &mut usize,
) {
    let mut seq: Vec<u8> = Vec::with_capacity(512);
    let mut orig_kmers: Vec<u64> = Vec::new();
    let mut orig_solid: Vec<bool> = Vec::new();
    let mut fwd_kmers: Vec<u64> = Vec::new();
    let mut solid_arr: Vec<bool> = Vec::new();

    for id in 0..arena.len() as u32 {
        let len = arena.get_len(id) as usize;
        if len < ENGINE_C_K {
            continue;
        }
        arena.extract_ascii_into(id, &mut seq);
        if !seq.iter().all(|&b| is_acgt_ascii(b)) {
            // Ingest guarantees ACGT; skip defensively without touching.
            continue;
        }

        if let Some(bits) = arena_mask {
            // ---------------- Q-aware Phase A (low-Q positions ONLY) ----------------
            // Low-Q positions (Q < 20) are evaluated first with a bilateral
            // immutable `orig_solid` 3-kmer anchor. Anchors are checked
            // strictly against the immutable `orig_solid` to prevent
            // self-generated cascading edits within and across passes.
            // Phase B below then repairs eligible high-Q positions; the two
            // phases together keep `corrected_bases` complete while
            // `lowq_corrected_bases` isolates the low-Q contribution.
            compute_forward_kmers(&seq, &mut orig_kmers);
            let n_win = orig_kmers.len();
            orig_solid.clear();
            orig_solid.extend(orig_kmers.iter().map(|&k| table.is_solid_kmer(k)));

            let gpos_base = arena.offsets[id as usize] as usize;
            let solid_min = table.solid_min();
            let mut read_changed = false;
            // Repeat a few times to handle adjacent low-Q errors whose
            // covering k-mers become solid only after a neighboring repair.
            for _pass in 0..4 {
                compute_forward_kmers(&seq, &mut fwd_kmers);
                solid_arr.clear();
                solid_arr.extend(fwd_kmers.iter().map(|&k| table.is_solid_kmer(k)));
                let mut changed_this_pass = false;

                for p in 0..len {
                    // Phase A evaluates ONLY low-Q positions.
                    if !bits.is_low_q(gpos_base + p) {
                        continue;
                    }
                    let lo = if p >= ENGINE_C_K - 1 {
                        p + 1 - ENGINE_C_K
                    } else {
                        0
                    };
                    let hi = p.min(len - ENGINE_C_K);
                    if lo > hi {
                        continue;
                    }
                    // Never overwrite a base supported by an already-solid
                    // original 31-mer, and never touch a base whose covering
                    // k-mers are all currently solid.
                    if (lo..=hi).any(|s| orig_solid[s]) {
                        continue;
                    }
                    if (lo..=hi).all(|s| solid_arr[s]) {
                        continue;
                    }
                    // Bilateral 3-kmer solid anchor strictly against the
                    // immutable `orig_solid`: either the three downstream
                    // k-mers (which do not cover p, so a substitution at p
                    // cannot repair them) or the three upstream k-mers must
                    // be solid in the original read. The upstream arm
                    // eliminates the 33 bp 3'-tail blind spot.
                    let has_downstream = hi + 3 < n_win
                        && orig_solid[hi + 1]
                        && orig_solid[hi + 2]
                        && orig_solid[hi + 3];
                    let has_upstream =
                        lo >= 3 && orig_solid[lo - 1] && orig_solid[lo - 2] && orig_solid[lo - 3];
                    if !(has_downstream || has_upstream) {
                        continue;
                    }

                    if let Some(valid_code) =
                        unique_valid_substitution(table, &seq, &fwd_kmers, p, lo, hi)
                    {
                        apply_substitution(
                            &mut seq,
                            &mut fwd_kmers,
                            &mut solid_arr,
                            p,
                            lo,
                            hi,
                            valid_code,
                        );
                        *corrected_bases += 1;
                        *lowq_corrected_bases += 1;
                        read_changed = true;
                        changed_this_pass = true;
                    }
                }
                if !changed_this_pass {
                    break;
                }
            }

            // ---------------- Q-aware Phase B (high-Q positions ONLY) ----------------
            // Immediately after Phase A: repairs isolated high-Q errors whose
            // covering k-mers all fail the dual-signal/Phase-B-veto guards.
            // Guards, in order: the position must be high-Q; no covering
            // k-mer may be solid in the immutable original read; no covering
            // k-mer may carry a strong all-HQ corroboration count
            // (`is_phase_b_vetoed`, independent of strand balance, so true
            // strand-biased high-Q alleles are protected); the covering
            // k-mers must not already be all solid; and a downstream-only
            // immutable `orig_solid` 3-kmer anchor must exist (the anchor
            // k-mers do not cover p, so the edit cannot repair them).
            for _pass in 0..4 {
                compute_forward_kmers(&seq, &mut fwd_kmers);
                solid_arr.clear();
                solid_arr.extend(fwd_kmers.iter().map(|&k| table.is_solid_kmer(k)));
                let mut changed_this_pass = false;

                for p in 0..len {
                    // Phase B evaluates ONLY high-Q positions.
                    if bits.is_low_q(gpos_base + p) {
                        continue;
                    }
                    let lo = if p >= ENGINE_C_K - 1 {
                        p + 1 - ENGINE_C_K
                    } else {
                        0
                    };
                    let hi = p.min(len - ENGINE_C_K);
                    if lo > hi {
                        continue;
                    }
                    // Never overwrite a base supported by an already-solid
                    // original 31-mer.
                    if (lo..=hi).any(|s| orig_solid[s]) {
                        continue;
                    }
                    // Phase B corroboration veto: any covering original
                    // k-mer with `hq_cnt >= max(solid_min / 2, 2)` vetoes
                    // the edit.
                    if (lo..=hi).any(|s| table.is_phase_b_vetoed(orig_kmers[s], solid_min)) {
                        continue;
                    }
                    // Never touch a base whose covering k-mers are all
                    // currently solid.
                    if (lo..=hi).all(|s| solid_arr[s]) {
                        continue;
                    }
                    // Downstream-only immutable 3-kmer solid anchor against
                    // `orig_solid`: the next three k-mers must exist and be
                    // solid in the original read.
                    if hi + 3 >= n_win
                        || !orig_solid[hi + 1]
                        || !orig_solid[hi + 2]
                        || !orig_solid[hi + 3]
                    {
                        continue;
                    }

                    if let Some(valid_code) =
                        unique_valid_substitution(table, &seq, &fwd_kmers, p, lo, hi)
                    {
                        apply_substitution(
                            &mut seq,
                            &mut fwd_kmers,
                            &mut solid_arr,
                            p,
                            lo,
                            hi,
                            valid_code,
                        );
                        *corrected_bases += 1;
                        read_changed = true;
                        changed_this_pass = true;
                    }
                }
                if !changed_this_pass {
                    break;
                }
            }
            if read_changed {
                arena
                    .overwrite_seq_checked(id, &seq)
                    .expect("Stage 1 writes length-preserving ACGT substitutions");
                *modified_reads += 1;
            }
        } else {
            // ---------------- Exact legacy anchor-and-extend loop ----------------
            compute_forward_kmers(&seq, &mut orig_kmers);
            let n_win = orig_kmers.len();
            orig_solid.clear();
            orig_solid.extend(orig_kmers.iter().map(|&k| table.is_solid_kmer(k)));

            let mut read_changed = false;
            // Repeat a few times to handle adjacent errors whose downstream
            // k-mers become solid only after a neighboring correction.
            for _pass in 0..4 {
                compute_forward_kmers(&seq, &mut fwd_kmers);
                solid_arr.clear();
                solid_arr.extend(fwd_kmers.iter().map(|&k| table.is_solid_kmer(k)));
                let mut changed_this_pass = false;

                for p in 0..len {
                    let lo = if p >= ENGINE_C_K - 1 {
                        p + 1 - ENGINE_C_K
                    } else {
                        0
                    };
                    let hi = p.min(len - ENGINE_C_K);
                    if lo > hi {
                        continue;
                    }
                    // Never overwrite a base supported by an already-solid
                    // original 31-mer, and never touch a base whose covering
                    // k-mers are all currently solid.
                    if (lo..=hi).any(|s| orig_solid[s]) {
                        continue;
                    }
                    if (lo..=hi).all(|s| solid_arr[s]) {
                        continue;
                    }
                    // The next three downstream k-mers must exist and be solid;
                    // they do not cover p, so a substitution at p cannot repair
                    // them.
                    if hi + 3 >= n_win
                        || !solid_arr[hi + 1]
                        || !solid_arr[hi + 2]
                        || !solid_arr[hi + 3]
                    {
                        continue;
                    }

                    if let Some(valid_code) =
                        unique_valid_substitution(table, &seq, &fwd_kmers, p, lo, hi)
                    {
                        apply_substitution(
                            &mut seq,
                            &mut fwd_kmers,
                            &mut solid_arr,
                            p,
                            lo,
                            hi,
                            valid_code,
                        );
                        *corrected_bases += 1;
                        read_changed = true;
                        changed_this_pass = true;
                    }
                }
                if !changed_this_pass {
                    break;
                }
            }
            if read_changed {
                arena
                    .overwrite_seq_checked(id, &seq)
                    .expect("Stage 1 writes length-preserving ACGT substitutions");
                *modified_reads += 1;
            }
        }
    }
}

/// Runs Stage 1 on `bank` in place.
///
/// Guarantees: read count, read order, read lengths, and 1:1 PE pairing are
/// preserved exactly. Only ACGT substitutions at non-solid bases are made.
///
/// Returns an explicit error if the fixed `KmerTable` reaches its 70% load
/// ceiling or if a required fixed allocation fails.
pub fn stage1_correct(
    bank: &mut ReadBank,
    cfg: &Stage1Config,
) -> Result<Stage1Outcome, KmerCorrectError> {
    stage1_correct_with_qual(bank, None, 0.0, cfg)
}

/// Runs Stage 1 on `bank` in place with the optional Q-aware low-Q channel.
///
/// When `low_q_mask` is `Some`, the mask must mirror `bank`'s three arenas
/// 1:1 (asserted on entry) and the Q-aware pipeline runs:
/// - Pass 1/Pass 2 visit **every** ACGT 31-mer window (full ACGT scan; no
///   low-Q window skipping, no `next_base` suppression on low-Q boundaries)
///   and track the all-HQ window fraction; Pass 2 records per-k-mer all-HQ
///   corroboration counts via `observe_with_qual`;
/// - Fallback Gate 1 (post-Pass 1) re-runs the unmasked legacy pipeline when
///   fewer than 20% of the ACGT windows are all-high-quality;
/// - Fallback Gate 2 (post-Pass 2) re-runs the unmasked legacy pipeline when
///   the masked calibration degenerates (no solid k-mers, or a large input
///   with an explicit calibration fallback / fewer than 10k solid k-mers);
///   `NO_VALLEY` never triggers a fallback. Dual-signal solidity is enabled
///   on the table before solid-kmer counting and Gate 2; fallback pipelines
///   keep legacy (`dual_signal = false`) semantics;
/// - Pass 3 runs Phase A (low-Q positions only, bilateral immutable
///   `orig_solid` 3-kmer anchors) followed by Phase B (high-Q positions
///   only, downstream-only immutable anchors and the `is_phase_b_vetoed`
///   all-HQ corroboration veto), so low-Q and high-Q errors are each repaired
///   under their own conservative guards.
///
/// The mask is dropped immediately after Pass 3 (before logging/returning).
pub fn stage1_correct_with_qual(
    bank: &mut ReadBank,
    low_q_mask: Option<ReadBankLowQMask>,
    hq_base_frac: f64,
    cfg: &Stage1Config,
) -> Result<Stage1Outcome, KmerCorrectError> {
    if let Some(ref mask) = low_q_mask {
        assert_eq!(
            mask.merged_reads.len(),
            bank.merged_reads.total_bases(),
            "low-Q mask merged_reads channel must mirror bank.merged_reads 1:1"
        );
        assert_eq!(
            mask.pe_forward.len(),
            bank.pe_forward.total_bases(),
            "low-Q mask pe_forward channel must mirror bank.pe_forward 1:1"
        );
        assert_eq!(
            mask.pe_reverse.len(),
            bank.pe_reverse.total_bases(),
            "low-Q mask pe_reverse channel must mirror bank.pe_reverse 1:1"
        );
    }
    match low_q_mask {
        Some(mask) => run_stage1_q_aware_pipeline(bank, mask, hq_base_frac, cfg),
        None => run_stage1_legacy_pipeline(bank, cfg, hq_base_frac),
    }
}

/// Exact legacy (unmasked) Stage 1 pipeline: Bloom Pass 1, exact table
/// Pass 2, anchor-and-extend Pass 3. Also the shared fallback target of both
/// Q-aware gates (`q_aware = false`).
fn run_stage1_legacy_pipeline(
    bank: &mut ReadBank,
    cfg: &Stage1Config,
    hq_base_frac: f64,
) -> Result<Stage1Outcome, KmerCorrectError> {
    let prefilter_mib = cfg.bloom_bytes.div_ceil(1024 * 1024).max(1);

    // ---------------- Pass 1: fixed 1 GiB counting Bloom prefilter ----------------
    let mut bloom = CountingBloom::try_with_bytes(cfg.bloom_bytes)?;
    let mut approx_distinct = 0u64;
    for_each_kmer(bank, |key, _rev, _next| {
        if bloom.increment(key) {
            approx_distinct += 1;
        }
    });
    let bloom_bytes = bloom.bytes();
    let bloom_nonzero_counters = bloom.nonzero_counters();
    let bloom_occupancy = bloom.occupancy();

    // ---------------- Pass 2: fixed-capacity exact open-addressed table ----------------
    let mut table = KmerTable::try_with_slots(cfg.table_slots)?;
    let mut observe_err: Option<KmerCorrectError> = None;
    for_each_kmer(bank, |key, rev, next| {
        if observe_err.is_some() {
            return;
        }
        if !bloom.passes(key) {
            return;
        }
        if let Err(e) = table.observe(key, rev, next) {
            observe_err = Some(e);
        }
    });
    // Drop the Bloom filter before threshold estimation/correction.
    drop(bloom);
    if let Some(e) = observe_err {
        return Err(e);
    }

    let hist = table.coverage_histogram();
    let estimate = estimate_solid_min_from_hist(&hist);
    // solid_min_override (when set) is applied before counting solid_kmers
    // and before the table is returned.
    let solid_min = cfg.solid_min_override.unwrap_or(estimate.solid_min);
    table.apply_solid_min(solid_min);
    let solid_kmers = table
        .iter_occupied()
        .filter(|s| table.slot_is_solid(*s))
        .count();

    // ---------------- Pass 3: anchor-and-extend correction ----------------
    let mut corrected_bases = 0usize;
    let mut lowq_corrected_bases = 0usize;
    let mut modified_reads = 0usize;

    let merged_len = bank.merged_reads.len();
    let merged_bases = bank.merged_reads.total_bases();
    let fwd_len = bank.pe_forward.len();
    let fwd_bases = bank.pe_forward.total_bases();
    let rev_len = bank.pe_reverse.len();
    let rev_bases = bank.pe_reverse.total_bases();

    correct_arena(
        &mut bank.merged_reads,
        &table,
        None,
        &mut corrected_bases,
        &mut lowq_corrected_bases,
        &mut modified_reads,
    );
    correct_arena(
        &mut bank.pe_forward,
        &table,
        None,
        &mut corrected_bases,
        &mut lowq_corrected_bases,
        &mut modified_reads,
    );
    correct_arena(
        &mut bank.pe_reverse,
        &table,
        None,
        &mut corrected_bases,
        &mut lowq_corrected_bases,
        &mut modified_reads,
    );

    let total_reads = merged_len + fwd_len + rev_len;
    let total_bases = merged_bases + fwd_bases + rev_bases;

    let corrected_bases_pct = if total_bases > 0 {
        corrected_bases as f64 * 100.0 / total_bases as f64
    } else {
        0.0
    };
    let modified_reads_pct = if total_reads > 0 {
        modified_reads as f64 * 100.0 / total_reads as f64
    } else {
        0.0
    };
    let table_mib = table.table_mib();
    let table_entries = table.len();
    let table_capacity = table.capacity();
    let table_load = table.load_factor();
    let vmhwm_mib = crate::skesa_v2::vmhwm_mib();

    let stats = Stage1Stats {
        prefilter_mib,
        bloom_bytes,
        bloom_nonzero_counters,
        bloom_occupancy,
        approx_distinct,
        table_entries,
        table_capacity,
        table_load,
        hist_entries: estimate.hist_entries,
        hist_mass_n: estimate.mass_n,
        overflow_count: estimate.overflow_count,
        overflow_fraction: estimate.overflow_fraction,
        c_peak: estimate.c_peak,
        c_valley: estimate.c_valley,
        upper: estimate.upper,
        solid_min,
        fallback_reason: estimate.fallback_reason,
        solid_kmers,
        corrected_bases,
        modified_reads,
        total_bases,
        total_reads,
        corrected_bases_pct,
        modified_reads_pct,
        table_mib,
        vmhwm_mib,
        q_aware: false,
        hq_base_frac,
        lowq_corrected_bases,
        dual_rejected_kmers: 0,
    };

    info!(
        "[ENGINE_C_STAGE1] corrected_bases_pct={:.4} modified_reads_pct={:.4} solid_kmers={} solid_min={} c_peak={} c_valley={} upper={} fallback_reason={} hist_entries={} hist_mass_n={} overflow_count={} overflow_fraction={:.6} bloom_bytes={} bloom_nonzero={} bloom_occupancy={:.6} table_entries={} table_capacity={} table_load={:.6} table_mib={:.2} prefilter_mib={} approx_distinct={} corrected_bases={} modified_reads={} total_bases={} total_reads={} vmhwm_mib={:.1}",
        stats.corrected_bases_pct,
        stats.modified_reads_pct,
        stats.solid_kmers,
        stats.solid_min,
        stats.c_peak,
        stats.c_valley,
        stats.upper,
        stats.fallback_reason.unwrap_or("NONE"),
        stats.hist_entries,
        stats.hist_mass_n,
        stats.overflow_count,
        stats.overflow_fraction,
        stats.bloom_bytes,
        stats.bloom_nonzero_counters,
        stats.bloom_occupancy,
        stats.table_entries,
        stats.table_capacity,
        stats.table_load,
        stats.table_mib,
        stats.prefilter_mib,
        stats.approx_distinct,
        stats.corrected_bases,
        stats.modified_reads,
        stats.total_bases,
        stats.total_reads,
        stats.vmhwm_mib,
    );

    info!(
        "[SKESA_V2_STAGE1] corrected_bases_pct={:.4} modified_reads_pct={:.4} solid_kmers={} solid_min={} c_peak={} c_valley={} upper={} fallback_reason={} hist_entries={} hist_mass_n={} overflow_count={} overflow_fraction={:.6} bloom_bytes={} bloom_nonzero={} bloom_occupancy={:.6} table_entries={} table_capacity={} table_load={:.6} table_mib={:.2} prefilter_mib={} approx_distinct={} corrected_bases={} modified_reads={} total_bases={} total_reads={} vmhwm_mib={:.1} q_aware={} hq_base_frac={:.4} lowq_corrected_bases={} dual_rejected_kmers={}",
        stats.corrected_bases_pct,
        stats.modified_reads_pct,
        stats.solid_kmers,
        stats.solid_min,
        stats.c_peak,
        stats.c_valley,
        stats.upper,
        stats.fallback_reason.unwrap_or("NONE"),
        stats.hist_entries,
        stats.hist_mass_n,
        stats.overflow_count,
        stats.overflow_fraction,
        stats.bloom_bytes,
        stats.bloom_nonzero_counters,
        stats.bloom_occupancy,
        stats.table_entries,
        stats.table_capacity,
        stats.table_load,
        stats.table_mib,
        stats.prefilter_mib,
        stats.approx_distinct,
        stats.corrected_bases,
        stats.modified_reads,
        stats.total_bases,
        stats.total_reads,
        stats.vmhwm_mib,
        stats.q_aware,
        stats.hq_base_frac,
        stats.lowq_corrected_bases,
        stats.dual_rejected_kmers,
    );

    Ok(Stage1Outcome { table, stats })
}

/// Q-aware Stage 1 pipeline: full-ACGT-scan Bloom Pass 1, full-ACGT-scan
/// exact table Pass 2 with per-k-mer all-HQ corroboration counting,
/// dual-signal solid counting, then Phase A (low-Q) + Phase B (high-Q) Pass
/// 3, with calibration fallback Gates 1 and 2 re-running the unmasked legacy
/// pipeline when the masked calibration is unsafe or degenerate.
fn run_stage1_q_aware_pipeline(
    bank: &mut ReadBank,
    low_q_mask: ReadBankLowQMask,
    hq_base_frac: f64,
    cfg: &Stage1Config,
) -> Result<Stage1Outcome, KmerCorrectError> {
    let prefilter_mib = cfg.bloom_bytes.div_ceil(1024 * 1024).max(1);

    // -------- Pass 1: fixed counting Bloom prefilter (full ACGT scan) --------
    let mut bloom = CountingBloom::try_with_bytes(cfg.bloom_bytes)?;
    let mut approx_distinct = 0u64;
    let mut total_kmer_windows = 0u64;
    let mut hq_kmer_windows = 0u64;
    for_each_kmer_q_aware(bank, &low_q_mask, |key, _rev, _next, all_hq| {
        total_kmer_windows += 1;
        if all_hq {
            hq_kmer_windows += 1;
        }
        // Every ACGT 31-mer enters the Bloom filter; `all_hq` only feeds the
        // Gate 1 window-fraction telemetry.
        if bloom.increment(key) {
            approx_distinct += 1;
        }
    });
    let bloom_bytes = bloom.bytes();
    let bloom_nonzero_counters = bloom.nonzero_counters();
    let bloom_occupancy = bloom.occupancy();

    // ---- Fallback Gate 1 (post-Pass 1): sparse-HQ calibration guard ----
    // Fewer than 20% all-HQ windows means the masked k-mer view is too
    // sparse to calibrate; explicitly release the Bloom filter and the mask
    // before re-running the unmasked legacy Pass 1-3.
    if total_kmer_windows > 0 && (hq_kmer_windows as f64 / total_kmer_windows as f64) < 0.20 {
        drop(bloom);
        drop(low_q_mask);
        return run_stage1_legacy_pipeline(bank, cfg, hq_base_frac);
    }

    // -------- Pass 2: fixed-capacity exact table (full ACGT scan, all-HQ
    // corroboration counts recorded per k-mer) --------
    let mut table = KmerTable::try_with_slots(cfg.table_slots)?;
    let mut observe_err: Option<KmerCorrectError> = None;
    for_each_kmer_q_aware(bank, &low_q_mask, |key, rev, next, all_hq| {
        if observe_err.is_some() {
            return;
        }
        if !bloom.passes(key) {
            return;
        }
        if let Err(e) = table.observe_with_qual(key, rev, next, all_hq) {
            observe_err = Some(e);
        }
    });
    // Drop the Bloom filter before threshold estimation/correction.
    drop(bloom);
    if let Some(e) = observe_err {
        return Err(e);
    }

    let hist = table.coverage_histogram();
    let estimate = estimate_solid_min_from_hist(&hist);
    // solid_min_override (when set) is applied before counting solid_kmers
    // and before Fallback Gate 2 is evaluated.
    let solid_min = cfg.solid_min_override.unwrap_or(estimate.solid_min);
    table.apply_solid_min(solid_min);
    // Dual-signal solidity is enabled BEFORE counting solid_kmers /
    // dual_rejected_kmers and before Fallback Gate 2, so both gates, Pass 3
    // and the returned table (hence `super_read.rs`) all observe the
    // dual-signal semantics. Legacy/fallback pipelines keep `false`.
    table.set_dual_signal(true);
    let solid_kmers = table
        .iter_occupied()
        .filter(|s| table.slot_is_solid(*s))
        .count();
    let dual_rejected_kmers = table.count_dual_rejected();

    // ---- Fallback Gate 2 (post-Pass 2): degenerate masked calibration ----
    // NO_VALLEY never triggers a fallback. Explicitly release the masked
    // table and the mask before re-running the unmasked legacy Pass 1-3.
    let gate2_empty = solid_kmers == 0 && total_kmer_windows > 0;
    let gate2_large = total_kmer_windows >= 1_000_000
        && (matches!(
            estimate.fallback_reason,
            Some("EMPTY" | "INSUFFICIENT" | "FLAT" | "OVERFLOW_DOMINATED")
        ) || solid_kmers < 10_000);
    if gate2_empty || gate2_large {
        drop(table);
        drop(low_q_mask);
        return run_stage1_legacy_pipeline(bank, cfg, hq_base_frac);
    }

    // -------- Pass 3: Q-aware correction (Phase A low-Q, then Phase B
    // high-Q, both with immutable anchors) --------
    let mut corrected_bases = 0usize;
    let mut lowq_corrected_bases = 0usize;
    let mut modified_reads = 0usize;

    let merged_len = bank.merged_reads.len();
    let merged_bases = bank.merged_reads.total_bases();
    let fwd_len = bank.pe_forward.len();
    let fwd_bases = bank.pe_forward.total_bases();
    let rev_len = bank.pe_reverse.len();
    let rev_bases = bank.pe_reverse.total_bases();

    correct_arena(
        &mut bank.merged_reads,
        &table,
        Some(&low_q_mask.merged_reads),
        &mut corrected_bases,
        &mut lowq_corrected_bases,
        &mut modified_reads,
    );
    correct_arena(
        &mut bank.pe_forward,
        &table,
        Some(&low_q_mask.pe_forward),
        &mut corrected_bases,
        &mut lowq_corrected_bases,
        &mut modified_reads,
    );
    correct_arena(
        &mut bank.pe_reverse,
        &table,
        Some(&low_q_mask.pe_reverse),
        &mut corrected_bases,
        &mut lowq_corrected_bases,
        &mut modified_reads,
    );

    // Mandatory explicit release of the mask immediately after Pass 3,
    // before logging and returning the outcome.
    drop(low_q_mask);

    let total_reads = merged_len + fwd_len + rev_len;
    let total_bases = merged_bases + fwd_bases + rev_bases;

    let corrected_bases_pct = if total_bases > 0 {
        corrected_bases as f64 * 100.0 / total_bases as f64
    } else {
        0.0
    };
    let modified_reads_pct = if total_reads > 0 {
        modified_reads as f64 * 100.0 / total_reads as f64
    } else {
        0.0
    };
    let table_mib = table.table_mib();
    let table_entries = table.len();
    let table_capacity = table.capacity();
    let table_load = table.load_factor();
    let vmhwm_mib = crate::skesa_v2::vmhwm_mib();

    let stats = Stage1Stats {
        prefilter_mib,
        bloom_bytes,
        bloom_nonzero_counters,
        bloom_occupancy,
        approx_distinct,
        table_entries,
        table_capacity,
        table_load,
        hist_entries: estimate.hist_entries,
        hist_mass_n: estimate.mass_n,
        overflow_count: estimate.overflow_count,
        overflow_fraction: estimate.overflow_fraction,
        c_peak: estimate.c_peak,
        c_valley: estimate.c_valley,
        upper: estimate.upper,
        solid_min,
        fallback_reason: estimate.fallback_reason,
        solid_kmers,
        corrected_bases,
        modified_reads,
        total_bases,
        total_reads,
        corrected_bases_pct,
        modified_reads_pct,
        table_mib,
        vmhwm_mib,
        q_aware: true,
        hq_base_frac,
        lowq_corrected_bases,
        dual_rejected_kmers,
    };

    info!(
        "[ENGINE_C_STAGE1] corrected_bases_pct={:.4} modified_reads_pct={:.4} solid_kmers={} solid_min={} c_peak={} c_valley={} upper={} fallback_reason={} hist_entries={} hist_mass_n={} overflow_count={} overflow_fraction={:.6} bloom_bytes={} bloom_nonzero={} bloom_occupancy={:.6} table_entries={} table_capacity={} table_load={:.6} table_mib={:.2} prefilter_mib={} approx_distinct={} corrected_bases={} modified_reads={} total_bases={} total_reads={} vmhwm_mib={:.1}",
        stats.corrected_bases_pct,
        stats.modified_reads_pct,
        stats.solid_kmers,
        stats.solid_min,
        stats.c_peak,
        stats.c_valley,
        stats.upper,
        stats.fallback_reason.unwrap_or("NONE"),
        stats.hist_entries,
        stats.hist_mass_n,
        stats.overflow_count,
        stats.overflow_fraction,
        stats.bloom_bytes,
        stats.bloom_nonzero_counters,
        stats.bloom_occupancy,
        stats.table_entries,
        stats.table_capacity,
        stats.table_load,
        stats.table_mib,
        stats.prefilter_mib,
        stats.approx_distinct,
        stats.corrected_bases,
        stats.modified_reads,
        stats.total_bases,
        stats.total_reads,
        stats.vmhwm_mib,
    );

    info!(
        "[SKESA_V2_STAGE1] corrected_bases_pct={:.4} modified_reads_pct={:.4} solid_kmers={} solid_min={} c_peak={} c_valley={} upper={} fallback_reason={} hist_entries={} hist_mass_n={} overflow_count={} overflow_fraction={:.6} bloom_bytes={} bloom_nonzero={} bloom_occupancy={:.6} table_entries={} table_capacity={} table_load={:.6} table_mib={:.2} prefilter_mib={} approx_distinct={} corrected_bases={} modified_reads={} total_bases={} total_reads={} vmhwm_mib={:.1} q_aware={} hq_base_frac={:.4} lowq_corrected_bases={} dual_rejected_kmers={}",
        stats.corrected_bases_pct,
        stats.modified_reads_pct,
        stats.solid_kmers,
        stats.solid_min,
        stats.c_peak,
        stats.c_valley,
        stats.upper,
        stats.fallback_reason.unwrap_or("NONE"),
        stats.hist_entries,
        stats.hist_mass_n,
        stats.overflow_count,
        stats.overflow_fraction,
        stats.bloom_bytes,
        stats.bloom_nonzero_counters,
        stats.bloom_occupancy,
        stats.table_entries,
        stats.table_capacity,
        stats.table_load,
        stats.table_mib,
        stats.prefilter_mib,
        stats.approx_distinct,
        stats.corrected_bases,
        stats.modified_reads,
        stats.total_bases,
        stats.total_reads,
        stats.vmhwm_mib,
        stats.q_aware,
        stats.hq_base_frac,
        stats.lowq_corrected_bases,
        stats.dual_rejected_kmers,
    );

    Ok(Stage1Outcome { table, stats })
}
