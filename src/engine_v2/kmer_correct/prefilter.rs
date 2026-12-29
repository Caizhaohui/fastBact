use super::*;

/// Fixed counting Bloom filter with packed 2-bit saturating counters.
///
/// Three deterministic distinct hash positions are incremented per observed
/// k-mer.  A k-mer is admitted to Pass 2 only when all three counters are
/// at least 2.  The default production allocation is exactly 1 GiB (4 counters per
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
pub(super) fn for_each_kmer<F: FnMut(u64, bool, Option<u8>)>(bank: &ReadBank, mut visitor: F) {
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
pub(super) fn for_each_kmer_q_aware<F>(bank: &ReadBank, mask: &ReadBankLowQMask, mut visitor: F)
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
