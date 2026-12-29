use super::*;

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
pub(super) struct AtomicCountingBloom2Bit {
    counters: Vec<AtomicU8>,
    counter_mask: usize,
}

impl AtomicCountingBloom2Bit {
    pub(super) fn try_with_bytes(bytes: usize) -> Result<Self> {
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
    pub(super) fn increment_parallel(&self, key: &PackedKey, len_bases: usize, kind: u8) {
        let [a, b, c] = bloom_positions(self.counter_mask, key, len_bases, kind);
        atomic_inc_counter(&self.counters, a);
        atomic_inc_counter(&self.counters, b);
        atomic_inc_counter(&self.counters, c);
    }

    /// Admission predicate with a dynamic floor (`T2_SPEC` §1.3): all three
    /// addressed counters must be `>= min_count`.
    #[inline]
    pub(super) fn passes_min(
        &self,
        key: &PackedKey,
        len_bases: usize,
        kind: u8,
        min_count: u8,
    ) -> bool {
        let [a, b, c] = bloom_positions(self.counter_mask, key, len_bases, kind);
        self.get_counter(a) >= min_count
            && self.get_counter(b) >= min_count
            && self.get_counter(c) >= min_count
    }

    /// Legacy admission predicate: all three addressed counters are >= 2
    /// (delegates to [`Self::passes_min`] with `min_count = 2`).
    #[inline]
    pub(super) fn passes(&self, key: &PackedKey, len_bases: usize, kind: u8) -> bool {
        self.passes_min(key, len_bases, kind, 2)
    }

    pub(super) fn nonzero_count_parallel(&self) -> usize {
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
    pub(super) fn occupancy(&self, nonzero: usize) -> f64 {
        nonzero as f64 / self.counter_count() as f64
    }
}

// ---------------------------------------------------------------------------
