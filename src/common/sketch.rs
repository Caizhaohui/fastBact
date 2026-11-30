//! Streaming cardinality and frequency sketches: HyperLogLog & Count-Min Sketch.
//!
//! - `HyperLogLog`: 14-bit precision (16,384 registers) for unique k-mer cardinality estimation.
//! - `CountMinSketch`: 4-row lock-free sketch with 4-bit saturating counters (packed in `AtomicU8`)
//!   supporting multi-threaded frequency counting up to 15.

use std::sync::atomic::{AtomicU8, Ordering};

// ----------------------------------------------------------------------------
// SplitMix64 Hash Generator
// ----------------------------------------------------------------------------

#[inline(always)]
pub fn splitmix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

// ----------------------------------------------------------------------------
// HyperLogLog (14-bit precision, 16,384 registers)
// ----------------------------------------------------------------------------

pub const HLL_PRECISION: usize = 14;
pub const HLL_REGISTERS: usize = 1 << HLL_PRECISION; // 16,384

/// HyperLogLog cardinality estimator using 14-bit register index and 50-bit zero counting.
#[derive(Clone, Debug)]
pub struct HyperLogLog {
    pub registers: Vec<u8>,
}

impl Default for HyperLogLog {
    fn default() -> Self {
        Self::new()
    }
}

impl HyperLogLog {
    /// Creates a new HyperLogLog sketch with 16,384 8-bit registers initialized to zero.
    pub fn new() -> Self {
        Self {
            registers: vec![0u8; HLL_REGISTERS],
        }
    }

    /// Adds a 64-bit hash item into the sketch.
    #[inline(always)]
    pub fn add_hash(&mut self, h: u64) {
        // High 14 bits determine the register index
        let idx = (h >> (64 - HLL_PRECISION)) as usize;
        // Remaining 50 bits for leading zero run count
        let w = h & ((1u64 << (64 - HLL_PRECISION)) - 1);
        let rho = if w == 0 {
            (64 - HLL_PRECISION + 1) as u8
        } else {
            (w.leading_zeros() as usize - HLL_PRECISION + 1) as u8
        };

        if rho > self.registers[idx] {
            self.registers[idx] = rho;
        }
    }

    /// Adds a raw canonical k-mer hash into the sketch, applying SplitMix64 avalanche
    /// mixing to eliminate min(h_fwd, h_rev) left-skew and ensure unbiased uniform distribution.
    #[inline(always)]
    pub fn add_canonical_hash(&mut self, canonical_hash: u64) {
        self.add_hash(splitmix64(canonical_hash));
    }

    /// Merges another HyperLogLog sketch into `self`.
    pub fn merge(&mut self, other: &Self) {
        assert_eq!(self.registers.len(), other.registers.len());
        for i in 0..HLL_REGISTERS {
            if other.registers[i] > self.registers[i] {
                self.registers[i] = other.registers[i];
            }
        }
    }

    /// Estimates the number of unique elements inserted into the sketch.
    pub fn estimate(&self) -> f64 {
        let m = HLL_REGISTERS as f64;
        // Bias correction constant alpha_m for m = 16384
        let alpha_m = 0.7213 / (1.0 + 1.079 / m);

        let mut sum = 0.0f64;
        let mut zero_registers = 0usize;

        for &val in &self.registers {
            sum += 2.0f64.powi(-(val as i32));
            if val == 0 {
                zero_registers += 1;
            }
        }

        let raw_estimate = alpha_m * m * m / sum;

        // Small range correction (LinearCounting)
        if raw_estimate <= 2.5 * m {
            if zero_registers > 0 {
                m * (m / zero_registers as f64).ln()
            } else {
                raw_estimate
            }
        } else if raw_estimate <= (1.0 / 30.0) * (u64::MAX as f64) {
            raw_estimate
        } else {
            // Large range correction
            let two_to_64 = 18446744073709551616.0f64;
            -two_to_64 * (1.0 - raw_estimate / two_to_64).ln()
        }
    }
}

// ----------------------------------------------------------------------------
// CountMinSketch (4 rows, 4-bit saturating counters, lock-free)
// ----------------------------------------------------------------------------

const CMS_ROWS: usize = 4;

/// Stage-3 Count-Min Sketch floor: 2^25 counters per row.
///
/// Four rows of 4-bit counters pack into `2 * width` bytes, so this width is
/// exactly 64 MiB = 67_108_864 bytes. The previous floor (2^21, 4 MiB) is what
/// saturated over the CS-SE01 library.
pub const STAGE3_CMS_MIN_WIDTH: usize = 1 << 25;
/// Byte size of [`STAGE3_CMS_MIN_WIDTH`] (64 MiB).
pub const STAGE3_CMS_MIN_BYTES: usize = 67_108_864;
const CMS_SEEDS: [u64; 4] = [
    0x243f6a8885a308d3,
    0x13198a2e03707344,
    0xa4093822299f31d0,
    0x082efa98ec4e6c89,
];

/// Lock-free Count-Min Sketch with 4 rows of 4-bit saturating counters (0..15).
/// Two counters are packed into each `AtomicU8`.
pub struct CountMinSketch {
    pub width: usize,         // Number of counters per row (must be power of 2)
    pub width_mask: usize,    // width - 1
    pub table: Vec<AtomicU8>, // (CMS_ROWS * width) / 2 bytes
}

impl CountMinSketch {
    /// Creates a CountMinSketch with specified width per row (rounded up to power of 2).
    /// Default standard width for bacterial genomes is 4,194,304 (8 MB RAM total).
    pub fn new(mut width: usize) -> Self {
        if !width.is_power_of_two() {
            width = width.next_power_of_two();
        }
        let total_counters = CMS_ROWS * width;
        let total_bytes = total_counters / 2;

        let mut table = Vec::with_capacity(total_bytes);
        for _ in 0..total_bytes {
            table.push(AtomicU8::new(0));
        }

        Self {
            width,
            width_mask: width - 1,
            table,
        }
    }

    /// Standard default 8MB sketch suitable for 1M - 100M k-mers.
    pub fn default_8mb() -> Self {
        Self::new(1 << 22) // 4M counters per row -> 8MB total
    }

    /// Computes the CMS row width (in counters) for a given genome size in bp.
    ///
    /// The floor is `STAGE3_CMS_MIN_WIDTH` (2^25 counters per row). With 4 rows
    /// of 4-bit counters that is 64 MiB = 67_108_864 bytes, so a collapsed
    /// genome-size estimate can no longer shrink Stage 3 to the old 4 MiB floor.
    ///
    /// M1A-03 (FB-AUD-019.2): BOTH the `* 16` multiplication and the
    /// `next_power_of_two()` rounding are checked. Rounding overflows first at
    /// `est = 2^59 + 1` (target `2^63 + 16` rounds to `2^64`) and the
    /// multiplication overflows at `est = 2^60`; previously this panicked in
    /// debug and wrapped to the `2^25` floor in release. Extreme inputs now
    /// saturate at the `1 << 27` cap, and normal bacterial estimates
    /// (`<= 10^10`) are bit-identical to the legacy formula.
    pub fn width_for_genome_size(est_genome_size: u64) -> usize {
        let target = est_genome_size
            .checked_mul(16)
            .and_then(|v| v.checked_next_power_of_two())
            .unwrap_or(1u64 << 27);
        let target = target.clamp(STAGE3_CMS_MIN_WIDTH as u64, 1u64 << 27);
        target as usize
    }

    /// Computes the total CMS table size in bytes for a given genome size in bp.
    pub fn allocated_bytes_for_genome_size(est_genome_size: u64) -> usize {
        let width = Self::width_for_genome_size(est_genome_size);
        (CMS_ROWS * width) / 2
    }

    /// Returns the total allocated table size in bytes for this sketch.
    pub fn allocated_bytes(&self) -> usize {
        (CMS_ROWS * self.width) / 2
    }

    /// Dynamically sizes CountMinSketch according to estimated genome size in bp.
    /// Allocates between 64 MiB (width 1<<25) and 256 MiB (width 1<<27).
    pub fn for_genome_size(est_genome_size: u64) -> Self {
        let width = Self::width_for_genome_size(est_genome_size);
        Self::new(width)
    }

    /// Increments the counter for a given 64-bit key across all 4 rows.
    /// Counters saturate at 15. Lock-free and safe across multiple rayon threads.
    #[inline(always)]
    pub fn add(&self, key: u64) {
        for (r, &seed) in CMS_SEEDS.iter().enumerate() {
            let h = splitmix64(key ^ seed);
            let col = (h as usize) & self.width_mask;
            let counter_idx = r * self.width + col;
            let byte_idx = counter_idx >> 1;
            let is_high = (counter_idx & 1) == 1;

            let atomic_byte = &self.table[byte_idx];
            let mut cur = atomic_byte.load(Ordering::Relaxed);
            loop {
                let cnt = if is_high {
                    (cur >> 4) & 0x0F
                } else {
                    cur & 0x0F
                };
                if cnt >= 15 {
                    break;
                }
                let next_cnt = cnt + 1;
                let next_val = if is_high {
                    (cur & 0x0F) | (next_cnt << 4)
                } else {
                    (cur & 0xF0) | next_cnt
                };
                match atomic_byte.compare_exchange_weak(
                    cur,
                    next_val,
                    Ordering::Relaxed,
                    Ordering::Relaxed,
                ) {
                    Ok(_) => break,
                    Err(actual) => cur = actual,
                }
            }
        }
    }

    /// Estimates the frequency count of `key`. Returns a value in 0..15.
    #[inline(always)]
    pub fn estimate(&self, key: u64) -> u8 {
        let mut min_val = 15u8;
        for (r, &seed) in CMS_SEEDS.iter().enumerate() {
            let h = splitmix64(key ^ seed);
            let col = (h as usize) & self.width_mask;
            let counter_idx = r * self.width + col;
            let byte_idx = counter_idx >> 1;
            let is_high = (counter_idx & 1) == 1;

            let cur = self.table[byte_idx].load(Ordering::Relaxed);
            let cnt = if is_high {
                (cur >> 4) & 0x0F
            } else {
                cur & 0x0F
            };
            if cnt < min_val {
                min_val = cnt;
            }
            if min_val == 0 {
                return 0;
            }
        }
        min_val
    }

    /// Increments and returns the updated estimated frequency.
    #[inline(always)]
    pub fn add_and_estimate(&self, key: u64) -> u8 {
        self.add(key);
        self.estimate(key)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    #[test]
    fn test_hll_cardinality_verification_gate() {
        // Verification Gate item 3:
        // HyperLogLog estimates unique 31-mers within +/- 3% error on 100,000 synthetic k-mers.
        let mut hll = HyperLogLog::new();
        let target_unique: usize = 100_000;

        for i in 0..target_unique {
            // Generate synthetic 31-mer 64-bit hash
            let h = splitmix64(i as u64);
            hll.add_hash(h);
        }

        let estimated = hll.estimate();
        let error = (estimated - target_unique as f64).abs() / (target_unique as f64);

        assert!(
            error < 0.03,
            "HLL error too high: estimated={}, target={}, error={:.4} (must be < 0.03)",
            estimated,
            target_unique,
            error
        );
    }

    #[test]
    fn test_hll_merge() {
        let mut hll1 = HyperLogLog::new();
        let mut hll2 = HyperLogLog::new();

        for i in 0..50_000 {
            hll1.add_hash(splitmix64(i as u64));
        }
        for i in 50_000..100_000 {
            hll2.add_hash(splitmix64(i as u64));
        }

        hll1.merge(&hll2);
        let estimated = hll1.estimate();
        let error = (estimated - 100_000.0).abs() / 100_000.0;
        assert!(error < 0.03, "Merged HLL error too high: {}", error);
    }

    #[test]
    fn test_count_min_sketch_basic() {
        let cms = CountMinSketch::new(1024);
        assert_eq!(cms.estimate(42), 0);

        for _ in 0..5 {
            cms.add(42);
        }
        assert_eq!(cms.estimate(42), 5);

        for _ in 0..20 {
            cms.add(42);
        }
        // Counter saturates at 15
        assert_eq!(cms.estimate(42), 15);
    }

    #[test]
    fn test_count_min_sketch_multithreaded() {
        let cms = Arc::new(CountMinSketch::new(4096));
        let num_threads = 4;
        let iters_per_thread = 3;
        let mut handles = Vec::new();

        for _ in 0..num_threads {
            let cms_clone = Arc::clone(&cms);
            handles.push(std::thread::spawn(move || {
                for _ in 0..iters_per_thread {
                    cms_clone.add(12345);
                }
            }));
        }

        for h in handles {
            h.join().unwrap();
        }

        assert_eq!(cms.estimate(12345), (num_threads * iters_per_thread) as u8);
    }

    /// Eight threads add disjoint shares of each key. The estimate must be at
    /// least `min(exact, 15)` because CAS retries cannot lose an increment and
    /// collisions can only raise a count.
    #[test]
    fn test_cms_parallel_estimate_never_underestimates() {
        let cms = Arc::new(CountMinSketch::new(1 << 14));
        let keys: Vec<(u64, u32)> = (0..160u64)
            .map(|i| (splitmix64(0xC0FFEE ^ (i * 0x9E37)), (i % 18) as u32))
            .collect();
        let mut handles = Vec::new();
        for thread in 0..8u32 {
            let cms = Arc::clone(&cms);
            let keys = keys.clone();
            handles.push(std::thread::spawn(move || {
                for &(key, count) in &keys {
                    let adds = count / 8 + u32::from(thread < count % 8);
                    for _ in 0..adds {
                        cms.add(key);
                    }
                }
            }));
        }
        for handle in handles {
            handle.join().unwrap();
        }
        for (key, count) in keys {
            let est = cms.estimate(key) as u32;
            assert!(
                est >= count.min(15),
                "key {key:#x} estimate {est} fell below min(exact, 15)={count}"
            );
        }
    }

    #[test]
    fn test_hll_splitmix64_uniformity_vs_raw_min() {
        // Controlled experiment demonstrating the min(X,Y) left-skew collapse
        // and its complete resolution via SplitMix64 finalizer.
        let mut hll_raw = HyperLogLog::new();
        let mut hll_fixed = HyperLogLog::new();
        let n = 200_000usize;

        for i in 0..n {
            // Two pseudo-random independent hash values representing h_fwd and h_rev
            let h_fwd = splitmix64(0x1234_5678_9ABC_DEF0 ^ (i as u64));
            let h_rev = splitmix64(0xFEDC_BA98_7654_3210 ^ (i as u64));
            let raw_min = h_fwd.min(h_rev);

            hll_raw.add_hash(raw_min);
            hll_fixed.add_canonical_hash(raw_min);
        }

        let est_raw = hll_raw.estimate();
        let err_raw = (est_raw - n as f64) / (n as f64);

        let est_fixed = hll_fixed.estimate();
        let err_fixed = (est_fixed - n as f64).abs() / (n as f64);

        // Raw min(X, Y) causes severe left-skew underestimation (-71% theoretical)
        assert!(
            err_raw < -0.50,
            "Expected raw min(X,Y) hash to collapse by >50%, got err={:.4}",
            err_raw
        );

        // SplitMix64 restores strictly uniform distribution with error <= 2.5%
        assert!(
            err_fixed <= 0.025,
            "Expected fixed HLL error <= 2.5%, got est={}, err={:.4}",
            est_fixed,
            err_fixed
        );
    }

    #[test]
    fn test_hll_multi_scale_cardinality() {
        // Multi-scale cardinality verification (50k, 200k, 1M, 2.5M)
        let scales = [50_000usize, 200_000usize, 1_000_000usize, 2_500_000usize];

        for &n in &scales {
            let mut hll = HyperLogLog::new();
            for i in 0..n {
                let h_fwd = splitmix64(0xABCD_EF01_2345_6789 ^ (i as u64));
                let h_rev = splitmix64(0x9876_5432_10FE_DCBA ^ (i as u64));
                let raw_min = h_fwd.min(h_rev);
                hll.add_canonical_hash(raw_min);
            }
            let est = hll.estimate();
            let err = (est - n as f64).abs() / (n as f64);
            assert!(
                err <= 0.025,
                "Scale N={}: error {:.4} exceeded 2.5% tolerance (est={})",
                n,
                err,
                est
            );
        }
    }

    #[test]
    fn test_stage3_cms_floor_is_64_mib() {
        // 15,998 bp is the CS-SE01 collapse. The old floor was width 2^21 (4 MiB).
        let width = CountMinSketch::width_for_genome_size(15_998);
        let bytes = CountMinSketch::allocated_bytes_for_genome_size(15_998);
        assert!(width >= STAGE3_CMS_MIN_WIDTH);
        assert_eq!(width, 1 << 25);
        assert_eq!(STAGE3_CMS_MIN_BYTES, 67_108_864);
        assert_eq!(bytes, STAGE3_CMS_MIN_BYTES);
        assert_eq!(bytes, 64 * 1024 * 1024);
        // Four rows of 4-bit counters: bytes = 2 * width.
        assert_eq!(bytes, 2 * width);

        assert_eq!(CountMinSketch::width_for_genome_size(500_000), 1 << 25);
        assert_eq!(
            CountMinSketch::allocated_bytes_for_genome_size(500_000),
            67_108_864
        );
        // Cap stays 256 MiB (width 2^27).
        assert_eq!(CountMinSketch::width_for_genome_size(50_000_000), 1 << 27);
        let cap_bytes = CountMinSketch::allocated_bytes_for_genome_size(50_000_000);
        assert_eq!(cap_bytes, 256 * 1024 * 1024);
    }

    // ------------------------------------------------------------------
    // M1A-03 (FB-AUD-019.2): CMS width overflow guards.
    // These tests pass in BOTH debug and release profiles: the pre-fix code
    // panicked in debug (`est * 16` / `next_power_of_two` overflow) and
    // wrapped to the 2^25 floor in release.
    // ------------------------------------------------------------------

    #[test]
    fn test_cms_width_extreme_sizes_saturate_at_cap() {
        // Rounding overflows first at est = 2^59 + 1; multiplication
        // overflows at est = 2^60. All extreme inputs must return the
        // 1 << 27 cap: zero panics, zero wrap to the 2^25 floor.
        assert_eq!(CountMinSketch::width_for_genome_size(1u64 << 59), 1 << 27);
        assert_eq!(
            CountMinSketch::width_for_genome_size((1u64 << 59) + 1),
            1 << 27
        );
        assert_eq!(CountMinSketch::width_for_genome_size(1u64 << 60), 1 << 27);
        assert_eq!(
            CountMinSketch::width_for_genome_size((1u64 << 63) / 16 + 1),
            1 << 27
        );
        assert_eq!(CountMinSketch::width_for_genome_size(u64::MAX), 1 << 27);
        assert_eq!(
            CountMinSketch::allocated_bytes_for_genome_size(u64::MAX),
            256 * 1024 * 1024
        );
    }

    #[test]
    fn test_cms_width_normal_bacterial_sizes_bit_identical() {
        // Rollback guard: for normal bacterial genome estimates (<= 10^10)
        // the guarded formula is bit-identical to the legacy expression
        // (which cannot overflow below 2^60).
        let legacy = |est: u64| {
            let target = (est * 16).next_power_of_two() as usize;
            target.clamp(STAGE3_CMS_MIN_WIDTH, 1 << 27)
        };
        let sizes = [
            0u64,
            1,
            15_998,
            500_000,
            1_000_000,
            4_640_000,
            5_000_000,
            10_000_000,
            50_000_000,
            100_000_000,
            1_000_000_000,
            5_000_000_000,
            10_000_000_000,
        ];
        for &est in &sizes {
            assert_eq!(CountMinSketch::width_for_genome_size(est), legacy(est));
        }
    }

    #[test]
    fn test_cms_width_monotonic_across_u64_domain() {
        // Acceptance: monotonic (non-decreasing) across all u64 inputs.
        let mut samples: Vec<u64> = Vec::new();
        for shift in 0..64 {
            samples.push(1u64 << shift);
            samples.push((1u64 << shift) + 1);
            if shift > 0 {
                samples.push((1u64 << shift) - 1);
            }
        }
        // Multiplication-overflow boundary neighborhood.
        samples.push((1u64 << 63) / 16);
        samples.push((1u64 << 63) / 16 + 1);
        samples.push(u64::MAX - 1);
        samples.push(u64::MAX);
        samples.sort_unstable();
        samples.dedup();

        let mut prev = 0usize;
        for &est in &samples {
            let width = CountMinSketch::width_for_genome_size(est);
            assert!(
                width >= prev,
                "width must be non-decreasing: est={} width={} prev={}",
                est,
                width,
                prev
            );
            assert!(width >= STAGE3_CMS_MIN_WIDTH);
            assert!(width <= 1 << 27);
            prev = width;
        }
    }
}
