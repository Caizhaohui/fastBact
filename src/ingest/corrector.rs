//! Lightweight, strictly deterministic bacterial read error correction (M3).
//!
//! Implements Candidate C: Deterministic Sharded Bloom-Prefiltered Exact
//! Trusted k-mer Table (`u64` canonical k-mers, `15 <= k_corr <= 31`, odd).
//!
//! - **Pass 1**: Deterministic read-ID chunked streaming through 64 sharded
//!   64-byte-blocked Bloom filters (`B_1`), registering seen-twice / FP
//!   candidate k-mers in `ShardedKmerTable` with count `0`, then dropping `B_1`.
//! - **Pass 2**: Deterministic chunked exact counting (saturating at `u16::MAX`)
//!   for registered keys only, eliminating all Bloom filter false positives.
//! - **Pass 3**: Word-safe parallel substitution correction into a fresh
//!   `ReadBank` in exact read-ID order (Commit 2).

use crate::common::bitseq::{BitSeqArena, ReadBank};
use crate::common::kmer::{NonAcgtWindowTracker, RollingKmer};
use crate::common::sketch::splitmix64;
use crate::ingest::estimator::{EstimatorConfidence, GenomeEstimate};
use hashbrown::HashMap;
use rayon::prelude::*;
use rustc_hash::FxBuildHasher;
use std::fmt;

/// Number of independent shards for deterministic parallel Bloom/table access.
pub const NUM_SHARDS: usize = 64;

/// Maximum k-mer keys buffered in a deterministic streaming chunk before flush.
pub const CHUNK_FLUSH_KEYS: usize = 1_000_000;

/// Hard budget constants (bytes) from the M3 Correction Architecture Contract.
pub const MAX_B1_BYTES: usize = 160 * 1024 * 1024;
pub const CHUNK_BUFFER_BUDGET_BYTES: usize = 16 * 1024 * 1024;
pub const WORKER_SCRATCH_BUDGET_BYTES: usize = 8 * 1024 * 1024;
pub const ALLOCATOR_HEADROOM_BYTES: usize = 64 * 1024 * 1024;
pub const MAX_TABLE_BYTES: usize = 264 * 1024 * 1024;
pub const DEFAULT_MAX_INCREMENTAL_BYTES: usize = 512 * 1024 * 1024;

/// Number of hash probes per key inside each 64-byte (512-bit) Bloom block.
const BLOOM_K_HASHES: usize = 5;

/// Estimated bytes per hash table entry (u64 key + u16 value + padding + ctrl).
const BYTES_PER_TABLE_SLOT: usize = 24;

/// Read error correction operating mode.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CorrectionMode {
    /// Disabled: zero overhead, bit-identical to baseline.
    #[default]
    Off,
    /// Enabled automatically when sample-level and spectrum gates pass.
    Auto,
    /// Diagnostic mode: bypasses coverage gate (`min_cov_gate`) and `LowCoverageWarning`,
    /// but still enforces unreliable-estimate, read-length, resource, and spectrum gates.
    On,
}

impl fmt::Display for CorrectionMode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CorrectionMode::Off => write!(f, "off"),
            CorrectionMode::Auto => write!(f, "auto"),
            CorrectionMode::On => write!(f, "on"),
        }
    }
}

/// Explicit reason why read error correction was bypassed without mutating `ReadBank`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BypassReason {
    DisabledOff,
    UnreliableEstimate,
    LowCoverage,
    ReadTooShort,
    ResourceBudget,
    SpectrumCollapse,
}

impl fmt::Display for BypassReason {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BypassReason::DisabledOff => write!(f, "DISABLED_OFF"),
            BypassReason::UnreliableEstimate => write!(f, "UNRELIABLE_ESTIMATE"),
            BypassReason::LowCoverage => write!(f, "LOW_COVERAGE"),
            BypassReason::ReadTooShort => write!(f, "READ_TOO_SHORT"),
            BypassReason::ResourceBudget => write!(f, "CORRECTION_BYPASS_RESOURCE_BUDGET"),
            BypassReason::SpectrumCollapse => write!(f, "SPECTRUM_COLLAPSE_BYPASS"),
        }
    }
}

/// Configuration for Stage 2.5 read error correction.
#[derive(Clone, Debug, PartialEq)]
pub struct CorrectionConfig {
    pub mode: CorrectionMode,
    pub k_corr: usize,
    pub max_incremental_bytes: usize,
    pub min_cov_gate: f64,
    pub min_trusted_count: Option<u16>,
}

impl Default for CorrectionConfig {
    fn default() -> Self {
        Self {
            mode: CorrectionMode::Off,
            k_corr: 23,
            max_incremental_bytes: DEFAULT_MAX_INCREMENTAL_BYTES,
            min_cov_gate: 40.0,
            min_trusted_count: None,
        }
    }
}

/// Observable diagnostics and edit counters for a correction run.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CorrectionStats {
    pub b1_bytes: usize,
    pub b1_fill_ratio: f64,
    pub b1_est_fpr: f64,
    pub candidate_kmers: usize,
    pub trusted_kmers: usize,
    pub table_bytes: usize,
    pub t_solid: u16,
    pub reads_total: usize,
    pub reads_modified: usize,
    pub bases_modified: usize,
    pub abstained_ambiguous: usize,
    pub abstained_allele_guard: usize,
    pub abstained_edit_budget: usize,
    pub bypass_reason: Option<BypassReason>,
}

/// 64-byte (512-bit / 8 `u64` words) cache-line-aligned Bloom filter block.
#[repr(C, align(64))]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct BloomBlock([u64; 8]);

/// Cache-line-blocked Bloom filter shard for Pass 1 singleton filtering.
#[derive(Clone, Debug)]
pub struct BlockedBloomShard {
    blocks: Vec<BloomBlock>,
    k_hashes: usize,
}

impl BlockedBloomShard {
    /// Allocates a cache-line-blocked Bloom filter shard of approximately `num_bytes`
    /// (rounded to 64-byte blocks, minimum 1 block) using `try_reserve_exact`.
    pub fn try_new(num_bytes: usize) -> Result<Self, &'static str> {
        let num_blocks = (num_bytes / 64).max(1);
        let mut blocks = Vec::new();
        blocks
            .try_reserve_exact(num_blocks)
            .map_err(|_| "BlockedBloomShard try_reserve_exact failed")?;
        blocks.resize(num_blocks, BloomBlock([0u64; 8]));
        Ok(Self {
            blocks,
            k_hashes: BLOOM_K_HASHES,
        })
    }

    /// Tests whether `key` is already present in this shard and sets its bits.
    /// Returns `true` if all `k_hashes` bits were already set.
    #[inline]
    pub fn test_and_set(&mut self, key: u64) -> bool {
        let h1 = splitmix64(key);
        let block_idx = (h1 as usize) % self.blocks.len();
        // Independent second mix for intra-block 9-bit bit positions (5 * 9 = 45 <= 64 bits).
        let mut h2 = splitmix64(h1 ^ 0x9E37_79B9_7F4A_7C15);
        let block = &mut self.blocks[block_idx];

        let mut all_set = true;
        for _ in 0..self.k_hashes {
            let bit = (h2 & 511) as usize;
            h2 >>= 9;
            let word = bit >> 6;
            let mask = 1u64 << (bit & 63);
            if (block.0[word] & mask) == 0 {
                all_set = false;
                block.0[word] |= mask;
            }
        }
        all_set
    }

    /// Fraction of bits currently set in `[0.0, 1.0]`.
    pub fn fill_ratio(&self) -> f64 {
        let set_bits: u64 = self
            .blocks
            .iter()
            .flat_map(|b| b.0.iter())
            .map(|w| w.count_ones() as u64)
            .sum();
        let total_bits = (self.blocks.len() * 512) as f64;
        set_bits as f64 / total_bits
    }

    /// Estimated false-positive rate `fill_ratio ^ k_hashes`.
    pub fn est_fpr(&self) -> f64 {
        self.fill_ratio().powi(self.k_hashes as i32)
    }

    /// Allocated byte size of this shard's block array.
    pub fn byte_len(&self) -> usize {
        self.blocks.len() * 64
    }
}

/// 64-way sharded exact canonical `u64` k-mer count table.
#[derive(Clone, Debug)]
pub struct ShardedKmerTable {
    shards: Vec<HashMap<u64, u16, FxBuildHasher>>,
}

impl ShardedKmerTable {
    /// Creates an empty 64-shard k-mer table without pre-reserving entries.
    pub fn new() -> Self {
        let mut shards = Vec::with_capacity(NUM_SHARDS);
        for _ in 0..NUM_SHARDS {
            shards.push(HashMap::with_hasher(FxBuildHasher));
        }
        Self { shards }
    }

    /// Creates a 64-shard k-mer table, pre-reserving `total_entries` evenly across
    /// all 64 shards via `try_reserve`.
    pub fn try_with_total_capacity(total_entries: usize) -> Result<Self, &'static str> {
        let per_shard = total_entries / NUM_SHARDS;
        let mut shards = Vec::with_capacity(NUM_SHARDS);
        for _ in 0..NUM_SHARDS {
            let mut map = HashMap::with_hasher(FxBuildHasher);
            if per_shard > 0 {
                map.try_reserve(per_shard)
                    .map_err(|_| "ShardedKmerTable try_reserve failed")?;
            }
            shards.push(map);
        }
        Ok(Self { shards })
    }

    /// Deterministic shard mapping for a canonical `u64` k-mer.
    #[inline(always)]
    pub fn shard_idx(kmer: u64) -> usize {
        (splitmix64(kmer) & (NUM_SHARDS as u64 - 1)) as usize
    }

    /// Looks up the exact count for a canonical `u64` k-mer (`0` if absent).
    #[inline(always)]
    pub fn get(&self, kmer: u64) -> u16 {
        let s = Self::shard_idx(kmer);
        self.shards[s].get(&kmer).copied().unwrap_or(0)
    }

    /// Inserts or updates a k-mer count directly (primarily for unit tests).
    #[inline]
    pub fn insert_for_test(&mut self, kmer: u64, count: u16) {
        let s = Self::shard_idx(kmer);
        self.shards[s].insert(kmer, count);
    }

    /// Total distinct candidate keys stored across all 64 shards.
    pub fn len(&self) -> usize {
        self.shards.iter().map(|s| s.len()).sum()
    }

    /// Returns `true` if the table contains no keys.
    pub fn is_empty(&self) -> bool {
        self.shards.iter().all(|s| s.is_empty())
    }

    /// Conservative estimate of allocated table memory in bytes.
    pub fn estimated_bytes(&self) -> usize {
        self.shards
            .iter()
            .map(|s| s.capacity() * BYTES_PER_TABLE_SLOT)
            .sum()
    }

    /// Counts distinct k-mers with `count >= t_solid`.
    pub fn count_trusted(&self, t_solid: u16) -> usize {
        self.shards
            .par_iter()
            .map(|s| s.values().filter(|&&c| c >= t_solid).count())
            .sum()
    }
}

impl Default for ShardedKmerTable {
    fn default() -> Self {
        Self::new()
    }
}

/// Computes `T_solid = clamp(max(3, floor(0.15 * D_k)), 3, 12)` unless overridden.
#[inline]
pub fn compute_t_solid(post_ingest_cov: f64, override_t: Option<u16>) -> u16 {
    if let Some(t) = override_t {
        return t.max(3);
    }
    let raw = (0.15 * post_ingest_cov).floor() as i64;
    raw.clamp(3, 12) as u16
}

/// Computes the exact median read length across all reads in `bank`.
pub fn compute_post_ingest_median_len(bank: &ReadBank) -> usize {
    let total = bank.total_reads();
    if total == 0 {
        return 0;
    }
    let mut lens = Vec::with_capacity(total);
    for id in 0..bank.merged_reads.len() as u32 {
        lens.push(bank.merged_reads.get_len(id));
    }
    for id in 0..bank.pe_forward.len() as u32 {
        lens.push(bank.pe_forward.get_len(id));
    }
    for id in 0..bank.pe_reverse.len() as u32 {
        lens.push(bank.pe_reverse.get_len(id));
    }
    let mid = lens.len() / 2;
    let (_, nth, _) = lens.select_nth_unstable(mid);
    *nth as usize
}

/// Estimates the heap bytes required to hold a `ReadBank` matching `bank`.
pub fn estimate_readbank_bytes(bank: &ReadBank) -> usize {
    let arena_bytes = |a: &BitSeqArena| -> usize {
        a.total_bases().div_ceil(32) * std::mem::size_of::<u64>()
            + a.len() * (std::mem::size_of::<u64>() + std::mem::size_of::<u32>())
    };
    arena_bytes(&bank.merged_reads) + arena_bytes(&bank.pe_forward) + arena_bytes(&bank.pe_reverse)
}

/// Evaluates the sample-level eligibility gate before any Pass 1 allocation.
pub fn evaluate_sample_gate(
    config: &CorrectionConfig,
    estimate: &GenomeEstimate,
    bank: &ReadBank,
) -> Result<(f64, usize, u16), BypassReason> {
    if config.mode == CorrectionMode::Off {
        return Err(BypassReason::DisabledOff);
    }
    if estimate.confidence == EstimatorConfidence::Unreliable
        || estimate.guard_triggered
        || estimate.u_ge_2 < 1000
    {
        return Err(BypassReason::UnreliableEstimate);
    }

    let post_ingest_bases = bank.total_bases();
    let effective_g = estimate.genome_size.max(1) as f64;
    let post_ingest_cov = post_ingest_bases as f64 / effective_g;

    if config.mode == CorrectionMode::Auto {
        if estimate.confidence != EstimatorConfidence::High {
            return Err(BypassReason::LowCoverage);
        }
        if post_ingest_cov < config.min_cov_gate {
            return Err(BypassReason::LowCoverage);
        }
    }

    let median_len = compute_post_ingest_median_len(bank);
    if median_len < config.k_corr + 10 {
        return Err(BypassReason::ReadTooShort);
    }

    let t_solid = compute_t_solid(post_ingest_cov, config.min_trusted_count);
    Ok((post_ingest_cov, median_len, t_solid))
}

/// Computes `B_1` byte budget (per-shard rounded, <= `MAX_B1_BYTES`) and verifies
/// that Pass 1 fixed overhead + `B_1` fits within `max_incremental_bytes`.
pub fn plan_b1_bytes(
    expected_distinct_kmers: u64,
    max_incremental_bytes: usize,
) -> Result<usize, BypassReason> {
    let fixed_overhead =
        CHUNK_BUFFER_BUDGET_BYTES + WORKER_SCRATCH_BUDGET_BYTES + ALLOCATOR_HEADROOM_BYTES;
    if fixed_overhead >= max_incremental_bytes {
        return Err(BypassReason::ResourceBudget);
    }
    let remaining_for_b1 = max_incremental_bytes - fixed_overhead;

    // Target ~10 bits per distinct k-mer (1.25 B/k-mer) for p1 ~ 0.01-0.03 at k_hashes=5.
    let raw_target = (expected_distinct_kmers as usize).saturating_mul(10) / 8;
    let min_b1 = NUM_SHARDS * 64;
    let max_allowed_b1 = MAX_B1_BYTES.min(remaining_for_b1);
    if max_allowed_b1 < min_b1 {
        return Err(BypassReason::ResourceBudget);
    }

    let target = raw_target.clamp(min_b1, max_allowed_b1);
    // Align down to a multiple of (NUM_SHARDS * 64) so each shard has equal 64-byte blocks.
    let aligned = (target / min_b1).max(1) * min_b1;
    if aligned > max_allowed_b1 {
        return Err(BypassReason::ResourceBudget);
    }
    Ok(aligned)
}

/// Streams canonical `u64` k-mers from `bank` in deterministic read-ID order
/// (`merged_reads`, `pe_forward`, `pe_reverse`), flushing chunks of up to
/// `CHUNK_FLUSH_KEYS` keys to `on_chunk`.
fn stream_bank_kmers_chunked<F>(
    bank: &ReadBank,
    k: usize,
    mut on_chunk: F,
) -> Result<(), BypassReason>
where
    F: FnMut(&[Vec<u64>]) -> Result<(), BypassReason>,
{
    let mut shard_chunks: Vec<Vec<u64>> = (0..NUM_SHARDS)
        .map(|_| Vec::with_capacity(CHUNK_FLUSH_KEYS / NUM_SHARDS + 64))
        .collect();
    let mut chunk_keys = 0usize;
    let mut buf = Vec::with_capacity(512);

    let mut push_arena = |arena: &BitSeqArena| -> Result<(), BypassReason> {
        for id in 0..arena.len() as u32 {
            let len = arena.get_len(id) as usize;
            if len < k {
                continue;
            }
            arena.extract_ascii_into(id, &mut buf);

            let mut tracker = NonAcgtWindowTracker::new();
            let mut rk: Option<RollingKmer<u64>> = None;

            for (pos, &b) in buf.iter().enumerate() {
                tracker.observe_ascii(pos, b);
                if pos + 1 < k {
                    continue;
                }
                let start = pos + 1 - k;
                if !tracker.window_start_valid(start) {
                    rk = None;
                    continue;
                }

                let canon = match rk.as_mut() {
                    Some(rolling) => {
                        let (c, _) = rolling.roll_next(b);
                        c
                    }
                    None => {
                        let Some(init) = RollingKmer::<u64>::from_ascii_checked(&buf[start..=pos])
                        else {
                            continue;
                        };
                        let (c, _) = init.canonical();
                        rk = Some(init);
                        c
                    }
                };

                let shard = ShardedKmerTable::shard_idx(canon);
                shard_chunks[shard].push(canon);
                chunk_keys += 1;

                if chunk_keys >= CHUNK_FLUSH_KEYS {
                    on_chunk(&shard_chunks)?;
                    for v in &mut shard_chunks {
                        v.clear();
                    }
                    chunk_keys = 0;
                }
            }
        }
        Ok(())
    };

    push_arena(&bank.merged_reads)?;
    push_arena(&bank.pe_forward)?;
    push_arena(&bank.pe_reverse)?;

    if chunk_keys > 0 {
        on_chunk(&shard_chunks)?;
    }
    Ok(())
}

/// Executes Pass 1 (Bloom singleton filtering + candidate registration) and Pass 2
/// (exact candidate counting) deterministically over `bank`.
pub fn build_exact_kmer_table(
    bank: &ReadBank,
    k: usize,
    expected_distinct_kmers: u64,
    max_incremental_bytes: usize,
) -> Result<(ShardedKmerTable, usize, f64, f64), BypassReason> {
    if !(15..=31).contains(&k) || k % 2 == 0 {
        return Err(BypassReason::ReadTooShort);
    }

    let b1_bytes = plan_b1_bytes(expected_distinct_kmers, max_incremental_bytes)?;
    let per_shard_bytes = b1_bytes / NUM_SHARDS;

    let mut b1_shards = Vec::with_capacity(NUM_SHARDS);
    for _ in 0..NUM_SHARDS {
        b1_shards.push(
            BlockedBloomShard::try_new(per_shard_bytes)
                .map_err(|_| BypassReason::ResourceBudget)?,
        );
    }
    let actual_b1_bytes: usize = b1_shards.iter().map(|s| s.byte_len()).sum();

    let mut table = ShardedKmerTable::new();
    let pass1_overhead = actual_b1_bytes
        + CHUNK_BUFFER_BUDGET_BYTES
        + WORKER_SCRATCH_BUDGET_BYTES
        + ALLOCATOR_HEADROOM_BYTES;

    // Pass 1: Deterministic chunked singleton filtering -> insert candidates with count 0.
    stream_bank_kmers_chunked(bank, k, |chunks| {
        b1_shards
            .par_iter_mut()
            .zip(table.shards.par_iter_mut())
            .zip(chunks.par_iter())
            .for_each(|((b1, map), keys)| {
                for &kmer in keys {
                    if b1.test_and_set(kmer) {
                        map.entry(kmer).or_insert(0);
                    }
                }
            });

        let table_bytes = table.estimated_bytes();
        if table_bytes > MAX_TABLE_BYTES
            || pass1_overhead.saturating_add(table_bytes) > max_incremental_bytes
        {
            return Err(BypassReason::ResourceBudget);
        }
        Ok(())
    })?;

    let b1_fill_ratio = b1_shards.iter().map(|s| s.fill_ratio()).sum::<f64>() / NUM_SHARDS as f64;
    let b1_est_fpr = b1_shards.iter().map(|s| s.est_fpr()).sum::<f64>() / NUM_SHARDS as f64;

    // Drop B_1 immediately after Pass 1 completes.
    drop(b1_shards);

    // Pass 2: Deterministic chunked exact counting for registered keys only.
    stream_bank_kmers_chunked(bank, k, |chunks| {
        table
            .shards
            .par_iter_mut()
            .zip(chunks.par_iter())
            .for_each(|(map, keys)| {
                for &kmer in keys {
                    if let Some(cnt) = map.get_mut(&kmer) {
                        *cnt = cnt.saturating_add(1);
                    }
                }
            });
        Ok(())
    })?;

    Ok((table, actual_b1_bytes, b1_fill_ratio, b1_est_fpr))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::bitseq::reverse_complement_ascii;

    #[test]
    fn test_blocked_bloom_shard_basic_and_fill() {
        let mut bloom = BlockedBloomShard::try_new(4096).expect("4 KiB shard must allocate");
        assert_eq!(bloom.byte_len(), 4096);
        assert_eq!(bloom.fill_ratio(), 0.0);

        // First insertion of distinct keys should mostly return false; second must always return true.
        let mut second_hits = 0usize;
        for i in 0..200u64 {
            let key = splitmix64(0xCAFE_0000 + i);
            let _ = bloom.test_and_set(key);
        }
        for i in 0..200u64 {
            let key = splitmix64(0xCAFE_0000 + i);
            if bloom.test_and_set(key) {
                second_hits += 1;
            }
        }
        assert_eq!(
            second_hits, 200,
            "Bloom filter must never have false negatives"
        );
        assert!(bloom.fill_ratio() > 0.0 && bloom.fill_ratio() < 0.5);
        assert!(bloom.est_fpr() < 0.05);
    }

    #[test]
    fn test_pass1_pass2_exact_counting_and_rc_canonical() {
        let mut bank = ReadBank::new();
        let seq = b"ACGTACGTACGTACGTACGTACGTACGTACGT"; // 32 bp
        let rc = reverse_complement_ascii(seq);

        // Push 5 forward copies and 3 reverse-complement copies (total 8x coverage).
        for _ in 0..5 {
            bank.merged_reads.push_seq(seq);
        }
        for _ in 0..3 {
            bank.pe_forward.push_seq(&rc);
        }

        // Also push a singleton read with a unique k-mer.
        let singleton = b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"; // 32 bp
        bank.pe_reverse.push_seq(singleton);

        let (table, b1_bytes, _fill, _fpr) =
            build_exact_kmer_table(&bank, 23, 1_000, DEFAULT_MAX_INCREMENTAL_BYTES)
                .expect("build_exact_kmer_table should succeed");
        assert!(b1_bytes >= NUM_SHARDS * 64);

        let rk = RollingKmer::<u64>::from_ascii(&seq[..23]);
        let (canon_seq, _) = rk.canonical();
        assert_eq!(table.get(canon_seq), 8);

        // Singleton key was either filtered by B_1 (count 0) or FP-admitted with exact count 1.
        let rk_sing = RollingKmer::<u64>::from_ascii(&singleton[..23]);
        let (canon_sing, _) = rk_sing.canonical();
        assert!(table.get(canon_sing) <= 1);
    }

    #[test]
    fn test_budget_check_rejects_tiny_budget() {
        let mut bank = ReadBank::new();
        bank.merged_reads
            .push_seq(b"ACGTACGTACGTACGTACGTACGTACGTACGT");

        let res = build_exact_kmer_table(&bank, 23, 1_000, 1024 * 1024);
        assert_eq!(res.unwrap_err(), BypassReason::ResourceBudget);
    }
}
