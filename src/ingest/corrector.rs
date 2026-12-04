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

use crate::common::bitseq::{is_acgt_ascii, BitSeqArena, ReadBank, ASCII_TO_2BIT};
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
pub const MAX_B1_BYTES: usize = 128 * 1024 * 1024;
pub const CHUNK_BUFFER_BUDGET_BYTES: usize = 16 * 1024 * 1024;
pub const PASS3_CHUNK_BUFFER_BYTES: usize = 4 * 1024 * 1024;
pub const WORKER_SCRATCH_BUDGET_BYTES: usize = 8 * 1024 * 1024;
pub const ALLOCATOR_HEADROOM_BYTES: usize = 64 * 1024 * 1024;
pub const MAX_TABLE_BYTES: usize = 300 * 1024 * 1024;
pub const DEFAULT_MAX_INCREMENTAL_BYTES: usize = 512 * 1024 * 1024;

/// Maximum read length (bp) processed by k-mer streaming and correction.
/// Reads longer than this bound are bypassed pre-decode so per-worker scratch stays <= 1 MiB.
const MAX_CORR_READ_LEN: usize = 2048;

/// Per-shard unsorted key threshold before in-place `sort_unstable` + `dedup` in Pass 1.
const SHARD_DEDUP_THRESHOLD: usize = 65_536;

/// Per-shard pre-allocation of the streaming chunk buffers: an even 1/64 share of
/// `CHUNK_FLUSH_KEYS` keys plus a small margin. Every shard buffer is shrunk back to this
/// after a flush, so no shard carries a grown capacity from one chunk into the next.
const CHUNK_KEYS_PER_SHARD: usize = CHUNK_FLUSH_KEYS / NUM_SHARDS + 64;

// The resting reservation of the 64 buffers must itself fit the 16 MiB chunk budget.
const _: () = assert!(
    NUM_SHARDS * CHUNK_KEYS_PER_SHARD * std::mem::size_of::<u64>() <= CHUNK_BUFFER_BUDGET_BYTES
);

/// Number of hash probes per key inside each 64-byte (512-bit) Bloom block.
const BLOOM_K_HASHES: usize = 5;

/// Estimated bytes per hash table entry (u64 key + u16 value + padding + ctrl).
const BYTES_PER_TABLE_SLOT: usize = 24;
/// Exact bytes per compact sorted shard entry (u64 key + u16 count).
const BYTES_PER_COMPACT_ENTRY: usize = 10;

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
    OffMode,
    UnreliableConfidence,
    LowCoverageGate,
    ShortReadLength,
    ResourceBudget,
    SpectrumCollapse,
}

impl fmt::Display for BypassReason {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BypassReason::OffMode => write!(f, "OFF_MODE"),
            BypassReason::UnreliableConfidence => write!(f, "UNRELIABLE_CONFIDENCE"),
            BypassReason::LowCoverageGate => write!(f, "LOW_COVERAGE_GATE"),
            BypassReason::ShortReadLength => write!(f, "SHORT_READ_LENGTH"),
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
    pub min_trusted_kmers_gate: usize,
}

impl Default for CorrectionConfig {
    fn default() -> Self {
        Self {
            mode: CorrectionMode::Off,
            k_corr: 23,
            max_incremental_bytes: DEFAULT_MAX_INCREMENTAL_BYTES,
            min_cov_gate: 40.0,
            min_trusted_count: None,
            min_trusted_kmers_gate: 10_000,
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

/// Compact sorted shard storage (10 B/entry: `Vec<u64>` keys + `Vec<u16>` counts).
#[derive(Clone, Debug, Default)]
pub struct CompactShard {
    keys: Vec<u64>,
    counts: Vec<u16>,
}

impl CompactShard {
    #[inline(always)]
    fn get(&self, kmer: u64) -> u16 {
        match self.keys.binary_search(&kmer) {
            Ok(idx) => self.counts[idx],
            Err(_) => 0,
        }
    }
}

#[derive(Clone, Debug)]
enum ShardStore {
    Map(HashMap<u64, u16, FxBuildHasher>),
    Compact(CompactShard),
}

impl ShardStore {
    fn new_map() -> Self {
        Self::Map(HashMap::with_hasher(FxBuildHasher))
    }

    fn as_map_mut(&mut self) -> &mut HashMap<u64, u16, FxBuildHasher> {
        match self {
            ShardStore::Map(m) => m,
            ShardStore::Compact(_) => panic!("ShardStore already compacted"),
        }
    }

    #[inline(always)]
    fn get(&self, kmer: u64) -> u16 {
        match self {
            ShardStore::Map(m) => m.get(&kmer).copied().unwrap_or(0),
            ShardStore::Compact(c) => c.get(kmer),
        }
    }

    fn len(&self) -> usize {
        match self {
            ShardStore::Map(m) => m.len(),
            ShardStore::Compact(c) => c.keys.len(),
        }
    }

    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    fn estimated_bytes(&self) -> usize {
        match self {
            ShardStore::Map(m) => m.capacity() * BYTES_PER_TABLE_SLOT,
            ShardStore::Compact(c) => c.keys.capacity() * BYTES_PER_COMPACT_ENTRY,
        }
    }

    fn count_trusted(&self, t_solid: u16) -> usize {
        match self {
            ShardStore::Map(m) => m.values().filter(|&&c| c >= t_solid).count(),
            ShardStore::Compact(c) => c.counts.iter().filter(|&&cnt| cnt >= t_solid).count(),
        }
    }

    fn compact_in_place(&mut self) {
        match self {
            ShardStore::Map(_) => {
                let map =
                    match std::mem::replace(self, ShardStore::Compact(CompactShard::default())) {
                        ShardStore::Map(m) => m,
                        ShardStore::Compact(_) => unreachable!(),
                    };
                let mut entries: Vec<(u64, u16)> =
                    map.into_iter().filter(|&(_, c)| c >= 2).collect();
                entries.sort_unstable_by_key(|&(k, _)| k);
                let mut keys = Vec::with_capacity(entries.len());
                let mut counts = Vec::with_capacity(entries.len());
                for (k, c) in entries {
                    keys.push(k);
                    counts.push(c);
                }
                *self = ShardStore::Compact(CompactShard { keys, counts });
            }
            ShardStore::Compact(c) => {
                let mut write_idx = 0usize;
                for read_idx in 0..c.keys.len() {
                    if c.counts[read_idx] >= 2 {
                        c.keys[write_idx] = c.keys[read_idx];
                        c.counts[write_idx] = c.counts[read_idx];
                        write_idx += 1;
                    }
                }
                c.keys.truncate(write_idx);
                c.counts.truncate(write_idx);
                c.keys.shrink_to_fit();
                c.counts.shrink_to_fit();
            }
        }
    }
}

/// 64-way sharded exact canonical `u64` k-mer count table.
#[derive(Clone, Debug)]
pub struct ShardedKmerTable {
    shards: Vec<ShardStore>,
}

impl ShardedKmerTable {
    /// Creates an empty 64-shard k-mer table without pre-reserving entries.
    pub fn new() -> Self {
        let mut shards = Vec::with_capacity(NUM_SHARDS);
        for _ in 0..NUM_SHARDS {
            shards.push(ShardStore::new_map());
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
            shards.push(ShardStore::Map(map));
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
        self.shards[s].get(kmer)
    }

    /// Inserts or updates a k-mer count directly (primarily for unit tests).
    #[inline]
    pub fn insert_for_test(&mut self, kmer: u64, count: u16) {
        let s = Self::shard_idx(kmer);
        self.shards[s].as_map_mut().insert(kmer, count);
    }

    /// Converts all 64 `HashMap` shards in-place into compact sorted `CompactShard`s
    /// (10 B/entry), keeping `count >= 2` and dropping the `HashMap` allocations.
    pub fn compact_in_place(&mut self) {
        self.shards
            .par_iter_mut()
            .for_each(|s| s.compact_in_place());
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
        self.shards.iter().map(|s| s.estimated_bytes()).sum()
    }

    /// Counts distinct k-mers with `count >= t_solid`.
    pub fn count_trusted(&self, t_solid: u16) -> usize {
        self.shards
            .par_iter()
            .map(|s| s.count_trusted(t_solid))
            .sum()
    }
}

impl Default for ShardedKmerTable {
    fn default() -> Self {
        Self::new()
    }
}

/// Computes `T_solid = clamp(floor(0.08 * D_k), 3, 8)` unless overridden.
#[inline]
pub fn compute_t_solid(post_ingest_cov: f64, override_t: Option<u16>) -> u16 {
    if let Some(t) = override_t {
        return t.max(3);
    }
    let raw = (0.08 * post_ingest_cov).floor() as i64;
    raw.clamp(3, 8) as u16
}

/// Computes the exact median read length across all reads in `bank`
/// (`merged_reads`, `pe_forward`, `pe_reverse`).
pub fn post_ingest_median_len(bank: &ReadBank) -> usize {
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

/// Backwards-compatible alias for [`post_ingest_median_len`].
#[inline]
pub fn compute_post_ingest_median_len(bank: &ReadBank) -> usize {
    post_ingest_median_len(bank)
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
    mode: CorrectionMode,
    estimate: &GenomeEstimate,
    bank: &ReadBank,
    effective_g: u64,
    cfg: &CorrectionConfig,
) -> Result<(), BypassReason> {
    if mode == CorrectionMode::Off {
        return Err(BypassReason::OffMode);
    }
    if estimate.confidence == EstimatorConfidence::Unreliable
        || estimate.guard_triggered
        || estimate.u_ge_2 < 1000
    {
        return Err(BypassReason::UnreliableConfidence);
    }

    let post_ingest_bases = bank.total_bases();
    let post_ingest_cov = post_ingest_bases as f64 / effective_g.max(1) as f64;

    if mode == CorrectionMode::Auto {
        if estimate.confidence != EstimatorConfidence::High {
            return Err(BypassReason::LowCoverageGate);
        }
        if post_ingest_cov < cfg.min_cov_gate {
            return Err(BypassReason::LowCoverageGate);
        }
    }

    if post_ingest_median_len(bank) < cfg.k_corr + 10 {
        return Err(BypassReason::ShortReadLength);
    }

    Ok(())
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

    // Target ~8 bits per distinct k-mer (1.0 B/k-mer) for low B_1 FPR; B_1 is dropped after Pass 1.
    let raw_target = expected_distinct_kmers as usize;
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

/// Capacity a `Vec<u64>` holds after `try_reserve(additional)`: std's amortized growth doubles
/// the current capacity, or takes exactly `len + additional` if that is larger, and never
/// allocates below 4 elements. Lets the Pass 1 budget check size a reservation before the
/// allocation happens; `test_amortized_capacity_projection_matches_vec_try_reserve` pins this
/// against the real `Vec`.
#[inline]
fn amortized_capacity(capacity: usize, len: usize, additional: usize) -> usize {
    let required = len.saturating_add(additional);
    if required > capacity {
        capacity.saturating_mul(2).max(required).max(4)
    } else {
        capacity
    }
}

/// Flushes the shard buffers through `on_chunk` and releases every capacity the chunk grew,
/// so the next chunk starts from the `CHUNK_KEYS_PER_SHARD` share of every shard.
fn flush_shard_chunks<F>(
    shard_chunks: &mut [Vec<u64>],
    on_chunk: &mut F,
    chunk_keys: &mut usize,
    chunk_reserved_keys: &mut usize,
) -> Result<(), BypassReason>
where
    F: FnMut(&[Vec<u64>]) -> Result<(), BypassReason>,
{
    on_chunk(shard_chunks)?;
    for v in shard_chunks {
        v.clear();
        if v.capacity() > CHUNK_KEYS_PER_SHARD {
            v.shrink_to(CHUNK_KEYS_PER_SHARD);
        }
    }
    *chunk_keys = 0;
    *chunk_reserved_keys = NUM_SHARDS * CHUNK_KEYS_PER_SHARD;
    Ok(())
}

/// Streams canonical `u64` k-mers from `bank` in deterministic read-ID order
/// (`merged_reads`, `pe_forward`, `pe_reverse`), flushing chunks of up to
/// `CHUNK_FLUSH_KEYS` keys to `on_chunk`.
///
/// The 64 shard buffers reserve at most `CHUNK_BUFFER_BUDGET_BYTES` at every instant
/// (contract §2). A buffer only grows through an explicit reservation, and when doubling a
/// full buffer would cross the budget the chunk is flushed *before* that allocation. After
/// every flush each buffer is shrunk back to its `CHUNK_KEYS_PER_SHARD` share, so a chunk
/// whose keys concentrate in a few shards never carries grown capacity into the next one.
fn stream_bank_kmers_chunked<F>(
    bank: &ReadBank,
    k: usize,
    mut on_chunk: F,
) -> Result<(), BypassReason>
where
    F: FnMut(&[Vec<u64>]) -> Result<(), BypassReason>,
{
    let mut shard_chunks: Vec<Vec<u64>> = Vec::with_capacity(NUM_SHARDS);
    for _ in 0..NUM_SHARDS {
        let mut buffer = Vec::new();
        buffer
            .try_reserve_exact(CHUNK_KEYS_PER_SHARD)
            .map_err(|_| BypassReason::ResourceBudget)?;
        shard_chunks.push(buffer);
    }
    let mut chunk_keys = 0usize;
    // Capacity the 64 buffers hold for the chunk in progress, in keys. Buffers only grow
    // through the explicit reservations below, so this is maintained in O(1) per pushed key.
    let mut chunk_reserved_keys = NUM_SHARDS * CHUNK_KEYS_PER_SHARD;
    let mut buf = Vec::with_capacity(512);

    let mut push_arena = |arena: &BitSeqArena| -> Result<(), BypassReason> {
        for id in 0..arena.len() as u32 {
            let len = arena.get_len(id) as usize;
            if len < k || len > MAX_CORR_READ_LEN {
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
                        let (c, _) = rolling.roll_next(ASCII_TO_2BIT[b as usize]);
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
                // A push into a full buffer reallocates it, transiently holding both the old
                // buffer and the new 2x allocation (capacity * 2 * 8 bytes). Flush before the
                // reallocating push if that transient would exceed CHUNK_BUFFER_BUDGET_BYTES.
                if shard_chunks[shard].len() == shard_chunks[shard].capacity() {
                    let total_reserved_bytes = chunk_reserved_keys * std::mem::size_of::<u64>();
                    let extra_bytes =
                        shard_chunks[shard].capacity().max(1) * 2 * std::mem::size_of::<u64>();
                    if total_reserved_bytes.saturating_add(extra_bytes) > CHUNK_BUFFER_BUDGET_BYTES
                    {
                        flush_shard_chunks(
                            &mut shard_chunks,
                            &mut on_chunk,
                            &mut chunk_keys,
                            &mut chunk_reserved_keys,
                        )?;
                    }
                }
                let buffer = &mut shard_chunks[shard];
                if buffer.len() == buffer.capacity() {
                    let additional = buffer.capacity().max(1);
                    buffer
                        .try_reserve_exact(additional)
                        .map_err(|_| BypassReason::ResourceBudget)?;
                    chunk_reserved_keys += additional;
                }
                buffer.push(canon);
                chunk_keys += 1;

                if chunk_keys >= CHUNK_FLUSH_KEYS {
                    flush_shard_chunks(
                        &mut shard_chunks,
                        &mut on_chunk,
                        &mut chunk_keys,
                        &mut chunk_reserved_keys,
                    )?;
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
        return Err(BypassReason::ShortReadLength);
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

    let mut shard_vecs: Vec<Vec<u64>> = (0..NUM_SHARDS).map(|_| Vec::new()).collect();
    let mut pending_counts = vec![0usize; NUM_SHARDS];
    let pass1_overhead = actual_b1_bytes
        + CHUNK_BUFFER_BUDGET_BYTES
        + WORKER_SCRATCH_BUDGET_BYTES
        + ALLOCATOR_HEADROOM_BYTES;

    // Pass 1: Deterministic chunked singleton filtering -> collect candidates in sorted/deduped Vec<u64> (8 B/entry).
    stream_bank_kmers_chunked(bank, k, |chunks| {
        // Pre-allocation budget check (contract §1.1, §2): size the worst case of this chunk —
        // every streamed key could register as a candidate — against the budget BEFORE any
        // shard grows, then reserve exactly that room fallibly, so an allocation failure
        // bypasses instead of aborting. The pushes below never reallocate.
        let projected_bytes: usize = shard_vecs
            .iter()
            .zip(chunks.iter())
            .map(|(vec, keys)| {
                amortized_capacity(vec.capacity(), vec.len(), keys.len())
                    * std::mem::size_of::<u64>()
            })
            .sum();
        if projected_bytes > MAX_TABLE_BYTES
            || pass1_overhead.saturating_add(projected_bytes) > max_incremental_bytes
        {
            return Err(BypassReason::ResourceBudget);
        }
        for (vec, keys) in shard_vecs.iter_mut().zip(chunks.iter()) {
            vec.try_reserve(keys.len())
                .map_err(|_| BypassReason::ResourceBudget)?;
        }

        b1_shards
            .par_iter_mut()
            .zip(shard_vecs.par_iter_mut())
            .zip(pending_counts.par_iter_mut())
            .zip(chunks.par_iter())
            .for_each(|(((b1, vec), pending), keys)| {
                for &kmer in keys {
                    if b1.test_and_set(kmer) {
                        vec.push(kmer);
                        *pending += 1;
                    }
                }
                if *pending >= SHARD_DEDUP_THRESHOLD {
                    vec.sort_unstable();
                    vec.dedup();
                    *pending = 0;
                }
            });

        // Confirm the budget on the capacity actually reserved. This equals the projection
        // above today; it stays as the backstop should std's amortized growth policy change.
        let vec_bytes: usize = shard_vecs
            .iter()
            .map(|v| v.capacity() * std::mem::size_of::<u64>())
            .sum();
        if vec_bytes > MAX_TABLE_BYTES
            || pass1_overhead.saturating_add(vec_bytes) > max_incremental_bytes
        {
            return Err(BypassReason::ResourceBudget);
        }
        Ok(())
    })?;

    // Final Pass 1 sort + dedup + shrink_to_fit across all 64 shards.
    shard_vecs.par_iter_mut().for_each(|vec| {
        vec.sort_unstable();
        vec.dedup();
        vec.shrink_to_fit();
    });

    let b1_fill_ratio = b1_shards.iter().map(|s| s.fill_ratio()).sum::<f64>() / NUM_SHARDS as f64;
    let b1_est_fpr = b1_shards.iter().map(|s| s.est_fpr()).sum::<f64>() / NUM_SHARDS as f64;

    // Drop B_1 immediately after Pass 1 completes.
    drop(b1_shards);

    // Pass 2 pre-allocation budget check (contract §1.2, §2): the `counts: Vec<u16>` arrays
    // (`keys.len() * 2` bytes) are added to the key payload already held and checked against
    // the remaining budget BEFORE anything is allocated.
    let keys_bytes: usize = shard_vecs
        .iter()
        .map(|keys| keys.capacity() * std::mem::size_of::<u64>())
        .sum();
    let counts_bytes: usize = shard_vecs
        .iter()
        .map(|keys| keys.len() * std::mem::size_of::<u16>())
        .sum();
    let table_bytes = keys_bytes.saturating_add(counts_bytes);
    let pass2_overhead =
        CHUNK_BUFFER_BUDGET_BYTES + WORKER_SCRATCH_BUDGET_BYTES + ALLOCATOR_HEADROOM_BYTES;
    if table_bytes > MAX_TABLE_BYTES
        || pass2_overhead.saturating_add(table_bytes) > max_incremental_bytes
    {
        return Err(BypassReason::ResourceBudget);
    }

    // Finalize CompactShards (10 B/entry) before Pass 2 exact counting, reserving `counts`
    // fallibly so an allocation failure bypasses instead of aborting.
    let mut shards = Vec::with_capacity(NUM_SHARDS);
    for keys in shard_vecs {
        let mut counts = Vec::new();
        counts
            .try_reserve_exact(keys.len())
            .map_err(|_| BypassReason::ResourceBudget)?;
        counts.resize(keys.len(), 0u16);
        shards.push(ShardStore::Compact(CompactShard { keys, counts }));
    }
    let mut table = ShardedKmerTable { shards };

    // Pass 2: Deterministic chunked exact counting via binary_search on sorted CompactShards.
    stream_bank_kmers_chunked(bank, k, |chunks| {
        table
            .shards
            .par_iter_mut()
            .zip(chunks.par_iter())
            .for_each(|(store, keys)| {
                let compact = match store {
                    ShardStore::Compact(c) => c,
                    ShardStore::Map(_) => unreachable!(),
                };
                for &kmer in keys {
                    if let Ok(idx) = compact.keys.binary_search(&kmer) {
                        compact.counts[idx] = compact.counts[idx].saturating_add(1);
                    }
                }
            });
        Ok(())
    })?;

    Ok((table, actual_b1_bytes, b1_fill_ratio, b1_est_fpr))
}

/// Per-read edit and abstention counters produced by [`correct_read_seq`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ReadEditStats {
    pub bases_modified: usize,
    pub abstained_ambiguous: usize,
    pub abstained_allele_guard: usize,
    pub abstained_edit_budget: usize,
}

#[inline]
fn query_window_count(window: &[u8], table: &ShardedKmerTable) -> u16 {
    if let Some(rk) = RollingKmer::<u64>::from_ascii_checked(window) {
        let (canon, _) = rk.canonical();
        table.get(canon)
    } else {
        0
    }
}

fn compute_orig_counts(seq: &[u8], table: &ShardedKmerTable, k: usize) -> Vec<u16> {
    let num_kmers = seq.len() - k + 1;
    let mut counts = vec![0u16; num_kmers];
    let mut tracker = NonAcgtWindowTracker::new();
    let mut rk: Option<RollingKmer<u64>> = None;

    for (pos, &b) in seq.iter().enumerate() {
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
                let (c, _) = rolling.roll_next(ASCII_TO_2BIT[b as usize]);
                c
            }
            None => {
                let Some(init) = RollingKmer::<u64>::from_ascii_checked(&seq[start..=pos]) else {
                    continue;
                };
                let (c, _) = init.canonical();
                rk = Some(init);
                c
            }
        };
        counts[start] = table.get(canon);
    }
    counts
}

fn find_longest_anchor(orig_counts: &[u16], t_solid: u16) -> Option<(usize, usize)> {
    let mut best: Option<(usize, usize)> = None;
    let mut best_len = 0usize;
    let mut cur_start: Option<usize> = None;

    for (i, &c) in orig_counts.iter().enumerate() {
        if c >= t_solid {
            if cur_start.is_none() {
                cur_start = Some(i);
            }
        } else if let Some(s) = cur_start.take() {
            let len = i - s;
            if len > best_len {
                best_len = len;
                best = Some((s, i - 1));
            }
        }
    }
    if let Some(s) = cur_start {
        let len = orig_counts.len() - s;
        if len > best_len {
            best = Some((s, orig_counts.len() - 1));
        }
    }
    best
}

/// Evaluates position `p` in `work` for a conservative substitution edit.
/// Returns `true` if `work[p]` was modified.
#[allow(clippy::too_many_arguments)]
fn evaluate_position(
    work: &mut [u8],
    p: usize,
    k: usize,
    t_solid: u16,
    orig_counts: &[u16],
    table: &ShardedKmerTable,
    adjacent_to_trusted: bool,
    stats: &mut ReadEditStats,
) -> bool {
    let b_orig_raw = work[p];
    if !is_acgt_ascii(b_orig_raw) {
        return false;
    }
    let b_orig = b_orig_raw.to_ascii_uppercase();
    let num_kmers = work.len() - k + 1;
    let s_min = p.saturating_sub(k - 1);
    let s_max = p.min(num_kmers - 1);

    let mut passing: [(u8, u16); 3] = [(0, 0); 3];
    let mut passing_len = 0usize;

    for &alt in &[b'A', b'C', b'G', b'T'] {
        if alt == b_orig {
            continue;
        }
        work[p] = alt;

        let mut max_consec = 0usize;
        let mut cur_consec = 0usize;
        let mut c_best = 0u16;

        for s in s_min..=s_max {
            let cnt = query_window_count(&work[s..s + k], table);
            if cnt >= t_solid {
                cur_consec += 1;
                if cur_consec > max_consec {
                    max_consec = cur_consec;
                }
                if cnt > c_best {
                    c_best = cnt;
                }
            } else {
                cur_consec = 0;
            }
        }

        let corroborated = max_consec >= 2 || (adjacent_to_trusted && max_consec >= 1);
        if corroborated {
            passing[passing_len] = (alt, c_best);
            passing_len += 1;
        }
    }

    work[p] = b_orig_raw;

    if passing_len == 0 {
        return false;
    }
    if passing_len > 1 {
        stats.abstained_ambiguous += 1;
        return false;
    }

    let (best_alt, c_best) = passing[0];
    let c_orig_min = orig_counts[s_min..=s_max]
        .iter()
        .copied()
        .min()
        .unwrap_or(0);
    let c_orig_max = orig_counts[s_min..=s_max]
        .iter()
        .copied()
        .max()
        .unwrap_or(0);
    // Authentic Variant & Low-Copy Replicon Guard: `c_orig_min >= 5` is unconditional. It
    // must not be scaled against `c_best` — an original allele supported in every covering
    // window is authentic whether the alternative sits at 100x or at the `u16::MAX` cap.
    let guard_thresh = 5u16.max(c_best / 5);
    if c_orig_min >= 5 || c_orig_max >= guard_thresh {
        stats.abstained_allele_guard += 1;
        return false;
    }

    work[p] = best_alt;
    true
}

fn find_all_anchors(orig_counts: &[u16], t_solid: u16) -> Vec<(usize, usize)> {
    let mut anchors = Vec::new();
    let mut cur_start: Option<usize> = None;
    for (i, &c) in orig_counts.iter().enumerate() {
        if c >= t_solid {
            if cur_start.is_none() {
                cur_start = Some(i);
            }
        } else if let Some(s) = cur_start.take() {
            anchors.push((s, i - 1));
        }
    }
    if let Some(s) = cur_start {
        anchors.push((s, orig_counts.len() - 1));
    }
    anchors
}

/// Conservatively corrects substitution errors in a single read sequence using the
/// frozen `ShardedKmerTable`.
///
/// Preserves read length (`out.len() == seq.len()`). If no trusted k-mer exists
/// initially, attempts a conservative unanchored seed rescue requiring `>= 2`
/// consecutive trusted k-mers from a single unique edit. Caps edits per read at
/// `max(5, seq.len() / 15)` (stopping when reached while keeping verified edits).
pub fn correct_read_seq(
    seq: &[u8],
    table: &ShardedKmerTable,
    k: usize,
    t_solid: u16,
) -> (Vec<u8>, ReadEditStats) {
    let mut stats = ReadEditStats::default();
    if seq.len() < k || !(15..=31).contains(&k) || k % 2 == 0 {
        return (seq.to_vec(), stats);
    }
    if seq.len() > MAX_CORR_READ_LEN {
        return (seq.to_vec(), stats);
    }

    let orig_counts = compute_orig_counts(seq, table, k);
    let max_edits = (seq.len() / 15).max(5);
    let mut work = seq.to_vec();
    let mut evaluated = vec![false; seq.len()];
    let mut edits = 0usize;

    let (anchor_kmer_start, anchor_kmer_end, cur_counts) =
        if let Some((s, e)) = find_longest_anchor(&orig_counts, t_solid) {
            (s, e, orig_counts.clone())
        } else {
            // Unanchored read rescue: scan for a single edit creating >= 2 consecutive
            // trusted k-mers (`adjacent_to_trusted = false` enforces `max_consec >= 2`).
            let mut rescued = false;
            for p in 0..seq.len() {
                evaluated[p] = true;
                if evaluate_position(
                    &mut work,
                    p,
                    k,
                    t_solid,
                    &orig_counts,
                    table,
                    false,
                    &mut stats,
                ) {
                    edits += 1;
                    rescued = true;
                    break;
                }
            }
            if !rescued {
                return (seq.to_vec(), stats);
            }
            let cur_counts = compute_orig_counts(&work, table, k);
            let Some((s, e)) = find_longest_anchor(&cur_counts, t_solid) else {
                stats.bases_modified = edits;
                return (work, stats);
            };
            (s, e, cur_counts)
        };

    let anchor_base_start = anchor_kmer_start;
    let anchor_base_end = anchor_kmer_end + k - 1;

    // Pass 1: Extend left from primary anchor_base_start - 1 down to 0.
    let mut trusted_left = anchor_base_start;
    for p in (0..anchor_base_start).rev() {
        if edits >= max_edits {
            stats.abstained_edit_budget += 1;
            stats.bases_modified = edits;
            return (work, stats);
        }
        let adj = p + 1 == trusted_left;
        if !evaluated[p] {
            let modified = evaluate_position(
                &mut work,
                p,
                k,
                t_solid,
                &orig_counts,
                table,
                adj,
                &mut stats,
            );
            if adj || modified {
                evaluated[p] = true;
            }
            if modified {
                edits += 1;
            }
        }
        if adj && query_window_count(&work[p..p + k], table) >= t_solid {
            trusted_left = p;
        }
    }

    // Pass 1: Extend right from primary anchor_base_end + 1 to seq.len() - 1.
    let mut trusted_right = anchor_base_end;
    for p in (anchor_base_end + 1)..seq.len() {
        if edits >= max_edits {
            stats.abstained_edit_budget += 1;
            stats.bases_modified = edits;
            return (work, stats);
        }
        let adj = p == trusted_right + 1;
        if !evaluated[p] {
            let modified = evaluate_position(
                &mut work,
                p,
                k,
                t_solid,
                &orig_counts,
                table,
                adj,
                &mut stats,
            );
            if adj || modified {
                evaluated[p] = true;
            }
            if modified {
                edits += 1;
            }
        }
        if adj && query_window_count(&work[p + 1 - k..=p], table) >= t_solid {
            trusted_right = p;
        }
    }

    // Pass 2: If any k-mers remain untrusted and secondary anchors exist, extend
    // from each remaining trusted anchor for any not-yet-evaluated positions.
    let anchors = find_all_anchors(&cur_counts, t_solid);
    if anchors.len() > 1 {
        let post_counts = compute_orig_counts(&work, table, k);
        let has_untrusted = post_counts.iter().any(|&c| c < t_solid);
        if has_untrusted {
            for &(ak_start, ak_end) in &anchors {
                if ak_start == anchor_kmer_start && ak_end == anchor_kmer_end {
                    continue;
                }
                let b_start = ak_start;
                let b_end = ak_end + k - 1;

                let mut t_left = b_start;
                for p in (0..b_start).rev() {
                    if edits >= max_edits {
                        stats.abstained_edit_budget += 1;
                        stats.bases_modified = edits;
                        return (work, stats);
                    }
                    let adj = p + 1 == t_left;
                    if !evaluated[p] {
                        let modified = query_window_count(&work[p..p + k], table) < t_solid
                            && evaluate_position(
                                &mut work,
                                p,
                                k,
                                t_solid,
                                &orig_counts,
                                table,
                                adj,
                                &mut stats,
                            );
                        if adj || modified {
                            evaluated[p] = true;
                        }
                        if modified {
                            edits += 1;
                        }
                    }
                    if adj && query_window_count(&work[p..p + k], table) >= t_solid {
                        t_left = p;
                    }
                }

                let mut t_right = b_end;
                for p in (b_end + 1)..seq.len() {
                    if edits >= max_edits {
                        stats.abstained_edit_budget += 1;
                        stats.bases_modified = edits;
                        return (work, stats);
                    }
                    let adj = p == t_right + 1;
                    if !evaluated[p] {
                        let modified = query_window_count(&work[p + 1 - k..=p], table) < t_solid
                            && evaluate_position(
                                &mut work,
                                p,
                                k,
                                t_solid,
                                &orig_counts,
                                table,
                                adj,
                                &mut stats,
                            );
                        if adj || modified {
                            evaluated[p] = true;
                        }
                        if modified {
                            edits += 1;
                        }
                    }
                    if adj && query_window_count(&work[p + 1 - k..=p], table) >= t_solid {
                        t_right = p;
                    }
                }
            }
        }
    }

    stats.bases_modified = edits;
    (work, stats)
}

/// Maximum number of reads evaluated in one Pass 3 parallel chunk.
const PASS3_CHUNK_MAX_READS: usize = 4096;

/// Exclusive end of the Pass 3 chunk that starts at `start`: the longest run of reads bounded
/// by BOTH `PASS3_CHUNK_MAX_READS` reads AND `PASS3_CHUNK_BUFFER_BYTES` of sequence
/// (contract §1.3). Always advances by at least one read; [`apply_pass3_correction`] refuses
/// any single read longer than the byte budget before the bank is touched, so a one-read
/// chunk never exceeds it.
fn pass3_chunk_end(lengths: &[u32], start: usize) -> usize {
    let mut end = start;
    let mut bases = 0usize;
    while end < lengths.len()
        && end - start < PASS3_CHUNK_MAX_READS
        && bases + lengths[end] as usize <= PASS3_CHUNK_BUFFER_BYTES
    {
        bases += lengths[end] as usize;
        end += 1;
    }
    end.max(start + 1).min(lengths.len())
}

/// Evaluates all reads in `arena` in parallel chunks bounded by BOTH
/// `PASS3_CHUNK_MAX_READS` reads AND `PASS3_CHUNK_BUFFER_BYTES` of sequence, and
/// overwrites modified reads in-place via [`BitSeqArena::overwrite_seq_checked`].
fn correct_arena_in_place(
    arena: &mut BitSeqArena,
    table: &ShardedKmerTable,
    k: usize,
    t_solid: u16,
    stats: &mut CorrectionStats,
) {
    let n = arena.len();
    let mut chunk_start = 0usize;
    while chunk_start < n {
        let chunk_end = pass3_chunk_end(&arena.lengths, chunk_start);
        let results: Vec<(u32, Vec<u8>, ReadEditStats)> = (chunk_start..chunk_end)
            .into_par_iter()
            .filter_map(|id| {
                let id_u32 = id as u32;
                let len = arena.get_len(id_u32) as usize;
                if len < k || len > MAX_CORR_READ_LEN {
                    return None;
                }
                let mut seq = Vec::with_capacity(len);
                arena.extract_ascii_into(id_u32, &mut seq);
                let (corrected, rstats) = correct_read_seq(&seq, table, k, t_solid);
                if rstats.bases_modified == 0
                    && rstats.abstained_ambiguous == 0
                    && rstats.abstained_allele_guard == 0
                    && rstats.abstained_edit_budget == 0
                {
                    return None;
                }
                let out_seq = if rstats.bases_modified > 0 {
                    corrected
                } else {
                    Vec::new()
                };
                Some((id_u32, out_seq, rstats))
            })
            .collect();

        for (id, corrected, rstats) in results {
            if rstats.bases_modified > 0 {
                // `correct_read_seq` only ever substitutes A/C/G/T into a sequence decoded from
                // this arena, so a refused writeback is a logic error, never a data condition.
                arena
                    .overwrite_seq_checked(id, &corrected)
                    .unwrap_or_else(|e| panic!("corrected read {id} failed writeback: {e}"));
                stats.reads_modified += 1;
                stats.bases_modified += rstats.bases_modified;
            }
            stats.abstained_ambiguous += rstats.abstained_ambiguous;
            stats.abstained_allele_guard += rstats.abstained_allele_guard;
            stats.abstained_edit_budget += rstats.abstained_edit_budget;
        }
        chunk_start = chunk_end;
    }
}

/// Executes Pass 3 word-safe parallel substitution correction using a frozen
/// `ShardedKmerTable`, writing length-preserving ACGT edits back into `bank` in-place
/// in chunks bounded by both 4,096 reads and `PASS3_CHUNK_BUFFER_BYTES` of sequence
/// (zero `ReadBank` duplication).
pub fn apply_pass3_correction(
    bank: &mut ReadBank,
    table: &ShardedKmerTable,
    k: usize,
    t_solid: u16,
    max_incremental_bytes: usize,
    stats: &mut CorrectionStats,
) -> Result<(), BypassReason> {
    let table_bytes = table.estimated_bytes();
    let pass3_budget = table_bytes
        .saturating_add(PASS3_CHUNK_BUFFER_BYTES)
        .saturating_add(WORKER_SCRATCH_BUDGET_BYTES)
        .saturating_add(ALLOCATOR_HEADROOM_BYTES);

    if table_bytes > MAX_TABLE_BYTES || pass3_budget > max_incremental_bytes {
        return Err(BypassReason::ResourceBudget);
    }

    // Pre-check BEFORE any mutation (contract §2, §4.4): every read must fit inside one
    // `PASS3_CHUNK_BUFFER_BYTES` chunk. A longer read could only be corrected by exceeding the
    // 4 MiB chunk cap, and refusing it mid-Pass-3 would leave a partially corrected bank.
    if [&bank.merged_reads, &bank.pe_forward, &bank.pe_reverse]
        .iter()
        .any(|arena| {
            arena
                .lengths
                .iter()
                .any(|&len| len as usize > PASS3_CHUNK_BUFFER_BYTES)
        })
    {
        return Err(BypassReason::ResourceBudget);
    }

    correct_arena_in_place(&mut bank.merged_reads, table, k, t_solid, stats);
    correct_arena_in_place(&mut bank.pe_forward, table, k, t_solid, stats);
    correct_arena_in_place(&mut bank.pe_reverse, table, k, t_solid, stats);

    Ok(())
}

/// Top-level Stage 2.5 read error correction entry point.
///
/// Enforces sample-level gates (`Off`, `Auto`, `On`), pre-allocation resource
/// budgets, and post-Pass-2 spectrum collapse gates (`min_trusted_kmers_gate`
/// and `trusted / candidate >= 0.05`). On any bypass, returns the original
/// `bank` 100% unmodified.
pub fn maybe_correct_read_bank(
    mut bank: ReadBank,
    mode: CorrectionMode,
    estimate: &GenomeEstimate,
    effective_g: u64,
    cfg: &CorrectionConfig,
) -> (ReadBank, CorrectionStats) {
    let mut stats = CorrectionStats {
        reads_total: bank.total_reads(),
        ..Default::default()
    };

    if let Err(reason) = evaluate_sample_gate(mode, estimate, &bank, effective_g, cfg) {
        stats.bypass_reason = Some(reason);
        return (bank, stats);
    }

    let post_ingest_cov = bank.total_bases() as f64 / effective_g.max(1) as f64;
    let t_solid = compute_t_solid(post_ingest_cov, cfg.min_trusted_count);
    stats.t_solid = t_solid;

    let expected_distinct = estimate.u_ge_1.max(bank.total_bases() as u64 / 4).max(1);
    let (mut table, b1_bytes, b1_fill_ratio, b1_est_fpr) = match build_exact_kmer_table(
        &bank,
        cfg.k_corr,
        expected_distinct,
        cfg.max_incremental_bytes,
    ) {
        Ok(res) => res,
        Err(reason) => {
            stats.bypass_reason = Some(reason);
            return (bank, stats);
        }
    };

    stats.b1_bytes = b1_bytes;
    stats.b1_fill_ratio = b1_fill_ratio;
    stats.b1_est_fpr = b1_est_fpr;
    stats.candidate_kmers = table.len();
    stats.trusted_kmers = table.count_trusted(t_solid);

    // Post-counting spectrum collapse gate.
    let trusted_ratio = stats.trusted_kmers as f64 / stats.candidate_kmers.max(1) as f64;
    if stats.trusted_kmers < cfg.min_trusted_kmers_gate || trusted_ratio < 0.05 {
        stats.table_bytes = table.estimated_bytes();
        stats.bypass_reason = Some(BypassReason::SpectrumCollapse);
        return (bank, stats);
    }

    // Compact HashMap shards into sorted 10 B/entry arrays (c >= 2) before Pass 3.
    table.compact_in_place();
    stats.table_bytes = table.estimated_bytes();

    if let Err(reason) = apply_pass3_correction(
        &mut bank,
        &table,
        cfg.k_corr,
        t_solid,
        cfg.max_incremental_bytes,
        &mut stats,
    ) {
        stats.bypass_reason = Some(reason);
        return (bank, stats);
    }

    (bank, stats)
}

/// Convenience helper for mutating `ReadBank` in-place with an explicit
/// `min_trusted_kmers_gate` override (used in small synthetic unit tests).
pub fn correct_read_bank_with_spectrum_floor(
    bank: &mut ReadBank,
    estimate: &GenomeEstimate,
    config: &CorrectionConfig,
    min_trusted_kmers_gate: usize,
) -> CorrectionStats {
    let mut cfg = config.clone();
    cfg.min_trusted_kmers_gate = min_trusted_kmers_gate;
    let taken = std::mem::take(bank);
    let (out_bank, stats) =
        maybe_correct_read_bank(taken, cfg.mode, estimate, estimate.genome_size, &cfg);
    *bank = out_bank;
    stats
}

/// Production Stage 2.5 read error correction entry point (in-place wrapper).
pub fn correct_read_bank(
    bank: &mut ReadBank,
    estimate: &GenomeEstimate,
    config: &CorrectionConfig,
) -> CorrectionStats {
    correct_read_bank_with_spectrum_floor(bank, estimate, config, 10_000)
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
        let seq = gen_dna(32, 0x9999_1234); // 32 bp non-periodic
        let rc = reverse_complement_ascii(&seq);

        // Push 5 forward copies and 3 reverse-complement copies (total 8x coverage).
        for _ in 0..5 {
            bank.merged_reads.push_seq(&seq);
        }
        for _ in 0..3 {
            bank.pe_forward.push_seq(&rc);
        }

        // Also push a singleton read with a unique non-periodic k-mer.
        let singleton = gen_dna(32, 0xDEAD_BEEF_5678); // 32 bp non-periodic
        bank.pe_reverse.push_seq(&singleton);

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

    #[test]
    fn test_amortized_capacity_projection_matches_vec_try_reserve() {
        // The Pass 1 pre-allocation check sizes a `try_reserve` before it happens, so the
        // projection must equal — never underestimate — the capacity std really reserves.
        for capacity in [0usize, 1, 7, 8, 9, 64, 100, 15_689, 65_536] {
            for len in [0, capacity / 2, capacity] {
                for additional in [0, 1, 7, 100, 3_333] {
                    let mut vec: Vec<u64> = Vec::new();
                    vec.try_reserve_exact(capacity)
                        .expect("tiny reservation must succeed");
                    vec.resize(len, 0);
                    vec.try_reserve(additional)
                        .expect("tiny reservation must succeed");

                    let projected = amortized_capacity(capacity, len, additional);
                    assert_eq!(
                        vec.capacity(),
                        projected,
                        "capacity={capacity} len={len} additional={additional}"
                    );
                    assert!(projected >= len + additional);
                }
            }
        }
    }

    /// Capacity a streaming buffer may hold at flush time while carrying `keys` keys of the
    /// chunk in progress: its `CHUNK_KEYS_PER_SHARD` share, doubled only as far as this
    /// chunk's own key count demands.
    fn expected_chunk_capacity(keys: usize) -> usize {
        let mut capacity = CHUNK_KEYS_PER_SHARD;
        while capacity < keys {
            capacity *= 2;
        }
        capacity
    }

    #[test]
    fn test_streaming_chunk_buffers_do_not_carry_capacity_across_flushes() {
        // Three full 1,000,000-key chunks plus a remainder (24,000 x 128 k-mers). The
        // splitmix64 shard hash spreads random k-mers uniformly, so in every chunk a few
        // shards exceed their 15,689-key share and double — exactly the buffers that used to
        // stay doubled after the flush, accumulating retained capacity chunk after chunk.
        let mut bank = ReadBank::new();
        for i in 0..24_000u64 {
            bank.merged_reads
                .push_seq(&gen_dna(150, splitmix64(0x2000_0000 + i)));
        }

        let mut flushes = 0usize;
        stream_bank_kmers_chunked(&bank, 23, |chunks| {
            flushes += 1;
            assert_eq!(chunks.len(), NUM_SHARDS);
            for v in chunks {
                assert_eq!(
                    v.capacity(),
                    expected_chunk_capacity(v.len()),
                    "a buffer must hold only the capacity its own chunk demanded"
                );
            }
            let reserved_bytes: usize = chunks
                .iter()
                .map(|v| v.capacity() * std::mem::size_of::<u64>())
                .sum();
            assert!(
                reserved_bytes <= CHUNK_BUFFER_BUDGET_BYTES,
                "streaming buffers reserved {reserved_bytes} bytes"
            );
            Ok(())
        })
        .expect("streaming never bypasses on its own");
        assert_eq!(flushes, 4, "three full chunks plus the remainder");
    }

    #[test]
    fn test_streaming_chunk_buffers_stay_within_budget_when_chunks_concentrate_in_one_shard() {
        // The adversarial shape named by the review: a uniform chunk, then chunks whose
        // ~1,000,000 keys all hash into ONE shard (a homopolymer read yields a single
        // distinct canonical k-mer; A/T and C/G pair up), alternating between two shards.
        // Reserved bytes are measured at every flush, i.e. while the chunk's growth is still
        // held, so the 16 MiB cap has to hold before the flush decision — not only after it.
        let mut bank = ReadBank::new();
        let mut expected_keys = 0usize;
        let mut push = |read: &[u8]| {
            expected_keys += read.len() - 23 + 1;
            bank.merged_reads.push_seq(read);
        };
        for i in 0..8_000u64 {
            push(&gen_dna(150, splitmix64(0x2100_0000 + i)));
        }
        for base in [b'A', b'C', b'G', b'T'] {
            let read = vec![base; 150];
            for _ in 0..8_000 {
                push(&read);
            }
        }

        let mut flushes = 0usize;
        let mut delivered_keys = 0usize;
        let mut max_reserved_bytes = 0usize;
        stream_bank_kmers_chunked(&bank, 23, |chunks| {
            flushes += 1;
            delivered_keys += chunks.iter().map(Vec::len).sum::<usize>();
            let reserved_bytes: usize = chunks
                .iter()
                .map(|v| v.capacity() * std::mem::size_of::<u64>())
                .sum();
            max_reserved_bytes = max_reserved_bytes.max(reserved_bytes);
            assert!(
                reserved_bytes <= CHUNK_BUFFER_BUDGET_BYTES,
                "flush {flushes}: streaming buffers reserved {reserved_bytes} bytes, \
                 cap {CHUNK_BUFFER_BUDGET_BYTES}"
            );
            Ok(())
        })
        .expect("streaming never bypasses on its own");
        eprintln!(
            "streaming buffers: {flushes} flushes, {delivered_keys} keys, \
             max reserved {max_reserved_bytes} bytes (cap {CHUNK_BUFFER_BUDGET_BYTES})"
        );

        // Early flushes must neither drop nor duplicate keys, and every full chunk flushes.
        assert_eq!(delivered_keys, expected_keys);
        assert!(flushes >= 6, "got {flushes} flushes");
        // Doubling transient accounting (total_reserved_bytes + cap * 2 * 8 <= 16 MiB)
        // flushes before a concentrated shard can double past 502_048 keys (~11.9 MiB).
        assert!(
            max_reserved_bytes <= 12 * 1024 * 1024,
            "max_reserved_bytes={max_reserved_bytes} exceeded expected pre-doubling cap"
        );
    }

    fn gen_dna(len: usize, seed: u64) -> Vec<u8> {
        let alphabet = [b'A', b'C', b'G', b'T'];
        (0..len)
            .map(|i| alphabet[(splitmix64(seed.wrapping_add(i as u64)) % 4) as usize])
            .collect()
    }

    fn alt_base(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    fn insert_seq_kmers(table: &mut ShardedKmerTable, seq: &[u8], k: usize, count: u16) {
        for w in seq.windows(k) {
            let rk = RollingKmer::<u64>::from_ascii(w);
            let (canon, _) = rk.canonical();
            table.insert_for_test(canon, count);
        }
    }

    fn make_high_cov_estimate(genome_size: u64, total_bases: u64) -> GenomeEstimate {
        GenomeEstimate {
            genome_size,
            exact_read_pairs: (total_bases / 300) as usize,
            total_bases,
            median_read_len: 150,
            max_read_len: 150,
            estimated_cov: total_bases as f64 / genome_size as f64,
            subsample_factor: 1.0,
            kmers: vec![31, 51, 71, 91, 111],
            confidence: EstimatorConfidence::High,
            u_ge_1: genome_size,
            u_ge_2: genome_size,
            sample_kmer_depth: total_bases as f64 / genome_size as f64,
            raw_genome_size: genome_size,
            guard_triggered: false,
        }
    }

    #[test]
    fn test_known_truth_1_error_free_reads_zero_edits() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(300, 0x1001);
        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth, k, 50);

        let read = &truth[50..200];
        let (corrected, stats) = correct_read_seq(read, &table, k, t_solid);
        assert_eq!(corrected, read);
        assert_eq!(stats.bases_modified, 0);
        assert_eq!(stats.abstained_ambiguous, 0);
        assert_eq!(stats.abstained_allele_guard, 0);
    }

    #[test]
    fn test_known_truth_2_isolated_substitution_error() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(300, 0x1002);
        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth, k, 50);

        let mut read = truth[50..200].to_vec();
        // Introduce 1 substitution error at interior position 35 (left of anchor) and 1 at 115 (right of anchor).
        read[35] = alt_base(read[35]);
        let (corrected_left, stats_left) = correct_read_seq(&read, &table, k, t_solid);
        assert_eq!(corrected_left, &truth[50..200]);
        assert_eq!(stats_left.bases_modified, 1);

        let mut read_r = truth[50..200].to_vec();
        read_r[115] = alt_base(read_r[115]);
        let (corrected_right, stats_right) = correct_read_seq(&read_r, &table, k, t_solid);
        assert_eq!(corrected_right, &truth[50..200]);
        assert_eq!(stats_right.bases_modified, 1);
    }

    #[test]
    fn test_known_truth_3_multiple_nearby_substitution_errors() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(300, 0x1003);
        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth, k, 60);

        let mut read = truth[50..200].to_vec();
        // Two nearby errors 6 bp apart on left side, both within k=23 of each other.
        read[30] = alt_base(read[30]);
        read[36] = alt_base(read[36]);
        let (corrected, stats) = correct_read_seq(&read, &table, k, t_solid);
        assert_eq!(corrected, &truth[50..200]);
        assert_eq!(stats.bases_modified, 2);
    }

    #[test]
    fn test_known_truth_4_read_end_errors() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(300, 0x1004);
        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth, k, 60);

        let mut read = truth[50..200].to_vec();
        read[0] = alt_base(read[0]);
        let last = read.len() - 1;
        read[last] = alt_base(read[last]);

        let (corrected, stats) = correct_read_seq(&read, &table, k, t_solid);
        assert_eq!(corrected, &truth[50..200]);
        assert_eq!(stats.bases_modified, 2);
    }

    #[test]
    fn test_known_truth_5_conflicting_ambiguous_candidates_abstain() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(150, 0x1005);

        // Two distinct valid haplotypes differing only at position 15 (within k-1 of 5' end,
        // and also corroborated by >= 2 k-mers since pos 15 is covered by 16 k-mers).
        let mut hap_a = truth.clone();
        let mut hap_b = truth.clone();
        hap_a[15] = b'A';
        hap_b[15] = b'C';

        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &hap_a, k, 50);
        insert_seq_kmers(&mut table, &hap_b, k, 50);

        // Read has 'G' (error) at position 15 -> both 'A' and 'C' are corroborated!
        let mut read = truth.clone();
        read[15] = b'G';
        let (corrected, stats) = correct_read_seq(&read, &table, k, t_solid);
        assert_eq!(corrected, read, "ambiguous candidate must abstain");
        assert_eq!(stats.bases_modified, 0);
        assert_eq!(stats.abstained_ambiguous, 1);
    }

    #[test]
    fn test_known_truth_6_reverse_complement_canonical_equivalence() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(200, 0x1006);
        let mut table = ShardedKmerTable::new();
        // Insert forward strand k-mers only; canonicalization must match RC reads.
        insert_seq_kmers(&mut table, &truth, k, 40);

        let rc_truth = reverse_complement_ascii(&truth[20..170]);
        let mut rc_read = rc_truth.clone();
        rc_read[25] = alt_base(rc_read[25]);

        let (corrected, stats) = correct_read_seq(&rc_read, &table, k, t_solid);
        assert_eq!(corrected, rc_truth);
        assert_eq!(stats.bases_modified, 1);
    }

    #[test]
    fn test_known_truth_7_authentic_paralog_5x_vs_100x_abstains() {
        let k = 23;
        let t_solid = 10;
        let homolog_100x = gen_dna(150, 0x1007);
        let mut paralog_5x = homolog_100x.clone();
        paralog_5x[30] = alt_base(paralog_5x[30]);

        let mut table = ShardedKmerTable::new();
        // Insert paralog first so shared flanking k-mers retain 100x homolog depth,
        // while paralog-specific k-mers spanning pos 30 have 5x support (< t_solid = 10, >= 3).
        insert_seq_kmers(&mut table, &paralog_5x, k, 5);
        insert_seq_kmers(&mut table, &homolog_100x, k, 100);

        let (corrected, stats) = correct_read_seq(&paralog_5x, &table, k, t_solid);
        assert_eq!(
            corrected, paralog_5x,
            "authentic 5x paralog must not be overwritten by 100x homolog"
        );
        assert_eq!(stats.bases_modified, 0);
        assert_eq!(stats.abstained_allele_guard, 1);
    }

    #[test]
    fn test_paralog_5x_vs_105x() {
        // The 100x case above sits exactly on the `20 * c_orig_min == c_best` boundary and
        // cannot tell an unconditional `c_orig_min >= 5` guard from a depth-scaled one. Here
        // `5 * 20 = 100 < c_best` for every homolog depth — 105x, 101x (just past the
        // boundary), 1,000x and saturated `u16::MAX` — so only the unconditional clause
        // protects the allele.
        let k = 23;
        let t_solid = 10;
        let homolog = gen_dna(150, 0x1007);
        let mut paralog_5x = homolog.clone();
        paralog_5x[30] = alt_base(paralog_5x[30]);

        for homolog_count in [105u16, 101, 1_000, u16::MAX] {
            let mut table = ShardedKmerTable::new();
            // Shared flanking k-mers take the homolog depth; paralog-specific k-mers stay at 5x.
            insert_seq_kmers(&mut table, &paralog_5x, k, 5);
            insert_seq_kmers(&mut table, &homolog, k, homolog_count);

            let (corrected, stats) = correct_read_seq(&paralog_5x, &table, k, t_solid);
            assert_eq!(
                corrected, paralog_5x,
                "authentic 5x paralog must not be overwritten by the {homolog_count}x homolog"
            );
            assert_eq!(stats.bases_modified, 0, "homolog depth {homolog_count}");
            assert_eq!(
                stats.abstained_allele_guard, 1,
                "homolog depth {homolog_count}"
            );
        }
    }

    #[test]
    fn test_known_truth_8_low_copy_replicon_5x_plasmid_retained() {
        let k = 23;
        let t_solid = 5;
        let chrom_100x = gen_dna(200, 0x1008_A);
        let plasmid_5x = gen_dna(150, 0x1008_B);

        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &chrom_100x, k, 100);
        insert_seq_kmers(&mut table, &plasmid_5x, k, 5);

        // Error-free 5x plasmid read must be 100% retained (0 edits).
        let (corrected, stats) = correct_read_seq(&plasmid_5x, &table, k, t_solid);
        assert_eq!(corrected, plasmid_5x);
        assert_eq!(stats.bases_modified, 0);

        // Even an isolated error on the 5x plasmid can be corrected if corroborated at >= t_solid = 5.
        let mut plasmid_err = plasmid_5x.clone();
        plasmid_err[15] = alt_base(plasmid_err[15]);
        let (corrected_err, stats_err) = correct_read_seq(&plasmid_err, &table, k, t_solid);
        assert_eq!(corrected_err, plasmid_5x);
        assert_eq!(stats_err.bases_modified, 1);
    }

    #[test]
    fn test_known_truth_9_mixed_local_coverage() {
        let k = 23;
        let t_solid = 6;
        let seq = gen_dna(150, 0x1009);
        let mut table = ShardedKmerTable::new();
        // Left half at 15x, right half at 120x.
        insert_seq_kmers(&mut table, &seq[..90], k, 15);
        insert_seq_kmers(&mut table, &seq[60..], k, 120);

        // Error in 15x region and error in 120x region (far enough apart to leave anchor).
        let mut read = seq.clone();
        read[10] = alt_base(read[10]);
        read[135] = alt_base(read[135]);
        let (corrected, stats) = correct_read_seq(&read, &table, k, t_solid);
        assert_eq!(corrected, seq);
        assert_eq!(stats.bases_modified, 2);
    }

    #[test]
    fn test_known_truth_10_all_or_nothing_edit_budget_reverts() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(150, 0x100A);
        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth, k, 60);

        // max_edits for 150 bp is max(5, 150/15) = 10.
        // Place 11 well-separated errors outside a central anchor [65..95]:
        // 5, 17, 29, 41, 53, 60 (left) and 100, 110, 120, 130, 140 (right).
        let mut read = truth.clone();
        for &pos in &[5usize, 17, 29, 41, 53, 60, 100, 110, 120, 130, 140] {
            read[pos] = alt_base(read[pos]);
        }

        let (corrected, stats) = correct_read_seq(&read, &table, k, t_solid);
        assert_eq!(stats.bases_modified, 10, "must stop at max_edits=10");
        assert_eq!(stats.abstained_edit_budget, 1);
        assert_ne!(corrected, read, "verified edits up to cap must be kept");
    }

    #[test]
    fn test_unanchored_read_rescue() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(100, 0x100F);
        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth, k, 60);

        // Errors spaced < 23 bp apart across the whole 100 bp read (0 trusted 23-mers initially!):
        // positions 18, 38, 58, 78 -> max gap is 20 bp < 23!
        let mut read = truth.clone();
        for &pos in &[18usize, 38, 58, 78] {
            read[pos] = alt_base(read[pos]);
        }

        let (corrected, stats) = correct_read_seq(&read, &table, k, t_solid);
        assert_eq!(corrected, truth);
        assert_eq!(stats.bases_modified, 4);
    }

    #[test]
    fn test_multi_anchor_two_error_gap_recovery() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(150, 0x100E);
        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth, k, 60);

        // Two adjacent errors at [40, 41] split the read into a secondary anchor [11..39]
        // and a primary anchor [42..149]. An isolated error at [10] on the far side of the
        // secondary anchor must still be corrected without being blocked by the [40, 41] gap!
        let mut read = truth.clone();
        read[10] = alt_base(read[10]);
        read[40] = alt_base(read[40]);
        read[41] = alt_base(read[41]);
        let (corrected, stats) = correct_read_seq(&read, &table, k, t_solid);
        assert_eq!(corrected, truth);
        assert_eq!(stats.bases_modified, 3);
    }

    #[test]
    fn test_correct_read_seq_skips_reads_longer_than_2048() {
        let k = 23;
        let t_solid = 5;
        let truth_long = gen_dna(2049, 0x1010);
        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth_long, k, 50);

        let mut read_2049 = truth_long.clone();
        read_2049[100] = alt_base(read_2049[100]);
        let (corrected_2049, stats_2049) = correct_read_seq(&read_2049, &table, k, t_solid);
        assert_eq!(corrected_2049, read_2049);
        assert_eq!(stats_2049, ReadEditStats::default());

        let mut read_2048 = truth_long[..2048].to_vec();
        read_2048[100] = alt_base(read_2048[100]);
        let (corrected_2048, stats_2048) = correct_read_seq(&read_2048, &table, k, t_solid);
        assert_eq!(corrected_2048, &truth_long[..2048]);
        assert_eq!(stats_2048.bases_modified, 1);
    }

    #[test]
    fn test_secondary_anchor_corrects_adjacent_read_ends_after_pass1_gap() {
        let k = 23;
        let t_solid = 5;

        // Left secondary anchor + ambiguous Pass 1 barrier at 69 + error at read start 0.
        let truth_l = gen_dna(150, 0x1011);
        let mut hap_l_alt = truth_l.clone();
        hap_l_alt[69] = alt_base(truth_l[69]);
        let mut table_l = ShardedKmerTable::new();
        insert_seq_kmers(&mut table_l, &truth_l, k, 60);
        insert_seq_kmers(&mut table_l, &hap_l_alt, k, 60);

        let mut read_l = truth_l.clone();
        read_l[69] = alt_base(alt_base(truth_l[69]));
        read_l[0] = alt_base(read_l[0]);
        let (corr_l, stats_l) = correct_read_seq(&read_l, &table_l, k, t_solid);
        assert_eq!(
            corr_l[0], truth_l[0],
            "5' read end adjacent to secondary anchor must be corrected"
        );
        assert_eq!(stats_l.bases_modified, 1);
        assert_eq!(stats_l.abstained_ambiguous, 1);

        // Right secondary anchor + ambiguous Pass 1 barrier at 80 + error at read end 149.
        let truth_r = gen_dna(150, 0x1012);
        let mut hap_r_alt = truth_r.clone();
        hap_r_alt[80] = alt_base(truth_r[80]);
        let mut table_r = ShardedKmerTable::new();
        insert_seq_kmers(&mut table_r, &truth_r, k, 60);
        insert_seq_kmers(&mut table_r, &hap_r_alt, k, 60);

        let mut read_r = truth_r.clone();
        read_r[80] = alt_base(alt_base(truth_r[80]));
        read_r[149] = alt_base(read_r[149]);
        let (corr_r, stats_r) = correct_read_seq(&read_r, &table_r, k, t_solid);
        assert_eq!(
            corr_r[149], truth_r[149],
            "3' read end adjacent to secondary anchor must be corrected"
        );
        assert_eq!(stats_r.bases_modified, 1);
        assert_eq!(stats_r.abstained_ambiguous, 1);
    }

    #[test]
    fn test_third_anchor_corrects_adjacent_terminal_base() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(200, 0x1013);

        // Two independent ambiguous haplotype barriers split the read into 3 anchors:
        // Anchor 1: k-mers [0..=67] (len 68, primary)
        // Barrier 1: pos 90
        // Anchor 2: k-mers [91..=117] (len 27, 1st secondary visited in Pass 2)
        // Barrier 2: pos 140
        // Anchor 3: k-mers [141..=176] (len 36, 3rd anchor, adjacent to terminal base 199)
        let mut hap_alt_1 = truth.clone();
        hap_alt_1[90] = alt_base(truth[90]);
        let mut hap_alt_2 = truth.clone();
        hap_alt_2[140] = alt_base(truth[140]);

        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth, k, 60);
        insert_seq_kmers(&mut table, &hap_alt_1, k, 60);
        insert_seq_kmers(&mut table, &hap_alt_2, k, 60);

        let mut read = truth.clone();
        read[90] = alt_base(alt_base(truth[90]));
        read[140] = alt_base(alt_base(truth[140]));
        read[199] = alt_base(read[199]);

        let (corr, stats) = correct_read_seq(&read, &table, k, t_solid);
        assert_eq!(
            corr[199], truth[199],
            "3' terminal base adjacent to 3rd anchor must remain eligible after 2nd anchor's non-adjacent scan"
        );
        assert_eq!(stats.bases_modified, 1);
    }

    #[test]
    fn test_streaming_and_pass3_skip_reads_longer_than_2048_pre_decode() {
        let k = 23;
        let t_solid = 5;
        let truth_short = gen_dna(150, 0x1014);
        let truth_long = gen_dna(2049, 0x1015);

        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth_short, k, 50);

        let mut bank = ReadBank::new();
        let mut err_short = truth_short.clone();
        err_short[75] = alt_base(err_short[75]);
        let mut err_long = truth_long.clone();
        err_long[100] = alt_base(err_long[100]);
        bank.merged_reads.push_seq(&err_short);
        bank.merged_reads.push_seq(&err_long);

        let mut streamed_keys = 0usize;
        stream_bank_kmers_chunked(&bank, k, |chunks| {
            streamed_keys += chunks.iter().map(Vec::len).sum::<usize>();
            Ok(())
        })
        .expect("streaming should succeed");
        assert_eq!(
            streamed_keys,
            truth_short.len() - k + 1,
            "reads > 2048 bp must be skipped before k-mer extraction"
        );

        let mut stats = CorrectionStats::default();
        apply_pass3_correction(
            &mut bank,
            &table,
            k,
            t_solid,
            DEFAULT_MAX_INCREMENTAL_BYTES,
            &mut stats,
        )
        .expect("Pass 3 should skip > 2048 bp reads while correcting <= 2048 bp reads");
        assert_eq!(stats.reads_modified, 1);
        assert_eq!(stats.bases_modified, 1);
        assert_eq!(bank.merged_reads.extract_ascii(0), truth_short);
        assert_eq!(bank.merged_reads.extract_ascii(1), err_long);
    }

    #[test]
    fn test_known_truth_11_and_12_determinism_t4_vs_t8_and_pe_correspondence() {
        let genome = gen_dna(2_000, 0x100B);
        let mut bank = ReadBank::new();

        // Populate merged_reads and paired-end pe_forward/pe_reverse (150 bp each) at ~50x.
        for rep in 0..20usize {
            for offset in (0..=(genome.len() - 150)).step_by(30) {
                let mut r_merged = genome[offset..offset + 150].to_vec();
                if rep == 0 && offset == 60 {
                    r_merged[20] = alt_base(r_merged[20]);
                }
                bank.merged_reads.push_seq(&r_merged);

                let mut r1 = genome[offset..offset + 150].to_vec();
                let rc_offset = (offset + 150).min(genome.len() - 150);
                let mut r2 = reverse_complement_ascii(&genome[rc_offset..rc_offset + 150]);
                if rep == 1 && offset == 90 {
                    r1[10] = alt_base(r1[10]);
                    r2[140] = alt_base(r2[140]);
                }
                bank.pe_forward.push_seq(&r1);
                bank.pe_reverse.push_seq(&r2);
            }
        }

        let estimate = make_high_cov_estimate(genome.len() as u64, bank.total_bases() as u64);
        let config = CorrectionConfig {
            mode: CorrectionMode::Auto,
            k_corr: 23,
            max_incremental_bytes: DEFAULT_MAX_INCREMENTAL_BYTES,
            min_cov_gate: 40.0,
            min_trusted_count: None,
            ..CorrectionConfig::default()
        };

        let mut bank_t4 = bank.clone();
        let pool4 = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        let stats_t4 = pool4.install(|| {
            correct_read_bank_with_spectrum_floor(&mut bank_t4, &estimate, &config, 500)
        });

        let mut bank_t8 = bank.clone();
        let pool8 = rayon::ThreadPoolBuilder::new()
            .num_threads(8)
            .build()
            .unwrap();
        let stats_t8 = pool8.install(|| {
            correct_read_bank_with_spectrum_floor(&mut bank_t8, &estimate, &config, 500)
        });

        assert_eq!(stats_t4.bypass_reason, None);
        assert_eq!(stats_t4, stats_t8, "-t 4 and -t 8 stats must be identical");
        assert_eq!(
            bank_t4, bank_t8,
            "-t 4 and -t 8 ReadBanks must be bit-identical"
        );
        assert_eq!(stats_t4.reads_modified, 3);
        assert_eq!(stats_t4.bases_modified, 3);

        // Scenario 12: pe_forward / pe_reverse 1:1 correspondence & exact length preservation.
        assert_eq!(bank_t4.merged_reads.len(), bank.merged_reads.len());
        assert_eq!(bank_t4.pe_forward.len(), bank.pe_forward.len());
        assert_eq!(bank_t4.pe_reverse.len(), bank.pe_reverse.len());
        assert_eq!(bank_t4.pe_forward.len(), bank_t4.pe_reverse.len());
        for id in 0..bank_t4.pe_forward.len() as u32 {
            assert_eq!(bank_t4.pe_forward.get_len(id), bank.pe_forward.get_len(id));
            assert_eq!(bank_t4.pe_reverse.get_len(id), bank.pe_reverse.get_len(id));
        }
    }

    #[test]
    fn test_known_truth_13_resource_budget_bypass_leaves_readbank_unmodified() {
        let genome = gen_dna(2_000, 0x100D);
        let mut bank = ReadBank::new();
        for _ in 0..20 {
            for offset in (0..=(genome.len() - 150)).step_by(50) {
                let mut r = genome[offset..offset + 150].to_vec();
                r[15] = alt_base(r[15]);
                bank.merged_reads.push_seq(&r);
            }
        }
        let bank_before = bank.clone();
        let estimate = make_high_cov_estimate(genome.len() as u64, bank.total_bases() as u64);
        let config = CorrectionConfig {
            mode: CorrectionMode::Auto,
            k_corr: 23,
            max_incremental_bytes: 1024 * 1024, // 1 MiB -> must trigger ResourceBudget bypass
            min_cov_gate: 40.0,
            min_trusted_count: None,
            ..CorrectionConfig::default()
        };

        let stats = correct_read_bank(&mut bank, &estimate, &config);
        assert_eq!(stats.bypass_reason, Some(BypassReason::ResourceBudget));
        assert_eq!(stats.reads_modified, 0);
        assert_eq!(stats.bases_modified, 0);
        assert_eq!(
            bank, bank_before,
            "bypass must leave ReadBank 100% unmodified"
        );
    }

    #[test]
    fn test_pass3_chunk_bounded_by_reads_and_bases() {
        // Read-count bound: short reads fill a chunk up to PASS3_CHUNK_MAX_READS reads.
        let short = vec![150u32; 2 * PASS3_CHUNK_MAX_READS];
        assert_eq!(pass3_chunk_end(&short, 0), PASS3_CHUNK_MAX_READS);
        assert_eq!(pass3_chunk_end(&short, PASS3_CHUNK_MAX_READS), short.len());

        // Byte bound: 4,096 x 1,100 bp = 4.30 MiB of sequence, more than one chunk may hold.
        // 4,194,304 / 1,100 = 3,813 whole reads (4,194,300 bp).
        let long = vec![1_100u32; PASS3_CHUNK_MAX_READS];
        assert_eq!(pass3_chunk_end(&long, 0), 3_813);
        assert_eq!(pass3_chunk_end(&long, 3_813), PASS3_CHUNK_MAX_READS);

        // Mixed lengths: every chunk honours both bounds, and the chunks tile the arena.
        let mixed: Vec<u32> = (0..20_000)
            .map(|i| if i % 3 == 0 { 2_047 } else { 31 })
            .collect();
        let mut start = 0usize;
        while start < mixed.len() {
            let end = pass3_chunk_end(&mixed, start);
            let bases: usize = mixed[start..end].iter().map(|&l| l as usize).sum();
            assert!(end > start && end - start <= PASS3_CHUNK_MAX_READS);
            assert!(
                bases <= PASS3_CHUNK_BUFFER_BYTES,
                "chunk {start}..{end} = {bases} bp"
            );
            start = end;
        }

        // A read of exactly the byte budget is a valid one-read chunk on its own.
        let exact = vec![PASS3_CHUNK_BUFFER_BYTES as u32, 150, 150];
        assert_eq!(pass3_chunk_end(&exact, 0), 1);
        assert_eq!(pass3_chunk_end(&exact, 1), 3);
    }

    #[test]
    fn test_pass3_long_reads_split_by_byte_bound_are_corrected() {
        // 4,096 x 1,100 bp reads (4.30 MiB) are split into 3,813 + 283 reads by the byte
        // bound. Every read carries one isolated error, so a skipped, repeated or truncated
        // chunk shows up as a read that is not restored to the truth.
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(1_100, 0x1022);
        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth, k, 50);

        let mut bank = ReadBank::new();
        for i in 0..PASS3_CHUNK_MAX_READS {
            let mut read = truth.clone();
            read[5 + (i % 20)] = alt_base(read[5 + (i % 20)]);
            bank.merged_reads.push_seq(&read);
        }

        let mut stats = CorrectionStats::default();
        apply_pass3_correction(
            &mut bank,
            &table,
            k,
            t_solid,
            DEFAULT_MAX_INCREMENTAL_BYTES,
            &mut stats,
        )
        .expect("reads within the chunk byte budget must be corrected");
        assert_eq!(stats.reads_modified, PASS3_CHUNK_MAX_READS);
        assert_eq!(stats.bases_modified, PASS3_CHUNK_MAX_READS);
        for id in 0..bank.merged_reads.len() as u32 {
            assert_eq!(bank.merged_reads.extract_ascii(id), truth, "read {id}");
        }
    }

    #[test]
    fn test_pass3_oversized_read_bypasses_before_mutating_bank() {
        let k = 23;
        let t_solid = 5;
        let truth = gen_dna(150, 0x1021);
        let mut table = ShardedKmerTable::new();
        insert_seq_kmers(&mut table, &truth, k, 50);

        let mut bank = ReadBank::new();
        // Read 0 carries a correctable isolated error; the pe_forward read is one base longer
        // than a whole Pass 3 chunk and sits in an arena processed after read 0's.
        let mut err_read = truth.clone();
        err_read[75] = alt_base(err_read[75]);
        bank.merged_reads.push_seq(&err_read);
        bank.pe_forward
            .push_seq(&vec![b'A'; PASS3_CHUNK_BUFFER_BYTES + 1]);
        let bank_before = bank.clone();

        let mut stats = CorrectionStats::default();
        let result = apply_pass3_correction(
            &mut bank,
            &table,
            k,
            t_solid,
            DEFAULT_MAX_INCREMENTAL_BYTES,
            &mut stats,
        );
        assert_eq!(result, Err(BypassReason::ResourceBudget));
        assert_eq!(
            bank, bank_before,
            "an oversized read must bypass before any arena is written"
        );
        assert_eq!((stats.reads_modified, stats.bases_modified), (0, 0));
    }

    fn build_synthetic_bank_for_gate_tests(
        genome: &[u8],
        read_len: usize,
        target_cov: f64,
    ) -> ReadBank {
        let mut bank = ReadBank::new();
        let target_bases = (genome.len() as f64 * target_cov).round() as usize;
        let mut bases = 0usize;
        let mut idx = 0usize;
        while bases < target_bases {
            let offset = (idx * 17) % (genome.len() - read_len);
            let mut r = genome[offset..offset + read_len].to_vec();
            if idx % 5 == 0 {
                r[10] = alt_base(r[10]);
            }
            bank.merged_reads.push_seq(&r);
            bases += read_len;
            idx += 1;
        }
        bank
    }

    #[test]
    fn test_eligibility_gates_and_bypasses() {
        let genome = gen_dna(2_000, 0x2001);
        let cfg = CorrectionConfig {
            min_trusted_kmers_gate: 500,
            ..CorrectionConfig::default()
        };

        // 1. Off mode -> OffMode bypass, untouched
        let bank_50x = build_synthetic_bank_for_gate_tests(&genome, 150, 50.0);
        let est_50x = make_high_cov_estimate(genome.len() as u64, bank_50x.total_bases() as u64);
        let (out_off, stats_off) = maybe_correct_read_bank(
            bank_50x.clone(),
            CorrectionMode::Off,
            &est_50x,
            genome.len() as u64,
            &cfg,
        );
        assert_eq!(stats_off.bypass_reason, Some(BypassReason::OffMode));
        assert_eq!(out_off, bank_50x);

        // 2. Auto at 30x -> LowCoverageGate bypass, untouched
        let bank_30x = build_synthetic_bank_for_gate_tests(&genome, 150, 30.0);
        let est_30x = make_high_cov_estimate(genome.len() as u64, bank_30x.total_bases() as u64);
        let (out_30_auto, stats_30_auto) = maybe_correct_read_bank(
            bank_30x.clone(),
            CorrectionMode::Auto,
            &est_30x,
            genome.len() as u64,
            &cfg,
        );
        assert_eq!(
            stats_30_auto.bypass_reason,
            Some(BypassReason::LowCoverageGate)
        );
        assert_eq!(out_30_auto, bank_30x);

        // 3. Auto at 40x -> passes gate and corrects!
        let bank_40x = build_synthetic_bank_for_gate_tests(&genome, 150, 40.0);
        let est_40x = make_high_cov_estimate(genome.len() as u64, bank_40x.total_bases() as u64);
        let (_out_40_auto, stats_40_auto) = maybe_correct_read_bank(
            bank_40x.clone(),
            CorrectionMode::Auto,
            &est_40x,
            genome.len() as u64,
            &cfg,
        );
        assert_eq!(stats_40_auto.bypass_reason, None);
        assert!(stats_40_auto.reads_modified > 0);

        // 4. Auto at 50x -> passes gate and corrects!
        let (_out_50_auto, stats_50_auto) = maybe_correct_read_bank(
            bank_50x.clone(),
            CorrectionMode::Auto,
            &est_50x,
            genome.len() as u64,
            &cfg,
        );
        assert_eq!(stats_50_auto.bypass_reason, None);
        assert!(stats_50_auto.reads_modified > 0);

        // 5. On at 30x (even with LowCoverageWarning) -> bypasses coverage gate and corrects!
        let mut est_30x_warn = est_30x.clone();
        est_30x_warn.confidence = EstimatorConfidence::LowCoverageWarning;
        let (_out_30_on, stats_30_on) = maybe_correct_read_bank(
            bank_30x.clone(),
            CorrectionMode::On,
            &est_30x_warn,
            genome.len() as u64,
            &cfg,
        );
        assert_eq!(stats_30_on.bypass_reason, None);
        assert!(stats_30_on.reads_modified > 0);

        // 6. Unreliable confidence -> UnreliableConfidence bypass even in On mode
        let mut est_unrel = est_50x.clone();
        est_unrel.confidence = EstimatorConfidence::Unreliable;
        let (out_unrel, stats_unrel) = maybe_correct_read_bank(
            bank_50x.clone(),
            CorrectionMode::On,
            &est_unrel,
            genome.len() as u64,
            &cfg,
        );
        assert_eq!(
            stats_unrel.bypass_reason,
            Some(BypassReason::UnreliableConfidence)
        );
        assert_eq!(out_unrel, bank_50x);

        // 7. ShortReadLength (< k_corr + 10 = 33) -> ShortReadLength bypass
        let bank_short = build_synthetic_bank_for_gate_tests(&genome, 30, 50.0);
        let (out_short, stats_short) = maybe_correct_read_bank(
            bank_short.clone(),
            CorrectionMode::Auto,
            &est_50x,
            genome.len() as u64,
            &cfg,
        );
        assert_eq!(
            stats_short.bypass_reason,
            Some(BypassReason::ShortReadLength)
        );
        assert_eq!(out_short, bank_short);

        // 8. SpectrumCollapse (production 10_000 floor on 2 kb genome) -> SpectrumCollapse bypass
        let prod_cfg = CorrectionConfig::default();
        let (out_spec, stats_spec) = maybe_correct_read_bank(
            bank_50x.clone(),
            CorrectionMode::Auto,
            &est_50x,
            genome.len() as u64,
            &prod_cfg,
        );
        assert_eq!(
            stats_spec.bypass_reason,
            Some(BypassReason::SpectrumCollapse)
        );
        assert_eq!(out_spec, bank_50x);
    }

    #[test]
    fn test_known_truth_quantitative_metrics() {
        // 50 kb chromosome (~80x) + 10 kb low-copy plasmid (5x) + 5x minority allele on 100x homolog.
        let k = 23usize;
        let read_len = 150usize;
        let chrom = gen_dna(50_000, 0x3001_A);
        let plasmid = gen_dna(10_000, 0x3001_B);

        // Create a 300 bp homolog region inside chrom at [1000..1300] and a 5x minority paralog SNP.
        let mut minority_paralog = chrom[1000..1300].to_vec();
        minority_paralog[100] = alt_base(minority_paralog[100]);

        let mut bank = ReadBank::new();
        let mut ground_truths: Vec<Vec<u8>> = Vec::new();
        let mut injected_reads: Vec<Vec<u8>> = Vec::new();
        let mut plasmid_read_indices: Vec<usize> = Vec::new();
        let mut minority_read_indices: Vec<usize> = Vec::new();

        // 1. Chromosome reads (~80x = 4,000,000 bp -> ~26,667 reads of 150 bp)
        //    Half error-free, half with ~0.5% isolated / nearby / read-end substitution errors.
        let num_chrom_reads = 26_700usize;
        for i in 0..num_chrom_reads {
            let offset = (splitmix64(0x4000_0000 + i as u64) as usize) % (chrom.len() - read_len);
            let truth = chrom[offset..offset + read_len].to_vec();
            let mut obs = truth.clone();

            // Inject ~0.5% errors on odd reads (avg ~1% on odd, ~0.5% overall)
            let roll = splitmix64(0x5000_0000 + i as u64) % 100;
            if roll < 30 {
                // 1 isolated interior or read-end error
                let pos = match i % 5 {
                    0 => 0,
                    1 => read_len - 1,
                    _ => 10 + (splitmix64(0x6000 + i as u64) as usize) % (read_len - 20),
                };
                obs[pos] = alt_base(obs[pos]);
            } else if roll < 40 {
                // 2 nearby errors (6 bp apart)
                let p1 = 15 + (splitmix64(0x7000 + i as u64) as usize) % (read_len - 40);
                obs[p1] = alt_base(obs[p1]);
                obs[p1 + 6] = alt_base(obs[p1 + 6]);
            }

            bank.merged_reads.push_seq(&obs);
            ground_truths.push(truth);
            injected_reads.push(obs);
        }

        // 2. Low-copy 5x plasmid reads (5x * 10,000 / 150 = 333 reads, error-free)
        let num_plasmid_reads = 333usize;
        for i in 0..num_plasmid_reads {
            let offset = (i * 30) % (plasmid.len() - read_len);
            let truth = plasmid[offset..offset + read_len].to_vec();
            let idx = ground_truths.len();
            bank.merged_reads.push_seq(&truth);
            ground_truths.push(truth.clone());
            injected_reads.push(truth);
            plasmid_read_indices.push(idx);
        }

        // 3. 5x minority allele reads on the 100x homolog (5 reads covering pos 100)
        for i in 0..5usize {
            let start = 25 + i * 5;
            let truth = minority_paralog[start..start + read_len].to_vec();
            let idx = ground_truths.len();
            bank.merged_reads.push_seq(&truth);
            ground_truths.push(truth.clone());
            injected_reads.push(truth);
            minority_read_indices.push(idx);
        }

        let effective_g = (chrom.len() + plasmid.len()) as u64;
        let est = make_high_cov_estimate(effective_g, bank.total_bases() as u64);
        let cfg = CorrectionConfig {
            mode: CorrectionMode::Auto,
            k_corr: k,
            ..CorrectionConfig::default()
        };

        let (corrected_bank, stats) =
            maybe_correct_read_bank(bank, CorrectionMode::Auto, &est, effective_g, &cfg);
        assert_eq!(stats.bypass_reason, None);
        assert!(stats.trusted_kmers >= 10_000);

        let total_reads = corrected_bank.merged_reads.len();
        let total_bases = corrected_bank.total_bases();
        let mut true_errors_injected = 0usize;
        let mut true_errors_repaired = 0usize;
        let mut correct_bases_modified = 0usize;
        let mut errors_unresolved = 0usize;
        let mut errors_modified_wrong_base = 0usize;
        let mut total_clean_bases = 0usize;

        for idx in 0..total_reads {
            let truth = &ground_truths[idx];
            let before = &injected_reads[idx];
            let after = corrected_bank.merged_reads.extract_ascii(idx as u32);
            assert_eq!(after.len(), truth.len());

            for j in 0..truth.len() {
                let is_err = before[j] != truth[j];
                if is_err {
                    true_errors_injected += 1;
                    if after[j] == truth[j] {
                        true_errors_repaired += 1;
                    } else if after[j] == before[j] {
                        errors_unresolved += 1;
                    } else {
                        errors_modified_wrong_base += 1;
                    }
                } else {
                    total_clean_bases += 1;
                    if after[j] != truth[j] {
                        correct_bases_modified += 1;
                    }
                }
            }
        }

        let plasmid_retention_ok = plasmid_read_indices.iter().all(|&idx| {
            corrected_bank.merged_reads.extract_ascii(idx as u32) == ground_truths[idx]
        });
        let minority_allele_retention_ok = minority_read_indices.iter().all(|&idx| {
            corrected_bank.merged_reads.extract_ascii(idx as u32) == ground_truths[idx]
        });

        let total_edits_attempted =
            true_errors_repaired + correct_bases_modified + errors_modified_wrong_base;
        let precision = true_errors_repaired as f64 / total_edits_attempted.max(1) as f64;
        let recall = true_errors_repaired as f64 / true_errors_injected.max(1) as f64;
        let net_gain = true_errors_repaired as isize
            - (correct_bases_modified + errors_modified_wrong_base) as isize;
        let frac_reads_modified = stats.reads_modified as f64 / total_reads as f64;
        let corrections_per_read = stats.bases_modified as f64 / total_reads as f64;
        let false_edit_rate = correct_bases_modified as f64 / total_clean_bases.max(1) as f64;

        println!(
            "KNOWN_TRUTH_ROW\ttotal_reads={}\ttotal_bases={}\ttrue_errors_injected={}\ttrue_errors_repaired={}\tcorrect_bases_modified={}\terrors_unresolved={}\terrors_modified_wrong_base={}\tprecision={:.6}\trecall={:.6}\tnet_gain={}\tfrac_reads_modified={:.6}\tcorrections_per_read={:.6}\tplasmid_retention_ok={}\tminority_allele_retention_ok={}",
            total_reads,
            total_bases,
            true_errors_injected,
            true_errors_repaired,
            correct_bases_modified,
            errors_unresolved,
            errors_modified_wrong_base,
            precision,
            recall,
            net_gain,
            frac_reads_modified,
            corrections_per_read,
            plasmid_retention_ok,
            minority_allele_retention_ok
        );

        assert!(precision >= 0.99, "precision {:.6} < 0.99", precision);
        assert!(
            false_edit_rate <= 0.0005,
            "false_edit_rate {:.6} > 0.0005",
            false_edit_rate
        );
        assert!(plasmid_retention_ok, "5x plasmid reads must be retained");
        assert!(
            minority_allele_retention_ok,
            "5x minority allele reads must be retained"
        );
    }
}
