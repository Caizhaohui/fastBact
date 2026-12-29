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

mod hist_calib;
mod prefilter;
mod q_correct;

pub use hist_calib::{estimate_solid_min_from_hist, ThresholdEstimate};
pub(crate) use prefilter::KmerSlot;
pub use prefilter::{CountingBloom, KmerTable};

use prefilter::{for_each_kmer, for_each_kmer_q_aware};
use q_correct::correct_arena;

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

/// Result of Stage 1: correction statistics plus the compact exact table that
/// Stage 2 compresses into a read-only `CompactExtendMap`.
pub struct Stage1Outcome {
    pub table: KmerTable,
    pub stats: Stage1Stats,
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
    let vmhwm_mib = crate::engine_v2::vmhwm_mib();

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
        "[FASTBACT_V2_STAGE1] corrected_bases_pct={:.4} modified_reads_pct={:.4} solid_kmers={} solid_min={} c_peak={} c_valley={} upper={} fallback_reason={} hist_entries={} hist_mass_n={} overflow_count={} overflow_fraction={:.6} bloom_bytes={} bloom_nonzero={} bloom_occupancy={:.6} table_entries={} table_capacity={} table_load={:.6} table_mib={:.2} prefilter_mib={} approx_distinct={} corrected_bases={} modified_reads={} total_bases={} total_reads={} vmhwm_mib={:.1} q_aware={} hq_base_frac={:.4} lowq_corrected_bases={} dual_rejected_kmers={}",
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
    let vmhwm_mib = crate::engine_v2::vmhwm_mib();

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
        "[FASTBACT_V2_STAGE1] corrected_bases_pct={:.4} modified_reads_pct={:.4} solid_kmers={} solid_min={} c_peak={} c_valley={} upper={} fallback_reason={} hist_entries={} hist_mass_n={} overflow_count={} overflow_fraction={:.6} bloom_bytes={} bloom_nonzero={} bloom_occupancy={:.6} table_entries={} table_capacity={} table_load={:.6} table_mib={:.2} prefilter_mib={} approx_distinct={} corrected_bases={} modified_reads={} total_bases={} total_reads={} vmhwm_mib={:.1} q_aware={} hq_base_frac={:.4} lowq_corrected_bases={} dual_rejected_kmers={}",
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
