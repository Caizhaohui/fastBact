//! Genome size estimation, coverage calculation, and dynamic multi-k schedule.
//!
//! Provides exact streaming FASTQ pair/base counting, dual-end pairing integrity checks,
//! and initial k-mer cardinality profiling via HyperLogLog and Count-Min Sketch.

use crate::common::bitseq::ReadBank;
use crate::common::kmer::RollingNtHash;
use crate::common::sketch::{splitmix64, CountMinSketch, HyperLogLog};
use anyhow::{bail, Result};
use std::path::Path;

/// Confidence state of genome size and depth estimation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EstimatorConfidence {
    /// High confidence: ample solid depth (D_k >= 20x) and clean solid k-mer spectrum.
    High,
    /// Low coverage warning: marginal solid depth (5x <= D_k < 20x); higher Poisson truncation variance.
    LowCoverageWarning,
    /// Unreliable: insufficient coverage (D_k < 5x), excessive error rate, or tiny dataset.
    Unreliable,
}

impl std::fmt::Display for EstimatorConfidence {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            EstimatorConfidence::High => write!(f, "HIGH"),
            EstimatorConfidence::LowCoverageWarning => write!(f, "LOW_COVERAGE_WARNING"),
            EstimatorConfidence::Unreliable => write!(f, "UNRELIABLE"),
        }
    }
}

/// Smallest bacterial genome accepted as a trusted size prior.
/// *Mycoplasma genitalium* is about 580 kb; 500 kb leaves a little headroom.
pub const MIN_BACTERIAL_GENOME_BP: u64 = 500_000;
/// Largest bacterial genome accepted as a trusted size prior.
pub const MAX_BACTERIAL_GENOME_BP: u64 = 15_000_000;
/// Implied coverage above this means the raw estimate collapsed (CS-SE01 was ~62,881×).
const ESTIMATOR_GUARD_COVERAGE_CEILING: f64 = 1500.0;

/// Result of the bacterial plausibility clamp and the 1500× coverage guard.
struct EstimatorGuardOutcome {
    raw_genome_size: u64,
    genome_size: u64,
    estimated_cov: f64,
    subsample_factor: f64,
    guard_triggered: bool,
}

/// Statistics from exact streaming FASTQ parsing.
#[derive(Clone, Debug, PartialEq)]
pub struct ExactCountStats {
    /// Exact count of valid read pairs
    pub exact_read_pairs: usize,
    /// Total bases observed in R1
    pub total_bases_r1: u64,
    /// Total bases observed in R2
    pub total_bases_r2: u64,
    /// Exact sum of all sequenced bases (R1 + R2)
    pub total_bases: u64,
    /// Minimum read length observed
    pub min_read_len: usize,
    /// Maximum read length observed
    pub max_read_len: usize,
    /// Mean read length across all reads
    pub mean_read_len: f64,
    /// Median read length
    pub median_read_len: usize,
}

/// Genome estimation summary statistics.
#[derive(Clone, Debug, PartialEq)]
pub struct GenomeEstimate {
    /// Estimated unique genome size in bp (excluding singleton error k-mers)
    pub genome_size: u64,
    /// Exact count of read pairs
    pub exact_read_pairs: usize,
    /// Exact total bases in R1 and R2
    pub total_bases: u64,
    /// Median read length observed in the sample
    pub median_read_len: usize,
    /// Maximum read length observed
    pub max_read_len: usize,
    /// Estimated sequencing depth
    pub estimated_cov: f64,
    /// Default subsampling keep probability in (0.0, 1.0] calculated using the canonical
    /// conservative 1.5x trigger threshold. Note: the fastBact CLI binary computes the
    /// operational subsampling factor dynamically in main.rs based on CLI arguments (such as
    /// `--subsample-threshold-ratio`).
    pub subsample_factor: f64,
    /// Dynamic odd multi-k schedule
    pub kmers: Vec<usize>,
    /// Confidence classification of the estimation
    pub confidence: EstimatorConfidence,
    /// HLL cardinality of all distinct k-mers (c >= 1)
    pub u_ge_1: u64,
    /// HLL cardinality of solid distinct k-mers (c >= 2)
    pub u_ge_2: u64,
    /// Average k-mer depth across solid k-mers in the sample window
    pub sample_kmer_depth: f64,
    /// Poisson genome-size estimate before the bacterial clamp / coverage guard.
    pub raw_genome_size: u64,
    /// `ESTIMATOR_GUARD_TRIGGERED`: `total_bases / raw_genome_size` exceeded 1500×.
    /// Subsampling is refused and `genome_size` is a `total_bases / 100` fallback.
    pub guard_triggered: bool,
}

/// Extracts read identifier prefix for paired-end synchronization checks.
///
/// Strips Casava/Illumina trailing whitespace comments and `/1` or `/2` suffixes.
#[inline]
pub fn extract_read_id_prefix(id: &[u8]) -> &[u8] {
    let non_ws = match id.iter().position(|&b| b.is_ascii_whitespace()) {
        Some(pos) => &id[..pos],
        None => id,
    };
    if non_ws.ends_with(b"/1") || non_ws.ends_with(b"/2") {
        &non_ws[..non_ws.len() - 2]
    } else {
        non_ws
    }
}

/// Explicit mate-orientation marker carried by a FASTQ record identifier.
///
/// M9C-02 (P1-02) Layer 3: distinguishes explicit `/1` / `/2` suffixes and
/// Illumina CASAVA 1.8+ `1:` / `2:` comment markers from unmarked identifiers
/// such as `@read001` or `@SRR.1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MateMarker {
    /// No explicit mate-orientation marker.
    Unmarked,
    /// Explicit R1 marker (`/1` suffix or `1:` CASAVA comment).
    Read1,
    /// Explicit R2 marker (`/2` suffix or `2:` CASAVA comment).
    Read2,
    /// Both marker forms were present but disagree with each other.
    Conflicting,
}

/// Extracts an explicit mate-orientation marker from a FASTQ header ID.
///
/// Recognized forms (M9C-02 Layer 3):
/// - header-token suffix `/1` or `/2` (e.g. `@read001/1`);
/// - first whitespace-delimited comment token starting with CASAVA 1.8+
///   `1:` or `2:` (e.g. `@INST:RUN:FC:LANE:TILE:X:Y 1:N:0:ACT`).
///
/// Bare numeric comments without a colon (e.g. SRA `@SRR.1 1 length=80`) are
/// intentionally not mate-orientation markers and stay [`MateMarker::Unmarked`].
#[inline]
pub fn extract_mate_marker(id: &[u8]) -> MateMarker {
    let (token, comment) = match id.iter().position(|&b| b.is_ascii_whitespace()) {
        Some(pos) => (&id[..pos], &id[pos..]),
        None => (id, &[][..]),
    };

    let slash = if token.ends_with(b"/1") {
        Some(MateMarker::Read1)
    } else if token.ends_with(b"/2") {
        Some(MateMarker::Read2)
    } else {
        None
    };

    let casava = comment
        .split(|&b| b.is_ascii_whitespace())
        .find(|part| !part.is_empty())
        .and_then(|part| {
            if part.len() >= 2 && part[1] == b':' {
                match part[0] {
                    b'1' => Some(MateMarker::Read1),
                    b'2' => Some(MateMarker::Read2),
                    _ => None,
                }
            } else {
                None
            }
        });

    match (slash, casava) {
        (Some(a), Some(b)) if a != b => MateMarker::Conflicting,
        (Some(a), _) => a,
        (_, Some(b)) => b,
        (None, None) => MateMarker::Unmarked,
    }
}

/// Returns an error when R1/R2 carry explicit mate markers that do not
/// satisfy the R1=`1`, R2=`2` contract (M9C-02 Layer 3).
pub fn validate_mate_orientation(id1: &[u8], id2: &[u8]) -> Result<(), String> {
    let m1 = extract_mate_marker(id1);
    let m2 = extract_mate_marker(id2);
    if m1 == MateMarker::Unmarked && m2 == MateMarker::Unmarked {
        return Ok(());
    }
    if m1 == MateMarker::Read1 && m2 == MateMarker::Read2 {
        return Ok(());
    }
    Err(format!(
        "explicit mate markers require R1=1 and R2=2 (got R1={:?}, R2={:?})",
        m1, m2
    ))
}

/// Rejects passing one physical file as both `-1` and `-2` (M9C-02 Layer 1).
///
/// Identity is checked both by canonical path (catches relative paths and
/// symlinks) and, on Unix, by `(dev, ino)` metadata (catches hard links and
/// any remaining path aliases). Non-existent paths are left for the normal
/// open path to report with its established error message.
pub fn ensure_distinct_mate_files<P: AsRef<Path>, Q: AsRef<Path>>(
    r1_path: P,
    r2_path: Q,
) -> Result<()> {
    let r1 = r1_path.as_ref();
    let r2 = r2_path.as_ref();

    if let (Ok(c1), Ok(c2)) = (std::fs::canonicalize(r1), std::fs::canonicalize(r2)) {
        if c1 == c2 {
            bail!(
                "R1 and R2 refer to the same file: {:?} and {:?} both resolve to {:?}",
                r1,
                r2,
                c1
            );
        }
    }

    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(m1), Ok(m2)) = (std::fs::metadata(r1), std::fs::metadata(r2)) {
            if m1.dev() == m2.dev() && m1.ino() == m2.ino() {
                bail!(
                    "R1 and R2 refer to the same file: {:?} and {:?} share device {} inode {}",
                    r1,
                    r2,
                    m1.dev(),
                    m1.ino()
                );
            }
        }
    }

    Ok(())
}

/// Dynamically computes the odd multi-k schedule based on median read length and pairing.
///
/// Ensures all returned k-values are odd integers within [21, 127] and bounded by read length.
pub fn compute_dynamic_kmers(median_len: usize, target_max_k: Option<usize>) -> Vec<usize> {
    let min_k = if median_len < 75 { 21 } else { 31 };

    // For paired-end reads, merged reads reach ~1.6x read length
    let effective_len = (median_len * 16) / 10;
    let auto_max = ((effective_len as f64) * 0.85) as usize;
    let mut max_k = target_max_k.unwrap_or(auto_max).clamp(min_k, 127);

    // Ensure max_k is odd
    if max_k % 2 == 0 {
        max_k -= 1;
    }

    if max_k <= min_k {
        return vec![min_k];
    }

    if median_len >= 100 {
        // High-performance 3-step ladder aligned with hardware registers:
        // k=31 (u64 native), k=63 (u128 native), k=max_k (up to 127 via [u64; 4])
        let mid_k = 63;
        if max_k > mid_k + 10 {
            vec![min_k, mid_k, max_k]
        } else if max_k > min_k {
            vec![min_k, max_k]
        } else {
            vec![min_k]
        }
    } else {
        // Generate up to 3 odd steps for short reads
        let steps = 2;
        let mut step_size = (max_k - min_k) / steps;
        if step_size % 2 == 1 {
            step_size += 1;
        }
        if step_size < 6 {
            step_size = 6;
        }

        let mut kmers = Vec::new();
        let mut k = min_k;
        while k <= max_k {
            kmers.push(k);
            k += step_size;
        }

        if *kmers.last().unwrap() != max_k && max_k > *kmers.last().unwrap() {
            if max_k - kmers.last().unwrap() >= 10 {
                kmers.push(max_k);
            } else {
                *kmers.last_mut().unwrap() = max_k;
            }
        }

        kmers.dedup();
        kmers
    }
}

// ---------------------------------------------------------------------------
// M2.3: post-ingest read-length-aware multi-k scheduling (auto mode only)
// ---------------------------------------------------------------------------

/// Raw median read length from which the Stage-1 ladder is protected
/// unconditionally (`PE150`, `PE200`, `PE231`, `PE250`).
const PROTECTED_RAW_MEDIAN_MIN: usize = 120;
/// Minimum length of a merged read for it to count as an authentic long-read
/// transition.
const MERGED_LONG_READ_MIN_LEN: u32 = 128;
/// Reciprocal of the minimum long-merged fraction for a library to count as
/// well merged (`1 / 20 = 5 %`).
const WELL_MERGED_DENOMINATOR: usize = 20;
/// Minimum unmerged-PE median length that selects the short-read ladder.
const SHORT_READ_PE_P50_MIN: usize = 85;
/// Short-read ladder validated on `SPADES_ECOLI_MC_100X` (`2x100`, Job
/// `3444374`): the initial graph is built at `k=21` and upgraded
/// `31 -> 45 -> 55`.
const SHORT_READ_LADDER: [usize; 4] = [21, 31, 45, 55];

/// Resolves the effective multi-k schedule from the post-ingest read lengths
/// (M2.3, `auto` mode only).
///
/// Stage 1 derives `fallback_kmers` from the *raw* median read length and
/// assumes 1.6x FLASH merging ([`compute_dynamic_kmers`]). On a `2x100`
/// library that assumption fails: trimming shortens the unmerged reads to
/// about 92 bp, only 0.21 % of the pairs merge, and the `k=127` step of
/// `[31, 63, 127]` is skipped. Building at `k=21` and upgrading
/// `31 -> 45 -> 55` instead raised GF by `+1.565 pp` and NGA50 by `+35 %`
/// with 0 misassemblies (Jobs `3437460` vs `3444374`). This helper applies
/// that bounded rule:
///
/// 1. **Protected classes** (`raw_median_len >= 120`): return `fallback_kmers`
///    unconditionally, so the `PE150`/`PE200`/`PE231`/`PE250` schedules are
///    preserved bit-identically regardless of downstream trimming.
/// 2. **Short-read class** (`raw_median_len < 120`), with
///    `total_pairs = bank.merged_reads.len() + bank.pe_forward.len()`:
///    - no pairs at all, or no unmerged pairs: return `fallback_kmers`;
///    - at least 5 % of the pairs merged into reads of `>= 128 bp`: return
///      `fallback_kmers` (a well-merged library has authentic long-read
///      transitions);
///    - otherwise let `pe_p50` be the median of all `pe_forward` and
///      `pe_reverse` lengths. `pe_p50 >= 85` selects `[21, 31, 45, 55]`;
///      anything lower returns `fallback_kmers`.
///
/// The 5 % test is evaluated in integer form
/// (`merged_long * 20 >= total_pairs`), which is exact. `pe_p50` is the same
/// order statistic as the `median_read_len` of [`count_fastx_exact`].
///
/// The result is never empty while `fallback_kmers` is non-empty. An explicit
/// `-k` schedule is honoured verbatim and must never be routed through this
/// helper.
pub fn compute_effective_kmers_post_ingest(
    bank: &ReadBank,
    raw_median_len: usize,
    fallback_kmers: &[usize],
) -> Vec<usize> {
    // 1. Protected read-length classes: never revised.
    if raw_median_len >= PROTECTED_RAW_MEDIAN_MIN {
        return fallback_kmers.to_vec();
    }

    // 2. Short-read class.
    let total_pairs = bank.merged_reads.len() + bank.pe_forward.len();
    if total_pairs == 0 || bank.pe_forward.is_empty() {
        return fallback_kmers.to_vec();
    }

    let merged_long = bank
        .merged_reads
        .lengths
        .iter()
        .filter(|&&l| l >= MERGED_LONG_READ_MIN_LEN)
        .count();
    if merged_long * WELL_MERGED_DENOMINATOR >= total_pairs {
        return fallback_kmers.to_vec();
    }

    let pe_p50 = pooled_median_len(&bank.pe_forward.lengths, &bank.pe_reverse.lengths);
    if pe_p50 >= SHORT_READ_PE_P50_MIN {
        SHORT_READ_LADDER.to_vec()
    } else {
        fallback_kmers.to_vec()
    }
}

/// Median (p50) of the pooled `forward` and `reverse` read lengths.
///
/// Returns the `n.div_ceil(2)`-th smallest length, the order statistic
/// [`count_fastx_exact`] uses for `median_read_len` (the lower median when
/// `n` is even), so both medians share one definition. Selection is O(n) and
/// uses a single transient `4 * n` byte buffer.
///
/// # Panics
/// Panics when both slices are empty; callers must guarantee at least one read.
fn pooled_median_len(forward: &[u32], reverse: &[u32]) -> usize {
    let n = forward.len() + reverse.len();
    let mut lens = Vec::with_capacity(n);
    lens.extend_from_slice(forward);
    lens.extend_from_slice(reverse);
    let (_, median, _) = lens.select_nth_unstable(n.div_ceil(2) - 1);
    *median as usize
}

/// Performs exact, zero-bias streaming counting of paired-end FASTQ reads.
///
/// Validates pairing synchronization, checks header prefixes, computes base totals,
/// and calculates exact length statistics in O(1) memory.
pub fn count_fastx_exact<P: AsRef<Path>>(r1_path: P, r2_path: P) -> Result<ExactCountStats> {
    // M9C-02 Layer 1: reject the same physical file passed as both -1 and -2.
    ensure_distinct_mate_files(&r1_path, &r2_path)?;

    let mut r1_reader = crate::ingest::trim_merge::open_fastx(&r1_path)?;
    let mut r2_reader = crate::ingest::trim_merge::open_fastx(&r2_path)?;

    let mut pair_count = 0usize;
    let mut total_bases_r1 = 0u64;
    let mut total_bases_r2 = 0u64;
    let mut min_read_len = usize::MAX;
    let mut max_read_len = 0usize;

    // Fixed-size frequency histogram for read lengths [0..4095] (O(1) 32 KB RAM)
    let mut len_hist = [0usize; 4096];
    let mut overflow_lens = Vec::new();

    loop {
        let rec1_opt = r1_reader.next();
        let rec2_opt = r2_reader.next();

        match (rec1_opt, rec2_opt) {
            (Some(Ok(rec1)), Some(Ok(rec2))) => {
                pair_count += 1;
                let id1_p = extract_read_id_prefix(rec1.id());
                let id2_p = extract_read_id_prefix(rec2.id());

                if id1_p != id2_p {
                    anyhow::bail!(
                        "FASTQ paired-end synchronization error at pair #{}: R1 ID '{:?}' does not match R2 ID '{:?}'",
                        pair_count,
                        String::from_utf8_lossy(rec1.id()),
                        String::from_utf8_lossy(rec2.id())
                    );
                }
                if let Err(reason) = validate_mate_orientation(rec1.id(), rec2.id()) {
                    anyhow::bail!(
                        "FASTQ paired-end mate orientation error at pair #{}: R1 ID '{:?}' / R2 ID '{:?}' rejected: {}",
                        pair_count,
                        String::from_utf8_lossy(rec1.id()),
                        String::from_utf8_lossy(rec2.id()),
                        reason
                    );
                }

                let l1 = rec1.seq().len();
                let l2 = rec2.seq().len();
                total_bases_r1 += l1 as u64;
                total_bases_r2 += l2 as u64;
                min_read_len = min_read_len.min(l1).min(l2);
                max_read_len = max_read_len.max(l1).max(l2);

                if l1 < 4096 {
                    len_hist[l1] += 1;
                } else {
                    overflow_lens.push(l1);
                }
                if l2 < 4096 {
                    len_hist[l2] += 1;
                } else {
                    overflow_lens.push(l2);
                }
            }
            (None, None) => break,
            (Some(Ok(_)), None) => {
                anyhow::bail!(
                    "FASTQ pairing mismatch: R1 has more reads than R2 (R2 ended prematurely after {} pairs)",
                    pair_count
                );
            }
            (None, Some(Ok(_))) => {
                anyhow::bail!(
                    "FASTQ pairing mismatch: R2 has more reads than R1 (R1 ended prematurely after {} pairs)",
                    pair_count
                );
            }
            (Some(Err(e)), _) => anyhow::bail!(
                "Corrupted/truncated FASTQ record in R1 at pair #{}: {}",
                pair_count + 1,
                e
            ),
            (_, Some(Err(e))) => anyhow::bail!(
                "Corrupted/truncated FASTQ record in R2 at pair #{}: {}",
                pair_count + 1,
                e
            ),
        }
    }

    if pair_count == 0 {
        anyhow::bail!("Input FASTQ files contain 0 valid read pairs");
    }

    let total_bases = total_bases_r1 + total_bases_r2;
    let total_reads = pair_count * 2;
    let mean_read_len = total_bases as f64 / total_reads as f64;

    // Compute median length from frequency histogram
    let median_target = total_reads.div_ceil(2);
    let mut cum = 0usize;
    let mut median_read_len = 0usize;

    for (len, &count) in len_hist.iter().enumerate() {
        cum += count;
        if cum >= median_target {
            median_read_len = len;
            break;
        }
    }
    if median_read_len == 0 && !overflow_lens.is_empty() {
        overflow_lens.sort_unstable();
        let idx = (overflow_lens.len() / 2).min(overflow_lens.len() - 1);
        median_read_len = overflow_lens[idx];
    }

    Ok(ExactCountStats {
        exact_read_pairs: pair_count,
        total_bases_r1,
        total_bases_r2,
        total_bases,
        min_read_len,
        max_read_len,
        mean_read_len,
        median_read_len,
    })
}

/// Early-stop predicate for the genome-size sample.
///
/// A repeat-only prefix (rRNA, transposons) can reach λ_s ≥ 15 after a few
/// thousand pairs because those k-mers have a high copy number while `u_solid`
/// is still tiny. CS-SE01 stopped there and froze the estimate at 15,998 bp.
/// Breaking is allowed only after a real slice of the library has been seen
/// and the solid cardinality is too large to be repeats alone. Libraries with
/// fewer than 30,000 pairs are always read up to `sample_target`.
pub(crate) fn should_stop_estimator_sampling(
    total_pairs: usize,
    pair_count: usize,
    m_sample: u64,
    u_solid: u64,
    lambda_s: f64,
) -> bool {
    if total_pairs < 30_000 {
        return false;
    }
    if pair_count < 5_000 || pair_count % 2_000 != 0 {
        return false;
    }
    if lambda_s < 15.0 {
        return false;
    }
    let sampled_enough = pair_count >= 30_000 || m_sample >= 9_000_000;
    sampled_enough && u_solid >= 200_000
}

/// Clamp a raw Poisson genome size into the bacterial window, or refuse it.
///
/// When `total_bases / raw_genome_size > 1500`, the estimate is marked
/// `ESTIMATOR_GUARD_TRIGGERED`. The reported size becomes
/// `(total_bases / 100)` clamped to `[500 kb, 15 Mb]`, and the subsampling
/// factor is forced to 1.0. Clamping the collapsed value and then subsampling
/// against it would keep only a few-fold coverage of the true genome.
fn apply_estimator_guard(
    raw_genome_size: u64,
    total_bases: u64,
    target_cov: f64,
) -> EstimatorGuardOutcome {
    let implied_cov = if raw_genome_size == 0 {
        f64::INFINITY
    } else {
        total_bases as f64 / raw_genome_size as f64
    };

    if implied_cov > ESTIMATOR_GUARD_COVERAGE_CEILING {
        let genome_size =
            (total_bases / 100).clamp(MIN_BACTERIAL_GENOME_BP, MAX_BACTERIAL_GENOME_BP);
        let estimated_cov = total_bases as f64 / genome_size as f64;
        return EstimatorGuardOutcome {
            raw_genome_size,
            genome_size,
            estimated_cov,
            subsample_factor: 1.0,
            guard_triggered: true,
        };
    }

    let genome_size = raw_genome_size.clamp(MIN_BACTERIAL_GENOME_BP, MAX_BACTERIAL_GENOME_BP);
    let estimated_cov = total_bases as f64 / genome_size as f64;
    let subsample_factor = if target_cov > 0.0 && estimated_cov > 1.5 * target_cov {
        (target_cov / estimated_cov).clamp(0.01, 1.0)
    } else {
        1.0
    };
    EstimatorGuardOutcome {
        raw_genome_size,
        genome_size,
        estimated_cov,
        subsample_factor,
        guard_triggered: false,
    }
}

/// `High` is not a legal confidence while the coverage guard has fired.
fn confidence_after_guard(
    guard_triggered: bool,
    provisional: EstimatorConfidence,
) -> EstimatorConfidence {
    if guard_triggered {
        EstimatorConfidence::Unreliable
    } else {
        provisional
    }
}

/// Estimates genome size and coverage by streaming initial read pairs and utilizing exact counting.
pub fn estimate_genome<P: AsRef<Path>>(
    r1_path: P,
    r2_path: P,
    max_pairs: usize,
    target_cov: f64,
) -> Result<GenomeEstimate> {
    // 1. Perform exact, zero-bias streaming counting of all read pairs and bases
    let count_stats = count_fastx_exact(&r1_path, &r2_path)?;

    // 2. Sample initial reads for dual HyperLogLog (total U>=1 and solid U>=2) and Count-Min Sketch
    let mut r1_reader = crate::ingest::trim_merge::open_fastx(&r1_path)?;
    let mut r2_reader = crate::ingest::trim_merge::open_fastx(&r2_path)?;

    let k = 21;
    let mut hll_total = HyperLogLog::new();
    let mut hll_solid = HyperLogLog::new();
    // 1 << 23 width = 8,388,608 slots per row (16 MB RAM total), ensuring minimal collision inflation
    let cms = CountMinSketch::new(1 << 23);

    let sample_target = max_pairs.min(150_000).min(count_stats.exact_read_pairs);
    let mut m_sample: u64 = 0;
    let mut pair_count = 0usize;

    while pair_count < sample_target {
        let rec1_opt = r1_reader.next();
        let rec2_opt = r2_reader.next();

        match (rec1_opt, rec2_opt) {
            (Some(Ok(rec1)), Some(Ok(rec2))) => {
                pair_count += 1;
                let s1 = rec1.seq();
                let s2 = rec2.seq();

                // Process k-mers in R1 using rolling ntHash with splitmix64 mixing
                if s1.len() >= k {
                    m_sample += (s1.len() - k + 1) as u64;
                    let mut rolling = RollingNtHash::new(&s1[..k]);
                    let raw = rolling.canonical();
                    let c = cms.add_and_estimate(raw);
                    let mixed = splitmix64(raw);
                    hll_total.add_hash(mixed);
                    if c >= 2 {
                        hll_solid.add_hash(mixed);
                    }
                    for i in k..s1.len() {
                        let raw = rolling.roll(s1[i - k], s1[i]);
                        let c = cms.add_and_estimate(raw);
                        let mixed = splitmix64(raw);
                        hll_total.add_hash(mixed);
                        if c >= 2 {
                            hll_solid.add_hash(mixed);
                        }
                    }
                }

                // Process k-mers in R2 using rolling ntHash with splitmix64 mixing
                if s2.len() >= k {
                    m_sample += (s2.len() - k + 1) as u64;
                    let mut rolling = RollingNtHash::new(&s2[..k]);
                    let raw = rolling.canonical();
                    let c = cms.add_and_estimate(raw);
                    let mixed = splitmix64(raw);
                    hll_total.add_hash(mixed);
                    if c >= 2 {
                        hll_solid.add_hash(mixed);
                    }
                    for i in k..s2.len() {
                        let raw = rolling.roll(s2[i - k], s2[i]);
                        let c = cms.add_and_estimate(raw);
                        let mixed = splitmix64(raw);
                        hll_total.add_hash(mixed);
                        if c >= 2 {
                            hll_solid.add_hash(mixed);
                        }
                    }
                }

                // Adaptive sampling. λ_s >= 15 used to stop the sample, but a
                // repeat-only prefix reaches that depth while u_solid is still
                // the repeat copy set (CS-SE01 froze at 15,998 bp). Break only
                // when the library is large enough and the solid cardinality
                // cannot be explained by repeats alone.
                if pair_count >= 5_000 && pair_count % 2_000 == 0 {
                    let u1 = hll_total.estimate().round() as u64;
                    let u2 = hll_solid.estimate().round() as u64;
                    let e1 = u1.saturating_sub(u2);
                    let m_tr = m_sample.saturating_sub(e1);
                    let lam = if u2 > 0 { m_tr as f64 / u2 as f64 } else { 0.0 };
                    if should_stop_estimator_sampling(
                        count_stats.exact_read_pairs,
                        pair_count,
                        m_sample,
                        u2,
                        lam,
                    ) {
                        break;
                    }
                }
            }
            _ => break,
        }
    }

    if pair_count == 0 {
        anyhow::bail!("Input FASTQ files contain 0 valid read pairs");
    }

    // 3. Compute distinct cardinality and zero/one-truncated Poisson genome size
    let u_ge_1 = hll_total.estimate().round() as u64;
    let u_ge_2 = hll_solid.estimate().round() as u64;
    let e_1 = u_ge_1.saturating_sub(u_ge_2);
    let m_true = m_sample.saturating_sub(e_1);
    let lambda_s = if u_ge_2 > 0 {
        m_true as f64 / u_ge_2 as f64
    } else {
        0.0
    };

    // Zero/one-truncated Poisson correction:
    // P(X >= 2) = 1 - (1 + lambda_s) * exp(-lambda_s)
    // The biological estimate is kept unfloored. The old 10 kb floor hid
    // sub-10 kb collapses from the coverage guard.
    let p_ge_2 = 1.0 - (1.0 + lambda_s) * (-lambda_s).exp();
    let raw_g = if u_ge_2 == 0 {
        0
    } else if p_ge_2 > 0.05 {
        (u_ge_2 as f64 / p_ge_2).round() as u64
    } else {
        u_ge_2
    };
    let guarded = apply_estimator_guard(raw_g, count_stats.total_bases, target_cov);

    // Coverage and confidence are computed from the guarded size. A collapsed
    // raw estimate must not remain High, or the CLI would subsample against it.
    let estimated_cov = guarded.estimated_cov;
    let d_k =
        estimated_cov * ((count_stats.mean_read_len - k as f64 + 1.0) / count_stats.mean_read_len);
    let solid_ratio = if u_ge_1 > 0 {
        u_ge_2 as f64 / u_ge_1 as f64
    } else {
        0.0
    };

    let provisional = if d_k < 5.0 || solid_ratio < 0.05 || u_ge_2 < 1_000 {
        EstimatorConfidence::Unreliable
    } else if d_k < 20.0 || solid_ratio < 0.15 {
        EstimatorConfidence::LowCoverageWarning
    } else {
        EstimatorConfidence::High
    };
    let confidence = confidence_after_guard(guarded.guard_triggered, provisional);

    let kmers = compute_dynamic_kmers(count_stats.median_read_len, None);

    Ok(GenomeEstimate {
        genome_size: guarded.genome_size,
        exact_read_pairs: count_stats.exact_read_pairs,
        total_bases: count_stats.total_bases,
        median_read_len: count_stats.median_read_len,
        max_read_len: count_stats.max_read_len,
        estimated_cov,
        subsample_factor: guarded.subsample_factor,
        kmers,
        confidence,
        u_ge_1,
        u_ge_2,
        sample_kmer_depth: lambda_s,
        raw_genome_size: guarded.raw_genome_size,
        guard_triggered: guarded.guard_triggered,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    #[test]
    fn test_extract_read_id_prefix() {
        assert_eq!(extract_read_id_prefix(b"@read1/1"), b"@read1");
        assert_eq!(extract_read_id_prefix(b"@read1/2"), b"@read1");
        assert_eq!(
            extract_read_id_prefix(b"@SRR28349173.1 1 length=150"),
            b"@SRR28349173.1"
        );
        assert_eq!(
            extract_read_id_prefix(b"@SRR28349173.1 2 length=150"),
            b"@SRR28349173.1"
        );
        assert_eq!(extract_read_id_prefix(b"@read_only"), b"@read_only");
    }

    #[test]
    fn test_count_fastx_exact_success() -> Result<()> {
        let mut f1 = NamedTempFile::new()?;
        let mut f2 = NamedTempFile::new()?;

        for i in 1..=10 {
            writeln!(f1, "@pair_{}/1\nACGTACGTACGT\n+\nIIIIIIIIIIII", i)?;
            writeln!(f2, "@pair_{}/2\nTGCATGCATGCA\n+\nIIIIIIIIIIII", i)?;
        }
        f1.flush()?;
        f2.flush()?;

        let stats = count_fastx_exact(f1.path(), f2.path())?;
        assert_eq!(stats.exact_read_pairs, 10);
        assert_eq!(stats.total_bases_r1, 120);
        assert_eq!(stats.total_bases_r2, 120);
        assert_eq!(stats.total_bases, 240);
        assert_eq!(stats.min_read_len, 12);
        assert_eq!(stats.max_read_len, 12);
        assert_eq!(stats.median_read_len, 12);
        assert!((stats.mean_read_len - 12.0).abs() < 1e-6);

        Ok(())
    }

    #[test]
    fn test_count_fastx_exact_mismatched_pair_count() -> Result<()> {
        let mut f1 = NamedTempFile::new()?;
        let mut f2 = NamedTempFile::new()?;

        for i in 1..=5 {
            writeln!(f1, "@pair_{}/1\nACGT\n+\nIIII", i)?;
        }
        for i in 1..=4 {
            writeln!(f2, "@pair_{}/2\nACGT\n+\nIIII", i)?;
        }
        f1.flush()?;
        f2.flush()?;

        let res = count_fastx_exact(f1.path(), f2.path());
        assert!(res.is_err());
        let err_msg = res.unwrap_err().to_string();
        assert!(err_msg.contains("R1 has more reads than R2"));

        Ok(())
    }

    #[test]
    fn test_count_fastx_exact_header_desync() -> Result<()> {
        let mut f1 = NamedTempFile::new()?;
        let mut f2 = NamedTempFile::new()?;

        writeln!(f1, "@pair_A/1\nACGT\n+\nIIII")?;
        writeln!(f2, "@pair_B/2\nACGT\n+\nIIII")?;
        f1.flush()?;
        f2.flush()?;

        let res = count_fastx_exact(f1.path(), f2.path());
        assert!(res.is_err());
        let err_msg = res.unwrap_err().to_string();
        assert!(err_msg.contains("synchronization error"));

        Ok(())
    }

    // ------------------------------------------------------------------
    // M1A-04 (FB-AUD-019.3): magic-byte gzip detection in the estimator
    // ------------------------------------------------------------------

    /// Wraps a file in a fast gzip encoder for writing test fixtures.
    fn gz_writer(path: &std::path::Path) -> flate2::write::GzEncoder<std::fs::File> {
        flate2::write::GzEncoder::new(
            std::fs::File::create(path).unwrap(),
            flate2::Compression::fast(),
        )
    }

    /// Writes `n` deterministic read pairs (length `read_len`) sampled from a
    /// fixed random genome into two FASTQ writers.
    fn write_pair_set<W1: Write, W2: Write>(w1: &mut W1, w2: &mut W2, n: usize, read_len: usize) {
        let genome = random_genome(64 * 1024, 0x1F8B_2026u64);
        assert!(genome.len() > read_len);
        for i in 0..n {
            let start = (i * 977 + 13) % (genome.len() - read_len);
            let r1 = genome[start..start + read_len].to_vec();
            let r2 = crate::common::bitseq::reverse_complement_ascii(&r1);
            write_pair(w1, w2, i, &r1, &r2);
        }
    }

    #[test]
    fn test_count_fastx_exact_gzip_content_named_plain_fq() -> Result<()> {
        // (a) gzip streams named `sample.fq`: the extension does NOT say
        // gzip, the `0x1f 0x8b` magic bytes do. The estimator must decode
        // the gzip stream transparently (M1A-04, FB-AUD-019.3).
        let tmp = tempfile::tempdir()?;
        let r1_path = tmp.path().join("sample_R1.fq");
        let r2_path = tmp.path().join("sample_R2.fq");
        {
            let mut gz1 = gz_writer(&r1_path);
            let mut gz2 = gz_writer(&r2_path);
            write_pair_set(&mut gz1, &mut gz2, 25, 150);
            gz1.finish()?;
            gz2.finish()?;
        }

        let stats = count_fastx_exact(&r1_path, &r2_path)?;
        assert_eq!(stats.exact_read_pairs, 25);
        assert_eq!(stats.total_bases_r1, 25 * 150);
        assert_eq!(stats.total_bases_r2, 25 * 150);
        assert_eq!(stats.total_bases, 25 * 300);
        assert_eq!(stats.min_read_len, 150);
        assert_eq!(stats.max_read_len, 150);
        assert_eq!(stats.median_read_len, 150);
        Ok(())
    }

    #[test]
    fn test_count_fastx_exact_plain_content_named_fastq_gz() -> Result<()> {
        // (b) plain FASTQ named `sample.fastq.gz`: the extension lies; the
        // content wins. Must be parsed as plain text, not gunzipped.
        let tmp = tempfile::tempdir()?;
        let r1_path = tmp.path().join("sample_R1.fastq.gz");
        let r2_path = tmp.path().join("sample_R2.fastq.gz");
        {
            let mut f1 = std::io::BufWriter::new(std::fs::File::create(&r1_path)?);
            let mut f2 = std::io::BufWriter::new(std::fs::File::create(&r2_path)?);
            write_pair_set(&mut f1, &mut f2, 25, 150);
            f1.flush()?;
            f2.flush()?;
        }

        let stats = count_fastx_exact(&r1_path, &r2_path)?;
        assert_eq!(stats.exact_read_pairs, 25);
        assert_eq!(stats.total_bases_r1, 25 * 150);
        assert_eq!(stats.total_bases_r2, 25 * 150);
        assert_eq!(stats.total_bases, 25 * 300);
        assert_eq!(stats.min_read_len, 150);
        assert_eq!(stats.max_read_len, 150);
        assert_eq!(stats.median_read_len, 150);
        Ok(())
    }

    #[test]
    fn test_count_fastx_exact_content_not_filename_decides() -> Result<()> {
        // (c) content — not the filename — decides decoding: gzip renamed to
        // `.fq`, plain renamed to `.fastq.gz`, and standard gzip
        // `.fastq.gz` all yield identical `ExactCountStats`.
        let tmp = tempfile::tempdir()?;
        let dir = tmp.path();

        let (mut g1, mut g2) = (
            gz_writer(&dir.join("r1_gz_as_fq.fq")),
            gz_writer(&dir.join("r2_gz_as_fq.fq")),
        );
        write_pair_set(&mut g1, &mut g2, 12, 150);
        g1.finish()?;
        g2.finish()?;

        let (mut s1, mut s2) = (
            gz_writer(&dir.join("r1_standard.fastq.gz")),
            gz_writer(&dir.join("r2_standard.fastq.gz")),
        );
        write_pair_set(&mut s1, &mut s2, 12, 150);
        s1.finish()?;
        s2.finish()?;

        let (mut p1, mut p2) = (
            std::io::BufWriter::new(std::fs::File::create(dir.join("r1_plain_as_gz.fastq.gz"))?),
            std::io::BufWriter::new(std::fs::File::create(dir.join("r2_plain_as_gz.fastq.gz"))?),
        );
        write_pair_set(&mut p1, &mut p2, 12, 150);
        p1.flush()?;
        p2.flush()?;

        let stats_gz_renamed =
            count_fastx_exact(dir.join("r1_gz_as_fq.fq"), dir.join("r2_gz_as_fq.fq"))?;
        let stats_gz_standard = count_fastx_exact(
            dir.join("r1_standard.fastq.gz"),
            dir.join("r2_standard.fastq.gz"),
        )?;
        let stats_plain_renamed = count_fastx_exact(
            dir.join("r1_plain_as_gz.fastq.gz"),
            dir.join("r2_plain_as_gz.fastq.gz"),
        )?;

        assert_eq!(stats_gz_renamed, stats_gz_standard);
        assert_eq!(stats_gz_renamed, stats_plain_renamed);
        Ok(())
    }

    #[test]
    fn test_estimate_genome_reads_gzip_content_named_plain_fq() -> Result<()> {
        // (d) `estimate_genome` opens the inputs twice (exact counting pass
        // + HLL/CMS sampling pass); both readers share the magic-byte
        // sniffer, so a gzip stream named `.fq` is decoded on both passes.
        let tmp = tempfile::tempdir()?;
        let r1_path = tmp.path().join("reads_R1.fq");
        let r2_path = tmp.path().join("reads_R2.fq");
        {
            let mut gz1 = gz_writer(&r1_path);
            let mut gz2 = gz_writer(&r2_path);
            write_pair_set(&mut gz1, &mut gz2, 600, 150);
            gz1.finish()?;
            gz2.finish()?;
        }

        let est = estimate_genome(&r1_path, &r2_path, 250_000, 120.0)?;
        assert_eq!(est.exact_read_pairs, 600);
        assert_eq!(est.total_bases, 600 * 300);
        assert_eq!(est.max_read_len, 150);
        assert!(!est.kmers.is_empty());
        Ok(())
    }

    #[test]
    fn test_compute_dynamic_kmers_standard_150bp() {
        let kmers = compute_dynamic_kmers(150, None);
        assert_eq!(*kmers.first().unwrap(), 31);
        assert_eq!(*kmers.last().unwrap(), 127);
        for &k in &kmers {
            assert_eq!(k % 2, 1, "k-mer {} must be odd", k);
            assert!((31..=127).contains(&k));
        }
    }

    #[test]
    fn test_compute_dynamic_kmers_short_75bp() {
        let kmers = compute_dynamic_kmers(50, None);
        assert_eq!(*kmers.first().unwrap(), 21);
        for &k in &kmers {
            assert_eq!(k % 2, 1);
        }
    }

    #[test]
    fn test_early_stop_requires_depth_sample_and_solid_cardinality() {
        // CS-SE01 shape: λ_s is already huge at 6,000 pairs, but u_solid is
        // only the repeat set. Stopping here froze the estimate at 15,998 bp.
        assert!(!should_stop_estimator_sampling(
            3_000_000, 6_000, 1_500_000, 15_998, 93.0
        ));
        // Same collapse later in the file still must not stop.
        assert!(!should_stop_estimator_sampling(
            3_000_000, 30_000, 9_000_000, 15_998, 93.0
        ));
        // Solid cardinality one below the repeat floor.
        assert!(!should_stop_estimator_sampling(
            200_000, 32_000, 10_000_000, 199_999, 16.0
        ));
        // Depth not yet saturated.
        assert!(!should_stop_estimator_sampling(
            200_000, 32_000, 10_000_000, 4_000_000, 14.9
        ));
        // Off the 2,000-pair cadence.
        assert!(!should_stop_estimator_sampling(
            200_000, 31_000, 10_000_000, 4_000_000, 16.0
        ));
        // Small libraries are read through sample_target. No premature break.
        assert!(!should_stop_estimator_sampling(
            29_999, 20_000, 20_000_000, 5_000_000, 40.0
        ));
        // Healthy large library: enough pairs, enough solid k-mers, λ_s >= 15.
        assert!(should_stop_estimator_sampling(
            200_000, 32_000, 10_000_000, 200_000, 16.0
        ));
        // pair_count can be under 30,000 when the base budget is already met.
        assert!(should_stop_estimator_sampling(
            80_000, 10_000, 9_000_000, 250_000, 20.0
        ));
        assert!(!should_stop_estimator_sampling(
            80_000, 10_000, 8_999_999, 250_000, 20.0
        ));
    }

    #[test]
    fn test_clamp_window_and_guard_refuses_subsample() {
        let healthy = apply_estimator_guard(4_898_381, 4_898_381 * 205, 120.0);
        assert!(!healthy.guard_triggered);
        assert_eq!(healthy.genome_size, 4_898_381);
        assert!(healthy.genome_size >= MIN_BACTERIAL_GENOME_BP);
        assert!(healthy.genome_size <= MAX_BACTERIAL_GENOME_BP);
        let healthy_cov = (4_898_381u64 * 205) as f64 / 4_898_381.0;
        assert!(healthy_cov > 1.5 * 120.0);
        let expected_factor = 120.0 / healthy_cov;
        assert!((healthy.subsample_factor - expected_factor).abs() < 1e-9);

        let low = apply_estimator_guard(100_000, 10_000_000, 120.0);
        assert!(
            !low.guard_triggered,
            "100x on a 100 kb raw estimate is not a collapse"
        );
        assert_eq!(low.genome_size, MIN_BACTERIAL_GENOME_BP);
        assert_eq!(low.subsample_factor, 1.0);

        let high = apply_estimator_guard(20_000_000, 2_000_000_000, 120.0);
        assert!(!high.guard_triggered);
        assert_eq!(high.genome_size, MAX_BACTERIAL_GENOME_BP);

        // CS-SE01: clamping 15,998 bp up to 500 kb and then subsampling would
        // keep ~0.06 of a 1.006 Gbp library. The guard must refuse that.
        let total = 1_006_000_000u64;
        let collapsed = apply_estimator_guard(15_998, total, 120.0);
        assert!(collapsed.guard_triggered);
        assert_eq!(collapsed.raw_genome_size, 15_998);
        assert_eq!(
            collapsed.genome_size,
            (total / 100).clamp(MIN_BACTERIAL_GENOME_BP, MAX_BACTERIAL_GENOME_BP)
        );
        assert_eq!(collapsed.genome_size, 10_060_000);
        assert_eq!(collapsed.subsample_factor, 1.0);
        assert_eq!(
            confidence_after_guard(true, EstimatorConfidence::High),
            EstimatorConfidence::Unreliable
        );
        let naive_g = 15_998u64.clamp(MIN_BACTERIAL_GENOME_BP, MAX_BACTERIAL_GENOME_BP);
        let naive_cov = total as f64 / naive_g as f64;
        let naive_factor = (120.0 / naive_cov).clamp(0.01, 1.0);
        assert!(
            naive_factor < 0.1,
            "clamp-and-subsample counterexample should be destructive, got {naive_factor}"
        );
        assert_ne!(collapsed.subsample_factor, naive_factor);

        let edges = apply_estimator_guard(MIN_BACTERIAL_GENOME_BP, 50_000_000, 120.0);
        assert!(!edges.guard_triggered);
        assert_eq!(edges.genome_size, MIN_BACTERIAL_GENOME_BP);
        let edges_hi = apply_estimator_guard(MAX_BACTERIAL_GENOME_BP, 1_000_000_000, 120.0);
        assert!(!edges_hi.guard_triggered);
        assert_eq!(edges_hi.genome_size, MAX_BACTERIAL_GENOME_BP);
    }

    fn write_pair(f1: &mut impl Write, f2: &mut impl Write, idx: usize, r1: &[u8], r2: &[u8]) {
        writeln!(
            f1,
            "@pair_{idx}/1\n{}\n+\n{}",
            std::str::from_utf8(r1).unwrap(),
            "I".repeat(r1.len())
        )
        .unwrap();
        writeln!(
            f2,
            "@pair_{idx}/2\n{}\n+\n{}",
            std::str::from_utf8(r2).unwrap(),
            "I".repeat(r2.len())
        )
        .unwrap();
    }

    fn random_genome(len: usize, seed: u64) -> Vec<u8> {
        const ALPHA: [u8; 4] = *b"ACGT";
        let mut genome = vec![0u8; len];
        let mut state = seed;
        for base in &mut genome {
            state = splitmix64(state);
            *base = ALPHA[(state & 3) as usize];
        }
        genome
    }

    #[test]
    fn test_normal_estimation_on_simulated_reads() {
        let genome_len = 700_000usize;
        let read_len = 150usize;
        // 8× keeps solid depth above the unreliable cutoff (D_k >= 5) without
        // approaching the 1500× guard.
        let n_pairs = genome_len * 8 / (read_len * 2);
        let genome = random_genome(genome_len, 0x00A1_1CE5u64);
        let mut f1 = NamedTempFile::new().unwrap();
        let mut f2 = NamedTempFile::new().unwrap();
        let mut rng = 0x5151_0001u64;
        for i in 0..n_pairs {
            rng = splitmix64(rng);
            let start = (rng as usize) % (genome_len - read_len);
            let r1 = &genome[start..start + read_len];
            rng = splitmix64(rng);
            let start2 = (rng as usize) % (genome_len - read_len);
            let r2 =
                crate::common::bitseq::reverse_complement_ascii(&genome[start2..start2 + read_len]);
            write_pair(f1.as_file_mut(), f2.as_file_mut(), i, r1, &r2);
        }
        f1.flush().unwrap();
        f2.flush().unwrap();

        let est = estimate_genome(f1.path(), f2.path(), 250_000, 120.0).unwrap();
        assert!(
            !est.guard_triggered,
            "diverse 8x library must not trip the guard"
        );
        assert!(est.genome_size >= MIN_BACTERIAL_GENOME_BP);
        assert!(est.genome_size <= MAX_BACTERIAL_GENOME_BP);
        assert_eq!(
            est.genome_size,
            est.raw_genome_size
                .clamp(MIN_BACTERIAL_GENOME_BP, MAX_BACTERIAL_GENOME_BP)
        );
        let lo = (genome_len as f64 * 0.70) as u64;
        let hi = (genome_len as f64 * 1.35) as u64;
        assert!(
            est.raw_genome_size >= lo && est.raw_genome_size <= hi,
            "raw genome size {} outside [{lo}, {hi}] for a {genome_len} bp simulation",
            est.raw_genome_size
        );
        assert_ne!(est.confidence, EstimatorConfidence::Unreliable);
    }

    #[test]
    fn test_repeat_collapse_triggers_guard_and_refuses_subsample() {
        let mut motif = Vec::new();
        while motif.len() < 150 {
            motif.extend_from_slice(b"ACGT");
        }
        motif.truncate(150);
        let rc = crate::common::bitseq::reverse_complement_ascii(&motif);
        let n_pairs = 4_000usize;
        let mut f1 = NamedTempFile::new().unwrap();
        let mut f2 = NamedTempFile::new().unwrap();
        for i in 0..n_pairs {
            write_pair(f1.as_file_mut(), f2.as_file_mut(), i, &motif, &rc);
        }
        f1.flush().unwrap();
        f2.flush().unwrap();

        // target_cov = 1 makes a clamp-and-subsample implementation return a
        // factor below 1. The guard must still refuse and keep every pair.
        let est = estimate_genome(f1.path(), f2.path(), 250_000, 1.0).unwrap();
        assert!(
            est.guard_triggered,
            "repeat-only sample must trip ESTIMATOR_GUARD_TRIGGERED"
        );
        assert!(est.raw_genome_size < 50_000, "raw={}", est.raw_genome_size);
        assert_eq!(est.subsample_factor, 1.0);
        assert_eq!(est.confidence, EstimatorConfidence::Unreliable);
        assert_ne!(est.confidence, EstimatorConfidence::High);
        assert_eq!(
            est.genome_size,
            (est.total_bases / 100).clamp(MIN_BACTERIAL_GENOME_BP, MAX_BACTERIAL_GENOME_BP)
        );
        assert!(est.genome_size >= MIN_BACTERIAL_GENOME_BP);
        assert!(est.genome_size <= MAX_BACTERIAL_GENOME_BP);
        let implied = est.total_bases as f64 / est.raw_genome_size.max(1) as f64;
        assert!(
            implied > 1500.0,
            "implied coverage {implied} should exceed the guard"
        );
    }

    #[test]
    fn test_repeat_prefix_does_not_freeze_the_estimate() {
        let mut motif = Vec::new();
        while motif.len() < 150 {
            motif.extend_from_slice(b"ACGT");
        }
        motif.truncate(150);
        let rc = crate::common::bitseq::reverse_complement_ascii(&motif);

        let genome_len = 180_000usize;
        let read_len = 150usize;
        let unique_pairs = genome_len * 8 / (read_len * 2);
        let repeat_pairs = 6_000usize;
        assert!(repeat_pairs + unique_pairs < 30_000);

        let genome = random_genome(genome_len, 0xB10_u64);
        let mut f1 = NamedTempFile::new().unwrap();
        let mut f2 = NamedTempFile::new().unwrap();
        for i in 0..repeat_pairs {
            write_pair(f1.as_file_mut(), f2.as_file_mut(), i, &motif, &rc);
        }
        let mut rng = 0xC0FFEE_u64;
        for j in 0..unique_pairs {
            rng = splitmix64(rng);
            let start = (rng as usize) % (genome_len - read_len);
            let r1 = &genome[start..start + read_len];
            rng = splitmix64(rng);
            let start2 = (rng as usize) % (genome_len - read_len);
            let r2 =
                crate::common::bitseq::reverse_complement_ascii(&genome[start2..start2 + read_len]);
            write_pair(
                f1.as_file_mut(),
                f2.as_file_mut(),
                repeat_pairs + j,
                r1,
                &r2,
            );
        }
        f1.flush().unwrap();
        f2.flush().unwrap();

        let est = estimate_genome(f1.path(), f2.path(), 250_000, 120.0).unwrap();
        assert!(
            !est.guard_triggered,
            "reading past the repeat prefix should see the unique sequence, raw={}",
            est.raw_genome_size
        );
        assert!(
            est.raw_genome_size > 100_000,
            "early-stop on the repeat prefix would leave raw near 0, got {}",
            est.raw_genome_size
        );
        assert!(est.genome_size >= MIN_BACTERIAL_GENOME_BP);
        assert!(est.genome_size <= MAX_BACTERIAL_GENOME_BP);
    }

    // ------------------------------------------------------------------
    // M2.3: post-ingest read-length-aware multi-k scheduling
    // ------------------------------------------------------------------

    /// Stage-1 ladder for a raw `2x100` library (`compute_dynamic_kmers(100, None)`).
    const PE100_FALLBACK: [usize; 3] = [31, 63, 127];
    /// The ladder validated in Job `3444374`, pinned literally on purpose.
    const SHORT_LADDER: [usize; 4] = [21, 31, 45, 55];

    fn acgt(len: usize) -> Vec<u8> {
        vec![b'A'; len]
    }

    /// Bank with `merged` merged reads of `merged_len` bp and `pe` unmerged
    /// pairs (`pe_len` bp in both mates). No I/O.
    fn bank_with(merged: usize, merged_len: usize, pe: usize, pe_len: usize) -> ReadBank {
        let mut bank = ReadBank::new();
        for _ in 0..merged {
            bank.merged_reads.push_seq(&acgt(merged_len));
        }
        for _ in 0..pe {
            bank.pe_forward.push_seq(&acgt(pe_len));
            bank.pe_reverse.push_seq(&acgt(pe_len));
        }
        bank
    }

    fn effective(bank: &ReadBank, raw_median_len: usize, fallback: &[usize]) -> Vec<usize> {
        compute_effective_kmers_post_ingest(bank, raw_median_len, fallback)
    }

    #[test]
    fn test_m23_protected_classes_preserve_fallback_regardless_of_trimming() {
        // Unmerged mates trimmed to 92 bp and no merges: a shape that selects
        // the short ladder in the short-read class. It must not matter here.
        let bank = bank_with(0, 0, 200, 92);
        for raw_median_len in [120usize, 150, 200, 231, 250] {
            let fallback = compute_dynamic_kmers(raw_median_len, None);
            assert_eq!(
                fallback,
                vec![31, 63, 127],
                "PE{raw_median_len} Stage-1 ladder"
            );
            assert_eq!(
                effective(&bank, raw_median_len, &fallback),
                fallback,
                "raw_median_len={raw_median_len} must preserve the Stage-1 ladder bit-identically"
            );
        }
    }

    #[test]
    fn test_m23_raw_median_below_120_enters_the_short_read_class() {
        let bank = bank_with(0, 0, 100, 92);
        assert_eq!(effective(&bank, 119, &PE100_FALLBACK), SHORT_LADDER);
        assert_eq!(effective(&bank, 120, &PE100_FALLBACK), PE100_FALLBACK);
    }

    #[test]
    fn test_m23_pe100_trimmed_library_selects_the_short_ladder() {
        // Job 3444374 shape: 2x100, mates trimmed to ~92 bp, fewer than 5 % of
        // the pairs merged into reads >= 128 bp (9 / 200 = 4.5 %).
        assert_eq!(
            effective(&bank_with(9, 180, 191, 92), 100, &PE100_FALLBACK),
            SHORT_LADDER
        );
        // Nothing merged at all.
        assert_eq!(
            effective(&bank_with(0, 0, 200, 92), 100, &PE100_FALLBACK),
            SHORT_LADDER
        );
    }

    #[test]
    fn test_m23_ecoli_mc_shape_reproduces_the_job_3444374_decision() {
        // SPADES_ECOLI_MC_100X: 4,784 / 2,259,906 pairs merged (0.21 %), mean
        // effective read length ~92 bp. Scaled down 10x; every merged read is
        // pessimistically assumed to be >= 128 bp.
        let bank = bank_with(478, 180, 225_512, 92);
        assert_eq!(effective(&bank, 100, &PE100_FALLBACK), SHORT_LADDER);
    }

    #[test]
    fn test_m23_pe100_well_merged_library_preserves_fallback() {
        // Exactly 5 % (10 / 200) merged into reads >= 128 bp.
        assert_eq!(
            effective(&bank_with(10, 180, 190, 92), 100, &PE100_FALLBACK),
            PE100_FALLBACK
        );
        // Decidedly well merged.
        assert_eq!(
            effective(&bank_with(120, 180, 80, 92), 100, &PE100_FALLBACK),
            PE100_FALLBACK
        );
    }

    #[test]
    fn test_m23_merged_fraction_boundary_is_inclusive() {
        // 9 / 200 = 4.5 % -> short ladder; 10 / 200 = 5.0 % -> preserved.
        assert_eq!(
            effective(&bank_with(9, 180, 191, 92), 100, &PE100_FALLBACK),
            SHORT_LADDER
        );
        assert_eq!(
            effective(&bank_with(10, 180, 190, 92), 100, &PE100_FALLBACK),
            PE100_FALLBACK
        );
        // Large library: 1 merged pair in 20 is enough, 1 in 21 is not.
        assert_eq!(
            effective(&bank_with(5_000, 180, 95_000, 92), 100, &PE100_FALLBACK),
            PE100_FALLBACK
        );
        assert_eq!(
            effective(&bank_with(4_999, 180, 95_001, 92), 100, &PE100_FALLBACK),
            SHORT_LADDER
        );
    }

    #[test]
    fn test_m23_only_long_merged_reads_count_towards_the_fraction() {
        // A fifth of the pairs merged, but below 128 bp: not well merged.
        assert_eq!(
            effective(&bank_with(40, 127, 160, 92), 100, &PE100_FALLBACK),
            SHORT_LADDER
        );
        // Exactly 128 bp counts.
        assert_eq!(
            effective(&bank_with(40, 128, 160, 92), 100, &PE100_FALLBACK),
            PE100_FALLBACK
        );
    }

    #[test]
    fn test_m23_empty_bank_or_no_unmerged_pairs_preserves_fallback() {
        // Nothing ingested at all.
        assert_eq!(
            effective(&ReadBank::new(), 100, &PE100_FALLBACK),
            PE100_FALLBACK
        );
        // Every pair merged: there are no unmerged mates to measure pe_p50 from.
        assert_eq!(
            effective(&bank_with(50, 180, 0, 0), 100, &PE100_FALLBACK),
            PE100_FALLBACK
        );
        assert_eq!(
            effective(&bank_with(50, 90, 0, 0), 100, &PE100_FALLBACK),
            PE100_FALLBACK
        );
    }

    #[test]
    fn test_m23_pe_p50_threshold_is_inclusive() {
        assert_eq!(
            effective(&bank_with(0, 0, 100, 85), 100, &PE100_FALLBACK),
            SHORT_LADDER
        );
        assert_eq!(
            effective(&bank_with(0, 0, 100, 84), 100, &PE100_FALLBACK),
            PE100_FALLBACK
        );
    }

    #[test]
    fn test_m23_pe_p50_pools_both_mates_as_lower_median() {
        // 10 mates at 100 bp + 10 mates at 80 bp: n = 20, the 10th smallest is 80.
        let mut bank = ReadBank::new();
        for _ in 0..10 {
            bank.pe_forward.push_seq(&acgt(100));
            bank.pe_reverse.push_seq(&acgt(80));
        }
        assert_eq!(effective(&bank, 100, &PE100_FALLBACK), PE100_FALLBACK);
        // 11 forward mates at 100 bp + 9 reverse mates at 80 bp: the 10th
        // smallest is now 100.
        let mut bank = ReadBank::new();
        for _ in 0..11 {
            bank.pe_forward.push_seq(&acgt(100));
        }
        for _ in 0..9 {
            bank.pe_reverse.push_seq(&acgt(80));
        }
        assert_eq!(effective(&bank, 100, &PE100_FALLBACK), SHORT_LADDER);
        // Forward mates only: an odd sample is a valid median too.
        let mut bank = ReadBank::new();
        for _ in 0..5 {
            bank.pe_forward.push_seq(&acgt(92));
        }
        assert_eq!(effective(&bank, 100, &PE100_FALLBACK), SHORT_LADDER);
    }

    #[test]
    fn test_m23_pe_p50_matches_the_count_fastx_exact_median_definition() -> Result<()> {
        // Both "medians" must be the same order statistic, otherwise the raw
        // and post-ingest lengths are not comparable.
        let mut f1 = NamedTempFile::new()?;
        let mut f2 = NamedTempFile::new()?;
        let mut forward_lens = Vec::new();
        let mut reverse_lens = Vec::new();
        let r1_lens = [96usize, 91, 88, 99];
        let r2_lens = [83usize, 92, 90, 85];
        for i in 0..40 {
            let (l1, l2) = (r1_lens[i % 4], r2_lens[i % 4]);
            write_pair(f1.as_file_mut(), f2.as_file_mut(), i, &acgt(l1), &acgt(l2));
            forward_lens.push(l1 as u32);
            reverse_lens.push(l2 as u32);
        }
        f1.flush()?;
        f2.flush()?;

        let stats = count_fastx_exact(f1.path(), f2.path())?;
        assert_eq!(
            pooled_median_len(&forward_lens, &reverse_lens),
            stats.median_read_len
        );
        Ok(())
    }

    #[test]
    fn test_m23_fallback_is_passed_through_verbatim() {
        let fallback = [21, 33, 55, 77];
        assert_eq!(effective(&ReadBank::new(), 100, &fallback), fallback);
        assert_eq!(
            effective(&bank_with(10, 180, 190, 92), 100, &fallback),
            fallback
        );
        assert_eq!(
            effective(&bank_with(0, 0, 10, 60), 100, &fallback),
            fallback
        );
        assert_eq!(
            effective(&bank_with(0, 0, 10, 92), 150, &fallback),
            fallback
        );
    }

    #[test]
    fn test_m23_short_ladder_satisfies_the_cli_schedule_invariants() {
        // The auto path bypasses `parse_and_validate_kmers`, so the ladder must
        // respect the same bounds M1A-02 enforces for an explicit `-k`. The
        // production constant is pinned to the approved literal values.
        assert_eq!(SHORT_READ_LADDER, [21, 31, 45, 55]);
        let ladder = effective(&bank_with(0, 0, 10, 92), 100, &PE100_FALLBACK);
        assert_eq!(ladder, SHORT_LADDER);
        assert!(ladder.iter().all(|&k| k % 2 == 1), "odd: {ladder:?}");
        assert!(
            ladder.windows(2).all(|w| w[0] < w[1]),
            "increasing: {ladder:?}"
        );
        assert!(ladder[0] <= crate::cli::MAX_FIRST_K);
        assert!(ladder.iter().all(|&k| k <= crate::cli::MAX_SUPPORTED_K));
        assert_eq!(
            crate::cli::parse_and_validate_kmers("21,31,45,55").unwrap(),
            ladder
        );
    }
}
