//! Genome size estimation, coverage calculation, and dynamic multi-k schedule.
//!
//! Provides exact streaming FASTQ pair/base counting, dual-end pairing integrity checks,
//! and initial k-mer cardinality profiling via HyperLogLog and Count-Min Sketch.

use crate::common::kmer::RollingNtHash;
use crate::common::sketch::{splitmix64, CountMinSketch, HyperLogLog};
use anyhow::Result;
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

/// Performs exact, zero-bias streaming counting of paired-end FASTQ reads.
///
/// Validates pairing synchronization, checks header prefixes, computes base totals,
/// and calculates exact length statistics in O(1) memory.
pub fn count_fastx_exact<P: AsRef<Path>>(r1_path: P, r2_path: P) -> Result<ExactCountStats> {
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
}
