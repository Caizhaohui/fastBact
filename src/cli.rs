//! Command-line argument parser for fastBact.

use crate::ingest::CorrectionMode;
use clap::{Parser, ValueEnum};
use std::path::PathBuf;

/// CLI value enum for `--read-correction <off|auto|on>`.
#[derive(ValueEnum, Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CorrectionModeArg {
    #[default]
    Off,
    Auto,
    On,
}

impl From<CorrectionModeArg> for CorrectionMode {
    fn from(arg: CorrectionModeArg) -> Self {
        match arg {
            CorrectionModeArg::Off => CorrectionMode::Off,
            CorrectionModeArg::Auto => CorrectionMode::Auto,
            CorrectionModeArg::On => CorrectionMode::On,
        }
    }
}

/// Engine selection for the CLI (additive; default engine remains legacy).
#[derive(ValueEnum, Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum EngineArg {
    #[default]
    Default,
    #[value(name = "v2", alias = "skesa-v2")]
    SkesaV2,
}

/// Widest k-mer size supported by any `KmerInt` implementation
/// (`[u64; 4]::MAX_K`). Enforced at runtime (M1A-02, FB-AUD-019.1);
/// `debug_assert!`-only checks in `kmer.rs` are not sufficient because
/// release builds would silently bit-truncate instead of failing.
pub const MAX_SUPPORTED_K: usize = 127;

/// Maximum first k-mer size: Stage 3 builds the k1 graph with the `u64`
/// `KmerInt` implementation, whose capacity is 31.
pub const MAX_FIRST_K: usize = 31;

/// Parses and validates a `-k/--kmers` schedule (M1A-02, FB-AUD-019.1).
///
/// Accepted inputs:
/// - `"auto"`: returns `Ok(Vec::new())`; the caller falls back to the
///   estimator's dynamic multi-k schedule.
/// - Comma-separated k-mer sizes, e.g. `"31,63,127"`: every entry must parse
///   as a `usize`, be odd, satisfy `1 <= k <= 127` (runtime `MAX_K` check),
///   the first entry must satisfy `k1 <= 31`, and the sequence must be
///   strictly increasing.
///
/// Every invalid input returns a diagnostic `Err(String)` — nothing is
/// silently dropped (the pre-fix `filter_map` discarded unparseable entries
/// and could panic on `kmers[0]` for an empty schedule).
pub fn parse_and_validate_kmers(spec: &str) -> Result<Vec<usize>, String> {
    let trimmed = spec.trim();
    if trimmed.eq_ignore_ascii_case("auto") {
        return Ok(Vec::new());
    }
    if trimmed.is_empty() {
        return Err("k-mer schedule is empty (use \"auto\" or e.g. \"31,63\")".to_string());
    }

    let mut kmers = Vec::new();
    for (idx, raw) in trimmed.split(',').enumerate() {
        let token = raw.trim();
        let k: usize = token.parse().map_err(|_| {
            format!(
                "k-mer entry {} ({:?}) is not a valid integer",
                idx + 1,
                token
            )
        })?;
        if k == 0 {
            return Err(format!("k-mer entry {} is 0; k must be >= 1", idx + 1));
        }
        if k % 2 == 0 {
            return Err(format!(
                "k-mer entry {} is {} (even); k-mer sizes must be odd",
                idx + 1,
                k
            ));
        }
        if k > MAX_SUPPORTED_K {
            return Err(format!(
                "k-mer entry {} is {}; k must be <= {} (runtime MAX_K check)",
                idx + 1,
                k,
                MAX_SUPPORTED_K
            ));
        }
        if idx == 0 && k > MAX_FIRST_K {
            return Err(format!(
                "first k-mer is {}; the initial Stage-3 graph uses the u64 k-mer type, so k1 must be <= {}",
                k, MAX_FIRST_K
            ));
        }
        if let Some(&prev) = kmers.last() {
            if k <= prev {
                return Err(format!(
                    "k-mer schedule must be strictly increasing: entry {} (k={}) follows k={}",
                    idx + 1,
                    k,
                    prev
                ));
            }
        }
        kmers.push(k);
    }

    Ok(kmers)
}

#[derive(Parser, Debug, Clone)]
#[command(
    name = "fastBact",
    author = "fastBact Developers",
    about = "Ultra-fast bacterial short-read genome assembler fusing Shovill and SPAdes"
)]
#[command(version)]
pub struct Cli {
    /// Forward paired-end reads (FASTQ, optionally gzipped)
    #[arg(short = '1', long = "r1", required = true)]
    pub r1: PathBuf,

    /// Reverse paired-end reads (FASTQ, optionally gzipped)
    #[arg(short = '2', long = "r2", required = true)]
    pub r2: PathBuf,

    /// Output directory for assembly results
    #[arg(short = 'o', long = "outdir", default_value = "fastbact_out")]
    pub outdir: PathBuf,

    /// Number of CPU threads
    #[arg(short = 't', long = "threads", default_value_t = 8)]
    pub threads: usize,

    /// Target subsampling sequencing depth (0 to disable)
    #[arg(long = "depth", default_value_t = 120.0)]
    pub depth: f64,

    /// Minimum contig length in final FASTA output (bp)
    #[arg(long = "min-len", default_value_t = 500)]
    pub min_len: usize,

    /// Minimum k-mer coverage depth for contig retention
    #[arg(long = "min-cov", default_value_t = 1.0)]
    pub min_cov: f32,

    /// Comma-separated list of k-mers (e.g. "31,55,79"), or "auto"
    #[arg(short = 'k', long = "kmers", default_value = "auto")]
    pub kmers: String,

    /// Bypass adapter & sliding-window quality trimming
    #[arg(long, hide = true)]
    pub no_trim: bool,

    /// Bypass FLASH-style PE overlap merging (keep all reads as unmerged PE)
    #[arg(long, hide = true)]
    pub no_merge: bool,

    /// Explicit expected genome size in base pairs (e.g. 4640000). Provides genome size prior for memory allocation and estimators.
    #[arg(long)]
    pub genome_size: Option<u64>,

    /// Enable automatic depth subsampling based on calibrated genome size & coverage estimation
    #[arg(long, default_value_t = false)]
    pub enable_auto_subsample: bool,

    /// Bypass coverage subsampling (keep 100% of reads)
    #[arg(long, default_value_t = false)]
    pub no_subsample: bool,

    /// Threshold multiplier for coverage auto-subsampling trigger (default: 1.5)
    #[arg(long, default_value_t = 1.5, hide = true, allow_hyphen_values = true)]
    pub subsample_threshold_ratio: f64,

    /// Random seed for depth subsampling (default: 0)
    #[arg(long, default_value_t = 0)]
    pub subsample_seed: u64,

    /// Bypass tip clipping in simplify_graph
    #[arg(long, hide = true)]
    pub no_tip_clip: bool,

    /// Bypass bubble popping in simplify_graph
    #[arg(long, hide = true)]
    pub no_bubble_pop: bool,

    /// Bypass local_multik upgrades (run only initial k1)
    #[arg(long, hide = true)]
    pub no_multik: bool,

    /// Legacy Var 1 multi-k CMS sizing (prior contigs sum fallback) for A/B benchmarking
    #[arg(long, hide = true)]
    pub legacy_multik_cms: bool,

    /// Bypass exSPAnder PE repeat resolution
    #[arg(long, hide = true)]
    pub no_exspander: bool,

    /// Bypass consensus pileup polishing
    #[arg(long, hide = true)]
    pub no_polish: bool,

    /// Directory to dump intermediate stage FASTAs & telemetry JSON
    #[arg(long, hide = true)]
    pub dump_stages: Option<PathBuf>,

    /// Lightweight pre-assembly read error correction mode (off, auto, on)
    #[arg(long = "read-correction", value_enum, default_value_t = CorrectionModeArg::Off)]
    pub read_correction: CorrectionModeArg,

    /// Assembly engine selection (default preserves the v0.2.3 frozen path)
    #[arg(long = "engine", value_enum, default_value_t = EngineArg::Default)]
    pub engine: EngineArg,

    /// Save a versioned S1 checkpoint (spills + seeds + islands) into DIR
    #[arg(long = "save-s1-spill", value_name = "DIR")]
    pub save_s1_spill: Option<PathBuf>,

    /// Resume S1 from a previously saved checkpoint in DIR and jump to S2
    #[arg(long = "resume-s1-spill", value_name = "DIR")]
    pub resume_s1_spill: Option<PathBuf>,
}

#[cfg(test)]
mod tests {
    use super::*;

    // ------------------------------------------------------------------
    // M1A-02 (FB-AUD-019.1): CLI -k schedule validation
    // ------------------------------------------------------------------

    #[test]
    fn test_parse_and_validate_kmers_accepts_valid_schedules() {
        // "auto" delegates to the estimator (empty schedule marker).
        assert_eq!(
            parse_and_validate_kmers("auto").unwrap(),
            Vec::<usize>::new()
        );
        assert_eq!(
            parse_and_validate_kmers("AUTO").unwrap(),
            Vec::<usize>::new()
        );
        assert_eq!(
            parse_and_validate_kmers(" auto ").unwrap(),
            Vec::<usize>::new()
        );

        assert_eq!(parse_and_validate_kmers("31").unwrap(), vec![31]);
        assert_eq!(parse_and_validate_kmers(" 31 ").unwrap(), vec![31]);
        assert_eq!(parse_and_validate_kmers("1").unwrap(), vec![1]);
        assert_eq!(parse_and_validate_kmers("31,63").unwrap(), vec![31, 63]);
        assert_eq!(
            parse_and_validate_kmers("31, 63, 127").unwrap(),
            vec![31, 63, 127]
        );
        assert_eq!(
            parse_and_validate_kmers("21,31,63,127").unwrap(),
            vec![21, 31, 63, 127]
        );
    }

    #[test]
    fn test_parse_and_validate_kmers_rejects_invalid_schedules() {
        // Empty specification.
        assert!(parse_and_validate_kmers("").is_err());
        assert!(parse_and_validate_kmers("   ").is_err());

        // Non-numeric entries (pre-fix: silently dropped by filter_map).
        assert!(parse_and_validate_kmers("abc").is_err());
        assert!(parse_and_validate_kmers("31,bad").is_err());
        assert!(parse_and_validate_kmers("auto,31").is_err());
        assert!(parse_and_validate_kmers("31,,63").is_err());

        // Even k-mer sizes.
        assert!(parse_and_validate_kmers("32").is_err());
        assert!(parse_and_validate_kmers("31,62,127").is_err());

        // First k-mer larger than the u64 k-mer capacity.
        assert!(parse_and_validate_kmers("33,63").is_err());
        assert!(parse_and_validate_kmers("63").is_err());

        // k above the runtime MAX_K bound of 127.
        assert!(parse_and_validate_kmers("31,129").is_err());
        assert!(parse_and_validate_kmers("129").is_err());

        // Non-increasing schedules.
        assert!(parse_and_validate_kmers("63,31").is_err());
        assert!(parse_and_validate_kmers("31,31").is_err());
        assert!(parse_and_validate_kmers("31,63,63").is_err());
        assert!(parse_and_validate_kmers("31,63,55,127").is_err());

        // Zero k-mer size.
        assert!(parse_and_validate_kmers("0").is_err());
        assert!(parse_and_validate_kmers("0,31").is_err());

        // Negative / non-usize values.
        assert!(parse_and_validate_kmers("-31").is_err());
        assert!(parse_and_validate_kmers("31.5").is_err());
    }

    #[test]
    fn test_parse_and_validate_kmers_error_messages_are_diagnostic() {
        let err = parse_and_validate_kmers("31,129").unwrap_err();
        assert!(
            err.contains("129"),
            "error should name the offending value: {err}"
        );
        assert!(err.contains("127"), "error should name the bound: {err}");

        let err = parse_and_validate_kmers("31,bad").unwrap_err();
        assert!(
            err.contains("bad"),
            "error should name the offending token: {err}"
        );

        // "31,31" hits the strictly-increasing rule (the duplicate check
        // fires before any first-k bound).
        let err = parse_and_validate_kmers("31,31").unwrap_err();
        assert!(
            err.contains("strictly increasing"),
            "error should explain the ordering rule: {err}"
        );

        // "63,31" hits the first-k bound (k1 = 63 > 31) before ordering.
        let err = parse_and_validate_kmers("63,31").unwrap_err();
        assert!(
            err.contains("first k-mer is 63"),
            "error should name the out-of-bound first k-mer: {err}"
        );
    }

    // ------------------------------------------------------------------
    // M2.2 (coverage-aware output retention): `--min-cov` default
    // ------------------------------------------------------------------

    #[test]
    fn test_min_cov_default_is_one_point_zero() {
        // M2.2 contract amendment: the default retention threshold is 1.0
        // (every active unitig with >= 1x solid k-mer support that passes
        // the length and homopolymer filters is emitted), replacing the
        // former 2.0. The behavioral half of this contract is pinned by
        // `polish::output::tests::test_m2_2_default_min_cov_*`.
        let required = ["fastBact", "-1", "r1.fq.gz", "-2", "r2.fq.gz"];

        // Omitting --min-cov yields the new default.
        let cli = Cli::try_parse_from(required).expect("minimal invocation must parse");
        assert_eq!(cli.min_cov, 1.0, "`--min-cov` must default to 1.0");

        // An explicit value still overrides the default unchanged.
        let cli = Cli::try_parse_from(required.into_iter().chain(["--min-cov", "2.0"]))
            .expect("explicit `--min-cov 2.0` must parse");
        assert_eq!(cli.min_cov, 2.0);
    }

    #[test]
    fn test_read_correction_cli_parsing() {
        let required = ["fastBact", "-1", "r1.fq.gz", "-2", "r2.fq.gz"];

        let cli_default = Cli::try_parse_from(required).expect("default must parse");
        assert_eq!(cli_default.read_correction, CorrectionModeArg::Off);

        let cli_off = Cli::try_parse_from(required.into_iter().chain(["--read-correction", "off"]))
            .expect("off must parse");
        assert_eq!(cli_off.read_correction, CorrectionModeArg::Off);

        let cli_auto =
            Cli::try_parse_from(required.into_iter().chain(["--read-correction", "auto"]))
                .expect("auto must parse");
        assert_eq!(cli_auto.read_correction, CorrectionModeArg::Auto);

        let cli_on = Cli::try_parse_from(required.into_iter().chain(["--read-correction", "on"]))
            .expect("on must parse");
        assert_eq!(cli_on.read_correction, CorrectionModeArg::On);

        let cli_invalid =
            Cli::try_parse_from(required.into_iter().chain(["--read-correction", "invalid"]));
        assert!(cli_invalid.is_err(), "invalid mode must be rejected");
    }
}
