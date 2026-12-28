//! fastBact: Ultra-fast Rust bacterial short-read genome assembler
//! fusing Shovill's pre/post-processing pipeline with SPAdes' multi-k cDBG & exSPAnder.

use anyhow::Result;
use clap::Parser;
use fastbact::cli::{Cli, EngineArg};
use fastbact::graph::build::build_cdbg_ext;
use fastbact::graph::local_multik::{upgrade_multik_ext, upgrade_multik_legacy};
use fastbact::ingest::corrector::{maybe_correct_read_bank, CorrectionConfig, CorrectionMode};
use fastbact::ingest::estimator::{
    compute_effective_kmers_post_ingest, estimate_genome, EstimatorConfidence,
};
use fastbact::ingest::trim_merge::ingest_reads_ext_with_seed;
use fastbact::polish::consensus::polish_stage;
use fastbact::polish::output::{curate_contigs, write_outputs};
use fastbact::resolve::exspander::{resolve_repeats_exspander, ExspanderParams};
use fastbact::resolve::mapper::map_paired_reads;
use std::time::Instant;
use tracing::{info, warn};

fn isolate_simplify_params(
    median_read_len: usize,
    solid_floor: f32,
    no_tip_clip: bool,
    no_bubble_pop: bool,
) -> fastbact::graph::simplify::SimplifyParams {
    let read_length = u32::try_from(median_read_len).unwrap_or(u32::MAX);
    let read_length = if read_length == 0 { 150 } else { read_length };
    let mut params = fastbact::graph::simplify::SimplifyParams::isolate(read_length, solid_floor);
    params.enable_tip_clip = !no_tip_clip;
    params.enable_bubble_pop = !no_bubble_pop;
    params
}

/// Stage-4 `later_params` for the outer post-upgrade simplification (M6B-3).
///
/// Relative dead-end filtering is the M6B-3 single variable and is enabled for
/// the OUTER post-upgrade pass only. The in-upgrade simplify inside
/// `upgrade_multik_*` still runs with RDE disabled: `simplify_upgraded_graph`
/// (`local_multik.rs`) clones the caller's parameters and forces
/// `enable_relative_dead_ends = false`, because an intermediate multi-k graph is
/// not a calibrated depth signal. Stage 5 is untouched, and its `Completed`
/// lifecycle state keeps RDE off there regardless of this flag.
fn stage4_outer_simplify_params(
    median_read_len: usize,
    no_tip_clip: bool,
    no_bubble_pop: bool,
) -> fastbact::graph::simplify::SimplifyParams {
    let mut params = isolate_simplify_params(median_read_len, 4.0, no_tip_clip, no_bubble_pop);
    params.enable_relative_dead_ends = true;
    params
}

/// Explicit peak-RSS measurement outcome (M9B, FB-V020-11).
///
/// The former `read_peak_rss_mb() -> f64` collapsed "unsupported platform",
/// "unreadable `/proc/self/status`", and "malformed `VmHWM` entry" into a
/// `0.0` sentinel that was then logged as `0.0 MB` — indistinguishable from
/// a real (impossible) zero measurement and misleading in benchmarks. This
/// enum makes every outcome explicit; the summary log renders
/// `NA (platform_unsupported)` or `NA (read_failed: <reason>)` for the
/// failure modes instead of a fabricated number.
#[allow(dead_code)]
enum RssMeasurement {
    /// Peak resident set size from the kernel `VmHWM` accounting, in MB
    /// (converted from the kB value in `/proc/self/status`).
    MeasuredMb(f64),
    /// `VmHWM` accounting does not exist on this platform.
    UnsupportedPlatform,
    /// The platform provides `VmHWM` accounting but reading or parsing it
    /// failed.
    ReadFailed(String),
}

/// Formats a peak-RSS measurement for the assembly summary log (FB-V020-11):
/// a real measurement renders as `<MB> MB`; unsupported platforms and read
/// failures render as explicit `NA (...)` markers — never a fabricated
/// `0.0 MB`.
fn format_peak_rss(measurement: &RssMeasurement) -> String {
    match measurement {
        RssMeasurement::MeasuredMb(mb) => format!("{:.1} MB", mb),
        RssMeasurement::UnsupportedPlatform => "NA (platform_unsupported)".to_string(),
        RssMeasurement::ReadFailed(reason) => format!("NA (read_failed: {})", reason),
    }
}

/// Parses the `VmHWM:` entry (kB) out of a `/proc/self/status`-style text and
/// returns the peak RSS in kB.
#[cfg(target_os = "linux")]
fn parse_vmhwm_kb(status: &str) -> Result<f64, String> {
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let kb_field = rest.trim().split_whitespace().next().unwrap_or("");
            return kb_field
                .parse::<f64>()
                .map_err(|e| format!("malformed VmHWM entry {:?}: {}", kb_field, e));
        }
    }
    Err("VmHWM entry not found".to_string())
}

/// Reads the peak RSS (`VmHWM`) in kB from `path` (normally
/// `/proc/self/status`).
#[cfg(target_os = "linux")]
fn read_vmhwm_kb_from(path: &std::path::Path) -> Result<f64, String> {
    let status = std::fs::read_to_string(path)
        .map_err(|e| format!("failed to read {}: {}", path.display(), e))?;
    parse_vmhwm_kb(&status)
}

fn read_peak_rss_mb() -> RssMeasurement {
    #[cfg(target_os = "linux")]
    {
        match read_vmhwm_kb_from(std::path::Path::new("/proc/self/status")) {
            Ok(kb) if kb.is_finite() && kb >= 0.0 => RssMeasurement::MeasuredMb(kb / 1024.0),
            Ok(kb) => RssMeasurement::ReadFailed(format!("nonsensical VmHWM value {} kB", kb)),
            Err(e) => RssMeasurement::ReadFailed(e),
        }
    }
    #[cfg(not(target_os = "linux"))]
    {
        RssMeasurement::UnsupportedPlatform
    }
}

fn main() -> Result<()> {
    let t_start = Instant::now();
    tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env()
                .unwrap_or_else(|_| tracing_subscriber::EnvFilter::new("info")),
        )
        .init();

    let args = Cli::parse();

    info!(
        "=== fastBact v{} (Rust Bacterial Genome Assembler) ===",
        env!("CARGO_PKG_VERSION")
    );
    info!("R1: {:?}", args.r1);
    info!("R2: {:?}", args.r2);
    info!("Outdir: {:?}", args.outdir);
    info!("Threads: {}", args.threads);

    // Phase S1 clean-room V2 dispatch happens BEFORE legacy k-mer schedule
    // validation, legacy assembly initialization and global Rayon init.
    if args.engine == EngineArg::SkesaV2 {
        anyhow::ensure!(
            args.kmers.trim().eq_ignore_ascii_case("auto"),
            "--engine skesa-v2 requires --kmers auto (explicit numeric k-mer schedules are rejected)"
        );
        return fastbact::skesa_v2::run(&args);
    }

    // M1A-02 (FB-AUD-019.1): validate the -k/--kmers schedule strictly and
    // fail fast BEFORE Stage 1. "auto" or odd, strictly increasing k-mers
    // (1 <= k1 <= 31, k <= 127, runtime MAX_K check). The pre-fix
    // `filter_map` silently dropped unparseable entries, could panic on
    // `kmers[0]` for an empty schedule, and let oversized k values reach
    // `debug_assert!`-only guards. Invalid schedules now exit cleanly with
    // a diagnostic and a non-zero exit code.
    let requested_kmers = fastbact::cli::parse_and_validate_kmers(&args.kmers)
        .map_err(|e| anyhow::anyhow!("invalid --kmers value {:?}: {}", args.kmers, e))?;
    if !requested_kmers.is_empty() {
        info!(
            "Requested multi-k schedule (validated): {:?}",
            requested_kmers
        );
    }

    // Set thread pool
    if args.threads > 0 {
        rayon::ThreadPoolBuilder::new()
            .num_threads(args.threads)
            .build_global()
            .ok();
    }

    // Stage 1: Genome Estimation
    info!("[Stage 1/6] Estimating genome size and coverage from reads...");
    let t_s1 = Instant::now();
    let estimate = estimate_genome(&args.r1, &args.r2, 250_000, args.depth)?;
    if estimate.guard_triggered {
        warn!(
            "[ESTIMATOR_GUARD_TRIGGERED] raw_genome_size={} bp implies coverage above 1500x on {} sequenced bases. Refusing to subsample. Fallback genome size={} bp (total_bases/100 clamped to [500000, 15000000]). Confidence={}.",
            estimate.raw_genome_size,
            estimate.total_bases,
            estimate.genome_size,
            estimate.confidence
        );
    }

    // B2-C1b-3B Decoupled Subsampling Policy:
    // 1) --no-subsample has highest priority -> 100% data retention.
    // 2) Subsampling is ONLY executed when explicitly requested via --enable-auto-subsample.
    //    Passing --genome-size or --depth alone provides priors/configuration, but NEVER discards reads.
    // 3) When --enable-auto-subsample is active:
    //    - If an explicit --genome-size (> 0) is provided, coverage is calculated against explicit_g.
    //    - Otherwise, coverage is calculated from HLL estimator.
    //    - If estimator confidence is LOW_COVERAGE_WARNING or UNRELIABLE, auto-subsampling
    //      is safely intercepted and downgraded to 100% data retention.
    if !args.subsample_threshold_ratio.is_finite() || args.subsample_threshold_ratio < 1.0 {
        anyhow::bail!(
            "Invalid --subsample-threshold-ratio: must be a finite float >= 1.0 (got {})",
            args.subsample_threshold_ratio
        );
    }
    let trigger_mult = args.subsample_threshold_ratio;

    let (subsample_factor, subsampling_enabled, subsampling_reason) = if args.no_subsample {
        (1.0, false, "EXPLICIT_NO_SUBSAMPLE_FLAG".to_string())
    } else if args.enable_auto_subsample {
        if let Some(explicit_g) = args.genome_size {
            if explicit_g == 0 {
                (1.0, false, "EXPLICIT_GENOME_SIZE_ZERO_INVALID".to_string())
            } else {
                let explicit_cov = estimate.total_bases as f64 / (explicit_g as f64);
                let trigger_cov = trigger_mult * args.depth;
                if args.depth > 0.0 && explicit_cov > trigger_cov {
                    let factor = (args.depth / explicit_cov).clamp(0.01, 1.0);
                    info!(
                        "[AUTO_SUBSAMPLE] User-guided genome size cap (cov={:.1}x > trigger={:.1}x [{:.1}x]). Subsampling factor={:.4}",
                        explicit_cov, trigger_cov, trigger_mult, factor
                    );
                    (
                        factor,
                        true,
                        format!("AUTO_SUBSAMPLE_EXPLICIT_GENOME_SIZE (cov={:.1}x > trigger={:.1}x, factor={:.4})", explicit_cov, trigger_cov, factor),
                    )
                } else {
                    info!(
                        "[AUTO_SUBSAMPLE] User-guided genome size, but library coverage ({:.1}x) is within conservative trigger ({:.1}x [{:.1}x]). Subsampling bypassed.",
                        explicit_cov, trigger_cov, trigger_mult
                    );
                    (
                        1.0,
                        false,
                        format!("AUTO_SUBSAMPLE_EXPLICIT_GENOME_SIZE_WITHIN_TARGET (cov={:.1}x <= trigger={:.1}x)", explicit_cov, trigger_cov),
                    )
                }
            }
        } else {
            match estimate.confidence {
                EstimatorConfidence::High => {
                    let est_cov = estimate.estimated_cov;
                    let trigger_cov = trigger_mult * args.depth;
                    if args.depth > 0.0 && est_cov > trigger_cov {
                        let factor = (args.depth / est_cov).clamp(0.01, 1.0);
                        info!(
                            "[AUTO_SUBSAMPLE] High estimator confidence (est_cov={:.1}x > trigger={:.1}x [{:.1}x]). Auto-subsampling factor={:.4}",
                            est_cov, trigger_cov, trigger_mult, factor
                        );
                        (
                            factor,
                            true,
                            format!(
                                "AUTO_SUBSAMPLE_HIGH_CONFIDENCE (est_cov={:.1}x > trigger={:.1}x, factor={:.4})",
                                est_cov, trigger_cov, factor
                            ),
                        )
                    } else {
                        info!(
                            "[AUTO_SUBSAMPLE] High estimator confidence, but library coverage ({:.1}x) is within conservative trigger ({:.1}x [{:.1}x]). Subsampling bypassed.",
                            est_cov, trigger_cov, trigger_mult
                        );
                        (
                            1.0,
                            false,
                            format!(
                                "AUTO_SUBSAMPLE_HIGH_CONFIDENCE_WITHIN_TARGET (est_cov={:.1}x <= trigger={:.1}x)",
                                est_cov, trigger_cov
                            ),
                        )
                    }
                }
                EstimatorConfidence::LowCoverageWarning => {
                    warn!(
                        "[SAFETY_GUARD] Auto-subsampling intercepted: Estimator confidence is LOW_COVERAGE_WARNING (est_cov={:.1}x, solid_depth={:.2}x). Subsampling safely downgraded to 100% data retention.",
                        estimate.estimated_cov, estimate.sample_kmer_depth
                    );
                    (
                        1.0,
                        false,
                        "AUTO_SUBSAMPLE_INTERCEPTED_LOW_COVERAGE_WARNING".to_string(),
                    )
                }
                EstimatorConfidence::Unreliable => {
                    warn!(
                        "[SAFETY_GUARD] Auto-subsampling intercepted: Estimator confidence is UNRELIABLE (est_cov={:.1}x). Subsampling safely downgraded to 100% data retention.",
                        estimate.estimated_cov
                    );
                    (
                        1.0,
                        false,
                        "AUTO_SUBSAMPLE_INTERCEPTED_UNRELIABLE".to_string(),
                    )
                }
            }
        }
    } else if args.genome_size.is_some() {
        info!("[SUBSAMPLE] Prior genome size specified without --enable-auto-subsample. Retaining 100% reads for assembly.");
        (
            1.0,
            false,
            "GENOME_SIZE_PRIOR_PROVIDED_SUBSAMPLING_NOT_ENABLED".to_string(),
        )
    } else {
        // Safe Default: Subsampling is disabled unless explicitly requested via --enable-auto-subsample
        (1.0, false, "DISABLED_BY_DEFAULT_SAFE_FALLBACK".to_string())
    };

    info!("--- Input Sequencing Statistics (C1b-3 Calibrated Ingest) ---");
    info!("  exact_read_pairs: {}", estimate.exact_read_pairs);
    info!("  total_bases: {} bp", estimate.total_bases);
    info!("  median_read_len: {} bp", estimate.median_read_len);
    info!("  max_read_len: {} bp", estimate.max_read_len);
    info!("  estimated_genome_size: {} bp", estimate.genome_size);
    info!("  raw_genome_size: {} bp", estimate.raw_genome_size);
    info!(
        "  estimator_guard: {}",
        if estimate.guard_triggered {
            "ESTIMATOR_GUARD_TRIGGERED"
        } else {
            "PASS"
        }
    );
    info!("  estimated_coverage: {:.1}x", estimate.estimated_cov);
    info!("  estimator_confidence: {}", estimate.confidence);
    info!("  solid_unique_kmers_u2: {}", estimate.u_ge_2);
    info!(
        "  sample_solid_kmer_depth: {:.2}x",
        estimate.sample_kmer_depth
    );
    info!("--- Subsampling Policy (C1b-3 Calibrated Policy) ---");
    info!("  subsampling_enabled: {}", subsampling_enabled);
    info!("  subsampling_reason: {}", subsampling_reason);
    info!("  subsample_factor: {:.4}", subsample_factor);
    info!("-----------------------------------------------------");

    // M1A-02 (FB-AUD-019.1): the schedule is either the validated explicit
    // list or the estimator's "auto" dynamic ladder. Both paths are
    // guaranteed non-empty below.
    //
    // M2.3: an explicit `-k` schedule is honoured verbatim. In "auto" mode
    // the Stage-1 ladder logged here is provisional: `compute_dynamic_kmers`
    // assumes 1.6x FLASH merging, so the effective schedule is re-resolved
    // from the post-trim read lengths once Stage 2 returns the ReadBank.
    let auto_schedule = requested_kmers.is_empty();
    anyhow::ensure!(
        !requested_kmers.is_empty() || !estimate.kmers.is_empty(),
        "no usable multi-k schedule: the estimator's auto schedule is empty"
    );
    info!(
        "Multi-k schedule: {:?} (elapsed: {:.2?})",
        if auto_schedule {
            &estimate.kmers
        } else {
            &requested_kmers
        },
        t_s1.elapsed()
    );

    // Stage 2: Streaming Ingest (Trimming & Overlap Merging)
    info!("[Stage 2/6] Streaming FASTQ reads, adapter trimming, quality clipping & FLASH merging (seed={})...", args.subsample_seed);
    let t_s2 = Instant::now();
    let (bank, ingest_stats) = ingest_reads_ext_with_seed(
        &args.r1,
        &args.r2,
        subsample_factor,
        30,
        20,
        !args.no_trim,
        !args.no_merge,
        args.subsample_seed,
    )?;
    info!(
        "Ingested {} merged reads ({} bp), {} unmerged PE reads (elapsed: {:.2?})",
        bank.merged_reads.len(),
        bank.merged_reads.total_bases(),
        bank.pe_forward.len(),
        t_s2.elapsed()
    );
    info!("--- Actual Ingestion Counts ---");
    info!("  actual_input_pairs: {}", ingest_stats.input_read_pairs);
    info!(
        "  actual_retained_pairs: {}",
        ingest_stats.retained_read_pairs
    );
    info!("-------------------------------");

    // M2.3: in "auto" mode the effective schedule is resolved from the
    // post-ingest read lengths. An explicit `-k` is honoured verbatim
    // (M1A-02 invariant) and never passes through the post-ingest rule.
    let kmers = if auto_schedule {
        let effective_kmers =
            compute_effective_kmers_post_ingest(&bank, estimate.median_read_len, &estimate.kmers);
        info!(
            "Effective post-ingest multi-k schedule: {:?}",
            effective_kmers
        );
        effective_kmers
    } else {
        requested_kmers
    };

    let effective_g = args
        .genome_size
        .filter(|&g| g > 0)
        .unwrap_or(estimate.genome_size);

    // Stage 2.5: Lightweight Pre-Assembly Read Error Correction (M3)
    let corr_mode: CorrectionMode = args.read_correction.into();
    let bank = if corr_mode == CorrectionMode::Off {
        info!("[Stage 2.5/6] Read Error Correction bypassed (mode=off)");
        bank
    } else {
        info!(
            "[Stage 2.5/6] Read Error Correction (mode={}, effective_g={} bp)...",
            corr_mode, effective_g
        );
        let t_s25 = Instant::now();
        let corr_cfg = CorrectionConfig {
            mode: corr_mode,
            ..CorrectionConfig::default()
        };
        let (corrected_bank, corr_stats) =
            maybe_correct_read_bank(bank, corr_mode, &estimate, effective_g, &corr_cfg);
        if let Some(reason) = corr_stats.bypass_reason {
            info!(
                "[Stage 2.5/6] Read Error Correction bypassed: bypass_reason={}, reads_total={}, b1_bytes={}, b1_fill_ratio={:.4}, b1_est_fpr={:.6}, candidate_kmers={}, trusted_kmers={}, table_bytes={}, t_solid={} (elapsed: {:.2?})",
                reason,
                corr_stats.reads_total,
                corr_stats.b1_bytes,
                corr_stats.b1_fill_ratio,
                corr_stats.b1_est_fpr,
                corr_stats.candidate_kmers,
                corr_stats.trusted_kmers,
                corr_stats.table_bytes,
                corr_stats.t_solid,
                t_s25.elapsed()
            );
        } else {
            info!(
                "[Stage 2.5/6] Read Error Correction complete: k_corr={}, t_solid={}, b1_bytes={}, b1_fill_ratio={:.4}, b1_est_fpr={:.6}, candidate_kmers={}, trusted_kmers={}, table_bytes={}, reads_total={}, reads_modified={}, bases_modified={}, abstained_ambiguous={}, abstained_allele_guard={}, abstained_edit_budget={} (elapsed: {:.2?})",
                corr_cfg.k_corr,
                corr_stats.t_solid,
                corr_stats.b1_bytes,
                corr_stats.b1_fill_ratio,
                corr_stats.b1_est_fpr,
                corr_stats.candidate_kmers,
                corr_stats.trusted_kmers,
                corr_stats.table_bytes,
                corr_stats.reads_total,
                corr_stats.reads_modified,
                corr_stats.bases_modified,
                corr_stats.abstained_ambiguous,
                corr_stats.abstained_allele_guard,
                corr_stats.abstained_edit_budget,
                t_s25.elapsed()
            );
        }
        corrected_bank
    };

    let mut stage_telemetries = Vec::new();
    // Resolved first k: the explicit k1, or the post-ingest auto k1.
    let k1 = kmers[0];

    // If dump_stages is active, prepare directory and initial k-mer telemetry
    let kmer_telemetry = if args.dump_stages.is_some() {
        std::fs::create_dir_all(args.dump_stages.as_ref().unwrap())?;
        fastbact::diag::sample_kmer_telemetry(&bank, k1, estimate.genome_size)
    } else {
        Default::default()
    };

    // Stage 3: Initial cDBG Build
    let g_source = if args.genome_size.filter(|&g| g > 0).is_some() {
        "CLI_USER_SPECIFIED"
    } else {
        "ESTIMATOR_HLL"
    };
    // width_for_genome_size floors at 2^25 counters/row (64 MiB = 67_108_864 bytes).
    // build_cdbg_ext allocates through the same function, so the logged width
    // and the Stage 3 sketch cannot diverge.
    let k1_cms_width = fastbact::common::sketch::CountMinSketch::width_for_genome_size(effective_g);
    let k1_cms_bytes =
        fastbact::common::sketch::CountMinSketch::allocated_bytes_for_genome_size(effective_g);
    info!(
        "[Stage 3/6] Building compacted De Bruijn graph at k={} (genome sketch size: {} bp, source: {}, CMS width={}, bytes={} MB)...",
        k1, effective_g, g_source, k1_cms_width, k1_cms_bytes / (1024 * 1024)
    );
    let t_s3 = Instant::now();
    let mut graph = build_cdbg_ext::<u64>(&bank, k1, None, Some(effective_g));
    let construct_elapsed = t_s3.elapsed();
    let construct_unitigs = graph.num_active_nodes();
    info!(
        "[Stage 3/6] cDBG construction at k={}: {} unitigs (elapsed: {:.2?})",
        k1, construct_unitigs, construct_elapsed
    );

    let mut sim_elapsed = std::time::Duration::ZERO;

    // M1A-05 (FB-AUD-020.1): --dump-stages is a strictly read-only snapshot
    // hook over the EXACT same Stage-3 simplification pass schedule as the
    // default non-dump mode: a single `simplify_graph_with` cycle with
    // identical parameters. The pre-M1A dump branch inserted an extra
    // explicit `clip_tips_with_params` mutation pass before the cycle (an
    // observer effect that could perturb the graph); that pass is removed
    // and snapshots are taken only before and after the cycle. The default
    // (non-dump) mutation sequence is unchanged.
    let k1_params = isolate_simplify_params(
        estimate.median_read_len,
        2.0,
        args.no_tip_clip,
        args.no_bubble_pop,
    );

    if let Some(ref dump_dir) = args.dump_stages {
        // Read-only snapshot: graph immediately after the k1 build.
        fastbact::diag::dump_graph_fasta(&graph, dump_dir.join("stage_01_raw_k1_cdbg.fa"))?;
        let (u, e, c, bp) = fastbact::diag::inspect_graph(&graph);
        stage_telemetries.push(fastbact::diag::StageGraphTelemetry {
            stage_name: "stage_01_raw_k1_cdbg".into(),
            k: k1,
            active_unitigs: u,
            active_edges: e,
            isolated_cycles: c,
            total_graph_bp: bp,
            genome_size_source: g_source.to_string(),
            genome_size_used: effective_g,
            cms_width: k1_cms_width,
            cms_allocated_bytes: k1_cms_bytes,
            upgrade_executed: true,
            early_stop_reason: "NONE_INITIAL_BUILD".to_string(),
            ..Default::default()
        });
    }

    let t_sim = Instant::now();
    let k1_sim_stats = fastbact::graph::simplify::simplify_graph_with(&mut graph, &k1_params);
    sim_elapsed += t_sim.elapsed();

    if let Some(ref dump_dir) = args.dump_stages {
        // Read-only snapshot: graph after the full default k1 simplification
        // cycle (tip clip, RDE, bubble pop, EC, recompact to fixed point).
        fastbact::diag::dump_graph_fasta(&graph, dump_dir.join("stage_02_k1_simplified.fa"))?;
        let (u2, e2, c2, bp2) = fastbact::diag::inspect_graph(&graph);
        stage_telemetries.push(fastbact::diag::StageGraphTelemetry {
            stage_name: "stage_02_k1_simplified".into(),
            k: k1,
            active_unitigs: u2,
            active_edges: e2,
            isolated_cycles: c2,
            deleted_tips_count: k1_sim_stats.deleted_tips_count,
            deleted_tips_bp: k1_sim_stats.deleted_tips_bp,
            popped_bubbles_count: k1_sim_stats.popped_bubbles_count,
            popped_bubbles_bp: k1_sim_stats.popped_bubbles_bp,
            total_graph_bp: bp2,
            ..Default::default()
        });
    }
    info!(
        "[Stage 3b/6] Initial graph simplification at k={}: {} unitigs (elapsed: {:.2?})",
        k1,
        graph.num_active_nodes(),
        sim_elapsed
    );
    info!(
        "Initial cDBG at k={}: {} active unitigs (elapsed: {:.2?})",
        k1,
        graph.num_active_nodes(),
        t_s3.elapsed()
    );

    // Stage 4: Multi-k Upgrades
    if !args.no_multik {
        info!("[Stage 4/6] Iterative local multi-k repeat bridging...");
        let t_s4 = Instant::now();
        for &next_k in &kmers[1..] {
            // M6B-3 single variable: relative dead-end filtering is enabled for
            // the OUTER post-upgrade Stage-4 pass only. The in-upgrade simplify
            // inside `upgrade_multik_*` re-forces the flag off
            // (`simplify_upgraded_graph`), so intermediate multi-k graphs still
            // skip RDE, and Stage 5's `Completed` state keeps it off there too.
            let later_params = stage4_outer_simplify_params(
                estimate.median_read_len,
                args.no_tip_clip,
                args.no_bubble_pop,
            );
            let upgrade_res = if args.legacy_multik_cms {
                info!(
                    "Upgrading graph to k={} (LEGACY Var 1 capacity path)...",
                    next_k
                );
                if next_k <= 63 {
                    upgrade_multik_legacy::<u128>(&mut graph, &bank, next_k, Some(&later_params))
                } else {
                    upgrade_multik_legacy::<[u64; 4]>(
                        &mut graph,
                        &bank,
                        next_k,
                        Some(&later_params),
                    )
                }
            } else {
                info!(
                    "Upgrading graph to k={} with explicit genome size {} bp (Var 2 propagation)...",
                    next_k, effective_g
                );
                if next_k <= 63 {
                    upgrade_multik_ext::<u128>(
                        &mut graph,
                        &bank,
                        next_k,
                        Some(effective_g),
                        Some(&later_params),
                    )
                } else {
                    upgrade_multik_ext::<[u64; 4]>(
                        &mut graph,
                        &bank,
                        next_k,
                        Some(effective_g),
                        Some(&later_params),
                    )
                }
            };
            info!(
                "[MULTI-K TELEMETRY] k={}: executed={}, early_stop={:?}, CMS source={}, size_used={} bp, width={}, bytes={} MB, unitigs: {} -> {}",
                next_k,
                upgrade_res.executed,
                upgrade_res.early_stop_reason,
                upgrade_res.genome_size_source,
                upgrade_res.genome_size_used,
                upgrade_res.cms_width,
                upgrade_res.cms_allocated_bytes / (1024 * 1024),
                upgrade_res.active_unitigs_before,
                upgrade_res.active_unitigs_after
            );
            if let Some(ref dump_dir) = args.dump_stages {
                fastbact::diag::dump_graph_fasta(
                    &graph,
                    dump_dir.join(format!("stage_04_multik_{}_raw.fa", next_k)),
                )?;
                let (u, e, c, bp) = fastbact::diag::inspect_graph(&graph);
                stage_telemetries.push(fastbact::diag::StageGraphTelemetry {
                    stage_name: format!("stage_04_multik_{}_raw", next_k),
                    k: next_k,
                    active_unitigs: u,
                    active_edges: e,
                    isolated_cycles: c,
                    total_graph_bp: bp,
                    genome_size_source: upgrade_res.genome_size_source.to_string(),
                    genome_size_used: upgrade_res.genome_size_used,
                    cms_width: upgrade_res.cms_width,
                    cms_allocated_bytes: upgrade_res.cms_allocated_bytes,
                    upgrade_executed: upgrade_res.executed,
                    early_stop_reason: upgrade_res.early_stop_reason.unwrap_or("NONE").to_string(),
                    ..Default::default()
                });
            }
            let sim_stats =
                fastbact::graph::simplify::simplify_graph_with(&mut graph, &later_params);
            if let Some(ref dump_dir) = args.dump_stages {
                fastbact::diag::dump_graph_fasta(
                    &graph,
                    dump_dir.join(format!("stage_04_multik_{}_simplified.fa", next_k)),
                )?;
                let (u, e, c, bp) = fastbact::diag::inspect_graph(&graph);
                stage_telemetries.push(fastbact::diag::StageGraphTelemetry {
                    stage_name: format!("stage_04_multik_{}_simplified", next_k),
                    k: next_k,
                    active_unitigs: u,
                    active_edges: e,
                    isolated_cycles: c,
                    deleted_tips_count: sim_stats.deleted_tips_count,
                    deleted_tips_bp: sim_stats.deleted_tips_bp,
                    popped_bubbles_count: sim_stats.popped_bubbles_count,
                    popped_bubbles_bp: sim_stats.popped_bubbles_bp,
                    total_graph_bp: bp,
                    ..Default::default()
                });
            }
        }
        info!(
            "Graph after multi-k: {} active unitigs (elapsed: {:.2?})",
            graph.num_active_nodes(),
            t_s4.elapsed()
        );
    }

    // Stage 5: exSPAnder Paired-End Repeat Resolution
    if !args.no_exspander {
        info!("[Stage 5/6] Resolving repeats with exSPAnder paired-end insert size constraints...");
        let t_s5 = Instant::now();
        let (matrix, dist) = map_paired_reads::<u64>(&graph, &bank, k1);
        info!(
            "Mapped paired reads: median insert size = {:.1} +/- {:.1} bp ({} links)",
            dist.median,
            dist.mad,
            matrix.links.len()
        );
        let params = ExspanderParams::default();
        resolve_repeats_exspander(&mut graph, &matrix, &dist, params)
            .expect("repeat resolution failed");
        let post_solid = if graph.k == k1 { 2.0 } else { 4.0 };
        let post_params = isolate_simplify_params(
            estimate.median_read_len,
            post_solid,
            args.no_tip_clip,
            args.no_bubble_pop,
        );
        let sim_stats = fastbact::graph::simplify::simplify_graph_with(&mut graph, &post_params);
        info!(
            "Graph after exSPAnder: {} active unitigs (elapsed: {:.2?})",
            graph.num_active_nodes(),
            t_s5.elapsed()
        );
        if let Some(ref dump_dir) = args.dump_stages {
            fastbact::diag::dump_graph_fasta(&graph, dump_dir.join("stage_05_exspander.fa"))?;
            let (u, e, c, bp) = fastbact::diag::inspect_graph(&graph);
            stage_telemetries.push(fastbact::diag::StageGraphTelemetry {
                stage_name: "stage_05_exspander".into(),
                k: *kmers.last().unwrap_or(&k1),
                active_unitigs: u,
                active_edges: e,
                isolated_cycles: c,
                deleted_tips_count: sim_stats.deleted_tips_count,
                deleted_tips_bp: sim_stats.deleted_tips_bp,
                popped_bubbles_count: sim_stats.popped_bubbles_count,
                popped_bubbles_bp: sim_stats.popped_bubbles_bp,
                total_graph_bp: bp,
                ..Default::default()
            });
        }
    }

    // Stage 6: Consensus Polishing & Final Output
    info!("[Stage 6/6] In-memory consensus polishing and FASTA/GFA curation...");
    let t_s6 = Instant::now();

    if !args.no_polish {
        let stats = polish_stage(&mut graph, &bank, args.min_len);
        info!(
            "Consensus polishing completed: {} bases modified (reads_seen: {}, fwd reads: {}, rev reads: {}, rejected anchors: {}, rejected mismatches: {}, rejected indel_bursts: {}, unanchored: {})",
            stats.bases_modified,
            stats.reads_seen,
            stats.fwd_mapped_reads,
            stats.rev_mapped_reads,
            stats.rejected_anchors,
            stats.rejected_mismatch_reads,
            stats.rejected_indel_reads,
            stats.unanchored_reads,
        );
    }

    let contigs = curate_contigs(&graph, args.min_len, args.min_cov);
    write_outputs(&graph, &contigs, &args.outdir)?;

    if let Some(ref dump_dir) = args.dump_stages {
        fastbact::diag::dump_contigs_fasta(&contigs, dump_dir.join("stage_06_final_polished.fa"))?;
        let (_, e, c, bp) = fastbact::diag::inspect_graph(&graph);
        stage_telemetries.push(fastbact::diag::StageGraphTelemetry {
            stage_name: "stage_06_final_polished".into(),
            k: *kmers.last().unwrap_or(&k1),
            active_unitigs: contigs.len(),
            active_edges: e,
            isolated_cycles: c,
            total_graph_bp: bp,
            ..Default::default()
        });

        let effective_cov = if estimate.genome_size > 0 {
            ingest_stats.bases_after_trim as f64 / estimate.genome_size as f64
        } else {
            0.0
        };
        let ingest_telemetry = fastbact::diag::IngestTelemetry {
            input_read_pairs: ingest_stats.input_read_pairs,
            retained_read_pairs: ingest_stats.retained_read_pairs,
            bases_before_trim: ingest_stats.bases_before_trim,
            bases_after_trim: ingest_stats.bases_after_trim,
            merged_pairs_count: ingest_stats.merged_pairs_count,
            merged_bases: ingest_stats.merged_bases,
            unmerged_pairs_count: ingest_stats.unmerged_pairs_count,
            effective_coverage: effective_cov,
            subsampling_enabled,
            subsampling_reason: subsampling_reason.clone(),
            estimated_genome_size: estimate.genome_size,
            estimated_genome_size_note: "C1B2_HLL_SPLITMIX64_POISSON_CALIBRATED".into(),
            estimated_coverage: estimate.estimated_cov,
            estimator_confidence: estimate.confidence.to_string(),
            actual_input_pairs: ingest_stats.input_read_pairs,
            actual_retained_pairs: ingest_stats.retained_read_pairs,
        };

        fastbact::diag::write_stage_telemetry_json(
            dump_dir.join("stage_telemetry.json"),
            &ingest_telemetry,
            &kmer_telemetry,
            &stage_telemetries,
        )?;
    }

    let total_len: usize = contigs.iter().map(|c| c.len).sum();
    let max_len = contigs.iter().map(|c| c.len).max().unwrap_or(0);
    let circular_count = contigs.iter().filter(|c| c.is_circular).count();

    // Calculate N50
    let mut sorted_lens: Vec<usize> = contigs.iter().map(|c| c.len).collect();
    sorted_lens.sort_unstable_by(|a, b| b.cmp(a));
    let half_len = total_len / 2;
    let mut acc = 0;
    let mut n50 = 0;
    for &l in &sorted_lens {
        acc += l;
        if acc >= half_len {
            n50 = l;
            break;
        }
    }

    info!(
        "Polishing and curation completed in {:.2?}. Output: {:?}",
        t_s6.elapsed(),
        args.outdir
    );
    info!("============================================================");
    info!("Assembly Summary:");
    info!("  Total Contigs: {}", contigs.len());
    info!("  Total Assembled Length: {} bp", total_len);
    info!("  Longest Contig: {} bp", max_len);
    info!("  N50: {} bp", n50);
    info!("  Circular Contigs: {}", circular_count);
    info!("  Subsampling Enabled: {}", subsampling_enabled);
    info!("  Subsampling Reason: {}", subsampling_reason);
    info!("  Actual Input Pairs: {}", ingest_stats.input_read_pairs);
    info!(
        "  Actual Retained Pairs: {}",
        ingest_stats.retained_read_pairs
    );
    info!(
        "  Peak Memory (RSS): {}",
        format_peak_rss(&read_peak_rss_mb())
    );
    info!("  Total Wall Time: {:.2?}", t_start.elapsed());
    info!("============================================================");

    Ok(())
}

#[cfg(test)]
mod m6b3_stage4_outer_rde_tests {
    use super::{isolate_simplify_params, stage4_outer_simplify_params};
    use fastbact::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge, UnitigNode};
    use fastbact::graph::simplify::simplify_graph_with;

    fn push_len(graph: &mut CdbgGraph, len: u32, cov: f32) -> u32 {
        let id = graph.nodes.len() as u32;
        let seq_id = graph.arena.push_seq(&vec![b'A'; len.max(1) as usize]);
        graph
            .nodes
            .push(UnitigNode::new(id, seq_id, len.max(1), cov));
        id
    }

    fn link(graph: &mut CdbgGraph, from: u32, to: u32) {
        let ov = graph.k.saturating_sub(1).min(255) as u8;
        let from_fwd = DirUnitigId::new(from, false);
        let to_fwd = DirUnitigId::new(to, false);
        graph.nodes[from as usize].add_edge(false, GraphEdge::new(to_fwd, ov, 10));
        graph.nodes[to as usize].add_edge(true, GraphEdge::new(from_fwd.twin(), ov, 10));
    }

    /// k=31 component with a defined local depth: a 5,000 bp 40x backbone, a
    /// 400 bp 2x one-ended dead end, one 2,000 bp 40x sibling branch (so the
    /// backbone is a genuine fork and recompaction cannot absorb the dead end),
    /// and ten connected 2,000 bp 40x fillers (the RDE component reference
    /// requires >= 10 non-circular unitigs).
    fn rde_fixture() -> (CdbgGraph, u32) {
        let mut graph = CdbgGraph::new(31);
        let chrom = push_len(&mut graph, 5000, 40.0);
        let spur = push_len(&mut graph, 400, 2.0);
        let side = push_len(&mut graph, 2000, 40.0);
        link(&mut graph, chrom, spur);
        link(&mut graph, chrom, side);
        for _ in 0..10 {
            let filler = push_len(&mut graph, 2000, 40.0);
            link(&mut graph, filler, chrom);
        }
        (graph, spur)
    }

    /// The Stage-4 outer parameters differ from the RDE-disabled parameters the
    /// same call site used before M6B-3 in exactly one field.
    #[test]
    fn stage4_outer_params_change_only_relative_dead_ends() {
        let outer = stage4_outer_simplify_params(150, false, false);
        let mut disabled = isolate_simplify_params(150, 4.0, false, false);
        disabled.enable_relative_dead_ends = false;

        assert!(
            outer.enable_relative_dead_ends,
            "M6B-3 outer Stage-4 pass must enable RDE"
        );
        assert_eq!(outer.read_length, disabled.read_length);
        assert_eq!(outer.solid_floor, disabled.solid_floor);
        assert_eq!(outer.tip_relative_coverage, disabled.tip_relative_coverage);
        assert_eq!(outer.tip_short_coefficient, disabled.tip_short_coefficient);
        assert_eq!(outer.bulge_coverage_ratio, disabled.bulge_coverage_ratio);
        assert_eq!(outer.bulge_min_similarity, disabled.bulge_min_similarity);
        assert_eq!(outer.ec_flank_ratio, disabled.ec_flank_ratio);
        assert_eq!(outer.ier_max_coverage, disabled.ier_max_coverage);
        assert_eq!(outer.ier_min_length_floor, disabled.ier_min_length_floor);
        assert_eq!(
            outer.relative_depth_fraction,
            disabled.relative_depth_fraction
        );
        assert_eq!(outer.max_iterations, disabled.max_iterations);
        assert_eq!(outer.enable_tip_clip, disabled.enable_tip_clip);
        assert_eq!(outer.enable_bubble_pop, disabled.enable_bubble_pop);
        assert_eq!(
            outer.enable_erroneous_connections,
            disabled.enable_erroneous_connections
        );
        assert_eq!(outer.enable_isolated_edges, disabled.enable_isolated_edges);
        assert_eq!(outer.use_sibling_tip_test, disabled.use_sibling_tip_test);
        assert_eq!(outer.enable_careful_bulge, disabled.enable_careful_bulge);
        assert_eq!(outer.max_ec_length, disabled.max_ec_length);
        assert_eq!(
            outer.max_relative_dead_end_len,
            disabled.max_relative_dead_end_len
        );
    }

    /// Behavioural half: the flag alone decides whether the shallow dead end is
    /// pruned by the outer Stage-4 simplify. With RDE off (the pre-M6B-3 and
    /// in-upgrade setting) the spur survives every other pass.
    #[test]
    fn stage4_outer_rde_prunes_shallow_dead_end_only_when_enabled() {
        let (mut kept, kept_spur) = rde_fixture();
        let mut rde_off = stage4_outer_simplify_params(150, false, false);
        rde_off.enable_relative_dead_ends = false;
        let stats_off = simplify_graph_with(&mut kept, &rde_off);
        assert_eq!(stats_off.removed_relative_dead_ends, 0);
        assert!(
            !kept.nodes[kept_spur as usize].is_deleted,
            "RDE-disabled outer pass must not prune the shallow dead end"
        );

        let (mut pruned, pruned_spur) = rde_fixture();
        let stats_on = simplify_graph_with(
            &mut pruned,
            &stage4_outer_simplify_params(150, false, false),
        );
        assert!(stats_on.removed_relative_dead_ends >= 1);
        assert!(
            pruned.nodes[pruned_spur as usize].is_deleted,
            "RDE-enabled outer pass must prune the shallow dead end"
        );
    }
}

// ----------------------------------------------------------------------
// M9B (FB-V020-11): explicit peak-RSS measurement semantics
// ----------------------------------------------------------------------

#[cfg(all(test, target_os = "linux"))]
mod m9b_peak_rss_tests {
    use super::{
        format_peak_rss, parse_vmhwm_kb, read_peak_rss_mb, read_vmhwm_kb_from, RssMeasurement,
    };
    use std::path::Path;

    #[test]
    fn test_parse_vmhwm_kb_valid_entry() {
        // A realistic /proc/self/status snippet: VmHWM is not the first line
        // and carries the standard "<value> kB" formatting.
        let status = "Name:\tfastBact\nUmask:\t0022\nVmPeak:\t 2000000 kB\nVmHWM:\t 1234567 kB\nVmRSS:\t  900000 kB\n";
        assert_eq!(parse_vmhwm_kb(status), Ok(1_234_567.0));
    }

    #[test]
    fn test_parse_vmhwm_kb_missing_entry() {
        // A status file without a VmHWM line must be an explicit ReadFailed,
        // never a silent 0.0 MB.
        let err = parse_vmhwm_kb("Name:\tproc\nVmRSS:\t 100 kB\n").unwrap_err();
        assert!(
            err.contains("VmHWM"),
            "error must identify the missing VmHWM entry: {err}"
        );
    }

    #[test]
    fn test_parse_vmhwm_kb_invalid_number() {
        let err = parse_vmhwm_kb("VmHWM:\tnot-a-number kB\n").unwrap_err();
        assert!(
            err.contains("malformed VmHWM entry") && err.contains("not-a-number"),
            "error must name the malformed value: {err}"
        );
    }

    #[test]
    fn test_read_vmhwm_kb_from_unreadable_path() {
        let err = read_vmhwm_kb_from(Path::new("/nonexistent/m9b/self/status")).unwrap_err();
        assert!(
            err.contains("failed to read") && err.contains("/nonexistent/m9b/self/status"),
            "error must carry the failing path and reason: {err}"
        );
    }

    #[test]
    fn test_format_peak_rss_semantics() {
        assert_eq!(
            format_peak_rss(&RssMeasurement::MeasuredMb(1234.56)),
            "1234.6 MB"
        );
        assert_eq!(
            format_peak_rss(&RssMeasurement::UnsupportedPlatform),
            "NA (platform_unsupported)"
        );
        assert_eq!(
            format_peak_rss(&RssMeasurement::ReadFailed("proc vanished".to_string())),
            "NA (read_failed: proc vanished)"
        );
    }

    #[test]
    fn test_read_peak_rss_mb_never_fabricates_zero() {
        // On Linux CI this must be a real measurement; in any case it must
        // never render as a fabricated 0.0 MB on failure.
        match read_peak_rss_mb() {
            RssMeasurement::MeasuredMb(mb) => {
                assert!(
                    mb > 0.0,
                    "VmHWM peak RSS of a live process is always > 0 MB, got {mb}"
                );
            }
            other => {
                let rendered = format_peak_rss(&other);
                assert!(
                    rendered.starts_with("NA ("),
                    "failure modes must log explicit NA markers, got {rendered:?}"
                );
            }
        }
    }
}
