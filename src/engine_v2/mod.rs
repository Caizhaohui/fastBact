//! Clean-room `--engine v2` Phase S1 entry point.
//!
//! Isolated implementation root: this module tree has zero imports or calls
//! into the prohibited legacy graph builder/simplifier/multik and resolver
//! modules. Only `common`, `ingest::trim_merge`, graph cdbg data types,
//! `polish::consensus`, `polish::output`, and the independently ported
//! primitives in this module tree are used.
//!
//! Phase S1 pipeline:
//! 1. authorized PE ingest (subsample=1.0, min_len=30, min_qual=20,
//!    trim=!no_trim, legacy merge=false);
//! 2. donor-compatible k31 correction;
//! 3. anonymous `FBCBPE01` corrected-PE spill;
//! 4. bounded-batch Super-Read closure streamed into anonymous `FBCBSR01`;
//! 5. clean-room high-k seed extraction (`seed_extract`) with 2-pass 1 GiB
//!    counting Bloom prefilter, immutable-count noise filtering, shared-k-base
//!    branch-vertex cDBG extraction, C1 calibration, admission, cross-k
//!    reconciliation and 500..=999 bp island quarantine;
//! 6. S1 FASTA output (`contigs.fa`, optional stages FASTA dumps).

pub mod bridge_verify;
pub mod finalize;
pub mod kmer_correct;
pub mod local_extend;
pub mod local_index;
pub mod s1_checkpoint;
pub mod seed_extract;
pub mod spill;
pub mod super_read;

use crate::cli::Cli;
use crate::common::bitseq::ReadBank;
use crate::engine_v2::bridge_verify::{run_s2_rounds, S2Config};
use crate::engine_v2::finalize::finalize_and_write;
use crate::engine_v2::kmer_correct::{stage1_correct_with_qual, Stage1Config, Stage1Outcome};
use crate::engine_v2::local_index::{PackedPePool, PackedSuperReadPool, SeedSeq};
use crate::engine_v2::s1_checkpoint::{
    load_s1_checkpoint, save_s1_checkpoint, S1CheckpointManifest, S1_CHECKPOINT_VERSION,
};
use crate::engine_v2::seed_extract::{
    extract_seeds_from_spills_with_median, SeedExtractConfig, SeedExtractOutcome, SeedRecord,
};
use crate::engine_v2::spill::{
    ensure_disk_backed_outdir, SpillTotals, SpillWriter, SrSpillWriter, TempSpillFile,
};
use crate::engine_v2::super_read::{
    stage2_build_superreads_to_sr_writer, Stage2Config, Stage2Stats,
};
use crate::ingest::trim_merge::ingest_reads_ext_with_seed_and_qual;
use anyhow::{Context, Result};
use std::collections::BTreeMap;
use std::io::{BufWriter, Write};
use std::path::Path;
use tracing::info;

/// Parses a `/proc/self/status` residency field (KiB).
fn read_proc_status_kib(field: &str) -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix(field) {
            return rest.split_whitespace().next()?.parse::<u64>().ok();
        }
    }
    None
}

/// Parses `VmHWM` (peak resident set size, KiB) from `/proc/self/status`.
pub fn read_vmhwm_kib() -> Option<u64> {
    read_proc_status_kib("VmHWM:")
}

/// Parses `VmRSS` (instantaneous resident set size, KiB) from `/proc/self/status`.
pub fn read_vmrss_kib() -> Option<u64> {
    read_proc_status_kib("VmRSS:")
}

/// Peak resident set size (`VmHWM`) in MiB, zero only when unavailable.
pub fn vmhwm_mib() -> f64 {
    read_vmhwm_kib().map(|kb| kb as f64 / 1024.0).unwrap_or(0.0)
}

/// Instantaneous resident set size (`VmRSS`) in MiB, zero only when unavailable.
pub fn vmrss_mib() -> f64 {
    read_vmrss_kib().map(|kb| kb as f64 / 1024.0).unwrap_or(0.0)
}

/// Logs sub-stage peak (`VmHWM`) and instantaneous (`VmRSS`) residency in MiB.
pub fn log_s2_stage_rss(stage: &str, round: usize) {
    info!(
        "[FASTBACT_V2_S2_STAGE_RSS] stage={} round={} vmhwm_mib={:.1} vmrss_mib={:.1}",
        stage,
        round,
        vmhwm_mib(),
        vmrss_mib()
    );
}

/// Lower median of all retained corrected individual-mate lengths (both mates
/// of every retained PE pair), matching donor Phase-A semantics.
pub fn lower_median_mate_len(bank: &ReadBank) -> usize {
    let n_pairs = bank.pe_forward.len().min(bank.pe_reverse.len());
    if n_pairs == 0 {
        return 0;
    }
    let mut counts: BTreeMap<usize, u64> = BTreeMap::new();
    for id in 0..n_pairs as u32 {
        *counts
            .entry(bank.pe_forward.get_len(id) as usize)
            .or_insert(0) += 1;
        *counts
            .entry(bank.pe_reverse.get_len(id) as usize)
            .or_insert(0) += 1;
    }
    let total = (n_pairs as u64) * 2;
    let target_rank = total.div_ceil(2);
    let mut cumulative = 0u64;
    for (len, count) in counts {
        cumulative = cumulative.saturating_add(count);
        if cumulative >= target_rank {
            return len;
        }
    }
    0
}

fn write_fasta_file(path: &Path, records: &[SeedRecord], prefix: &str) -> Result<()> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).with_context(|| {
            format!(
                "failed to create FASTA parent directory {}",
                parent.display()
            )
        })?;
    }
    let file = std::fs::File::create(path)
        .with_context(|| format!("failed to create FASTA output {}", path.display()))?;
    let mut writer = BufWriter::new(file);
    for (idx, rec) in records.iter().enumerate() {
        writeln!(
            writer,
            ">{}_{} len={} k={} circular={} closure_support={}",
            prefix,
            idx,
            rec.seq.len(),
            rec.source_k,
            rec.is_circular,
            rec.closure_support
        )?;
        for chunk in rec.seq.chunks(80) {
            writer.write_all(chunk)?;
            writer.write_all(b"\n")?;
        }
    }
    writer.flush()?;
    writer
        .into_inner()
        .map_err(|e| anyhow::anyhow!("failed to finalize FASTA output: {e}"))?
        .sync_all()
        .with_context(|| format!("failed to sync FASTA output {}", path.display()))?;
    Ok(())
}

fn write_s1_outputs(
    args: &Cli,
    outcome: &SeedExtractOutcome,
    linear_ge1k: usize,
    circle_count: usize,
) -> Result<()> {
    std::fs::create_dir_all(&args.outdir)
        .with_context(|| format!("failed to create output directory {:?}", args.outdir))?;
    // Phase S1 trusted core seeds (linear >= 1,000 bp + verified circles).
    write_fasta_file(&args.outdir.join("contigs.fa"), &outcome.seeds, "s1_seed")?;
    // Islands are quarantined; write to outdir/stages and/or the explicit dump dir.
    let default_stages = args.outdir.join("stages");
    if let Some(ref dump_dir) = args.dump_stages {
        std::fs::create_dir_all(dump_dir)
            .with_context(|| format!("failed to create dump stages dir {}", dump_dir.display()))?;
        write_fasta_file(&dump_dir.join("s1_seeds.fa"), &outcome.seeds, "s1_seed")?;
        write_fasta_file(
            &dump_dir.join("s1_islands.fa"),
            &outcome.isolated_islands,
            "s1_island",
        )?;
        if dump_dir != &default_stages {
            write_fasta_file(
                &default_stages.join("s1_seeds.fa"),
                &outcome.seeds,
                "s1_seed",
            )?;
            write_fasta_file(
                &default_stages.join("s1_islands.fa"),
                &outcome.isolated_islands,
                "s1_island",
            )?;
        }
    } else {
        write_fasta_file(
            &default_stages.join("s1_seeds.fa"),
            &outcome.seeds,
            "s1_seed",
        )?;
        write_fasta_file(
            &default_stages.join("s1_islands.fa"),
            &outcome.isolated_islands,
            "s1_island",
        )?;
    }
    info!(
        "[FASTBACT_V2_S1_OUTPUT] outdir={:?} total_seeds={} linear_ge1k={} circles={} islands_500_999={}",
        args.outdir,
        outcome.seeds.len(),
        linear_ge1k,
        circle_count,
        outcome.isolated_islands.len()
    );
    Ok(())
}

/// Runs the complete Phase S1 clean-room V2 pipeline and writes S1 outputs.
pub fn run(args: &Cli) -> Result<()> {
    info!("[FASTBACT_V2] engine=v2 phase=S1 k_schedule=auto");
    ensure_disk_backed_outdir(&args.outdir)?;
    anyhow::ensure!(
        !(args.save_s1_spill.is_some() && args.resume_s1_spill.is_some()),
        "--save-s1-spill and --resume-s1-spill are mutually exclusive"
    );
    if let Some(ref resume_dir) = args.resume_s1_spill {
        return run_resume_s1(args, resume_dir);
    }

    // Authorized ingest path: 100% retention, min_len=30, min_qual=20,
    // trimming=!no_trim, legacy read merging disabled unconditionally.
    // The Q-aware companion channel additionally returns the 1-bit low-Q
    // mask (None when qualities are unavailable or the high-quality base
    // fraction is below MIN_HQ_BASE_FRAC) plus the measured hq_base_frac.
    let (mut bank, ingest_stats, low_q_mask, hq_base_frac) = ingest_reads_ext_with_seed_and_qual(
        &args.r1,
        &args.r2,
        1.0,
        30,
        20,
        !args.no_trim,
        false,
        0,
    )?;
    anyhow::ensure!(
        bank.merged_reads.is_empty(),
        "V2 ingest invariant violated: legacy merged_reads must stay empty"
    );
    let pair_count = bank.pe_forward.len().min(bank.pe_reverse.len());
    anyhow::ensure!(
        bank.pe_forward.len() == bank.pe_reverse.len(),
        "V2 ingest invariant violated: PE arenas out of sync"
    );
    anyhow::ensure!(pair_count > 0, "V2 ingest produced zero retained pairs");
    anyhow::ensure!(
        pair_count as u64 <= (u32::MAX as u64) + 1,
        "ResourceLimit: retained pair count {} overflows dense u32 pair_id",
        pair_count
    );
    let median_mate_len = lower_median_mate_len(&bank);
    info!(
        "[FASTBACT_V2_INGEST] input_pairs={} retained_pairs={} bases_before_trim={} bases_after_trim={} merged_pairs={} unmerged_pairs={} median_mate_len={}",
        ingest_stats.input_read_pairs,
        ingest_stats.retained_read_pairs,
        ingest_stats.bases_before_trim,
        ingest_stats.bases_after_trim,
        ingest_stats.merged_pairs_count,
        ingest_stats.unmerged_pairs_count,
        median_mate_len
    );

    // ---------------- Stage 1 correction ----------------
    let Stage1Outcome {
        table,
        stats: stage1_stats,
    } = stage1_correct_with_qual(
        &mut bank,
        low_q_mask,
        hq_base_frac,
        &Stage1Config::default(),
    )?;
    info!(
        "[FASTBACT_V2_S1_CORRECT] corrected_bases={} modified_reads={} solid_min={} solid_kmers={} bloom_occupancy={:.6} table_entries={} table_mib={:.2} q_aware={} hq_base_frac={:.4} lowq_corrected_bases={}",
        stage1_stats.corrected_bases,
        stage1_stats.modified_reads,
        stage1_stats.solid_min,
        stage1_stats.solid_kmers,
        stage1_stats.bloom_occupancy,
        stage1_stats.table_entries,
        stage1_stats.table_mib,
        stage1_stats.q_aware,
        stage1_stats.hq_base_frac,
        stage1_stats.lowq_corrected_bases
    );

    // ---------------- Corrected PE anonymous spill (FBCBPE01) ----------------
    let mut pe_spill = TempSpillFile::create(&args.outdir)?;
    let pe_info = {
        let mut totals = SpillTotals::new(false);
        for id in 0..pair_count as u32 {
            totals.add_lengths(
                bank.pe_forward.get_len(id) as usize,
                bank.pe_reverse.get_len(id) as usize,
            )?;
        }
        let mut writer = SpillWriter::new(pe_spill.file_mut(), totals)?;
        let mut r1: Vec<u8> = Vec::with_capacity(512);
        let mut r2: Vec<u8> = Vec::with_capacity(512);
        for id in 0..pair_count as u32 {
            bank.pe_forward.extract_ascii_into(id, &mut r1);
            bank.pe_reverse.extract_ascii_into(id, &mut r2);
            writer.write_pair(&r1, &r2)?;
        }
        writer.finish()?
    };
    pe_spill.refresh_len()?;

    // ---------------- Stage 2 Super-Read closure streamed to FBCBSR01 ----------------
    let mut sr_spill = TempSpillFile::create(&args.outdir)?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads.clamp(1, 8))
        .build()
        .context("failed to build dedicated engine_v2 rayon ThreadPool")?;
    let mut sr_writer = SrSpillWriter::new(sr_spill.file_mut(), pair_count as u64, false)?;
    let stage2_cfg = Stage2Config::default();
    let stage2_stats: Stage2Stats = pool.install(|| {
        stage2_build_superreads_to_sr_writer(bank, table, &stage2_cfg, &mut sr_writer)
    })?;
    let sr_info = sr_writer.finish()?;
    sr_spill.refresh_len()?;
    info!(
        "[FASTBACT_V2_SPILL] pe_pairs={} pe_total_bases={} pe_payload_bytes={} pe_crc32={:#010x} sr_count={} sr_total_bases={} sr_payload_bytes={} sr_crc32={:#010x} anonymous_nlink0=true",
        pe_info.header.pair_count,
        pe_info.header.total_bases,
        pe_info.header.payload_bytes,
        pe_info.crc32,
        sr_info.header.sr_count,
        sr_info.header.total_bases,
        sr_info.header.payload_bytes,
        sr_info.crc32
    );
    info!(
        "[FASTBACT_V2_S1_CLOSURE] total_pe={} closed_total={} closed_rate={:.6} p25={} median={} p90={} max_len={} mu={:.1} sigma={:.1} map_mib={:.2}",
        stage2_stats.total_pe,
        stage2_stats.closed_total,
        stage2_stats.closed_rate,
        stage2_stats.p25,
        stage2_stats.median,
        stage2_stats.p90,
        stage2_stats.max_len,
        stage2_stats.mu,
        stage2_stats.sigma,
        stage2_stats.map_mib
    );

    // ---------------- Stage S1 seed extraction ----------------
    let extract_cfg = SeedExtractConfig::default();
    let outcome = pool.install(|| -> Result<SeedExtractOutcome> {
        extract_seeds_from_spills_with_median(
            pe_spill.file_mut(),
            sr_spill.file_mut(),
            &extract_cfg,
            median_mate_len,
        )
    })?;

    let ckpt_schedule = outcome.schedule.clone();
    let ckpt_c1 = outcome.per_k.iter().find_map(|t| t.c1).unwrap_or(0);
    let linear_ge1k = outcome.seeds.iter().filter(|s| !s.is_circular).count();
    let circle_count = outcome.seeds.iter().filter(|s| s.is_circular).count();
    write_s1_outputs(args, &outcome, linear_ge1k, circle_count)?;
    info!(
        "[FASTBACT_V2_S1_SUMMARY] schedule={:?} median_mate_len={} seeds={} linear_ge1k={} circles={} islands_500_999={} vmhwm_mib={:.1}",
        outcome.schedule,
        outcome.median_mate_len,
        outcome.seeds.len(),
        linear_ge1k,
        circle_count,
        outcome.isolated_islands.len(),
        vmhwm_mib()
    );

    // Move S1 retained sequences into S2 core-seed records, then explicitly
    // release the remaining S1 outcome/records before constructing S2 pools.
    let s1_seed_records = outcome.seeds;
    let s1_island_records = outcome.isolated_islands;
    let mut s2_seeds: Vec<SeedSeq> = Vec::with_capacity(s1_seed_records.len());
    for (idx, rec) in s1_seed_records.into_iter().enumerate() {
        s2_seeds.push(SeedSeq::new(
            idx as u32,
            rec.seq,
            rec.is_circular,
            rec.closure_support,
            rec.source_k,
            0,
        ));
    }
    let s2_islands: Vec<SeedSeq> = s1_island_records
        .into_iter()
        .enumerate()
        .map(|(idx, rec)| {
            SeedSeq::new(
                idx as u32,
                rec.seq,
                rec.is_circular,
                rec.closure_support,
                rec.source_k,
                0,
            )
        })
        .collect();

    if let Some(ref save_dir) = args.save_s1_spill {
        let manifest = S1CheckpointManifest {
            version: S1_CHECKPOINT_VERSION,
            median_mate_len,
            k_schedule: ckpt_schedule,
            c1: ckpt_c1,
            mu: stage2_stats.mu,
            sigma: stage2_stats.sigma,
            pe_pairs: pe_info.header.pair_count,
            pe_total_bases: pe_info.header.total_bases,
            pe_crc32: pe_info.crc32,
            sr_count: sr_info.header.sr_count,
            sr_total_bases: sr_info.header.total_bases,
            sr_crc32: sr_info.crc32,
            seeds_count: s2_seeds.len(),
            islands_count: s2_islands.len(),
            seeds_crc32: None,
            islands_crc32: None,
        };
        save_s1_checkpoint(
            save_dir,
            &manifest,
            &mut pe_spill,
            &mut sr_spill,
            &s2_seeds,
            &s2_islands,
        )?;
        info!(
            "[FASTBACT_V2_S1_SAVED] dir={:?} pe_pairs={} sr_count={} seeds={} islands={}",
            save_dir,
            manifest.pe_pairs,
            manifest.sr_count,
            manifest.seeds_count,
            manifest.islands_count
        );
    }

    run_s2_tail(
        args,
        &pool,
        pe_spill,
        sr_spill,
        s2_seeds,
        s2_islands,
        pe_info.header.pair_count,
        (ckpt_c1 > 0).then_some(ckpt_c1),
    )
}

#[allow(clippy::too_many_arguments)]
fn run_s2_tail(
    args: &Cli,
    pool: &rayon::ThreadPool,
    mut pe_spill: TempSpillFile,
    mut sr_spill: TempSpillFile,
    s2_seeds: Vec<SeedSeq>,
    s2_islands: Vec<SeedSeq>,
    pe_pair_count: u64,
    s1_c1: Option<u32>,
) -> Result<()> {
    // ---------------- Phase S2: reconstruct packed evidence pools ----------------
    pe_spill
        .rewind()
        .context("failed to rewind PE spill for S2")?;
    sr_spill
        .rewind()
        .context("failed to rewind SR spill for S2")?;
    let pe_pool = PackedPePool::from_spill_file(pe_spill.file_mut())?;
    let sr_pool = PackedSuperReadPool::from_spill_file(sr_spill.file_mut(), pe_pair_count)?;
    info!(
        "[FASTBACT_V2_S2_POOLS] pe_pairs={} pe_mates={} pe_total_bases={} pe_bytes={} sr_count={} sr_total_bases={} sr_bytes={}",
        pe_pool.pair_count(),
        pe_pool.mate_count(),
        pe_pool.total_bases(),
        pe_pool.accounted_bytes(),
        sr_pool.sr_count(),
        sr_pool.total_bases(),
        sr_pool.accounted_bytes()
    );
    log_s2_stage_rss("AfterPools", 0);

    // ---------------- Phase S2: three rounds + island reclamation ----------------
    let s2_cfg = S2Config {
        s1_c1,
        ..Default::default()
    };
    let s2 = run_s2_rounds(pool, s2_seeds, &s2_islands, &pe_pool, &sr_pool, &s2_cfg)?;
    for round in &s2.rounds {
        let sc = &round.stop_counts;
        info!(
            "[FASTBACT_V2_S2_ROUND] round={} endpoints={} recruited={} walks_ok={} max_k_loc={} stop_Docked={} stop_MissingSupport={} stop_AmbiguousBranch={} stop_NoFeasibleK={} stop_Cycle={} stop_AmbiguousDock={} stop_ExtensionLimit={} stop_RecruitmentLimit={} stop_GraphLimit={} stop_ScratchLimit={} stop_Undocked={} accepted_joins={} accepted_reciprocal={} accepted_onesided={} circles_closed={} calibratable={} mu={:.2} sigma={:.2} rho={:.6e} lock2_rej={} lock2_no_anchor={} lock2_moments={} lock2_raw_lt3={} lock2_ht_min={} lock2_med_mis={} lock3_rej={} lock4_rej={} lock4_dup_rej={} lock4_rep_exempt={} anchored_pairs_admitted={} repeat_tail_anchors_rejected={} anchor_resolved_branches={} tip_resolved_branches={} bubble_resolved_branches={} graph_cache_evictions={} vmhwm_mib={:.1}",
            round.round,
            round.endpoints,
            round.recruited_pairs,
            round.walks_ok,
            round.max_k_loc,
            sc.docked,
            sc.missing_support,
            sc.ambiguous_branch,
            sc.no_feasible_k,
            sc.cycle,
            sc.ambiguous_dock,
            sc.extension_limit,
            sc.recruitment_limit,
            sc.graph_limit,
            sc.scratch_limit,
            sc.undocked,
            round.accepted_joins,
            round.accepted_reciprocal,
            round.accepted_onesided,
            round.circles_closed,
            round.calibratable,
            round.mu,
            round.sigma,
            round.rho,
            round.lock2_rejections,
            round.lock2_breakdown.no_anchorable_boundary,
            round.lock2_breakdown.moments_rejected,
            round.lock2_breakdown.n_obs_sample_lt_3,
            round.lock2_breakdown.ht_count_below_min,
            round.lock2_breakdown.median_mismatch,
            round.lock3_rejections,
            round.lock4_rejections,
            round.lock4_duplication_rejections,
            round.lock4_repeat_exemptions,
            round.anchored_pairs_admitted,
            round.repeat_tail_anchors_rejected,
            round.anchor_resolved_branches,
            round.tip_resolved_branches,
            round.bubble_resolved_branches,
            round.graph_cache_evictions,
            round.vmhwm_mib
        );
    }
    let reclaimed_islands = s2.reclaimed_islands;
    let final_seed_count = s2.seeds.len();
    let total_rounds = s2.rounds.len();
    let total_walks_ok = s2.walks_ok();
    let final_seeds = s2.seeds;
    drop(s2.remaining_islands);
    drop(s2_islands);
    // Release S2 read/index/scratch structures before polishing; retain only
    // the validated corrected-PE descriptor for streaming polishing.
    drop(sr_pool);
    drop(sr_spill);
    let final_outcome = finalize_and_write(
        final_seeds,
        pe_pool,
        &mut pe_spill,
        args.min_len,
        args.min_cov,
        args.no_polish,
        &args.outdir,
    )?;
    info!(
        "[FASTBACT_V2_S2_SUMMARY] final_seeds={} reclaimed_islands={} rounds={} total_walks_ok={} final_contigs={} final_bp={} vmhwm_mib={:.1}",
        final_seed_count,
        reclaimed_islands,
        total_rounds,
        total_walks_ok,
        final_outcome.contigs,
        final_outcome.contigs_bp,
        vmhwm_mib()
    );
    Ok(())
}

fn run_resume_s1(args: &Cli, resume_dir: &Path) -> Result<()> {
    let loaded = load_s1_checkpoint(resume_dir, &args.outdir)?;
    let manifest = loaded.manifest;
    let s2_seeds = loaded.seeds;
    let s2_islands = loaded.islands;
    info!(
        "[FASTBACT_V2_S1_RESUMED] dir={:?} pe_pairs={} sr_count={} seeds={} islands={} median_mate_len={} k_schedule={:?} c1={} mu={:.1} sigma={:.1}",
        resume_dir,
        manifest.pe_pairs,
        manifest.sr_count,
        s2_seeds.len(),
        s2_islands.len(),
        manifest.median_mate_len,
        manifest.k_schedule,
        manifest.c1,
        manifest.mu,
        manifest.sigma
    );

    // Reconstruct S1 stage output records from the checkpointed SeedSeq data.
    let seed_records: Vec<SeedRecord> = s2_seeds
        .iter()
        .map(|s| SeedRecord {
            seq: s.seq.clone(),
            is_circular: s.is_circular,
            source_k: s.k_origin,
            closure_support: s.closure_support,
        })
        .collect();
    let island_records: Vec<SeedRecord> = s2_islands
        .iter()
        .map(|s| SeedRecord {
            seq: s.seq.clone(),
            is_circular: s.is_circular,
            source_k: s.k_origin,
            closure_support: s.closure_support,
        })
        .collect();
    let outcome = SeedExtractOutcome {
        schedule: manifest.k_schedule.clone(),
        median_mate_len: manifest.median_mate_len,
        seeds: seed_records,
        isolated_islands: island_records,
        per_k: Vec::new(),
    };
    let linear_ge1k = outcome.seeds.iter().filter(|s| !s.is_circular).count();
    let circle_count = outcome.seeds.iter().filter(|s| s.is_circular).count();
    write_s1_outputs(args, &outcome, linear_ge1k, circle_count)?;
    info!(
        "[FASTBACT_V2_S1_SUMMARY] schedule={:?} median_mate_len={} seeds={} linear_ge1k={} circles={} islands_500_999={} vmhwm_mib={:.1}",
        outcome.schedule,
        outcome.median_mate_len,
        outcome.seeds.len(),
        linear_ge1k,
        circle_count,
        outcome.isolated_islands.len(),
        vmhwm_mib()
    );
    drop(outcome);

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads.clamp(1, 8))
        .build()
        .context("failed to build dedicated engine_v2 rayon ThreadPool")?;
    run_s2_tail(
        args,
        &pool,
        loaded.pe_spill,
        loaded.sr_spill,
        s2_seeds,
        s2_islands,
        manifest.pe_pairs,
        (manifest.c1 > 0).then_some(manifest.c1),
    )
}
