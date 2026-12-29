use super::*;

// Shared per-round verification preparation and batch diagnostics
// ---------------------------------------------------------------------------

fn rejection_class(reason: &str) -> u8 {
    match reason {
        "Lock3CompetitionSource" | "Lock3CompetitionTarget" => 3,
        other
            if other.starts_with("Lock4")
                || other == "InsufficientFlankContext"
                || other == "ValidationWindowTooSmall"
                || other == "BaselineZero" =>
        {
            4
        }
        _ => 1,
    }
}

// ---------------------------------------------------------------------------
// Shared per-round verification preparation and batch diagnostics
// ---------------------------------------------------------------------------

/// Typed Lock 2 rejection sub-reasons (diagnostic only; zero threshold change).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lock2RejectReason {
    NoAnchorableBoundary,
    MomentsRejected,
    NObsSampleLt3,
    HtCountBelowMin,
    MedianMismatch,
}

impl Lock2RejectReason {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NoAnchorableBoundary => "Lock2NoAnchorableBoundary",
            Self::MomentsRejected => "Lock2MomentsRejected",
            Self::NObsSampleLt3 => "Lock2RawSampleBelowMinimum",
            Self::HtCountBelowMin => "Lock2CountBelowMinimum",
            Self::MedianMismatch => "Lock2MedianMismatch",
        }
    }
}

/// Deterministic Lock 2 sub-reason counter breakdown.  Invariant:
/// `total() == lock2_rej`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Lock2RejectBreakdown {
    pub no_anchorable_boundary: usize,
    pub moments_rejected: usize,
    pub n_obs_sample_lt_3: usize,
    pub ht_count_below_min: usize,
    pub median_mismatch: usize,
}

impl Lock2RejectBreakdown {
    pub fn record(&mut self, reason: Lock2RejectReason) {
        match reason {
            Lock2RejectReason::NoAnchorableBoundary => {
                self.no_anchorable_boundary = self.no_anchorable_boundary.saturating_add(1);
            }
            Lock2RejectReason::MomentsRejected => {
                self.moments_rejected = self.moments_rejected.saturating_add(1);
            }
            Lock2RejectReason::NObsSampleLt3 => {
                self.n_obs_sample_lt_3 = self.n_obs_sample_lt_3.saturating_add(1);
            }
            Lock2RejectReason::HtCountBelowMin => {
                self.ht_count_below_min = self.ht_count_below_min.saturating_add(1);
            }
            Lock2RejectReason::MedianMismatch => {
                self.median_mismatch = self.median_mismatch.saturating_add(1);
            }
        }
    }

    pub fn merge(&mut self, other: &Self) {
        self.no_anchorable_boundary = self
            .no_anchorable_boundary
            .saturating_add(other.no_anchorable_boundary);
        self.moments_rejected = self.moments_rejected.saturating_add(other.moments_rejected);
        self.n_obs_sample_lt_3 = self
            .n_obs_sample_lt_3
            .saturating_add(other.n_obs_sample_lt_3);
        self.ht_count_below_min = self
            .ht_count_below_min
            .saturating_add(other.ht_count_below_min);
        self.median_mismatch = self.median_mismatch.saturating_add(other.median_mismatch);
    }

    pub fn total(&self) -> usize {
        self.no_anchorable_boundary
            .saturating_add(self.moments_rejected)
            .saturating_add(self.n_obs_sample_lt_3)
            .saturating_add(self.ht_count_below_min)
            .saturating_add(self.median_mismatch)
    }
}

struct VerifyCoreResult {
    pub(super) results: Vec<Result<JoinVerification>>,
    verify_wall_ms: u64,
    top5_slow: Vec<(usize, u64, usize)>,
    pub(super) filtered_repeat_keys: usize,
    subsampled_cands: usize,
    lock1_pass: usize,
    lock1_structural_rej: usize,
    lock2_pass: usize,
    lock2_rej: usize,
    lock2_breakdown: Lock2RejectBreakdown,
    lock3_pass: usize,
    lock3_rej: usize,
    lock4_pass: usize,
    lock4_rej: usize,
}

#[allow(clippy::too_many_arguments)]
fn verify_candidates_core(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidates: &[JoinCandidate],
    candidate_offset: usize,
    shared: &VerifySharedContext<'_>,
) -> Result<VerifyCoreResult> {
    let verify_start = std::time::Instant::now();
    let mut timed: Vec<(usize, Result<JoinVerification>, u64)> = pool.install(|| {
        candidates
            .par_iter()
            .enumerate()
            .map(|(idx, cand)| {
                let orig_idx = candidate_offset.saturating_add(idx);
                let t0 = std::time::Instant::now();
                let res = verify_join_with_index(seeds, pe, sr, uniq, calib, cand, Some(shared));
                (orig_idx, res, t0.elapsed().as_millis() as u64)
            })
            .collect()
    });
    let verify_wall_ms = verify_start.elapsed().as_millis() as u64;
    timed.sort_unstable_by_key(|(idx, _, _)| *idx);
    let mut results: Vec<Result<JoinVerification>> = Vec::with_capacity(timed.len());
    let mut slow: Vec<(usize, u64, usize)> = Vec::with_capacity(timed.len());
    let mut filtered_repeat_keys = 0usize;
    let mut subsampled_cands = 0usize;
    for (idx, res, elapsed_ms) in timed {
        if let Ok(ver) = &res {
            if let Some(reason) = ver.lock2_reason {
                let (t, n_exp, n_min, e_cross) = match &ver.moments {
                    Some(m) => (m.t, m.n_exp, m.n_min, m.e_cross),
                    None => (f64::NAN, f64::NAN, 0, f64::NAN),
                };
                let median_l_obs = ver.median_l_obs.unwrap_or(f64::NAN);
                tracing::info!(
                    "[FASTBACT_V2_S2_LOCK2_REJ] cand={} src={:?} dst={:?} reason={} gap={} g_eff={:.1} t={:.1} n_obs_sample={} n_obs_gate={} n_exp={:.2} n_min={} median_l_obs={:.2} e_cross={:.2}",
                    idx,
                    ver.candidate.source_end,
                    ver.candidate.target_end,
                    reason.as_str(),
                    ver.candidate.gap,
                    ver.g_eff,
                    t,
                    ver.n_obs,
                    ver.n_obs_gate,
                    n_exp,
                    n_min,
                    median_l_obs,
                    e_cross
                );
            }
            if !ver.accepted && ver.lock2_reason.is_none() {
                let reason = ver.rejection.unwrap_or("Unknown");
                if rejection_class(reason) == 4 {
                    tracing::info!(
                        "[FASTBACT_V2_S2_LOCK4_REJ] cand={} src={:?} dst={:?} gap={} reason={} window_len={} cand_pairs={} n_obs={} junction_supports={:?} dup_cands={} repeat_exempt={} max_disc_num={} max_disc_den={}",
                        idx,
                        ver.candidate.source_end,
                        ver.candidate.target_end,
                        ver.candidate.gap,
                        reason,
                        ver.window_len,
                        ver.candidate_pairs,
                        ver.n_obs,
                        ver.junction_supports,
                        ver.duplication_candidates,
                        ver.repeat_exemptions,
                        ver.max_disc_num,
                        ver.max_disc_den
                    );
                }
            }
        }
        let (pairs, filtered, subsampled) = match &res {
            Ok(ver) => (
                ver.candidate_pairs_total,
                ver.filtered_repeat_keys,
                ver.subsampled_pairs,
            ),
            Err(_) => (0, 0, false),
        };
        filtered_repeat_keys = filtered_repeat_keys.saturating_add(filtered);
        if subsampled {
            subsampled_cands += 1;
        }
        slow.push((idx, elapsed_ms, pairs));
        results.push(res);
    }
    let mut lock2_breakdown = Lock2RejectBreakdown::default();
    let mut lock3_rej = 0usize;
    let mut lock4_rej = 0usize;
    let mut structural_rej = 0usize;
    for res in &results {
        match res {
            Ok(ver) => {
                if !ver.accepted {
                    if let Some(reason) = ver.lock2_reason {
                        lock2_breakdown.record(reason);
                    } else {
                        let reason = ver.rejection.unwrap_or("Unknown");
                        match rejection_class(reason) {
                            1 => structural_rej += 1,
                            3 => lock3_rej += 1,
                            _ => lock4_rej += 1,
                        }
                    }
                }
            }
            Err(_) => structural_rej += 1,
        }
    }
    let lock2_rej = lock2_breakdown.total();
    let total = results.len();
    let lock1_pass = total.saturating_sub(structural_rej);
    let lock2_pass = lock1_pass.saturating_sub(lock2_rej);
    let lock3_pass = lock2_pass.saturating_sub(lock3_rej);
    let lock4_pass = lock3_pass.saturating_sub(lock4_rej);
    slow.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    slow.truncate(5);
    Ok(VerifyCoreResult {
        results,
        verify_wall_ms,
        top5_slow: slow,
        filtered_repeat_keys,
        subsampled_cands,
        lock1_pass,
        lock1_structural_rej: structural_rej,
        lock2_pass,
        lock2_rej,
        lock2_breakdown,
        lock3_pass,
        lock3_rej,
        lock4_pass,
        lock4_rej,
    })
}

/// Detailed diagnostics for a batch verification round.
#[derive(Clone, Debug, Default)]
pub struct VerifyBatchReport {
    pub verifications: Vec<JoinVerification>,
    pub verify_wall_ms: u64,
    /// Total preparation + per-batch CSR build wall time.
    pub build_ms: u64,
    pub filtered_repeat_keys: usize,
    pub seed_filtered_repeat_keys: usize,
    pub subsampled_cands: usize,
    pub top5_slow: Vec<(usize, u64, usize)>,
    pub lock1_pass: usize,
    pub lock1_rej: usize,
    pub lock2_pass: usize,
    pub lock2_rej: usize,
    pub lock2_breakdown: Lock2RejectBreakdown,
    pub lock3_pass: usize,
    pub lock3_rej: usize,
    pub lock4_pass: usize,
    pub lock4_rej: usize,
    /// Number of deterministic `ValidationIndex` batches executed.
    pub verify_batches: usize,
    /// Maximum unique union-key count across batches (does not double-count
    /// keys shared between batches).
    pub max_batch_union_keys: usize,
    /// Number of oversized singleton candidates validated via chunked
    /// temporary `ValidationIndex` builds.
    pub oversized_singletons: usize,
    /// Maximum physical key count passed to any `ValidationIndex` build.
    pub max_index_build_keys: usize,
}

#[allow(clippy::too_many_arguments)]
fn verify_join_batch_impl(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidates: &[JoinCandidate],
    max_union_keys: usize,
    c1_override: Option<u32>,
    log_round: Option<usize>,
) -> Result<VerifyBatchReport> {
    if candidates.is_empty() {
        if let Some(round) = log_round {
            crate::engine_v2::log_s2_stage_rss("AfterVerifyBuild", round);
            crate::engine_v2::log_s2_stage_rss("AfterVerifyCore", round);
        }
        return Ok(VerifyBatchReport::default());
    }
    let effective_limit = max_union_keys.max(1);
    let build_start = std::time::Instant::now();
    let seed_index = GlobalSeedAnchorIndex::build(seeds);
    let max_record_len = max_record_len_in_pools(pe, sr);
    let posting_cap = validation_posting_cap(seeds, calib, c1_override);
    let mut per_candidate_keys: Vec<Option<Vec<u64>>> = pool.install(|| {
        candidates
            .par_iter()
            .map(|cand| {
                candidate_validation_keys(seeds, pe, uniq, calib, &seed_index, max_record_len, cand)
            })
            .collect()
    });
    let mut needed: FxHashSet<SeedEnd> = FxHashSet::default();
    for cand in candidates {
        needed.insert(cand.source_end);
        needed.insert(cand.target_end);
    }
    let competition_index = RoundCompetitionIndex::build(Some(pool), seeds, pe, uniq, &needed);
    let mut build_duration = build_start.elapsed();

    // Deterministic contiguous partition: `None` candidates add zero keys; a
    // candidate larger than the limit forms its own singleton batch.
    let mut batches: Vec<(usize, usize)> = Vec::new();
    let mut batch_start = 0usize;
    let mut batch_set: FxHashSet<u64> = FxHashSet::default();
    for (i, keys_opt) in per_candidate_keys.iter().enumerate() {
        let new_keys = keys_opt.as_ref().map_or(0, |ks| ks.len());
        if i > batch_start && batch_set.len().saturating_add(new_keys) > effective_limit {
            batches.push((batch_start, i));
            batch_start = i;
            batch_set.clear();
        }
        if let Some(keys) = keys_opt {
            for &key in keys {
                batch_set.insert(key);
            }
        }
    }
    if batch_start < candidates.len() {
        batches.push((batch_start, candidates.len()));
    }
    drop(batch_set);

    let seed_filtered_repeat_keys = seed_index.filtered_repeat_keys;
    let verify_batches = batches.len();
    let mut report = VerifyBatchReport {
        seed_filtered_repeat_keys,
        verify_batches,
        ..VerifyBatchReport::default()
    };
    let mut global_slow: Vec<(usize, u64, usize)> = Vec::new();
    let mut max_batch_union_keys = 0usize;
    let max_index_build_keys_counter = AtomicUsize::new(0);
    for (start, end) in batches {
        let mut union_keys: Vec<u64> = Vec::new();
        for slot in per_candidate_keys.iter_mut().take(end).skip(start) {
            if let Some(keys) = slot.take() {
                union_keys.extend(keys);
            }
        }
        union_keys.sort_unstable();
        union_keys.dedup();
        let union_len = union_keys.len();
        max_batch_union_keys = max_batch_union_keys.max(union_len);
        let validation_index = if union_len > effective_limit {
            report.oversized_singletons = report.oversized_singletons.saturating_add(1);
            drop(union_keys);
            tracing::warn!(
                "[FASTBACT_V2_S2_OVERSIZED_SINGLETON] round={} cand={} union_keys={} limit={} mode=chunked_validation_index",
                log_round.unwrap_or(0),
                start,
                union_len,
                effective_limit
            );
            None
        } else {
            let batch_build_start = std::time::Instant::now();
            let built = pool.install(|| {
                build_validation_index_counted(pe, sr, &union_keys, &max_index_build_keys_counter)
            })?;
            build_duration += batch_build_start.elapsed();
            drop(union_keys);
            Some(built)
        };
        if let Some(round) = log_round {
            crate::engine_v2::log_s2_stage_rss("AfterVerifyBuild", round);
        }
        let validation_source = match &validation_index {
            Some(index) => ValidationSource::Shared(index),
            None => ValidationSource::Chunked {
                max_keys: effective_limit,
            },
        };
        let shared = VerifySharedContext {
            validation: validation_source,
            seed_index: &seed_index,
            competition_index: &competition_index,
            posting_cap,
            max_record_len,
            max_index_build_keys: &max_index_build_keys_counter,
        };
        let core = verify_candidates_core(
            pool,
            seeds,
            pe,
            sr,
            uniq,
            calib,
            &candidates[start..end],
            start,
            &shared,
        )?;
        drop(validation_index);
        let VerifyCoreResult {
            results,
            verify_wall_ms,
            top5_slow,
            filtered_repeat_keys,
            subsampled_cands,
            lock1_pass,
            lock1_structural_rej,
            lock2_pass,
            lock2_rej,
            lock2_breakdown,
            lock3_pass,
            lock3_rej,
            lock4_pass,
            lock4_rej,
        } = core;
        for res in results {
            report.verifications.push(res?);
        }
        report.verify_wall_ms = report.verify_wall_ms.saturating_add(verify_wall_ms);
        report.filtered_repeat_keys = report
            .filtered_repeat_keys
            .saturating_add(filtered_repeat_keys);
        report.subsampled_cands = report.subsampled_cands.saturating_add(subsampled_cands);
        report.lock1_pass = report.lock1_pass.saturating_add(lock1_pass);
        report.lock1_rej = report.lock1_rej.saturating_add(lock1_structural_rej);
        report.lock2_pass = report.lock2_pass.saturating_add(lock2_pass);
        report.lock2_rej = report.lock2_rej.saturating_add(lock2_rej);
        report.lock2_breakdown.merge(&lock2_breakdown);
        report.lock3_pass = report.lock3_pass.saturating_add(lock3_pass);
        report.lock3_rej = report.lock3_rej.saturating_add(lock3_rej);
        report.lock4_pass = report.lock4_pass.saturating_add(lock4_pass);
        report.lock4_rej = report.lock4_rej.saturating_add(lock4_rej);
        global_slow.extend(top5_slow);
    }
    global_slow.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    global_slow.truncate(5);
    report.top5_slow = global_slow;
    report.build_ms = build_duration.as_millis() as u64;
    report.max_batch_union_keys = max_batch_union_keys;
    report.max_index_build_keys = max_index_build_keys_counter.load(AtomicOrdering::Relaxed);
    if let Some(round) = log_round {
        crate::engine_v2::log_s2_stage_rss("AfterVerifyCore", round);
    }
    Ok(report)
}

/// Verifies a batch of join candidates with one shared read-only round
/// snapshot (`GlobalSeedAnchorIndex`, Lock 3 endpoint competition index) and
/// deterministic per-batch `ValidationIndex` builds bounded by
/// [`VALIDATION_BATCH_MAX_UNION_KEYS`].
pub fn verify_join_batch(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidates: &[JoinCandidate],
) -> Result<VerifyBatchReport> {
    verify_join_batch_with_key_limit(
        pool,
        seeds,
        pe,
        sr,
        uniq,
        calib,
        candidates,
        VALIDATION_BATCH_MAX_UNION_KEYS,
    )
}

/// Same as [`verify_join_batch`] with an explicit per-batch unique union-key
/// ceiling.
#[allow(clippy::too_many_arguments)]
pub fn verify_join_batch_with_key_limit(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidates: &[JoinCandidate],
    max_union_keys: usize,
) -> Result<VerifyBatchReport> {
    verify_join_batch_impl(
        pool,
        seeds,
        pe,
        sr,
        uniq,
        calib,
        candidates,
        max_union_keys,
        None,
        None,
    )
}

// ---------------------------------------------------------------------------
// Round execution, deterministic commit and island reclamation
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct S2Config {
    pub num_rounds: usize,
    pub min_calib_pairs: usize,
    pub local: LocalExtensionConfig,
    /// Phase-S1 calibrated haploid depth C1 when available (`manifest.c1`);
    /// used by Lock 4 validation posting-cap estimation.
    pub s1_c1: Option<u32>,
}

impl Default for S2Config {
    fn default() -> Self {
        Self {
            num_rounds: PRODUCTION_ROUNDS,
            min_calib_pairs: DEFAULT_MIN_CALIB_PAIRS,
            local: LocalExtensionConfig::default(),
            s1_c1: None,
        }
    }
}

impl S2Config {
    pub fn for_tests() -> Self {
        Self {
            num_rounds: PRODUCTION_ROUNDS,
            min_calib_pairs: 20,
            local: LocalExtensionConfig::for_tests(),
            s1_c1: None,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct RoundDiagnostics {
    pub round: usize,
    pub endpoints: usize,
    pub recruited_pairs: u64,
    pub walks_ok: u64,
    pub max_k_loc: usize,
    pub stop_counts: StopReasonCounts,
    pub accepted_joins: usize,
    pub accepted_reciprocal: usize,
    pub accepted_onesided: usize,
    pub circles_closed: usize,
    pub calibratable: bool,
    pub mu: f64,
    pub sigma: f64,
    pub rho: f64,
    pub eligible_calib_pairs: usize,
    pub lock1_rejections: usize,
    pub lock2_rejections: usize,
    pub lock2_breakdown: Lock2RejectBreakdown,
    pub anchored_pairs_admitted: u64,
    pub repeat_tail_anchors_rejected: u64,
    pub anchor_resolved_branches: u64,
    pub tip_resolved_branches: u64,
    pub bubble_resolved_branches: u64,
    pub graph_cache_evictions: u64,
    pub lock3_rejections: usize,
    pub lock4_rejections: usize,
    pub lock4_duplication_rejections: usize,
    pub lock4_repeat_exemptions: usize,
    pub vmhwm_mib: f64,
}

#[derive(Clone, Debug)]
pub struct S2Outcome {
    pub seeds: Vec<SeedSeq>,
    pub reclaimed_islands: usize,
    pub remaining_islands: Vec<SeedSeq>,
    pub rounds: Vec<RoundDiagnostics>,
}

impl S2Outcome {
    pub fn walks_ok(&self) -> u64 {
        self.rounds.iter().map(|r| r.walks_ok).sum()
    }
}

#[derive(Clone, Debug)]
struct VerifiedJoin {
    pub(super) candidate: JoinCandidate,
    min_support: u64,
    residual: f64,
    pub(super) junction_supports: Vec<u32>,
    closure_support: u32,
}

fn canonical_linear_seq(seq: &[u8]) -> Vec<u8> {
    let rc = reverse_complement_ascii(seq);
    if rc < seq.to_vec() {
        rc
    } else {
        seq.to_vec()
    }
}

fn canonical_circle_seq(seq: &[u8]) -> Vec<u8> {
    let rc = reverse_complement_ascii(seq);
    let a = minimal_rotation(seq);
    let b = minimal_rotation(&rc);
    if a <= b {
        a
    } else {
        b
    }
}

fn other_side(side: TerminusSide) -> TerminusSide {
    match side {
        TerminusSide::Left => TerminusSide::Right,
        TerminusSide::Right => TerminusSide::Left,
    }
}

fn opposite_end(end: SeedEnd) -> SeedEnd {
    SeedEnd::new(end.seed_id, other_side(end.side))
}

fn join_oriented_bridge(
    join: &VerifiedJoin,
    from: SeedEnd,
    gap: i64,
) -> Option<(SeedEnd, Vec<u8>)> {
    if join.candidate.source_end == from {
        Some((join.candidate.target_end, join.candidate.bridge.clone()))
    } else if join.candidate.target_end == from {
        let bridge = if gap > 0 {
            reverse_complement_ascii(&join.candidate.bridge)
        } else {
            Vec::new()
        };
        Some((join.candidate.source_end, bridge))
    } else {
        None
    }
}

#[allow(clippy::type_complexity)]
fn commit_components(
    seeds: &[SeedSeq],
    selected: &[VerifiedJoin],
) -> Result<(Vec<SeedSeq>, usize, usize, usize, usize, usize, usize)> {
    if selected.is_empty() {
        return Ok((seeds.to_vec(), 0, 0, 0, 0, 0, 0));
    }
    let mut incident: FxHashMap<SeedEnd, Vec<usize>> = FxHashMap::default();
    for (idx, join) in selected.iter().enumerate() {
        incident
            .entry(join.candidate.source_end)
            .or_default()
            .push(idx);
        incident
            .entry(join.candidate.target_end)
            .or_default()
            .push(idx);
    }
    // Seed-node connected components over selected joins.
    let mut seed_adj: FxHashMap<u32, Vec<usize>> = FxHashMap::default();
    for (idx, join) in selected.iter().enumerate() {
        seed_adj
            .entry(join.candidate.source_end.seed_id)
            .or_default()
            .push(idx);
        if join.candidate.target_end.seed_id != join.candidate.source_end.seed_id {
            seed_adj
                .entry(join.candidate.target_end.seed_id)
                .or_default()
                .push(idx);
        }
    }
    let mut visited_seeds: FxHashSet<u32> = FxHashSet::default();
    let mut seed_ids_sorted: Vec<u32> = seed_adj.keys().copied().collect();
    seed_ids_sorted.sort_unstable();
    let mut committed: Vec<SeedSeq> = Vec::new();
    let mut consumed: FxHashSet<u32> = FxHashSet::default();
    let mut accepted_join_count = 0usize;
    let mut accepted_reciprocal = 0usize;
    let mut accepted_onesided = 0usize;
    let mut circles_closed = 0usize;
    let mut rejected_components = 0usize;
    let mut merged_contigs = 0usize;
    for start_seed in seed_ids_sorted {
        if visited_seeds.contains(&start_seed) {
            continue;
        }
        let mut stack: Vec<u32> = vec![start_seed];
        let mut component_seeds: Vec<u32> = Vec::new();
        let mut component_join_set: FxHashSet<usize> = FxHashSet::default();
        visited_seeds.insert(start_seed);
        while let Some(sid) = stack.pop() {
            component_seeds.push(sid);
            if let Some(js) = seed_adj.get(&sid) {
                for &j in js {
                    component_join_set.insert(j);
                    let other_id = if selected[j].candidate.source_end.seed_id == sid {
                        selected[j].candidate.target_end.seed_id
                    } else {
                        selected[j].candidate.source_end.seed_id
                    };
                    if visited_seeds.insert(other_id) {
                        stack.push(other_id);
                    }
                }
            }
        }
        component_seeds.sort_unstable();
        let component_joins: Vec<usize> = component_join_set.into_iter().collect();
        if component_seeds.len() == 1 {
            let sid = component_seeds[0];
            let Some(seed) = find_seed_ref(seeds, sid) else {
                rejected_components += 1;
                continue;
            };
            if component_joins.len() != 1 {
                rejected_components += 1;
                continue;
            }
            let join = &selected[component_joins[0]];
            if join.candidate.source_end.seed_id != sid
                || join.candidate.target_end.seed_id != sid
                || join.candidate.source_end.side == join.candidate.target_end.side
            {
                rejected_components += 1;
                continue;
            }
            let a_seq = oriented_seed_sequence(seed, join.candidate.source_end);
            let gap = join.candidate.gap;
            let circle_seq = if gap > 0 {
                let mut s = a_seq;
                s.extend_from_slice(&join.candidate.bridge);
                s
            } else if gap == 0 {
                a_seq
            } else {
                let period_i = a_seq.len() as i64 + gap;
                if period_i <= 0 || period_i as usize > a_seq.len() {
                    rejected_components += 1;
                    continue;
                }
                a_seq[..period_i as usize].to_vec()
            };
            if circle_seq.is_empty() {
                rejected_components += 1;
                continue;
            }
            let junction_min = join.junction_supports.iter().copied().min().unwrap_or(1);
            let closure_support = join.closure_support.min(junction_min.max(1)).max(1);
            committed.push(SeedSeq::new(
                seed.id,
                circle_seq,
                true,
                closure_support,
                seed.k_origin,
                seed.c1_origin,
            ));
            consumed.insert(sid);
            accepted_join_count += 1;
            if join.candidate.one_sided {
                accepted_onesided += 1;
            } else {
                accepted_reciprocal += 1;
            }
            circles_closed += 1;
            merged_contigs += 1;
            continue;
        }
        // Multi-node component: require a simple path (edges = nodes - 1).
        if component_joins.len() != component_seeds.len() - 1 {
            // Multi-node cycle (or inconsistent multigraph).
            rejected_components += 1;
            continue;
        }
        let mut start_node: Option<u32> = None;
        for &sid in &component_seeds {
            let deg = seed_adj.get(&sid).map(|v| v.len()).unwrap_or(0);
            if deg == 1 {
                start_node = Some(sid);
                break;
            }
        }
        let Some(start_id) = start_node else {
            rejected_components += 1;
            continue;
        };
        let start_seed = match find_seed_ref(seeds, start_id) {
            Some(s) => s,
            None => {
                rejected_components += 1;
                continue;
            }
        };
        let first_join_idx = seed_adj.get(&start_id).and_then(|v| v.first().copied());
        let Some(first_join_idx) = first_join_idx else {
            rejected_components += 1;
            continue;
        };
        let first_join = &selected[first_join_idx];
        let start_endpoint = if first_join.candidate.source_end.seed_id == start_id {
            first_join.candidate.source_end
        } else {
            first_join.candidate.target_end
        };
        let mut merged = oriented_seed_sequence(start_seed, start_endpoint);
        let mut consumed_seed_ids: Vec<u32> = vec![start_id];
        let mut used_joins: FxHashSet<usize> = FxHashSet::default();
        let mut current_seed_id = start_id;
        let mut current_join_endpoint = start_endpoint;
        let mut valid_path = true;
        let mut join_closure = u32::MAX;
        loop {
            let incident_list = match incident.get(&current_join_endpoint) {
                Some(v) => v,
                None => {
                    valid_path = false;
                    break;
                }
            };
            let join_idx = incident_list
                .iter()
                .copied()
                .find(|j| !used_joins.contains(j));
            let Some(join_idx) = join_idx else {
                valid_path = false;
                break;
            };
            if used_joins.contains(&join_idx) {
                valid_path = false;
                break;
            }
            used_joins.insert(join_idx);
            let join = &selected[join_idx];
            if join.candidate.source_end == current_join_endpoint
                && join.candidate.target_end == current_join_endpoint
            {
                valid_path = false;
                break;
            }
            let Some((next_endpoint, bridge)) =
                join_oriented_bridge(join, current_join_endpoint, join.candidate.gap)
            else {
                valid_path = false;
                break;
            };
            if next_endpoint == current_join_endpoint {
                valid_path = false;
                break;
            }
            let next_seed_id = next_endpoint.seed_id;
            if consumed_seed_ids.contains(&next_seed_id) {
                valid_path = false;
                break;
            }
            let Some(next_seed) = find_seed_ref(seeds, next_seed_id) else {
                valid_path = false;
                break;
            };
            let inward = inward_seed_sequence(next_seed, next_endpoint);
            if join.candidate.gap > 0 {
                merged.extend_from_slice(&bridge);
                merged.extend_from_slice(&inward);
            } else if join.candidate.gap == 0 {
                merged.extend_from_slice(&inward);
            } else {
                let overlap = match join.candidate.gap.checked_neg() {
                    Some(v) if v > 0 => v as usize,
                    _ => {
                        valid_path = false;
                        break;
                    }
                };
                if overlap >= inward.len() {
                    valid_path = false;
                    break;
                }
                merged.extend_from_slice(&inward[overlap..]);
            }
            consumed_seed_ids.push(next_seed_id);
            join_closure = join_closure.min(join.closure_support.max(1));
            let free_endpoint = opposite_end(next_endpoint);
            if incident
                .get(&free_endpoint)
                .is_some_and(|v| v.iter().any(|j| !used_joins.contains(j)))
            {
                current_seed_id = next_seed_id;
                current_join_endpoint = free_endpoint;
                continue;
            }
            let _ = current_seed_id;
            break;
        }
        if !valid_path
            || used_joins.len() != component_joins.len()
            || consumed_seed_ids.len() != component_seeds.len()
        {
            rejected_components += 1;
            continue;
        }
        let mut closure_support = if join_closure == u32::MAX {
            1
        } else {
            join_closure.max(1)
        };
        let mut k_origin = 0usize;
        let mut c1_origin = u32::MAX;
        for &sid in &consumed_seed_ids {
            if let Some(s) = find_seed_ref(seeds, sid) {
                closure_support = closure_support.min(s.closure_support.max(1)).max(1);
                k_origin = k_origin.max(s.k_origin);
                c1_origin = c1_origin.min(s.c1_origin);
            }
            consumed.insert(sid);
        }
        if c1_origin == u32::MAX {
            c1_origin = 0;
        }
        committed.push(SeedSeq::new(
            consumed_seed_ids[0],
            merged,
            false,
            closure_support,
            k_origin,
            c1_origin,
        ));
        accepted_join_count += used_joins.len();
        for &join_idx in &used_joins {
            if selected[join_idx].candidate.one_sided {
                accepted_onesided += 1;
            } else {
                accepted_reciprocal += 1;
            }
        }
        merged_contigs += 1;
    }
    // Keep unconsumed seeds byte-identical, then append committed components in
    // deterministic canonical order and assign dense IDs.
    let mut final_seeds: Vec<SeedSeq> = Vec::new();
    for seed in seeds {
        if !consumed.contains(&seed.id) {
            final_seeds.push(seed.clone());
        }
    }
    committed.sort_by(|a, b| {
        let ca = if a.is_circular {
            canonical_circle_seq(&a.seq)
        } else {
            canonical_linear_seq(&a.seq)
        };
        let cb = if b.is_circular {
            canonical_circle_seq(&b.seq)
        } else {
            canonical_linear_seq(&b.seq)
        };
        (std::cmp::Reverse(a.seq.len()), ca, a.is_circular).cmp(&(
            std::cmp::Reverse(b.seq.len()),
            cb,
            b.is_circular,
        ))
    });
    final_seeds.extend(committed);
    for (idx, s) in final_seeds.iter_mut().enumerate() {
        s.id = idx as u32;
    }
    let _ = rejected_components;
    debug_assert_eq!(
        accepted_reciprocal.saturating_add(accepted_onesided),
        accepted_join_count
    );
    Ok((
        final_seeds,
        accepted_join_count,
        accepted_reciprocal,
        accepted_onesided,
        circles_closed,
        rejected_components,
        merged_contigs,
    ))
}

fn canonical_31_keys_of_seq(seq: &[u8], circular: bool) -> Vec<u64> {
    let mut keys: Vec<u64> = Vec::new();
    if circular && !seq.is_empty() {
        let len = seq.len();
        let ext: Vec<u8> = (0..len + 30).map(|i| seq[i % len]).collect();
        scan_canonical_31(&ext, |start, key, _| {
            if start < len {
                keys.push(key);
            }
        });
    } else {
        scan_canonical_31(seq, |_, key, _| keys.push(key));
    }
    keys.sort_unstable();
    keys.dedup();
    keys
}

fn circle_contains(haystack: &[u8], needle: &[u8], needle_rc: &[u8]) -> bool {
    if haystack.is_empty() || needle.is_empty() {
        return false;
    }
    let need_len = haystack.len() + needle.len().min(haystack.len());
    let mut text = Vec::with_capacity(need_len);
    while text.len() < need_len {
        text.extend_from_slice(haystack);
    }
    let text = &text[..need_len.min(text.len())];
    let _n = needle.len();
    let matches = |pat: &[u8]| -> bool {
        if pat.len() > text.len() {
            return false;
        }
        (0..=(text.len() - pat.len())).any(|i| &text[i..i + pat.len()] == pat)
    };
    matches(needle) || matches(needle_rc)
}

fn linear_contains(haystack: &[u8], needle: &[u8], needle_rc: &[u8]) -> bool {
    if needle.len() > haystack.len() {
        return false;
    }
    (0..=(haystack.len() - needle.len())).any(|i| {
        &haystack[i..i + needle.len()] == needle || &haystack[i..i + needle.len()] == needle_rc
    })
}

fn reclaim_islands(final_seeds: &[SeedSeq], islands: &[SeedSeq]) -> (Vec<SeedSeq>, Vec<SeedSeq>) {
    if islands.is_empty() {
        return (final_seeds.to_vec(), Vec::new());
    }
    // Freeze within-reserve occurrence counts before the first reclamation.
    let mut frozen_counts: FxHashMap<u64, u64> = FxHashMap::default();
    for island in islands {
        if island.seq.len() < 31 {
            continue;
        }
        let keys = canonical_31_keys_of_seq(&island.seq, false);
        let _ = keys;
        scan_canonical_31(&island.seq, |_, key, _| {
            *frozen_counts.entry(key).or_insert(0) += 1;
        });
        if island.is_circular && !island.seq.is_empty() {
            let len = island.seq.len();
            let ext: Vec<u8> = (0..len + 30).map(|i| island.seq[i % len]).collect();
            scan_canonical_31(&ext, |start, key, _| {
                if start < len {
                    *frozen_counts.entry(key).or_insert(0) += 1;
                }
            });
        }
    }
    // Processing order: descending length, ascending canonical sequence.
    let mut order: Vec<usize> = (0..islands.len()).collect();
    order.sort_by(|&ia, &ib| {
        let a = &islands[ia];
        let b = &islands[ib];
        (
            std::cmp::Reverse(a.seq.len()),
            canonical_linear_seq(&a.seq),
            a.id,
        )
            .cmp(&(
                std::cmp::Reverse(b.seq.len()),
                canonical_linear_seq(&b.seq),
                b.id,
            ))
    });
    let mut covered: FxHashSet<u64> = FxHashSet::default();
    let mut accepted_seqs: Vec<(Vec<u8>, bool)> = Vec::new();
    for seed in final_seeds {
        for k in canonical_31_keys_of_seq(&seed.seq, seed.is_circular) {
            covered.insert(k);
        }
        accepted_seqs.push((seed.seq.clone(), seed.is_circular));
    }
    let mut reclaimed: Vec<SeedSeq> = Vec::new();
    let mut rejected: Vec<SeedSeq> = Vec::new();
    for idx in order {
        let island = &islands[idx];
        if island.seq.len() < 31 {
            rejected.push(island.clone());
            continue;
        }
        let distinct_keys = canonical_31_keys_of_seq(&island.seq, false);
        if distinct_keys.is_empty() {
            rejected.push(island.clone());
            continue;
        }
        let total = distinct_keys.len() as u64;
        let covered_count = distinct_keys
            .iter()
            .filter(|k| covered.contains(*k))
            .count() as u64;
        if covered_count * 10 >= total * 9 {
            rejected.push(island.clone());
            continue;
        }
        let rc = reverse_complement_ascii(&island.seq);
        let mut contained = false;
        for (seq, circ) in &accepted_seqs {
            let hit = if *circ {
                circle_contains(seq, &island.seq, &rc)
            } else {
                linear_contains(seq, &island.seq, &rc)
            };
            if hit {
                contained = true;
                break;
            }
        }
        if contained {
            rejected.push(island.clone());
            continue;
        }
        let unique_count = distinct_keys
            .iter()
            .filter(|k| frozen_counts.get(*k) == Some(&1))
            .count() as u64;
        if unique_count * 10 < total * 9 {
            rejected.push(island.clone());
            continue;
        }
        let mut rec = island.clone();
        rec.is_circular = false;
        rec.id = (final_seeds.len() + reclaimed.len()) as u32;
        for k in &distinct_keys {
            covered.insert(*k);
        }
        accepted_seqs.push((rec.seq.clone(), false));
        reclaimed.push(rec);
    }
    let mut out = final_seeds.to_vec();
    for rec in &reclaimed {
        out.push(rec.clone());
    }
    for (i, s) in out.iter_mut().enumerate() {
        s.id = i as u32;
    }
    (out, rejected)
}

/// Runs the exact three immutable-snapshot S2 rounds, commits deterministic
/// components, and reclaims eligible `500..=999 bp` islands after round three.
pub fn run_s2_rounds(
    pool: &rayon::ThreadPool,
    mut seeds: Vec<SeedSeq>,
    islands: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    cfg: &S2Config,
) -> Result<S2Outcome> {
    let mut rounds: Vec<RoundDiagnostics> = Vec::new();
    let mut minimizer_cache = PersistentMinimizerCache::new();
    for round in 1..=cfg.num_rounds {
        let mut diag = RoundDiagnostics {
            round,
            ..RoundDiagnostics::default()
        };
        let active_endpoints = seeds
            .iter()
            .filter(|s| !s.is_circular && s.seq.len() >= MIN_TRUSTED_SEED_LEN)
            .count()
            .saturating_mul(2);
        diag.endpoints = active_endpoints;
        let uniq = SeedUniqIndex::build(&seeds)?;
        let dock = SeedDockIndex::build_from_uniq(&seeds, &uniq)?;
        let calib_opt =
            calibrate_insert_with_pool(Some(pool), pe, &seeds, &uniq, cfg.min_calib_pairs)?;
        let Some(calib) = calib_opt else {
            diag.calibratable = false;
            tracing::info!(
                "[FASTBACT_V2_S2_VERIFY] round={} candidates={} max_batch_union_keys={} batches={} build_ms={} verify_ms={} verify_wall_ms={} filtered_repeat_keys={} seed_filtered_repeat_keys={} subsampled_cands={} lock1_pass={} lock1_rej={} lock2_pass={} lock2_rej={} lock2_no_anchor={} lock2_moments={} lock2_raw_lt3={} lock2_ht_min={} lock2_med_mis={} lock3_pass={} lock3_rej={} lock4_pass={} lock4_rej={} accepted={} accepted_joins={} accepted_reciprocal={} accepted_onesided={} circles_closed={} merged_contigs={} top5_slow={:?}",
                round,
                0usize,
                0usize,
                0usize,
                0u64,
                0u64,
                0u64,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                Vec::<(usize, u64, usize)>::new()
            );
            diag.vmhwm_mib = crate::engine_v2::vmhwm_mib();
            rounds.push(diag);
            tracing::info!(
                "[FASTBACT_V2_S2_ROUND_EARLY_STOP] round={} reason={} accepted_joins=0",
                round,
                "calibration_unavailable"
            );
            break;
        };
        diag.calibratable = true;
        diag.mu = calib.mu;
        diag.sigma = calib.sigma;
        diag.rho = calib.rho;
        diag.eligible_calib_pairs = calib.eligible_pairs;
        crate::engine_v2::log_s2_stage_rss("AfterCalib", round);
        let terminal_keys = crate::engine_v2::local_index::terminal_minimizer_keys_calibrated(
            &seeds,
            calib.mu,
            calib.sigma,
        );
        let _ = pool.install(|| {
            minimizer_cache.ensure_keys(pe, sr, &terminal_keys, MINIMIZER_MAX_FREQUENCY)
        })?;
        drop(terminal_keys);
        let ext = run_local_extension_round_with_cache(
            pool,
            &seeds,
            pe,
            sr,
            &mut minimizer_cache,
            &uniq,
            &dock,
            &cfg.local,
            Some((calib.mu, calib.sigma)),
        )?;
        diag.endpoints = ext.outcomes.len();
        diag.recruited_pairs = ext.outcomes.iter().map(|o| o.recruited_pairs as u64).sum();
        diag.walks_ok = ext.walks_ok();
        diag.max_k_loc = ext.outcomes.iter().map(|o| o.max_k_loc).max().unwrap_or(0);
        diag.stop_counts = ext.stop_counts.clone();
        diag.anchored_pairs_admitted = ext.anchored_pairs_admitted;
        diag.repeat_tail_anchors_rejected = ext.repeat_tail_anchors_rejected;
        diag.anchor_resolved_branches = ext.anchor_resolved_branches;
        diag.tip_resolved_branches = ext.tip_resolved_branches;
        diag.bubble_resolved_branches = ext.bubble_resolved_branches;
        diag.graph_cache_evictions = ext.graph_cache_evictions;
        crate::engine_v2::log_s2_stage_rss("AfterExtend", round);
        // `dock` and the cross-round minimizer CSR cache are dead once local
        // extension completes; release both before Lock 1/verify so they never
        // overlap the ValidationIndex peak.  The cache is rebuilt
        // deterministically (identical posting union) on the next round.
        drop(dock);
        minimizer_cache = PersistentMinimizerCache::new();

        // Lock 1: reciprocal pairing plus strictly exclusive one-sided promotion.
        let (candidates, lock1_rejections) = pair_lock1_proposals(&ext.outcomes);
        diag.lock1_rejections = diag.lock1_rejections.saturating_add(lock1_rejections);
        let candidate_count = candidates.len();
        let verify_report = verify_join_batch_impl(
            pool,
            &seeds,
            pe,
            sr,
            &uniq,
            &calib,
            &candidates,
            VALIDATION_BATCH_MAX_UNION_KEYS,
            cfg.s1_c1,
            Some(round),
        )?;
        let VerifyBatchReport {
            verifications: verification_results,
            verify_wall_ms,
            build_ms,
            filtered_repeat_keys,
            seed_filtered_repeat_keys,
            subsampled_cands,
            top5_slow,
            lock1_pass,
            lock2_pass,
            lock2_rej,
            lock2_breakdown,
            lock3_pass,
            lock3_rej,
            lock4_pass,
            lock4_rej,
            verify_batches,
            max_batch_union_keys,
            oversized_singletons,
            max_index_build_keys,
            ..
        } = verify_report;
        let verify_ms = verify_wall_ms;
        tracing::info!(
            "[FASTBACT_V2_S2_VERIFY_START] round={} candidates={} max_batch_union_keys={} oversized_singletons={} max_index_build_keys={} batches={} build_ms={}",
            round,
            candidate_count,
            max_batch_union_keys,
            oversized_singletons,
            max_index_build_keys,
            verify_batches,
            build_ms
        );
        debug_assert_eq!(lock2_breakdown.total(), lock2_rej);
        diag.lock2_breakdown = lock2_breakdown;
        diag.lock2_rejections = diag.lock2_breakdown.total();
        let mut verified_joins: Vec<VerifiedJoin> = Vec::new();
        for ver in verification_results {
            if !ver.accepted {
                if let Some(reason) = ver.lock2_reason {
                    debug_assert_eq!(ver.rejection, Some(reason.as_str()));
                    continue;
                }
                let reason = ver.rejection.unwrap_or("Unknown");
                match rejection_class(reason) {
                    1 => diag.lock1_rejections += 1,
                    3 => diag.lock3_rejections += 1,
                    _ => {
                        diag.lock4_rejections += 1;
                        if reason == "Lock4Duplication" {
                            diag.lock4_duplication_rejections += 1;
                        }
                    }
                }
                continue;
            }
            diag.lock4_repeat_exemptions += ver.repeat_exemptions;
            let residual = match (ver.median_l_obs, ver.moments.as_ref()) {
                (Some(med), Some(m)) => (med - m.e_cross).abs(),
                _ => f64::INFINITY,
            };
            let junction_min = ver
                .junction_supports
                .iter()
                .copied()
                .min()
                .unwrap_or(1)
                .max(1);
            let closure_support = (ver.n_obs.min(junction_min as u64)).max(1) as u32;
            verified_joins.push(VerifiedJoin {
                candidate: ver.candidate,
                min_support: ver.n_obs,
                residual,
                junction_supports: ver.junction_supports,
                closure_support,
            });
        }
        debug_assert_eq!(diag.lock2_breakdown.total(), diag.lock2_rejections);
        // Deterministic acceptance order.
        verified_joins.sort_by(|a, b| {
            b.min_support
                .cmp(&a.min_support)
                .then_with(|| {
                    a.residual
                        .partial_cmp(&b.residual)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| {
                    (a.candidate.source_end, a.candidate.target_end)
                        .cmp(&(b.candidate.source_end, b.candidate.target_end))
                })
                .then_with(|| {
                    canonical_linear_seq(&a.candidate.bridge)
                        .cmp(&canonical_linear_seq(&b.candidate.bridge))
                })
        });
        // Select mutually compatible proposals; endpoints unique.
        let mut selected: Vec<VerifiedJoin> = Vec::new();
        let mut used_endpoints: FxHashSet<SeedEnd> = FxHashSet::default();
        for join in verified_joins
            .iter()
            .filter(|j| j.candidate.source_end.seed_id != j.candidate.target_end.seed_id)
        {
            if used_endpoints.contains(&join.candidate.source_end)
                || used_endpoints.contains(&join.candidate.target_end)
            {
                continue;
            }
            used_endpoints.insert(join.candidate.source_end);
            used_endpoints.insert(join.candidate.target_end);
            selected.push(join.clone());
        }
        let external_endpoints: FxHashSet<SeedEnd> = selected
            .iter()
            .flat_map(|j| [j.candidate.source_end, j.candidate.target_end])
            .collect();
        for join in verified_joins
            .iter()
            .filter(|j| j.candidate.source_end.seed_id == j.candidate.target_end.seed_id)
        {
            let e1 = join.candidate.source_end;
            let e2 = join.candidate.target_end;
            if e1 == e2
                || used_endpoints.contains(&e1)
                || used_endpoints.contains(&e2)
                || external_endpoints.contains(&e1)
                || external_endpoints.contains(&e2)
            {
                continue;
            }
            // Reject self-loop when any other passing external join touches
            // either endpoint.
            if verified_joins.iter().any(|other| {
                other.candidate.source_end.seed_id != other.candidate.target_end.seed_id
                    && [other.candidate.source_end, other.candidate.target_end]
                        .iter()
                        .any(|e| *e == e1 || *e == e2)
            }) {
                continue;
            }
            used_endpoints.insert(e1);
            used_endpoints.insert(e2);
            selected.push(join.clone());
        }

        if selected.is_empty() {
            tracing::info!(
                "[FASTBACT_V2_S2_VERIFY] round={} candidates={} max_batch_union_keys={} batches={} build_ms={} verify_ms={} verify_wall_ms={} filtered_repeat_keys={} seed_filtered_repeat_keys={} subsampled_cands={} lock1_pass={} lock1_rej={} lock2_pass={} lock2_rej={} lock2_no_anchor={} lock2_moments={} lock2_raw_lt3={} lock2_ht_min={} lock2_med_mis={} lock3_pass={} lock3_rej={} lock4_pass={} lock4_rej={} accepted={} accepted_joins={} accepted_reciprocal={} accepted_onesided={} circles_closed={} merged_contigs={} top5_slow={:?}",
                round,
                candidate_count,
                max_batch_union_keys,
                verify_batches,
                build_ms,
                verify_ms,
                verify_wall_ms,
                filtered_repeat_keys,
                seed_filtered_repeat_keys,
                subsampled_cands,
                lock1_pass,
                diag.lock1_rejections,
                lock2_pass,
                lock2_rej,
                diag.lock2_breakdown.no_anchorable_boundary,
                diag.lock2_breakdown.moments_rejected,
                diag.lock2_breakdown.n_obs_sample_lt_3,
                diag.lock2_breakdown.ht_count_below_min,
                diag.lock2_breakdown.median_mismatch,
                lock3_pass,
                lock3_rej,
                lock4_pass,
                lock4_rej,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                top5_slow
            );
            diag.vmhwm_mib = crate::engine_v2::vmhwm_mib();
            rounds.push(diag);
            tracing::info!(
                "[FASTBACT_V2_S2_ROUND_EARLY_STOP] round={} reason={} accepted_joins=0",
                round,
                "selected_empty"
            );
            break;
        }
        let (
            new_seeds,
            accepted_joins,
            accepted_reciprocal,
            accepted_onesided,
            circles_closed,
            _rejected_components,
            merged_contigs,
        ) = commit_components(&seeds, &selected)?;
        debug_assert_eq!(
            accepted_reciprocal.saturating_add(accepted_onesided),
            accepted_joins
        );
        diag.accepted_joins = accepted_joins;
        diag.accepted_reciprocal = accepted_reciprocal;
        diag.accepted_onesided = accepted_onesided;
        diag.circles_closed = circles_closed;
        tracing::info!(
            "[FASTBACT_V2_S2_VERIFY] round={} candidates={} max_batch_union_keys={} batches={} build_ms={} verify_ms={} verify_wall_ms={} filtered_repeat_keys={} seed_filtered_repeat_keys={} subsampled_cands={} lock1_pass={} lock1_rej={} lock2_pass={} lock2_rej={} lock2_no_anchor={} lock2_moments={} lock2_raw_lt3={} lock2_ht_min={} lock2_med_mis={} lock3_pass={} lock3_rej={} lock4_pass={} lock4_rej={} accepted={} accepted_joins={} accepted_reciprocal={} accepted_onesided={} circles_closed={} merged_contigs={} top5_slow={:?}",
            round,
            candidate_count,
            max_batch_union_keys,
            verify_batches,
            build_ms,
            verify_ms,
            verify_wall_ms,
            filtered_repeat_keys,
            seed_filtered_repeat_keys,
            subsampled_cands,
            lock1_pass,
            diag.lock1_rejections,
            lock2_pass,
            lock2_rej,
            diag.lock2_breakdown.no_anchorable_boundary,
            diag.lock2_breakdown.moments_rejected,
            diag.lock2_breakdown.n_obs_sample_lt_3,
            diag.lock2_breakdown.ht_count_below_min,
            diag.lock2_breakdown.median_mismatch,
            lock3_pass,
            lock3_rej,
            lock4_pass,
            lock4_rej,
            lock4_pass,
            accepted_joins,
            accepted_reciprocal,
            accepted_onesided,
            circles_closed,
            merged_contigs,
            top5_slow
        );
        let changed = accepted_joins > 0;
        if changed {
            seeds = new_seeds;
        }
        diag.vmhwm_mib = crate::engine_v2::vmhwm_mib();
        rounds.push(diag);
        if accepted_joins == 0 {
            tracing::info!(
                "[FASTBACT_V2_S2_ROUND_EARLY_STOP] round={} reason={} accepted_joins=0",
                round,
                "accepted_joins_zero"
            );
            break;
        }
    }
    let (final_seeds, remaining_islands) = reclaim_islands(&seeds, islands);
    let reclaimed_islands = final_seeds.len().saturating_sub(seeds.len());
    Ok(S2Outcome {
        seeds: final_seeds,
        reclaimed_islands,
        remaining_islands,
        rounds,
    })
}
