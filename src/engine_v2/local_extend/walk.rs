use super::*;

// Task state and walk
// ---------------------------------------------------------------------------

pub(super) struct TaskRuntime {
    source_end: SeedEnd,
    source_seq: Vec<u8>,
    window_w: usize,
    anchor_window_d: usize,
    repeat_tail_31mers: FxHashSet<u64>,
    pass_count: usize,
    pub(super) recruited_pairs: BTreeSet<u32>,
    pub(super) anchored_pairs: FxHashMap<u32, (bool, bool)>,
    recruited_srs: BTreeSet<u32>,
    admitted_records: FxHashSet<RecordKey>,
    decoded_bases: usize,
    query_records: Vec<RecordKey>,
    new_frontier_records: Vec<RecordKey>,
    pending_query_keys: Vec<u64>,
    new_frontier_keys: BTreeSet<u64>,
    walk_tail: Option<Vec<u8>>,
    last_tail_len: usize,
    evidence_generation: u32,
    stop: Option<StopReason>,
    proposal: Option<DockProposal>,
    max_k_loc: usize,
    escalations: usize,
    de_escalations: usize,
    extension_bases: usize,
    graph_vertices: usize,
    graph_transitions: usize,
    anchored_pairs_admitted: usize,
    repeat_tail_anchors_rejected: usize,
    anchor_resolved_branches: usize,
    tip_resolved_branches: usize,
    bubble_resolved_branches: usize,
    graph_cache_evictions: u64,
    last_retryable_stop: StopReason,
    subsampled_this_pass: bool,
    admitted_new_pairs: usize,
}

impl TaskRuntime {
    fn task_base_arena_bytes(&self) -> usize {
        self.decoded_bases
            .saturating_add(self.recruited_pairs.len().saturating_mul(64))
            .saturating_add(self.anchored_pairs.len().saturating_mul(64))
            .saturating_add(self.admitted_records.len().saturating_mul(32))
            .saturating_add(self.query_records.len().saturating_mul(32))
            .saturating_add(self.walk_tail.as_ref().map_or(0, |t| t.len()))
            .saturating_add(self.pending_query_keys.len().saturating_mul(8))
            .saturating_add(
                self.repeat_tail_31mers
                    .len()
                    .saturating_mul((std::mem::size_of::<u64>() + 16).saturating_mul(2)),
            )
    }

    fn task_arena_bytes(&self, graph: Option<&LocalGraph>) -> usize {
        self.task_base_arena_bytes()
            .saturating_add(graph.map_or(0, |g| g.accounted_bytes()))
    }

    fn task_arena_bytes_with_cache(&self, cache_bytes: usize, new_bytes: usize) -> usize {
        self.task_base_arena_bytes()
            .saturating_add(cache_bytes)
            .saturating_add(new_bytes)
    }
}

fn build_query_sequences(
    task: &TaskRuntime,
    pass: usize,
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
) -> Vec<Vec<u8>> {
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    if pass == 1 {
        let qlen = task.anchor_window_d.max(1).min(task.source_seq.len());
        seqs.push(task.source_seq[task.source_seq.len() - qlen..].to_vec());
        return seqs;
    }
    for &rec in &task.query_records {
        seqs.push(decode_record(rec, pe, sr));
    }
    if let Some(tail) = &task.walk_tail {
        seqs.push(tail.clone());
    }
    seqs
}

#[derive(Clone, Copy, Debug)]
struct PairPlan {
    pair_id: u32,
    add_bytes: usize,
    add_sr: u8,
    is_anchored: bool,
    pe_anchored: bool,
    sr_anchored: bool,
}

fn pair_group_members(pair_id: u32, pe: &PackedPePool, sr: &PackedSuperReadPool) -> Vec<RecordKey> {
    let mut group: Vec<RecordKey> = Vec::with_capacity(3);
    let ord0 = pair_id.saturating_mul(2);
    if (ord0 as usize) < pe.mate_count() {
        group.push(RecordKey::Pe(ord0));
    }
    if ((ord0 + 1) as usize) < pe.mate_count() {
        group.push(RecordKey::Pe(ord0 + 1));
    }
    if let Some(sr_ord) = sr.sr_ord_for_pair(pair_id) {
        group.push(RecordKey::Sr(sr_ord));
    }
    group
}

fn plan_pair_admission(
    pair_id: u32,
    task: &TaskRuntime,
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
) -> PairPlan {
    let mut add_bytes = 0usize;
    let ord0 = pair_id.saturating_mul(2);
    if (ord0 as usize) < pe.mate_count() {
        let rec = RecordKey::Pe(ord0);
        if !task.admitted_records.contains(&rec) {
            add_bytes = add_bytes.saturating_add(pe.mate_len(ord0));
        }
    }
    if ((ord0 + 1) as usize) < pe.mate_count() {
        let rec = RecordKey::Pe(ord0 + 1);
        if !task.admitted_records.contains(&rec) {
            add_bytes = add_bytes.saturating_add(pe.mate_len(ord0 + 1));
        }
    }
    let mut add_sr = 0u8;
    if let Some(sr_ord) = sr.sr_ord_for_pair(pair_id) {
        if !task.recruited_srs.contains(&sr_ord) {
            add_sr = 1;
        }
        let rec = RecordKey::Sr(sr_ord);
        if !task.admitted_records.contains(&rec) {
            add_bytes = add_bytes.saturating_add(sr.sr_len(sr_ord));
        }
    }
    PairPlan {
        pair_id,
        add_bytes,
        add_sr,
        is_anchored: false,
        pe_anchored: false,
        sr_anchored: false,
    }
}

fn admit_pair_plan(
    task: &mut TaskRuntime,
    plan: PairPlan,
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
) {
    task.recruited_pairs.insert(plan.pair_id);
    if plan.is_anchored
        && task
            .anchored_pairs
            .insert(plan.pair_id, (plan.pe_anchored, plan.sr_anchored))
            .is_none()
    {
        task.anchored_pairs_admitted = task.anchored_pairs_admitted.saturating_add(1);
    }
    if let Some(sr_ord) = sr.sr_ord_for_pair(plan.pair_id) {
        task.recruited_srs.insert(sr_ord);
    }
    let group = pair_group_members(plan.pair_id, pe, sr);
    for member in group {
        if task.admitted_records.insert(member) {
            let len = record_len(member, pe, sr);
            task.decoded_bases = task.decoded_bases.saturating_add(len);
            task.new_frontier_records.push(member);
        }
    }
}

fn task_saturated(task: &TaskRuntime, cfg: &LocalExtensionConfig) -> bool {
    let target = SUBSAMPLE_SAFE_TARGET_PAIRS.min(cfg.max_source_pairs);
    task.recruited_pairs.len() >= target
}

fn do_recruitment_pass(
    task: &mut TaskRuntime,
    pass: usize,
    initial_index: &MinimizerIndex,
    extra_indices: &[MinimizerIndex],
    uniq: &SeedUniqIndex,
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    cfg: &LocalExtensionConfig,
) {
    task.admitted_new_pairs = 0;
    if task.stop.is_some() {
        return;
    }
    let pairs_before = task.recruited_pairs.len();
    task.subsampled_this_pass = false;
    let query_seqs = build_query_sequences(task, pass, pe, sr);
    if query_seqs.is_empty() {
        return;
    }
    let query_index = QueryAdmissibilityIndex::build(&query_seqs, cfg.min_recruit_overlap);
    let mut candidates: BTreeSet<RecordKey> = BTreeSet::new();
    for &key in &task.pending_query_keys {
        for &posting in initial_index.query(key) {
            candidates.insert(posting_to_record(posting));
        }
        for extra in extra_indices {
            for &posting in extra.query(key) {
                candidates.insert(posting_to_record(posting));
            }
        }
    }
    let mut eligible_pairs: BTreeSet<u32> = BTreeSet::new();
    #[cfg(debug_assertions)]
    let mut debug_equiv_checked = 0usize;
    for rec in candidates {
        if task.admitted_records.contains(&rec) {
            continue;
        }
        let Some(pair_id) = rec.pair_id(sr) else {
            continue;
        };
        if task.recruited_pairs.contains(&pair_id) {
            continue;
        }
        let cand_seq = decode_record(rec, pe, sr);
        let admissible = query_index.admits(&cand_seq);
        #[cfg(debug_assertions)]
        {
            if debug_equiv_checked < 64 {
                debug_equiv_checked += 1;
                debug_assert_eq!(
                    admissible,
                    candidate_admissible(&query_seqs, &cand_seq, cfg.min_recruit_overlap),
                    "QueryAdmissibilityIndex mismatch on pass {} record {:?}",
                    pass,
                    rec
                );
            }
        }
        if !admissible {
            continue;
        }
        eligible_pairs.insert(pair_id);
    }
    if eligible_pairs.is_empty() {
        return;
    }
    let mut plans: Vec<PairPlan> = Vec::with_capacity(eligible_pairs.len());
    let mut total_new_pairs = 0usize;
    let mut total_new_srs = 0usize;
    let mut total_new_bytes = 0usize;
    for pair_id in eligible_pairs {
        let anchor_info = classify_pair_anchor(
            pair_id,
            task.source_end,
            &task.source_seq,
            uniq,
            task.anchor_window_d,
            &task.repeat_tail_31mers,
            pe,
            sr,
        );
        if anchor_info.class == AnchorClass::RepeatTailOnly {
            task.repeat_tail_anchors_rejected = task.repeat_tail_anchors_rejected.saturating_add(1);
        }
        let mut plan = plan_pair_admission(pair_id, task, pe, sr);
        plan.is_anchored = anchor_info.class == AnchorClass::Anchored;
        plan.pe_anchored = anchor_info.pe_anchored;
        plan.sr_anchored = anchor_info.sr_anchored;
        total_new_pairs = total_new_pairs.saturating_add(1);
        total_new_srs = total_new_srs.saturating_add(plan.add_sr as usize);
        total_new_bytes = total_new_bytes.saturating_add(plan.add_bytes);
        plans.push(plan);
    }
    let exceeding_pair_cap =
        task.recruited_pairs.len().saturating_add(total_new_pairs) > cfg.max_source_pairs;
    let exceeding_sr_cap =
        task.recruited_srs.len().saturating_add(total_new_srs) > cfg.max_sr_records;
    let exceeding_base_cap =
        task.decoded_bases.saturating_add(total_new_bytes) > cfg.max_decoded_bases;
    let estimated_arena = task
        .task_arena_bytes(None)
        .saturating_add(total_new_bytes)
        .saturating_add(total_new_pairs.saturating_mul(96));
    let exceeding_arena_cap = estimated_arena > cfg.max_task_arena_bytes;
    let subsample =
        exceeding_pair_cap || exceeding_sr_cap || exceeding_base_cap || exceeding_arena_cap;
    let pair_limit: usize;
    if subsample {
        task.subsampled_this_pass = true;
        plans.sort_unstable_by_key(|p| (!p.is_anchored, mix64(p.pair_id as u64), p.pair_id));
        let safe_target = SUBSAMPLE_SAFE_TARGET_PAIRS.min(cfg.max_source_pairs);
        pair_limit = safe_target
            .max(task.recruited_pairs.len())
            .min(cfg.max_source_pairs);
    } else {
        pair_limit = cfg.max_source_pairs;
    }
    for plan in plans {
        if task.recruited_pairs.len() >= pair_limit {
            break;
        }
        if plan.add_sr > 0 && task.recruited_srs.len() >= cfg.max_sr_records {
            continue;
        }
        if plan.add_bytes > 0
            && task.decoded_bases.saturating_add(plan.add_bytes) > cfg.max_decoded_bases
        {
            continue;
        }
        let arena_after = task
            .task_arena_bytes(None)
            .saturating_add(plan.add_bytes)
            .saturating_add(96);
        if arena_after > cfg.max_task_arena_bytes {
            continue;
        }
        admit_pair_plan(task, plan, pe, sr);
    }
    task.admitted_new_pairs = task.recruited_pairs.len().saturating_sub(pairs_before);
    // P1-02 / §1.2: gate frontier expansion on the final anchored-pair count
    // after all admissions in this pass (including Pass 1).  Once the anchored
    // floor is met, only admitted anchored-pair members may seed the next
    // pass frontier; unanchored pairs still support walks but never expand
    // into other repeat copies.
    if task.anchored_pairs.len() >= ANCHOR_BRANCH_MIN_SUPPORT as usize {
        let anchored_pairs = &task.anchored_pairs;
        task.new_frontier_records.retain(|rec| {
            rec.pair_id(sr)
                .map_or(false, |pair_id| anchored_pairs.contains_key(&pair_id))
        });
    }
    // Extract all minimizer keys of newly admitted records for the next pass.
    // Saturated tasks will never admit another pair, so do not pay for frontier
    // key extraction (and never schedule a ghost pass) once the safe target is hit.
    if !task_saturated(task, cfg) && !task.new_frontier_records.is_empty() {
        let frontier = task.new_frontier_records.clone();
        for rec in frontier {
            let seq = decode_record(rec, pe, sr);
            for key in extract_minimizer_keys_k21_w15(&seq) {
                task.new_frontier_keys.insert(key);
            }
        }
    }
}

struct WalkOutcome {
    stop: StopReason,
    provisional: Vec<u8>,
    extension_bases: usize,
    max_k_loc: usize,
    escalations: usize,
    de_escalations: usize,
    graph_vertices: usize,
    graph_transitions: usize,
    anchor_resolved_branches: usize,
    tip_resolved_branches: usize,
    bubble_resolved_branches: usize,
    cache_evictions: u64,
    proposal: Option<DockProposal>,
}

/// Invocation-local per-`k` `LocalGraph` cache (`[RT-MA-3]`).  Owned by a
/// single `attempt_walk` call; dropped on return; never persisted across
/// passes/tasks.
struct WalkGraphCache {
    slots: Vec<Option<LocalGraph>>,
    slot_bytes: Vec<usize>,
    total_bytes: usize,
    max_slot_bytes: usize,
    evictions: u64,
}

impl WalkGraphCache {
    fn new(len: usize) -> Self {
        let mut slots: Vec<Option<LocalGraph>> = Vec::with_capacity(len);
        for _ in 0..len {
            slots.push(None);
        }
        Self {
            slots,
            slot_bytes: vec![0usize; len],
            total_bytes: 0,
            max_slot_bytes: 0,
            evictions: 0,
        }
    }

    fn graph(&self, idx: usize) -> &LocalGraph {
        self.slots[idx]
            .as_ref()
            .expect("WalkGraphCache slot must be populated")
    }

    fn evict(&mut self, slot: usize) {
        if slot < self.slots.len() && self.slots[slot].is_some() {
            self.slots[slot] = None;
            let bytes = self.slot_bytes[slot];
            self.slot_bytes[slot] = 0;
            self.total_bytes = self.total_bytes.saturating_sub(bytes);
            self.evictions = self.evictions.saturating_add(1);
        }
    }

    fn select_eviction_victim(&self, idx: usize, active_k_idx: usize) -> Option<usize> {
        let mut best: Option<(usize, usize)> = None;
        for slot in 0..self.slots.len() {
            if slot == idx || slot == active_k_idx || self.slots[slot].is_none() {
                continue;
            }
            let dist = slot.abs_diff(idx);
            match best {
                None => best = Some((dist, slot)),
                Some((best_dist, best_slot)) => {
                    if dist > best_dist || (dist == best_dist && slot < best_slot) {
                        best = Some((dist, slot));
                    }
                }
            }
        }
        best.map(|(_, slot)| slot)
    }

    fn get_or_build(
        &mut self,
        idx: usize,
        active_k_idx: usize,
        k: usize,
        task: &TaskRuntime,
        pe: &PackedPePool,
        sr: &PackedSuperReadPool,
        cfg: &LocalExtensionConfig,
    ) -> Result<(), StopReason> {
        if self.slots[idx].is_some() {
            return Ok(());
        }
        let base_bytes = task.task_arena_bytes(None);
        // P1-04: reject excessive task base usage outright before attempting
        // any allocation or eviction.
        if base_bytes > cfg.max_task_arena_bytes {
            return Err(StopReason::ScratchLimit);
        }
        // Pre-evict deterministically (inactive farthest-from-`idx` / lowest
        // tie, then `active_k_idx`) using a conservative estimate before
        // calling build_local_graph with the remaining budget.
        let est_bytes = self
            .max_slot_bytes
            .max(task.recruited_pairs.len().saturating_mul(64));
        while base_bytes
            .saturating_add(self.total_bytes)
            .saturating_add(est_bytes)
            > cfg.max_task_arena_bytes
        {
            let Some(victim) = self.select_eviction_victim(idx, active_k_idx) else {
                break;
            };
            self.evict(victim);
        }
        if base_bytes
            .saturating_add(self.total_bytes)
            .saturating_add(est_bytes)
            > cfg.max_task_arena_bytes
            && active_k_idx != idx
            && self.slots[active_k_idx].is_some()
        {
            self.evict(active_k_idx);
        }
        let remaining = cfg
            .max_task_arena_bytes
            .saturating_sub(base_bytes)
            .saturating_sub(self.total_bytes);
        let new_graph = match build_local_graph(k, task, pe, sr, cfg, remaining) {
            Ok(graph) => graph,
            Err(StopReason::ScratchLimit) if self.total_bytes > 0 => {
                // A cached graph occupied part of the budget.  Evict every
                // remaining cached slot deterministically and retry exactly
                // once with the cache-free remaining budget.
                loop {
                    if let Some(victim) = self.select_eviction_victim(idx, active_k_idx) {
                        self.evict(victim);
                        continue;
                    }
                    if active_k_idx != idx && self.slots[active_k_idx].is_some() {
                        self.evict(active_k_idx);
                        continue;
                    }
                    break;
                }
                let retry_remaining = cfg.max_task_arena_bytes.saturating_sub(base_bytes);
                build_local_graph(k, task, pe, sr, cfg, retry_remaining)?
            }
            Err(reason) => return Err(reason),
        };
        let new_bytes = new_graph.accounted_bytes();
        if base_bytes
            .saturating_add(self.total_bytes)
            .saturating_add(new_bytes)
            > cfg.max_task_arena_bytes
        {
            return Err(StopReason::ScratchLimit);
        }
        self.max_slot_bytes = self.max_slot_bytes.max(new_bytes);
        self.slots[idx] = Some(new_graph);
        self.slot_bytes[idx] = new_bytes;
        self.total_bytes = self.total_bytes.saturating_add(new_bytes);
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum LookaheadResolution {
    Tip(u8),
    Bubble(u8),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TipProbeOutcome {
    DeadEnd,
    Survived,
}

/// Probes one branch of a tip lookahead for dead-end status.  Mirrors the real
/// walk's per-advance docking check: a unique dock or any docking error
/// (`AmbiguousDock` included) marks the branch as surviving/ambiguous, never as
/// a dead tip (P1 tip-docking fix).
#[allow(clippy::too_many_arguments)]
fn probe_tip_branch(
    graph: &LocalGraph,
    provisional: &[u8],
    start_suffix: &Kmer9,
    branch_base: u8,
    tip_win: usize,
    task: &TaskRuntime,
    seeds: &[SeedSeq],
    uniq: &SeedUniqIndex,
    dock: &SeedDockIndex,
    cfg: &LocalExtensionConfig,
) -> TipProbeOutcome {
    let k = graph.k;
    let mut seq = provisional.to_vec();
    let mut suffix = *start_suffix;
    let mut visited: FxHashSet<Kmer9> = FxHashSet::default();
    visited.insert(suffix);
    let mut steps = 0usize;
    let mut next_base = branch_base;
    loop {
        if steps >= tip_win {
            return TipProbeOutcome::Survived;
        }
        seq.push(TWO_BIT_TO_ASCII[next_base as usize]);
        suffix.push_base(next_base, k);
        steps += 1;
        match find_dock_candidates(
            &seq,
            task.source_end,
            task.source_seq.len(),
            seeds,
            uniq,
            dock,
            cfg,
        ) {
            Ok(cands) if cands.len() == 1 => return TipProbeOutcome::Survived,
            Ok(cands) if cands.is_empty() => {}
            Ok(_) | Err(_) => return TipProbeOutcome::Survived,
        }
        if !visited.insert(suffix) {
            return TipProbeOutcome::Survived;
        }
        match evaluate_transitions(graph, &suffix) {
            EvalState::Empty => return TipProbeOutcome::DeadEnd,
            EvalState::Multiple(_) => return TipProbeOutcome::Survived,
            EvalState::One(next) => {
                if steps >= tip_win {
                    return TipProbeOutcome::Survived;
                }
                next_base = next;
            }
        }
    }
}

/// Collects the oriented `Kmer9` path vertices (excluding the shared starting
/// suffix) for one branch of a micro-bubble probe up to `bubble_win` steps.
fn probe_bubble_path(
    graph: &LocalGraph,
    start_suffix: &Kmer9,
    branch_base: u8,
    bubble_win: usize,
) -> FxHashSet<Kmer9> {
    let k = graph.k;
    let mut suffix = *start_suffix;
    let mut path: FxHashSet<Kmer9> = FxHashSet::default();
    let mut seen: FxHashSet<Kmer9> = FxHashSet::default();
    let mut steps = 0usize;
    let mut next_base = Some(branch_base);
    while let Some(base) = next_base {
        if steps >= bubble_win {
            break;
        }
        suffix.push_base(base, k);
        steps += 1;
        path.insert(suffix);
        if !seen.insert(suffix) {
            break;
        }
        if steps >= bubble_win {
            break;
        }
        match evaluate_transitions(graph, &suffix) {
            EvalState::One(b) => next_base = Some(b),
            EvalState::Empty | EvalState::Multiple(_) => break,
        }
    }
    path
}

/// Lower-median transition support over up to 20 bp immediately upstream of
/// the fork suffix (local single-copy depth estimate for Rule B).
fn estimate_fork_local_depth(graph: &LocalGraph, provisional: &[u8]) -> u32 {
    let k = graph.k;
    let l = provisional.len();
    let max_back = 20usize.min(l.saturating_sub(k));
    if max_back == 0 {
        return 0;
    }
    let mut supports: Vec<u32> = Vec::with_capacity(max_back);
    for back in 1..=max_back {
        let start = l - k - back;
        let end = l - back + 1;
        if start >= end || end > l {
            continue;
        }
        let slice = &provisional[start..end];
        if slice.len() != k + 1 {
            continue;
        }
        let Some(raw) = Kmer9::from_ascii(slice, k + 1) else {
            continue;
        };
        let (canon, _) = raw.canonicalize(k + 1);
        supports.push(graph.transitions.get(&canon).copied().unwrap_or(0));
    }
    if supports.is_empty() {
        return 0;
    }
    supports.sort_unstable();
    supports[(supports.len() - 1) / 2]
}

#[allow(clippy::too_many_arguments)]
fn resolve_tip_or_bubble_lookahead(
    graph: &LocalGraph,
    provisional: &[u8],
    suffix: &Kmer9,
    task: &TaskRuntime,
    seeds: &[SeedSeq],
    uniq: &SeedUniqIndex,
    dock: &SeedDockIndex,
    cfg: &LocalExtensionConfig,
    dissent_bases: u8,
) -> Option<LookaheadResolution> {
    let k = graph.k;
    let (surviving, ns) = surviving_transitions(graph, suffix);
    if ns < 2 {
        return None;
    }
    let anchored_active = task.anchored_pairs.len() >= ANCHOR_BRANCH_MIN_SUPPORT as usize;
    let mut anchor_sup = [0u32; 4];
    for i in 0..ns {
        anchor_sup[i] = anchored_transition_support(graph, suffix, surviving[i].0);
    }

    // Rule A — dead-end short tip.
    let tip_win = (k + 32).min(160);
    let mut dead_end = [false; 4];
    let mut survivor_count = 0usize;
    let mut survivor_idx = 0usize;
    for i in 0..ns {
        let outcome = probe_tip_branch(
            graph,
            provisional,
            suffix,
            surviving[i].0,
            tip_win,
            task,
            seeds,
            uniq,
            dock,
            cfg,
        );
        if outcome == TipProbeOutcome::DeadEnd {
            dead_end[i] = true;
        } else {
            survivor_count += 1;
            survivor_idx = i;
        }
    }
    if survivor_count == 1 {
        let win = survivor_idx;
        let winner_base = surviving[win].0;
        let s_main = surviving[win].1;
        let mut ok = true;
        let mut proven_dead_loser_mask: u8 = 0;
        for i in 0..ns {
            if i == win {
                continue;
            }
            if !dead_end[i] {
                ok = false;
                break;
            }
            if 4u64 * surviving[i].1 as u64 >= s_main as u64 {
                ok = false;
                break;
            }
            proven_dead_loser_mask |= 1u8 << surviving[i].0;
        }
        // Only exempt dissent bits individually proven to be strict dead-end
        // losing branches; any other dissenting base keeps the veto.
        let unresolved_dissent = dissent_bases & !(1u8 << winner_base) & !proven_dead_loser_mask;
        if unresolved_dissent != 0 {
            ok = false;
        }
        if ok && anchored_active {
            let a_winner = anchor_sup[win];
            let mut max_other = 0u32;
            for i in 0..ns {
                if i != win && anchor_sup[i] > max_other {
                    max_other = anchor_sup[i];
                }
            }
            if a_winner < ANCHOR_BRANCH_MIN_SUPPORT || a_winner <= max_other {
                ok = false;
            }
        }
        if ok {
            return Some(LookaheadResolution::Tip(winner_base));
        }
    }

    // Rule B — short-range reconvergent 1x micro-bubble.
    if ns == 2 {
        let (i_main, i_minor) = if surviving[0].1 >= surviving[1].1 {
            (0usize, 1usize)
        } else {
            (1usize, 0usize)
        };
        let (b_main, s_main) = surviving[i_main];
        let (b_minor, s_minor) = surviving[i_minor];
        let a_main = anchor_sup[i_main];
        let a_minor = anchor_sup[i_minor];
        let ratio_margin_ok =
            s_main as u64 >= 2u64 * s_minor as u64 && s_main.saturating_sub(s_minor) >= 5;
        let local_depth = estimate_fork_local_depth(graph, provisional);
        let depth_ok =
            local_depth > 0 && (s_main as u64 + s_minor as u64) <= (local_depth as u64 * 165) / 100;
        let dissent_ok = (dissent_bases & !(1u8 << b_main)) == 0;
        let support_guard = if anchored_active {
            a_main >= ANCHOR_BRANCH_MIN_SUPPORT && a_minor == 0
        } else {
            s_main as u64 >= 4u64 * s_minor as u64 && s_minor <= 2
        };
        if ratio_margin_ok && depth_ok && dissent_ok && support_guard {
            let bubble_win = k + 16;
            let main_path = probe_bubble_path(graph, suffix, b_main, bubble_win);
            if !main_path.is_empty() {
                let minor_path = probe_bubble_path(graph, suffix, b_minor, bubble_win);
                if minor_path.iter().any(|v| main_path.contains(v)) {
                    return Some(LookaheadResolution::Bubble(b_main));
                }
            }
        }
    }

    None
}

fn attempt_walk(
    task: &TaskRuntime,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    dock: &SeedDockIndex,
    cfg: &LocalExtensionConfig,
) -> WalkOutcome {
    let schedule = &cfg.k_schedule;
    let mut max_k_loc = schedule.first().copied().unwrap_or(0);
    let mut escalations = 0usize;
    let mut de_escalations = 0usize;
    let mut anchor_resolved_branches = 0usize;
    let mut tip_resolved_branches = 0usize;
    let mut bubble_resolved_branches = 0usize;
    let mut provisional = task.source_seq.clone();
    let mut extension_bases = 0usize;
    let mut graph_vertices = 0usize;
    let mut graph_transitions = 0usize;
    let mut visited: FxHashSet<(u8, Kmer9, u8, u32)> = FxHashSet::default();
    let evidence_generation = task.evidence_generation;
    let mut cache = WalkGraphCache::new(schedule.len());

    // Find the smallest feasible initial k.
    let mut current_k_idx: Option<usize> = None;
    for (idx, &k) in schedule.iter().enumerate() {
        if let Err(reason) = cache.get_or_build(idx, idx, k, task, pe, sr, cfg) {
            return WalkOutcome {
                stop: reason,
                provisional,
                extension_bases,
                max_k_loc,
                escalations,
                de_escalations,
                graph_vertices,
                graph_transitions,
                anchor_resolved_branches,
                tip_resolved_branches,
                bubble_resolved_branches,
                cache_evictions: cache.evictions,
                proposal: None,
            };
        }
        let feasible = {
            let g = cache.graph(idx);
            g.saw_transition_window && vertex_observed(g, &provisional)
        };
        if feasible {
            max_k_loc = max_k_loc.max(k);
            current_k_idx = Some(idx);
            break;
        }
    }
    let Some(mut k_idx) = current_k_idx else {
        return WalkOutcome {
            stop: StopReason::NoFeasibleK,
            provisional,
            extension_bases,
            max_k_loc,
            escalations,
            de_escalations,
            graph_vertices,
            graph_transitions,
            anchor_resolved_branches,
            tip_resolved_branches,
            bubble_resolved_branches,
            cache_evictions: cache.evictions,
            proposal: None,
        };
    };
    {
        let g = cache.graph(k_idx);
        graph_vertices = graph_vertices.max(g.vertices.len());
        graph_transitions = graph_transitions.max(g.transitions.len());
        max_k_loc = max_k_loc.max(g.k);
    }

    let mut advanced_at_current_k = 0usize;
    let mut attempted_mask: u16 = 0;
    let mut escalation_context: u8 = 0;
    let mut loop_guard = 0usize;

    loop {
        loop_guard += 1;
        if loop_guard > cfg.max_extension_bases.saturating_mul(16).max(1024) {
            return WalkOutcome {
                stop: StopReason::Cycle,
                provisional,
                extension_bases,
                max_k_loc,
                escalations,
                de_escalations,
                graph_vertices,
                graph_transitions,
                anchor_resolved_branches,
                tip_resolved_branches,
                bubble_resolved_branches,
                cache_evictions: cache.evictions,
                proposal: None,
            };
        }
        if let Err(reason) = cache.get_or_build(k_idx, k_idx, schedule[k_idx], task, pe, sr, cfg) {
            return WalkOutcome {
                stop: reason,
                provisional,
                extension_bases,
                max_k_loc,
                escalations,
                de_escalations,
                graph_vertices,
                graph_transitions,
                anchor_resolved_branches,
                tip_resolved_branches,
                bubble_resolved_branches,
                cache_evictions: cache.evictions,
                proposal: None,
            };
        }
        let current_k = cache.graph(k_idx).k;
        let Some(suffix_raw) = suffix_kmer(&provisional, current_k) else {
            return WalkOutcome {
                stop: StopReason::MissingSupport,
                provisional,
                extension_bases,
                max_k_loc,
                escalations,
                de_escalations,
                graph_vertices,
                graph_transitions,
                anchor_resolved_branches,
                tip_resolved_branches,
                bubble_resolved_branches,
                cache_evictions: cache.evictions,
                proposal: None,
            };
        };
        let (suffix_canon, _) = suffix_raw.canonicalize(current_k);
        let state_key = (
            k_idx as u8,
            suffix_canon,
            escalation_context,
            evidence_generation,
        );
        if !visited.insert(state_key) {
            return WalkOutcome {
                stop: StopReason::Cycle,
                provisional,
                extension_bases,
                max_k_loc,
                escalations,
                de_escalations,
                graph_vertices,
                graph_transitions,
                anchor_resolved_branches,
                tip_resolved_branches,
                bubble_resolved_branches,
                cache_evictions: cache.evictions,
                proposal: None,
            };
        }
        let eval = {
            let g = cache.graph(k_idx);
            evaluate_transitions(g, &suffix_raw)
        };
        let mut chosen: Option<(usize, u8, bool)> = None;
        let mut terminal_reason: Option<StopReason> = None;
        match eval {
            EvalState::One(base) => {
                chosen = Some((k_idx, base, false));
            }
            EvalState::Multiple(_) => {
                attempted_mask |= 1u16 << (k_idx as u16 % 16);
                let mut saw_branch = true;
                let mut found_larger = false;
                let mut dissent_bases: u8 = 0;
                // P1-05: track feasible Multiple branch indices independently
                // of cache residency so evicted higher-k dissenters are never
                // silently skipped.
                let mut multiple_branch_indices: Vec<usize> = vec![k_idx];
                for idx in (k_idx + 1)..schedule.len() {
                    if idx >= 16 || (attempted_mask & (1u16 << idx)) != 0 {
                        continue;
                    }
                    let k2 = schedule[idx];
                    if let Err(reason) = cache.get_or_build(idx, k_idx, k2, task, pe, sr, cfg) {
                        terminal_reason = Some(reason);
                        break;
                    }
                    let (saw, observed, verts, trans) = {
                        let g2 = cache.graph(idx);
                        (
                            g2.saw_transition_window,
                            vertex_observed(g2, &provisional),
                            g2.vertices.len(),
                            g2.transitions.len(),
                        )
                    };
                    graph_vertices = graph_vertices.max(verts);
                    graph_transitions = graph_transitions.max(trans);
                    if !saw || !observed {
                        attempted_mask |= 1u16 << idx;
                        continue;
                    }
                    found_larger = true;
                    max_k_loc = max_k_loc.max(k2);
                    let Some(suffix_g2) = suffix_kmer(&provisional, k2) else {
                        attempted_mask |= 1u16 << idx;
                        continue;
                    };
                    let eval2 = {
                        let g2 = cache.graph(idx);
                        evaluate_transitions(g2, &suffix_g2)
                    };
                    match eval2 {
                        EvalState::One(base) => {
                            let anchored_support = {
                                let g2 = cache.graph(idx);
                                anchored_transition_support(g2, &suffix_g2, base)
                            };
                            // P1-03: after an ambiguous branch, a higher-k One
                            // must satisfy the anchored floor whenever the pair
                            // set is globally anchored enough.
                            if task.anchored_pairs.len() >= ANCHOR_BRANCH_MIN_SUPPORT as usize
                                && anchored_support < ANCHOR_BRANCH_MIN_SUPPORT
                            {
                                attempted_mask |= 1u16 << idx;
                            } else {
                                escalations += 1;
                                chosen = Some((idx, base, true));
                                break;
                            }
                        }
                        EvalState::Multiple(_) => {
                            saw_branch = true;
                            attempted_mask |= 1u16 << idx;
                            multiple_branch_indices.push(idx);
                        }
                        EvalState::Empty => {
                            attempted_mask |= 1u16 << idx;
                        }
                    }
                }
                if chosen.is_none()
                    && terminal_reason.is_none()
                    && saw_branch
                    && task.anchored_pairs.len() >= ANCHOR_BRANCH_MIN_SUPPORT as usize
                {
                    multiple_branch_indices.sort_unstable();
                    multiple_branch_indices.dedup();
                    for pos in (0..multiple_branch_indices.len()).rev() {
                        let idx = multiple_branch_indices[pos];
                        let k2 = schedule[idx];
                        if let Err(reason) = cache.get_or_build(idx, k_idx, k2, task, pe, sr, cfg) {
                            terminal_reason = Some(reason);
                            break;
                        }
                        let Some(suffix_g) = suffix_kmer(&provisional, k2) else {
                            continue;
                        };
                        let (top1_base, a_top1, a_top2) = {
                            let g = cache.graph(idx);
                            let (surviving, ns) = surviving_transitions(g, &suffix_g);
                            let mut top1_base = 0u8;
                            let mut top1 = 0u32;
                            let mut top2 = 0u32;
                            for i in 0..ns {
                                let (base, _) = surviving[i];
                                let a = anchored_transition_support(g, &suffix_g, base);
                                if a > top1 {
                                    top2 = top1;
                                    top1 = a;
                                    top1_base = base;
                                } else if a > top2 {
                                    top2 = a;
                                }
                            }
                            (top1_base, top1, top2)
                        };
                        // [RT-BR-3] Coordinate anchored Mate dominance with
                        // Rule B's 1.45x single-copy depth guard: a reconvergent
                        // divergent repeat (e.g. 10:5 with 8:2 anchored support
                        // at 1.50x) must not be collapsed by Mate dominance.
                        let dominance_blocked_by_repeat = if a_top1 >= ANCHOR_BRANCH_MIN_SUPPORT
                            && (a_top1 as u64) >= (a_top2 as u64) * ANCHOR_BRANCH_DOMINANCE_RATIO
                        {
                            let g = cache.graph(idx);
                            let (branches, nb) = surviving_transitions(g, &suffix_g);
                            if nb == 2 {
                                let local_depth = estimate_fork_local_depth(g, &provisional);
                                let combined = branches[0].1 as u64 + branches[1].1 as u64;
                                if local_depth > 0
                                    && combined.saturating_mul(100)
                                        > (local_depth as u64).saturating_mul(145)
                                {
                                    let bubble_win = k2 + 16;
                                    let p0 =
                                        probe_bubble_path(g, &suffix_g, branches[0].0, bubble_win);
                                    let p1 =
                                        probe_bubble_path(g, &suffix_g, branches[1].0, bubble_win);
                                    !p0.is_empty() && p1.iter().any(|v| p0.contains(v))
                                } else {
                                    false
                                }
                            } else {
                                false
                            }
                        } else {
                            false
                        };
                        if dominance_blocked_by_repeat {
                            terminal_reason = Some(StopReason::AmbiguousBranch);
                            break;
                        }
                        // P2-01: explicit dominance precedence before the
                        // dissent veto (so 8:2 resolves rather than vetoing).
                        if a_top1 >= ANCHOR_BRANCH_MIN_SUPPORT
                            && (a_top1 as u64) >= (a_top2 as u64) * ANCHOR_BRANCH_DOMINANCE_RATIO
                        {
                            anchor_resolved_branches = anchor_resolved_branches.saturating_add(1);
                            if idx > k_idx {
                                escalations += 1;
                                chosen = Some((idx, top1_base, true));
                            } else {
                                chosen = Some((idx, top1_base, false));
                            }
                            break;
                        }
                        if a_top2 > 0 {
                            // P0: preserve directional higher-k contradictory
                            // anchored evidence across eviction as a branch-base
                            // bitmask without preempting the guarded tip/bubble
                            // lookahead until it has run.  Keep `break` so a
                            // lower-k anchor dominance cannot override this.
                            // [RT-BR-3] Only record genuine non-noise anchored
                            // contradictions (`a_b >= 2`): a single 1-read
                            // sequencing-error noise mate (`a_top2 == 1`) must
                            // never blanket-veto a clean 1x tip/bubble at k.
                            if idx > k_idx {
                                let g = cache.graph(idx);
                                let (branches, nb) = surviving_transitions(g, &suffix_g);
                                for i in 0..nb {
                                    let base = branches[i].0;
                                    let a_b = anchored_transition_support(g, &suffix_g, base);
                                    if a_b >= 2 {
                                        dissent_bases |= 1u8 << base;
                                    }
                                }
                            }
                            break;
                        }
                    }
                }
                if chosen.is_none() && terminal_reason.is_none() {
                    let k_now = schedule[k_idx];
                    if let Err(reason) = cache.get_or_build(k_idx, k_idx, k_now, task, pe, sr, cfg)
                    {
                        terminal_reason = Some(reason);
                    } else {
                        let resolution = {
                            let g = cache.graph(k_idx);
                            resolve_tip_or_bubble_lookahead(
                                g,
                                &provisional,
                                &suffix_raw,
                                task,
                                seeds,
                                uniq,
                                dock,
                                cfg,
                                dissent_bases,
                            )
                        };
                        match resolution {
                            Some(LookaheadResolution::Tip(base)) => {
                                tip_resolved_branches = tip_resolved_branches.saturating_add(1);
                                chosen = Some((k_idx, base, false));
                            }
                            Some(LookaheadResolution::Bubble(base)) => {
                                bubble_resolved_branches =
                                    bubble_resolved_branches.saturating_add(1);
                                chosen = Some((k_idx, base, false));
                            }
                            None => {}
                        }
                    }
                }
                if chosen.is_none() && terminal_reason.is_none() {
                    if saw_branch && found_larger {
                        terminal_reason = Some(StopReason::AmbiguousBranch);
                    } else if saw_branch {
                        terminal_reason = Some(StopReason::AmbiguousBranch);
                    } else {
                        terminal_reason = Some(StopReason::MissingSupport);
                    }
                }
            }
            EvalState::Empty => {
                attempted_mask |= 1u16 << (k_idx as u16 % 16);
                let mut saw_branch = false;
                let mut found_larger = false;
                // Try larger feasible k contexts first.
                for idx in (k_idx + 1)..schedule.len() {
                    if idx >= 16 || (attempted_mask & (1u16 << idx)) != 0 {
                        continue;
                    }
                    let k2 = schedule[idx];
                    if let Err(reason) = cache.get_or_build(idx, k_idx, k2, task, pe, sr, cfg) {
                        terminal_reason = Some(reason);
                        break;
                    }
                    let (saw, observed, verts, trans) = {
                        let g2 = cache.graph(idx);
                        (
                            g2.saw_transition_window,
                            vertex_observed(g2, &provisional),
                            g2.vertices.len(),
                            g2.transitions.len(),
                        )
                    };
                    graph_vertices = graph_vertices.max(verts);
                    graph_transitions = graph_transitions.max(trans);
                    if !saw || !observed {
                        attempted_mask |= 1u16 << idx;
                        continue;
                    }
                    found_larger = true;
                    max_k_loc = max_k_loc.max(k2);
                    let Some(suffix_g2) = suffix_kmer(&provisional, k2) else {
                        attempted_mask |= 1u16 << idx;
                        continue;
                    };
                    let eval2 = {
                        let g2 = cache.graph(idx);
                        evaluate_transitions(g2, &suffix_g2)
                    };
                    match eval2 {
                        EvalState::One(base) => {
                            escalations += 1;
                            chosen = Some((idx, base, true));
                            break;
                        }
                        EvalState::Multiple(_) => {
                            saw_branch = true;
                            attempted_mask |= 1u16 << idx;
                        }
                        EvalState::Empty => {
                            attempted_mask |= 1u16 << idx;
                        }
                    }
                }
                if chosen.is_none()
                    && terminal_reason.is_none()
                    && k_idx > 0
                    && advanced_at_current_k >= 1
                {
                    // Guarded de-escalation strictly descending from k_hi.
                    let mut found_lower = false;
                    for idx in (0..k_idx).rev() {
                        if idx >= 16 || (attempted_mask & (1u16 << idx)) != 0 {
                            continue;
                        }
                        let k2 = schedule[idx];
                        if let Err(reason) = cache.get_or_build(idx, k_idx, k2, task, pe, sr, cfg) {
                            terminal_reason = Some(reason);
                            break;
                        }
                        let (saw, observed, verts, trans) = {
                            let g2 = cache.graph(idx);
                            (
                                g2.saw_transition_window,
                                vertex_observed(g2, &provisional),
                                g2.vertices.len(),
                                g2.transitions.len(),
                            )
                        };
                        graph_vertices = graph_vertices.max(verts);
                        graph_transitions = graph_transitions.max(trans);
                        if !saw || !observed {
                            attempted_mask |= 1u16 << idx;
                            continue;
                        }
                        found_lower = true;
                        max_k_loc = max_k_loc.max(k2);
                        let Some(suffix_g2) = suffix_kmer(&provisional, k2) else {
                            attempted_mask |= 1u16 << idx;
                            continue;
                        };
                        let eval2 = {
                            let g2 = cache.graph(idx);
                            evaluate_transitions(g2, &suffix_g2)
                        };
                        match eval2 {
                            EvalState::One(base) => {
                                de_escalations += 1;
                                chosen = Some((idx, base, true));
                                break;
                            }
                            EvalState::Multiple(_) => {
                                saw_branch = true;
                                attempted_mask |= 1u16 << idx;
                            }
                            EvalState::Empty => {
                                attempted_mask |= 1u16 << idx;
                            }
                        }
                    }
                    if chosen.is_none() && terminal_reason.is_none() {
                        let _ = (saw_branch, found_larger, found_lower);
                        terminal_reason = Some(if saw_branch {
                            StopReason::AmbiguousBranch
                        } else {
                            StopReason::MissingSupport
                        });
                    }
                } else if chosen.is_none() && terminal_reason.is_none() {
                    terminal_reason = Some(if saw_branch {
                        StopReason::AmbiguousBranch
                    } else {
                        StopReason::MissingSupport
                    });
                }
            }
        }
        if let Some(reason) = terminal_reason {
            return WalkOutcome {
                stop: reason,
                provisional,
                extension_bases,
                max_k_loc,
                escalations,
                de_escalations,
                graph_vertices,
                graph_transitions,
                anchor_resolved_branches,
                tip_resolved_branches,
                bubble_resolved_branches,
                cache_evictions: cache.evictions,
                proposal: None,
            };
        }
        let (new_k_idx, base, k_changed) = chosen.unwrap();
        if new_k_idx != k_idx {
            entered_different_k(&mut advanced_at_current_k, k_changed);
        }
        if extension_bases >= cfg.max_extension_bases {
            return WalkOutcome {
                stop: StopReason::ExtensionLimit,
                provisional,
                extension_bases,
                max_k_loc,
                escalations,
                de_escalations,
                graph_vertices,
                graph_transitions,
                anchor_resolved_branches,
                tip_resolved_branches,
                bubble_resolved_branches,
                cache_evictions: cache.evictions,
                proposal: None,
            };
        }
        k_idx = new_k_idx;
        max_k_loc = max_k_loc.max(schedule[k_idx]);
        provisional.push(TWO_BIT_TO_ASCII[base as usize]);
        extension_bases += 1;
        if k_changed {
            advanced_at_current_k = 1;
        } else {
            advanced_at_current_k = advanced_at_current_k.saturating_add(1);
        }
        attempted_mask = 0;
        escalation_context = 0;
        if task.task_arena_bytes_with_cache(cache.total_bytes, 0) > cfg.max_task_arena_bytes {
            return WalkOutcome {
                stop: StopReason::ScratchLimit,
                provisional,
                extension_bases,
                max_k_loc,
                escalations,
                de_escalations,
                graph_vertices,
                graph_transitions,
                anchor_resolved_branches,
                tip_resolved_branches,
                bubble_resolved_branches,
                cache_evictions: cache.evictions,
                proposal: None,
            };
        }
        // Check docking after each unambiguous supported base.
        match find_dock_candidates(
            &provisional,
            task.source_end,
            task.source_seq.len(),
            seeds,
            uniq,
            dock,
            cfg,
        ) {
            Ok(candidates) => {
                if candidates.len() == 1 {
                    let c = &candidates[0];
                    let proposal = DockProposal {
                        source_end: task.source_end,
                        target_end: c.target_end,
                        gap: c.gap,
                        bridge: c.bridge.clone(),
                        agreement_bases: c.agreement_bases,
                        unique_anchors: c.unique_anchors,
                    };
                    return WalkOutcome {
                        stop: StopReason::Docked,
                        provisional,
                        extension_bases,
                        max_k_loc,
                        escalations,
                        de_escalations,
                        graph_vertices,
                        graph_transitions,
                        anchor_resolved_branches,
                        tip_resolved_branches,
                        bubble_resolved_branches,
                        cache_evictions: cache.evictions,
                        proposal: Some(proposal),
                    };
                } else if candidates.len() > 1 {
                    return WalkOutcome {
                        stop: StopReason::AmbiguousDock,
                        provisional,
                        extension_bases,
                        max_k_loc,
                        escalations,
                        de_escalations,
                        graph_vertices,
                        graph_transitions,
                        anchor_resolved_branches,
                        tip_resolved_branches,
                        bubble_resolved_branches,
                        cache_evictions: cache.evictions,
                        proposal: None,
                    };
                }
            }
            Err(reason) => {
                if matches!(reason, StopReason::AmbiguousDock) {
                    return WalkOutcome {
                        stop: StopReason::AmbiguousDock,
                        provisional,
                        extension_bases,
                        max_k_loc,
                        escalations,
                        de_escalations,
                        graph_vertices,
                        graph_transitions,
                        anchor_resolved_branches,
                        tip_resolved_branches,
                        bubble_resolved_branches,
                        cache_evictions: cache.evictions,
                        proposal: None,
                    };
                }
            }
        }
    }
}

#[inline]
fn entered_different_k(advanced: &mut usize, _changed: bool) {
    *advanced = 0;
}

// ---------------------------------------------------------------------------
// Round entry point
// ---------------------------------------------------------------------------

/// Runs one immutable-snapshot local extension round over every active linear
/// seed terminus.  `initial_index` is the terminal-window minimizer CSR built
/// by the caller; frontier-specific CSR batches are deterministically expanded
/// inside this function when needed.
pub fn run_local_extension_round(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    initial_index: &MinimizerIndex,
    uniq: &SeedUniqIndex,
    dock: &SeedDockIndex,
    cfg: &LocalExtensionConfig,
    mu_sigma: Option<(f64, f64)>,
) -> Result<LocalExtensionRoundResult> {
    run_local_extension_round_impl(
        pool,
        seeds,
        pe,
        sr,
        Some(initial_index),
        None,
        uniq,
        dock,
        cfg,
        mu_sigma,
    )
}

/// Same as [`run_local_extension_round`] but reuses a cross-round persistent
/// minimizer CSR cache instead of a caller-mounted initial index.
#[allow(clippy::too_many_arguments)]
pub fn run_local_extension_round_with_cache(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    cache: &mut PersistentMinimizerCache,
    uniq: &SeedUniqIndex,
    dock: &SeedDockIndex,
    cfg: &LocalExtensionConfig,
    mu_sigma: Option<(f64, f64)>,
) -> Result<LocalExtensionRoundResult> {
    run_local_extension_round_impl(
        pool,
        seeds,
        pe,
        sr,
        None,
        Some(cache),
        uniq,
        dock,
        cfg,
        mu_sigma,
    )
}

#[allow(clippy::too_many_arguments)]
fn run_local_extension_round_impl(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    initial_index: Option<&MinimizerIndex>,
    mut cache: Option<&mut PersistentMinimizerCache>,
    uniq: &SeedUniqIndex,
    dock: &SeedDockIndex,
    cfg: &LocalExtensionConfig,
    mu_sigma: Option<(f64, f64)>,
) -> Result<LocalExtensionRoundResult> {
    if initial_index.is_none() && cache.is_none() {
        bail!("run_local_extension_round_impl requires an index or cache");
    }
    if cfg.k_schedule.is_empty() {
        bail!("local extension k schedule is empty");
    }
    for &k in &cfg.k_schedule {
        if k < 3 || k % 2 == 0 || k > MAX_LOCAL_K {
            bail!(
                "invalid local extension k={} (must be odd in 3..={})",
                k,
                MAX_LOCAL_K
            );
        }
    }
    let mut tasks: Vec<TaskRuntime> = Vec::new();
    for seed in seeds {
        if seed.is_circular || seed.seq.len() < MIN_TRUSTED_SEED_LEN {
            continue;
        }
        for side in [TerminusSide::Left, TerminusSide::Right] {
            let end = SeedEnd::new(seed.id, side);
            let source_seq = oriented_seed_sequence(seed, end);
            let window_w = match mu_sigma {
                Some((mu, sigma)) => {
                    crate::engine_v2::local_index::terminal_window_w(source_seq.len(), mu, sigma)
                }
                None => source_seq
                    .len()
                    .min(crate::engine_v2::local_index::PRE_CALIBRATION_TERMINAL_WINDOW_BASES),
            };
            let anchor_window_d = compute_anchor_window_d(source_seq.len(), mu_sigma);
            let repeat_tail_31mers = build_repeat_tail_31mers(&source_seq, anchor_window_d, uniq);
            let qlen = anchor_window_d.max(1).min(source_seq.len());
            let query = &source_seq[source_seq.len() - qlen..];
            let pending_query_keys = extract_minimizer_keys_k21_w15(query);
            tasks.push(TaskRuntime {
                source_end: end,
                source_seq,
                window_w,
                anchor_window_d,
                repeat_tail_31mers,
                pass_count: 0,
                recruited_pairs: BTreeSet::new(),
                anchored_pairs: FxHashMap::default(),
                recruited_srs: BTreeSet::new(),
                admitted_records: FxHashSet::default(),
                decoded_bases: 0,
                query_records: Vec::new(),
                new_frontier_records: Vec::new(),
                pending_query_keys,
                new_frontier_keys: BTreeSet::new(),
                walk_tail: None,
                last_tail_len: 0,
                evidence_generation: 0,
                stop: None,
                proposal: None,
                max_k_loc: 0,
                escalations: 0,
                de_escalations: 0,
                extension_bases: 0,
                graph_vertices: 0,
                graph_transitions: 0,
                anchored_pairs_admitted: 0,
                repeat_tail_anchors_rejected: 0,
                anchor_resolved_branches: 0,
                tip_resolved_branches: 0,
                bubble_resolved_branches: 0,
                graph_cache_evictions: 0,
                last_retryable_stop: StopReason::Undocked,
                subsampled_this_pass: false,
                admitted_new_pairs: 0,
            });
        }
    }
    if tasks.is_empty() {
        return Ok(LocalExtensionRoundResult {
            outcomes: Vec::new(),
            stop_counts: StopReasonCounts::default(),
            anchored_pairs_admitted: 0,
            repeat_tail_anchors_rejected: 0,
            anchor_resolved_branches: 0,
            tip_resolved_branches: 0,
            bubble_resolved_branches: 0,
            graph_cache_evictions: 0,
        });
    }

    let round_start = std::time::Instant::now();
    let mut extra_indices: Vec<MinimizerIndex> = Vec::new();
    let mut accumulated_keys: BTreeSet<u64> = match initial_index {
        Some(idx) => idx.keys().iter().copied().collect(),
        None => BTreeSet::new(),
    };
    let empty_index = MinimizerIndex::empty();

    for pass in 1..=cfg.max_recruitment_passes {
        let active_at_start = tasks.iter().filter(|t| t.stop.is_none()).count();
        let mut missing_keys_count: usize = 0;
        let mut index_build_ms: u64 = 0;
        let cache_indices: Option<&[MinimizerIndex]>;
        if let Some(cache_ref) = cache.as_deref_mut() {
            let mut pending: Vec<u64> = Vec::new();
            for task in tasks.iter() {
                if task.stop.is_some() {
                    continue;
                }
                pending.extend_from_slice(&task.pending_query_keys);
            }
            let build_start = std::time::Instant::now();
            missing_keys_count =
                pool.install(|| cache_ref.ensure_keys(pe, sr, &pending, MINIMIZER_MAX_FREQUENCY))?;
            index_build_ms = build_start.elapsed().as_millis() as u64;
            cache_indices = Some(&cache_ref.indices);
        } else {
            cache_indices = None;
            if pass > 1 {
                // Build only a delta CSR for pending query keys not yet covered by
                // the initial index or any previously built delta index.
                let mut missing: BTreeSet<u64> = BTreeSet::new();
                for task in tasks.iter() {
                    if task.stop.is_some() {
                        continue;
                    }
                    for &k in &task.pending_query_keys {
                        if !accumulated_keys.contains(&k) {
                            missing.insert(k);
                        }
                    }
                }
                missing_keys_count = missing.len();
                if !missing.is_empty() {
                    let keys_vec: Vec<u64> = missing.iter().copied().collect();
                    let build_start = std::time::Instant::now();
                    let delta = pool.install(|| {
                        MinimizerIndex::build_for_seed_set(
                            pe,
                            sr,
                            &keys_vec,
                            MINIMIZER_MAX_FREQUENCY,
                        )
                    })?;
                    index_build_ms = build_start.elapsed().as_millis() as u64;
                    extra_indices.push(delta);
                    accumulated_keys.extend(missing.iter().copied());
                }
            }
        }
        let (base_index, extra_slice): (&MinimizerIndex, &[MinimizerIndex]) = match cache_indices {
            Some(indices) if !indices.is_empty() => (&indices[0], &indices[1..]),
            Some(_) => (&empty_index, &[]),
            None => (
                initial_index.expect("checked initial index"),
                &extra_indices,
            ),
        };
        let recruit_start = std::time::Instant::now();
        pool.install(|| {
            tasks.par_iter_mut().for_each(|task| {
                task.subsampled_this_pass = false;
                if task.stop.is_some() {
                    return;
                }
                task.pass_count += 1;
                task.new_frontier_records.clear();
                task.new_frontier_keys.clear();
                do_recruitment_pass(task, pass, base_index, extra_slice, uniq, pe, sr, cfg);
            });
        });
        let recruit_ms = recruit_start.elapsed().as_millis() as u64;
        let walk_start = std::time::Instant::now();
        pool.install(|| {
            tasks.par_iter_mut().for_each(|task| {
                if task.stop.is_some() {
                    return;
                }
                // If pass > 1 admitted no new pairs, recruited_pairs is
                // byte-identical to the previous pass. Re-running attempt_walk
                // would deterministically repeat the same walk with
                // new_tail == None, so finalize immediately.
                if pass > 1 && task.admitted_new_pairs == 0 {
                    task.stop = Some(task.last_retryable_stop);
                    return;
                }
                // Attempt local extension with all evidence recruited so far.
                let walk = attempt_walk(task, seeds, pe, sr, uniq, dock, cfg);
                task.max_k_loc = task.max_k_loc.max(walk.max_k_loc);
                task.escalations = task.escalations.max(walk.escalations);
                task.de_escalations = task.de_escalations.max(walk.de_escalations);
                task.extension_bases = task.extension_bases.max(walk.extension_bases);
                task.graph_vertices = task.graph_vertices.max(walk.graph_vertices);
                task.graph_transitions = task.graph_transitions.max(walk.graph_transitions);
                task.anchor_resolved_branches = task
                    .anchor_resolved_branches
                    .max(walk.anchor_resolved_branches);
                task.tip_resolved_branches =
                    task.tip_resolved_branches.max(walk.tip_resolved_branches);
                task.bubble_resolved_branches = task
                    .bubble_resolved_branches
                    .max(walk.bubble_resolved_branches);
                task.graph_cache_evictions = task
                    .graph_cache_evictions
                    .saturating_add(walk.cache_evictions);
                match walk.stop {
                    StopReason::Docked => {
                        task.stop = Some(StopReason::Docked);
                        task.proposal = walk.proposal;
                        task.extension_bases = walk.extension_bases;
                    }
                    StopReason::AmbiguousDock
                    | StopReason::ExtensionLimit
                    | StopReason::GraphLimit
                    | StopReason::ScratchLimit
                    | StopReason::Cycle => {
                        task.stop = Some(walk.stop);
                    }
                    retryable => {
                        let new_tail = if walk.extension_bases > 0 {
                            let w = task.window_w.max(1).min(walk.provisional.len());
                            let tail = walk.provisional[walk.provisional.len() - w..].to_vec();
                            if walk.extension_bases > task.last_tail_len {
                                Some(tail)
                            } else {
                                None
                            }
                        } else {
                            None
                        };
                        let has_new_frontier = !task.new_frontier_records.is_empty();
                        let progress = has_new_frontier || new_tail.is_some();
                        let saturated = task_saturated(task, cfg);
                        if pass < cfg.max_recruitment_passes && progress && !saturated {
                            task.last_retryable_stop = retryable;
                            task.evidence_generation = task.evidence_generation.saturating_add(1);
                            // Prepare next pass query set from newly admitted
                            // records and/or changed walk tail.
                            let new_records = std::mem::take(&mut task.new_frontier_records);
                            let new_keys = std::mem::take(&mut task.new_frontier_keys);
                            task.query_records = new_records;
                            let mut keys: Vec<u64> = new_keys.into_iter().collect();
                            if let Some(tail) = new_tail {
                                task.last_tail_len = walk.extension_bases;
                                for k in extract_minimizer_keys_k21_w15(&tail) {
                                    keys.push(k);
                                }
                                task.walk_tail = Some(tail);
                            } else {
                                task.walk_tail = None;
                            }
                            keys.sort_unstable();
                            keys.dedup();
                            task.pending_query_keys = keys;
                        } else if pass >= cfg.max_recruitment_passes && progress {
                            task.stop = Some(StopReason::RecruitmentLimit);
                        } else {
                            task.stop = Some(retryable);
                        }
                    }
                }
            });
        });
        let walk_ms = walk_start.elapsed().as_millis() as u64;
        let docked = tasks
            .iter()
            .filter(|t| t.stop == Some(StopReason::Docked))
            .count();
        let stopped = tasks.iter().filter(|t| t.stop.is_some()).count();
        let subsampled_tasks = tasks.iter().filter(|t| t.subsampled_this_pass).count();
        let anchored_pairs_admitted: u64 =
            tasks.iter().map(|t| t.anchored_pairs_admitted as u64).sum();
        let repeat_tail_anchors_rejected: u64 = tasks
            .iter()
            .map(|t| t.repeat_tail_anchors_rejected as u64)
            .sum();
        let anchor_resolved_branches: u64 = tasks
            .iter()
            .map(|t| t.anchor_resolved_branches as u64)
            .sum();
        let tip_resolved_branches: u64 = tasks.iter().map(|t| t.tip_resolved_branches as u64).sum();
        let bubble_resolved_branches: u64 = tasks
            .iter()
            .map(|t| t.bubble_resolved_branches as u64)
            .sum();
        let elapsed_ms = round_start.elapsed().as_millis() as u64;
        tracing::info!(
            "[FASTBACT_V2_S2_EXTEND_PASS] pass={} active={} docked={} stopped={} missing_keys={} index_build_ms={} recruit_ms={} walk_ms={} elapsed_ms={} subsampled_tasks={} anchored_pairs_admitted={} repeat_tail_anchors_rejected={} anchor_resolved_branches={} tip_resolved={} bubble_resolved={}",
            pass,
            active_at_start,
            docked,
            stopped,
            missing_keys_count,
            index_build_ms,
            recruit_ms,
            walk_ms,
            elapsed_ms,
            subsampled_tasks,
            anchored_pairs_admitted,
            repeat_tail_anchors_rejected,
            anchor_resolved_branches,
            tip_resolved_branches,
            bubble_resolved_branches
        );
        if tasks.iter().all(|t| t.stop.is_some()) {
            break;
        }
        if pass == cfg.max_recruitment_passes {
            for task in tasks.iter_mut() {
                if task.stop.is_none() {
                    task.stop = Some(task.last_retryable_stop);
                }
            }
            break;
        }
    }

    let mut outcomes = Vec::with_capacity(tasks.len());
    let mut stop_counts = StopReasonCounts::default();
    let mut round_anchored_pairs_admitted: u64 = 0;
    let mut round_repeat_tail_anchors_rejected: u64 = 0;
    let mut round_anchor_resolved_branches: u64 = 0;
    let mut round_tip_resolved_branches: u64 = 0;
    let mut round_bubble_resolved_branches: u64 = 0;
    let mut round_graph_cache_evictions: u64 = 0;
    for task in tasks {
        let reason = task.stop.unwrap_or(StopReason::Undocked);
        stop_counts.record(reason);
        let anchored_pairs_admitted = task.anchored_pairs_admitted as u64;
        let repeat_tail_anchors_rejected = task.repeat_tail_anchors_rejected as u64;
        let anchor_resolved_branches = task.anchor_resolved_branches as u64;
        let tip_resolved_branches = task.tip_resolved_branches as u64;
        let bubble_resolved_branches = task.bubble_resolved_branches as u64;
        round_anchored_pairs_admitted =
            round_anchored_pairs_admitted.saturating_add(anchored_pairs_admitted);
        round_repeat_tail_anchors_rejected =
            round_repeat_tail_anchors_rejected.saturating_add(repeat_tail_anchors_rejected);
        round_anchor_resolved_branches =
            round_anchor_resolved_branches.saturating_add(anchor_resolved_branches);
        round_tip_resolved_branches =
            round_tip_resolved_branches.saturating_add(tip_resolved_branches);
        round_bubble_resolved_branches =
            round_bubble_resolved_branches.saturating_add(bubble_resolved_branches);
        round_graph_cache_evictions =
            round_graph_cache_evictions.saturating_add(task.graph_cache_evictions);
        outcomes.push(LocalExtensionOutcome {
            source_end: task.source_end,
            stop_reason: reason,
            recruited_pairs: task.recruited_pairs.len(),
            recruited_srs: task.recruited_srs.len(),
            max_k_loc: task.max_k_loc,
            escalations: task.escalations,
            de_escalations: task.de_escalations,
            extension_bases: task.extension_bases,
            graph_vertices: task.graph_vertices,
            graph_transitions: task.graph_transitions,
            pass_count: task.pass_count,
            anchored_pairs_admitted,
            repeat_tail_anchors_rejected,
            anchor_resolved_branches,
            tip_resolved_branches,
            bubble_resolved_branches,
            proposal: task.proposal,
        });
    }
    Ok(LocalExtensionRoundResult {
        outcomes,
        stop_counts,
        anchored_pairs_admitted: round_anchored_pairs_admitted,
        repeat_tail_anchors_rejected: round_repeat_tail_anchors_rejected,
        anchor_resolved_branches: round_anchor_resolved_branches,
        tip_resolved_branches: round_tip_resolved_branches,
        bubble_resolved_branches: round_bubble_resolved_branches,
        graph_cache_evictions: round_graph_cache_evictions,
    })
}
