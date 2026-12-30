//! Phase S2 physical bridge verification (`FASTBACT_V2_SPEC_V1_1` §5 + V1.2
//! amendment `RT-S0-10`).
//!
//! Implements:
//! - serial insert calibration (`mu`, `sigma`, `rho`, eligible domains);
//! - exact pure-`std` `f64` Gaussian tail `Q(z)` and length-biased crossing
//!   moments;
//! - Lock 1 reciprocal one-to-one docking;
//! - Lock 2 left-truncated conditional insert test with collapsed-coordinate
//!   effective span `G_eff`;
//! - Lock 3 two-sided 25% competition;
//! - Lock 4 full indexed physical validation (`ValidationIndex`, no 8,192
//!   cap), including Discordant clusters and `RT-S0-10` exact `k=31`
//!   distinct-pair copy-number provenance;
//! - three immutable-snapshot rounds, deterministic component commit and
//!   500..=999 bp island reclamation.
//!
//! Zero legacy graph/resolver imports or calls.

use crate::common::bitseq::{is_acgt_ascii, reverse_complement_ascii, ASCII_TO_2BIT};
use crate::engine_v2::local_extend::{
    inward_seed_sequence, mix64, oriented_seed_sequence, run_local_extension_round_with_cache,
    DockProposal, Kmer9, LocalExtensionConfig, LocalExtensionOutcome, SeedEnd, StopReason,
    StopReasonCounts, TerminusSide,
};
pub use crate::engine_v2::local_index::PersistentMinimizerCache;
use crate::engine_v2::local_index::{
    is_sr_posting, pe_ord_pair_id, untag_sr_ord, PackedPePool, PackedSuperReadPool, SeedDockIndex,
    SeedSeq, SeedUniqIndex, ValidationIndex, MINIMIZER_MAX_FREQUENCY, MIN_TRUSTED_SEED_LEN,
};
use crate::engine_v2::seed_extract::minimal_rotation;
use anyhow::{bail, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::collections::BTreeSet;
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};

// ---------------------------------------------------------------------------
// Constants
// ---------------------------------------------------------------------------

pub const DEFAULT_MIN_CALIB_PAIRS: usize = 1_000;
pub const LOCK2_MIN_ANCHOR_DEPTH: usize = 62;
pub const LOCK4_FLANK_BASES: usize = 300;
pub const LOCK4_JUNCTION_SIDE_BASES: usize = 20;
pub const LOCK4_MIN_JUNCTION_PAIRS: usize = 3;
pub const LOCK4_DISCORDANCE_WINDOW: usize = 100;
pub const LOCK4_DEPTH_WINDOW: usize = 50;
pub const LOCK4_CORE_BASELINE_BASES: usize = 100;
pub const LOCK4_DUP_LONG_MATCH_LEN: usize = 127;
pub const PRODUCTION_ROUNDS: usize = 3;
pub const ISLAND_RECLAIM_MIN_UNIQUE_FRAC_NUM: usize = 9;
pub const ISLAND_RECLAIM_MIN_UNIQUE_FRAC_DEN: usize = 10;

/// Deterministic cap on candidate PE/SR pairs entering Lock 2/Lock 4 loops.
pub const MAX_VERIFY_CANDIDATE_PAIRS: usize = 4_096;
/// Per-batch unique validation query-key ceiling for `ValidationIndex` builds.
pub const VALIDATION_BATCH_MAX_UNION_KEYS: usize = 400_000;
/// Global seed 31-mer anchor posting ceiling (ultra-high-frequency repeats skipped).
const GLOBAL_SEED_MAX_POSTINGS: usize = 64;
/// Per-read candidate seed placement caps (conservative ambiguity saturation).
const MAX_PLACEMENT_SEEDS_PER_READ: usize = 64;
const MAX_PLACEMENT_STARTS_PER_READ: usize = 512;
/// Floor posting cap for high-frequency repeat validation k=31 anchors.
/// Raised from 256 to 512 so Lock 4.3 remains sensitive to 4-7x repeats with
/// PE+SR posting load (2-3 postings per pair).
const VALIDATION_POSTING_CAP_FLOOR: usize = 512;
/// Lock 4 validation posting cap multiplier over estimated haploid depth C1:
/// `max(512, 24 * C1)`.
const VALIDATION_POSTING_CAP_MULTIPLIER: f64 = 24.0;

#[allow(clippy::excessive_precision)]
const SQRT_2PI: f64 = 2.5066282746310005024157652848110452530069867406099;

// ---------------------------------------------------------------------------

mod lock_gates;
mod mate_index;
mod moments;
mod verify_round;

pub use lock_gates::*;
pub use mate_index::*;
pub use moments::*;
pub use verify_round::*;

// Candidate / context / verification types
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct JoinCandidate {
    pub source_end: SeedEnd,
    pub target_end: SeedEnd,
    pub gap: i64,
    pub bridge: Vec<u8>,
    /// True only when Lock 1 promoted an exclusively one-sided dock proposal
    /// (never set by reciprocal pairing).
    pub one_sided: bool,
}

impl JoinCandidate {
    pub fn swapped(&self) -> Self {
        let bridge = if self.gap > 0 {
            reverse_complement_ascii(&self.bridge)
        } else {
            Vec::new()
        };
        Self {
            source_end: self.target_end,
            target_end: self.source_end,
            gap: self.gap,
            bridge,
            one_sided: self.one_sided,
        }
    }
    fn canonicalized(&self) -> Self {
        if (self.source_end, self.target_end) <= (self.target_end, self.source_end) {
            self.clone()
        } else {
            self.swapped()
        }
    }
}

#[derive(Clone, Debug)]
pub struct JoinVerification {
    pub accepted: bool,
    pub rejection: Option<&'static str>,
    /// Typed Lock 2 sub-reason single source of truth (`Some` iff Lock 2
    /// rejected this candidate).
    pub lock2_reason: Option<Lock2RejectReason>,
    pub candidate: JoinCandidate,
    pub g_eff: f64,
    pub x_a: Option<usize>,
    pub x_b: Option<usize>,
    pub moments: Option<CrossingMoments>,
    pub n_obs: u64,
    pub n_obs_gate: u64,
    pub median_l_obs: Option<f64>,
    pub junction_supports: Vec<u32>,
    pub competition_support: (u64, u64, u64),
    pub duplication_candidates: usize,
    pub repeat_exemptions: usize,
    pub window_len: usize,
    /// Candidate pairs entering the Lock 2/Lock 4 loops after filtering and
    /// deterministic subsampling.
    pub candidate_pairs: usize,
    /// Deduplicated eligible candidate pair count before subsampling.
    pub candidate_pairs_total: usize,
    /// High-frequency repeat validation keys skipped in this candidate.
    pub filtered_repeat_keys: usize,
    /// Whether `candidate_pairs` was deterministically subsampled.
    pub subsampled_pairs: bool,
    /// Worst observed Lock 4 discordance ratio `max_disc_num / max_disc_den`
    /// over informative window starts (`informative[k] > 0`).
    pub max_disc_num: u64,
    pub max_disc_den: u64,
}

impl JoinVerification {
    fn reject(mut self, reason: &'static str) -> Self {
        self.accepted = false;
        self.rejection = Some(reason);
        self
    }

    fn reject_lock2(mut self, reason: Lock2RejectReason) -> Self {
        self.accepted = false;
        self.lock2_reason = Some(reason);
        self.rejection = Some(reason.as_str());
        self
    }
}

pub fn reciprocal_proposals_match(forward: &DockProposal, reverse: &DockProposal) -> bool {
    if forward.source_end != reverse.target_end || forward.target_end != reverse.source_end {
        return false;
    }
    if forward.source_end == forward.target_end {
        return false;
    }
    if forward.gap != reverse.gap {
        return false;
    }
    if forward.gap > 0 {
        if forward.bridge.len() != forward.gap as usize
            || reverse.bridge.len() != reverse.gap as usize
        {
            return false;
        }
        reverse.bridge == reverse_complement_ascii(&forward.bridge)
    } else {
        forward.bridge.is_empty() && reverse.bridge.is_empty()
    }
}

/// Lock 1 reciprocal check for an explicit pair of oriented dock proposals.
pub fn check_reciprocal(forward: &DockProposal, reverse: &DockProposal) -> Option<JoinCandidate> {
    if !reciprocal_proposals_match(forward, reverse) {
        return None;
    }
    Some(
        JoinCandidate {
            source_end: forward.source_end,
            target_end: forward.target_end,
            gap: forward.gap,
            bridge: forward.bridge.clone(),
            one_sided: false,
        }
        .canonicalized(),
    )
}

/// Promotes a single oriented one-sided dock proposal into a candidate after
/// validating endpoint distinction and gap/bridge consistency.
pub fn promote_one_sided(p: &DockProposal) -> Option<JoinCandidate> {
    if p.source_end == p.target_end {
        return None;
    }
    if p.gap > 0 {
        if p.bridge.len() != p.gap as usize {
            return None;
        }
    } else if !p.bridge.is_empty() {
        return None;
    }
    Some(
        JoinCandidate {
            source_end: p.source_end,
            target_end: p.target_end,
            gap: p.gap,
            bridge: p.bridge.clone(),
            one_sided: true,
        }
        .canonicalized(),
    )
}

/// Lock 1 pairing over a completed local-extension round.
///
/// Reciprocal proposal pairs (`len == 2`) keep the strict reciprocal check and
/// never demote on mismatch. A lone proposal `A -> B` is promoted as strictly
/// exclusive one-sided iff all four exclusivity guards hold:
/// 1. `outgoing[A]` targets only `B`, with `A` not `AmbiguousDock`;
/// 2. `outgoing[B]` is empty and `B` is not `AmbiguousDock`;
/// 3. `incoming[B]` is sourced only from `A`;
/// 4. `incoming[A]` is empty (no competing `D -> A`).
pub fn pair_lock1_proposals(outcomes: &[LocalExtensionOutcome]) -> (Vec<JoinCandidate>, usize) {
    let mut outgoing: FxHashMap<SeedEnd, Vec<&DockProposal>> = FxHashMap::default();
    let mut incoming: FxHashMap<SeedEnd, Vec<&DockProposal>> = FxHashMap::default();
    let mut ambiguous_dock: FxHashSet<SeedEnd> = FxHashSet::default();
    let mut by_pair: FxHashMap<(SeedEnd, SeedEnd), Vec<DockProposal>> = FxHashMap::default();
    for outcome in outcomes {
        if outcome.stop_reason == StopReason::AmbiguousDock {
            ambiguous_dock.insert(outcome.source_end);
        }
        if let Some(p) = &outcome.proposal {
            outgoing.entry(p.source_end).or_default().push(p);
            incoming.entry(p.target_end).or_default().push(p);
            let key = if p.source_end <= p.target_end {
                (p.source_end, p.target_end)
            } else {
                (p.target_end, p.source_end)
            };
            by_pair.entry(key).or_default().push(p.clone());
        }
    }
    let mut pair_keys: Vec<(SeedEnd, SeedEnd)> = by_pair.keys().copied().collect();
    pair_keys.sort_unstable();
    let mut candidates: Vec<JoinCandidate> = Vec::new();
    let mut lock1_rejections = 0usize;
    for key in pair_keys {
        let proposals = by_pair.remove(&key).unwrap_or_default();
        match proposals.len() {
            2 => {
                let p_low = proposals
                    .iter()
                    .find(|p| p.source_end == key.0 && p.target_end == key.1);
                let p_high = proposals
                    .iter()
                    .find(|p| p.source_end == key.1 && p.target_end == key.0);
                let (Some(p_low), Some(p_high)) = (p_low, p_high) else {
                    lock1_rejections += 1;
                    continue;
                };
                let Some(cand) = check_reciprocal(p_low, p_high) else {
                    lock1_rejections += 1;
                    continue;
                };
                candidates.push(cand);
            }
            1 => {
                let p = &proposals[0];
                let a = p.source_end;
                let b = p.target_end;
                let a_out_only_b = !ambiguous_dock.contains(&a)
                    && outgoing
                        .get(&a)
                        .is_some_and(|list| list.len() == 1 && list[0].target_end == b);
                let b_has_no_outgoing = outgoing.get(&b).is_none_or(|list| list.is_empty())
                    && !ambiguous_dock.contains(&b);
                let b_in_only_a = incoming.get(&b).is_some_and(|list| list.len() == 1);
                let a_has_no_incoming = incoming.get(&a).is_none_or(|list| list.is_empty());
                if a_out_only_b && b_has_no_outgoing && b_in_only_a && a_has_no_incoming {
                    if let Some(cand) = promote_one_sided(p) {
                        candidates.push(cand);
                    } else {
                        lock1_rejections += 1;
                    }
                } else {
                    lock1_rejections += 1;
                }
            }
            _ => lock1_rejections += 1,
        }
    }
    (candidates, lock1_rejections)
}

// ---------------------------------------------------------------------------
