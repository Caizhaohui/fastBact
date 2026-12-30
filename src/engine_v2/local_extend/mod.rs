//! Phase S2 joint local extension (`FASTBACT_V2_SPEC_V1_1` §4).
//!
//! Every task owns one oriented physical seed terminus.  Tasks read an
//! immutable seed/evidence snapshot, recruit a complete mate/SR evidence group
//! through the indexed minimizer CSR, build exact high-k local micro-graphs at
//! `[41, 61, 81, 101, 127, 175, 225, 275]`, apply simultaneous relative
//! branch-noise suppression, escalate/de-escalate guardedly, and propose only
//! exact terminal docks (`>= 80 bp`, `>= 2` nonoverlapping unique 31-mer
//! anchors) through `SeedDockIndex` / `SeedUniqIndex`.
//!
//! No legacy graph/resolver module is imported or called.  Every parallel
//! operation executes inside the dedicated Rayon `ThreadPool` passed by the
//! engine through `pool.install(|| ...)`.

use crate::common::bitseq::{
    is_acgt_ascii, reverse_complement_ascii, ASCII_TO_2BIT, TWO_BIT_TO_ASCII,
};
use crate::common::sketch::splitmix64;
pub use crate::engine_v2::local_index::PersistentMinimizerCache;
use crate::engine_v2::local_index::{
    extract_minimizer_keys_k21_w15, DockSide, MinimizerIndex, PackedPePool, PackedSuperReadPool,
    SeedDockIndex, SeedSeq, SeedUniqIndex, DOCK_WINDOW_BASES, MINIMIZER_K, MINIMIZER_MAX_FREQUENCY,
    MINIMIZER_W, MIN_TRUSTED_SEED_LEN, SR_TAG,
};
use anyhow::{bail, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::collections::hash_map::Entry;
use std::collections::{BTreeSet, VecDeque};

// ---------------------------------------------------------------------------
// Constants and terminal stop reasons
// ---------------------------------------------------------------------------

/// Frozen local micro-graph k schedule.
pub const K_SCHEDULE: [usize; 8] = [41, 61, 81, 101, 127, 175, 225, 275];
/// Maximum scheduled local k.
pub const MAX_LOCAL_K: usize = 275;
/// Maximum local transition length (`k + 1`).
pub const MAX_LOCAL_TRANSITION_K: usize = 276;
/// Maximum representable bases in `[u64; 9]` (576 bits).
pub const MAX_KMER9_BASES: usize = 288;
/// Maximum significant transition bits: `2 * 276 = 552 <= 576`.
pub const MAX_TRANSITION_BITS: usize = 2 * MAX_LOCAL_TRANSITION_K;

pub const MAX_TASK_SOURCE_PAIRS: usize = 16_384;
pub const MAX_TASK_SR_RECORDS: usize = 16_384;
pub const MAX_TASK_DECODED_BASES: usize = 8 * 1024 * 1024;
pub const MAX_TASK_VERTICES: usize = 500_000;
pub const MAX_TASK_TRANSITIONS: usize = 1_000_000;
pub const MAX_TASK_EXTENSION_BASES: usize = 4_096;
pub const MAX_TASK_RECRUITMENT_PASSES: usize = 8;
pub const MAX_TASK_ARENA_BYTES: usize = 192 * 1024 * 1024;

/// Safe deterministic high-depth subsampling target in `[10_000, 12_288]`.
pub const SUBSAMPLE_SAFE_TARGET_PAIRS: usize = 12_288;

/// Deterministic 64-bit mixing function for uniform hash subsampling.
#[inline]
pub fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

/// Minimum exact overlap for direct recruitment admission.
pub const RECRUIT_MIN_EXACT_OVERLAP: usize = 41;
/// Minimum exact collinear target-terminal agreement for docking.
pub const DOCK_MIN_AGREEMENT_BASES: usize = 80;

/// Minimum anchored pair support for anchored branch disambiguation.
pub const ANCHOR_BRANCH_MIN_SUPPORT: u32 = 3;
/// Integer dominance ratio (`a_top1 >= ANCHOR_BRANCH_DOMINANCE_RATIO * a_top2`).
pub const ANCHOR_BRANCH_DOMINANCE_RATIO: u64 = 4;

/// Exact `[u64; 9]` packed canonical k-mer / (k+1)-mer representation.
///
/// The first base occupies the highest significant 2-bit group of the low
/// `2 * len` significant bits; unused high bits are always zero.  Ordering
/// compares all nine words from the most significant word downward.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Kmer9 {
    pub w: [u64; 9],
}

impl Kmer9 {
    #[inline]
    pub const fn zero() -> Self {
        Self { w: [0u64; 9] }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.w.iter().all(|&x| x == 0)
    }

    #[inline]
    pub fn mask_to_bits(&mut self, len_bases: usize) {
        if len_bases == 0 {
            self.w = [0u64; 9];
            return;
        }
        let total_bits = len_bases * 2;
        let full_words = total_bits / 64;
        let rem = total_bits % 64;
        if full_words < 9 {
            if rem > 0 {
                self.w[full_words] &= (1u64 << rem) - 1;
                for limb in self.w.iter_mut().skip(full_words + 1) {
                    *limb = 0;
                }
            } else {
                for limb in self.w.iter_mut().skip(full_words) {
                    *limb = 0;
                }
            }
        }
    }

    #[inline]
    pub fn shift_left2_or(&mut self, code: u8) {
        let mut carry = (code & 3) as u64;
        for limb in self.w.iter_mut() {
            let next = *limb >> 62;
            *limb = (*limb << 2) | carry;
            carry = next;
        }
    }

    #[inline]
    pub fn shift_right2(&mut self) {
        let mut carry = 0u64;
        for limb in self.w.iter_mut().rev() {
            let v = *limb;
            *limb = (v >> 2) | (carry << 62);
            carry = v & 3;
        }
    }

    #[inline]
    pub fn set_base_at_bitpos(&mut self, bitpos: usize, code: u8) {
        let word_idx = bitpos / 64;
        let shift = bitpos % 64;
        if word_idx < 9 && shift + 2 <= 64 {
            let mask = 3u64 << shift;
            self.w[word_idx] = (self.w[word_idx] & !mask) | (((code & 3) as u64) << shift);
        }
    }

    #[inline]
    pub fn push_base(&mut self, code: u8, len_bases: usize) {
        self.shift_left2_or(code);
        self.mask_to_bits(len_bases);
    }

    #[inline]
    pub fn base_at(&self, index: usize, len_bases: usize) -> u8 {
        if index >= len_bases {
            return 0;
        }
        let bitpos = 2 * (len_bases - 1 - index);
        let word_idx = bitpos / 64;
        let shift = bitpos % 64;
        if word_idx >= 9 {
            return 0;
        }
        ((self.w[word_idx] >> shift) & 3) as u8
    }

    /// Reverse complement of the low `len_bases` significant bases.
    pub fn revcomp(&self, len_bases: usize) -> Self {
        let mut out = Self::zero();
        if len_bases == 0 || len_bases > MAX_KMER9_BASES {
            return out;
        }
        for i in 0..len_bases {
            let code = self.base_at(len_bases - 1 - i, len_bases);
            out.push_base(code ^ 3, len_bases);
        }
        out.mask_to_bits(len_bases);
        out
    }

    /// Returns `(canonical_key, raw_is_rc)` where `raw_is_rc == true` means
    /// `self` is the reverse complement of the canonical key.
    #[inline]
    pub fn canonicalize(&self, len_bases: usize) -> (Self, bool) {
        let rc = self.revcomp(len_bases);
        if rc < *self {
            (rc, true)
        } else {
            (*self, false)
        }
    }

    pub fn from_ascii(seq: &[u8], len_bases: usize) -> Option<Self> {
        if seq.len() != len_bases || len_bases > MAX_KMER9_BASES {
            return None;
        }
        let mut out = Self::zero();
        for &b in seq {
            if !is_acgt_ascii(b) {
                return None;
            }
            out.push_base(ASCII_TO_2BIT[b as usize], len_bases);
        }
        Some(out)
    }

    pub fn to_ascii(&self, len_bases: usize) -> Vec<u8> {
        let mut out = Vec::with_capacity(len_bases);
        for i in 0..len_bases {
            out.push(TWO_BIT_TO_ASCII[self.base_at(i, len_bases) as usize]);
        }
        out
    }
}

impl Ord for Kmer9 {
    fn cmp(&self, other: &Self) -> Ordering {
        for i in (0..9).rev() {
            let c = self.w[i].cmp(&other.w[i]);
            if c != Ordering::Equal {
                return c;
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for Kmer9 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Scans canonical k-mers over ASCII sequence; masked/non-ACGT bases reset the
/// rolling window.  Callback receives `(start, canonical_key, raw_is_rc)`.
pub fn scan_canonical_kmer9<F>(seq: &[u8], k: usize, mut emit: F) -> bool
where
    F: FnMut(usize, Kmer9, bool),
{
    if k == 0 || k > MAX_KMER9_BASES || seq.len() < k {
        return false;
    }
    let mut fwd = Kmer9::zero();
    let mut rc = Kmer9::zero();
    let mut valid_run = 0usize;
    let mut any = false;
    for (pos, &b) in seq.iter().enumerate() {
        if !is_acgt_ascii(b) {
            fwd = Kmer9::zero();
            rc = Kmer9::zero();
            valid_run = 0;
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        fwd.push_base(code, k);
        rc.shift_right2();
        rc.set_base_at_bitpos(2 * (k - 1), code ^ 3);
        rc.mask_to_bits(k);
        valid_run += 1;
        if valid_run >= k {
            let start = pos + 1 - k;
            let raw_is_rc = rc < fwd;
            let key = if raw_is_rc { rc } else { fwd };
            debug_assert_eq!(key, fwd.canonicalize(k).0);
            emit(start, key, raw_is_rc);
            any = true;
        }
    }
    any
}

// ---------------------------------------------------------------------------
// StopReason and telemetry types
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum StopReason {
    Docked,
    MissingSupport,
    AmbiguousBranch,
    NoFeasibleK,
    Cycle,
    AmbiguousDock,
    ExtensionLimit,
    RecruitmentLimit,
    GraphLimit,
    ScratchLimit,
    Undocked,
}

impl StopReason {
    pub const ALL: [StopReason; 11] = [
        StopReason::Docked,
        StopReason::MissingSupport,
        StopReason::AmbiguousBranch,
        StopReason::NoFeasibleK,
        StopReason::Cycle,
        StopReason::AmbiguousDock,
        StopReason::ExtensionLimit,
        StopReason::RecruitmentLimit,
        StopReason::GraphLimit,
        StopReason::ScratchLimit,
        StopReason::Undocked,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            StopReason::Docked => "Docked",
            StopReason::MissingSupport => "MissingSupport",
            StopReason::AmbiguousBranch => "AmbiguousBranch",
            StopReason::NoFeasibleK => "NoFeasibleK",
            StopReason::Cycle => "Cycle",
            StopReason::AmbiguousDock => "AmbiguousDock",
            StopReason::ExtensionLimit => "ExtensionLimit",
            StopReason::RecruitmentLimit => "RecruitmentLimit",
            StopReason::GraphLimit => "GraphLimit",
            StopReason::ScratchLimit => "ScratchLimit",
            StopReason::Undocked => "Undocked",
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct StopReasonCounts {
    pub docked: u64,
    pub missing_support: u64,
    pub ambiguous_branch: u64,
    pub no_feasible_k: u64,
    pub cycle: u64,
    pub ambiguous_dock: u64,
    pub extension_limit: u64,
    pub recruitment_limit: u64,
    pub graph_limit: u64,
    pub scratch_limit: u64,
    pub undocked: u64,
}

impl StopReasonCounts {
    pub fn record(&mut self, reason: StopReason) {
        match reason {
            StopReason::Docked => self.docked += 1,
            StopReason::MissingSupport => self.missing_support += 1,
            StopReason::AmbiguousBranch => self.ambiguous_branch += 1,
            StopReason::NoFeasibleK => self.no_feasible_k += 1,
            StopReason::Cycle => self.cycle += 1,
            StopReason::AmbiguousDock => self.ambiguous_dock += 1,
            StopReason::ExtensionLimit => self.extension_limit += 1,
            StopReason::RecruitmentLimit => self.recruitment_limit += 1,
            StopReason::GraphLimit => self.graph_limit += 1,
            StopReason::ScratchLimit => self.scratch_limit += 1,
            StopReason::Undocked => self.undocked += 1,
        }
    }

    pub fn add(&mut self, other: &StopReasonCounts) {
        self.docked += other.docked;
        self.missing_support += other.missing_support;
        self.ambiguous_branch += other.ambiguous_branch;
        self.no_feasible_k += other.no_feasible_k;
        self.cycle += other.cycle;
        self.ambiguous_dock += other.ambiguous_dock;
        self.extension_limit += other.extension_limit;
        self.recruitment_limit += other.recruitment_limit;
        self.graph_limit += other.graph_limit;
        self.scratch_limit += other.scratch_limit;
        self.undocked += other.undocked;
    }

    pub fn total(&self) -> u64 {
        self.docked
            + self.missing_support
            + self.ambiguous_branch
            + self.no_feasible_k
            + self.cycle
            + self.ambiguous_dock
            + self.extension_limit
            + self.recruitment_limit
            + self.graph_limit
            + self.scratch_limit
            + self.undocked
    }
}

#[derive(Clone, Debug)]
pub struct LocalExtensionConfig {
    pub max_source_pairs: usize,
    pub max_sr_records: usize,
    pub max_decoded_bases: usize,
    pub max_vertices: usize,
    pub max_transitions: usize,
    pub max_extension_bases: usize,
    pub max_recruitment_passes: usize,
    pub max_task_arena_bytes: usize,
    pub min_dock_agreement: usize,
    pub min_recruit_overlap: usize,
    pub k_schedule: Vec<usize>,
}

impl Default for LocalExtensionConfig {
    fn default() -> Self {
        Self {
            max_source_pairs: MAX_TASK_SOURCE_PAIRS,
            max_sr_records: MAX_TASK_SR_RECORDS,
            max_decoded_bases: MAX_TASK_DECODED_BASES,
            max_vertices: MAX_TASK_VERTICES,
            max_transitions: MAX_TASK_TRANSITIONS,
            max_extension_bases: MAX_TASK_EXTENSION_BASES,
            max_recruitment_passes: MAX_TASK_RECRUITMENT_PASSES,
            max_task_arena_bytes: MAX_TASK_ARENA_BYTES,
            min_dock_agreement: DOCK_MIN_AGREEMENT_BASES,
            min_recruit_overlap: RECRUIT_MIN_EXACT_OVERLAP,
            k_schedule: K_SCHEDULE.to_vec(),
        }
    }
}

impl LocalExtensionConfig {
    pub fn for_tests() -> Self {
        Self::default()
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum TerminusSide {
    Left = 0,
    Right = 1,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SeedEnd {
    pub seed_id: u32,
    pub side: TerminusSide,
}

impl SeedEnd {
    pub fn new(seed_id: u32, side: TerminusSide) -> Self {
        Self { seed_id, side }
    }

    pub fn left(seed_id: u32) -> Self {
        Self::new(seed_id, TerminusSide::Left)
    }

    pub fn right(seed_id: u32) -> Self {
        Self::new(seed_id, TerminusSide::Right)
    }

    /// Outward-facing oriented sequence of a seed terminus: `Right` is seed
    /// forward, `Left` is the reverse complement of the seed.
    pub fn is_rc_orientation(self) -> bool {
        matches!(self.side, TerminusSide::Left)
    }
}

pub fn oriented_seed_sequence(seed: &SeedSeq, end: SeedEnd) -> Vec<u8> {
    if end.is_rc_orientation() {
        reverse_complement_ascii(&seed.seq)
    } else {
        seed.seq.clone()
    }
}

/// Sequence of a seed starting at `end` and proceeding inward through it.
pub fn inward_seed_sequence(seed: &SeedSeq, end: SeedEnd) -> Vec<u8> {
    if end.is_rc_orientation() {
        seed.seq.clone()
    } else {
        reverse_complement_ascii(&seed.seq)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DockProposal {
    pub source_end: SeedEnd,
    pub target_end: SeedEnd,
    pub gap: i64,
    /// Positive bridge oriented from `source_end` outward toward `target_end`.
    pub bridge: Vec<u8>,
    pub agreement_bases: usize,
    pub unique_anchors: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LocalExtensionOutcome {
    pub source_end: SeedEnd,
    pub stop_reason: StopReason,
    pub recruited_pairs: usize,
    pub recruited_srs: usize,
    pub max_k_loc: usize,
    pub escalations: usize,
    pub de_escalations: usize,
    pub extension_bases: usize,
    pub graph_vertices: usize,
    pub graph_transitions: usize,
    pub pass_count: usize,
    pub anchored_pairs_admitted: u64,
    pub repeat_tail_anchors_rejected: u64,
    pub anchor_resolved_branches: u64,
    pub tip_resolved_branches: u64,
    pub bubble_resolved_branches: u64,
    pub proposal: Option<DockProposal>,
}

#[derive(Clone, Debug)]
pub struct LocalExtensionRoundResult {
    pub outcomes: Vec<LocalExtensionOutcome>,
    pub stop_counts: StopReasonCounts,
    pub anchored_pairs_admitted: u64,
    pub repeat_tail_anchors_rejected: u64,
    pub anchor_resolved_branches: u64,
    pub tip_resolved_branches: u64,
    pub bubble_resolved_branches: u64,
    pub graph_cache_evictions: u64,
}

impl LocalExtensionRoundResult {
    pub fn walks_ok(&self) -> u64 {
        self.stop_counts.docked
    }
}

// ---------------------------------------------------------------------------

mod kmer9;
mod local_graph;
mod lookahead;
mod walk;

pub use kmer9::*;
pub use local_graph::*;
pub use lookahead::*;
pub use walk::*;
