//! Phase S2 joint local extension (`SKESA_V2_SPEC_V1_1` §4).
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
pub use crate::skesa_v2::local_index::PersistentMinimizerCache;
use crate::skesa_v2::local_index::{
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
// Record and sequence helpers
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum RecordKey {
    Pe(u32),
    Sr(u32),
}

impl RecordKey {
    pub fn pair_id(self, sr_pool: &PackedSuperReadPool) -> Option<u32> {
        match self {
            RecordKey::Pe(ord) => Some(ord / 2),
            RecordKey::Sr(ord) => sr_pool.pair_id(ord),
        }
    }
}

fn record_len(rec: RecordKey, pe: &PackedPePool, sr: &PackedSuperReadPool) -> usize {
    match rec {
        RecordKey::Pe(ord) => pe.mate_len(ord),
        RecordKey::Sr(ord) => sr.sr_len(ord),
    }
}

fn decode_record(rec: RecordKey, pe: &PackedPePool, sr: &PackedSuperReadPool) -> Vec<u8> {
    let mut out = Vec::new();
    decode_record_into(rec, pe, sr, &mut out);
    out
}

fn decode_record_into(
    rec: RecordKey,
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    out: &mut Vec<u8>,
) {
    out.clear();
    match rec {
        RecordKey::Pe(ord) => pe.decode_mate_into(ord, out),
        RecordKey::Sr(ord) => sr.decode_sr_into(ord, out),
    }
}

fn posting_to_record(posting: u32) -> RecordKey {
    if (posting & SR_TAG) != 0 {
        RecordKey::Sr(posting & (SR_TAG - 1))
    } else {
        RecordKey::Pe(posting)
    }
}

fn find_seed(seeds: &[SeedSeq], id: u32) -> Option<&SeedSeq> {
    if let Some(s) = seeds.get(id as usize) {
        if s.id == id {
            return Some(s);
        }
    }
    seeds.iter().find(|s| s.id == id)
}

/// Returns the outward terminal query length `min(W, 500)` where
/// `W = min(L, ceil(mu + 4*sigma) + 300)` when calibrated and
/// `W = min(L, 1500)` otherwise.
pub fn pass1_query_window(seed_len: usize, mu_sigma: Option<(f64, f64)>) -> usize {
    let w = match mu_sigma {
        Some((mu, sigma)) => crate::skesa_v2::local_index::terminal_window_w(seed_len, mu, sigma),
        None => seed_len.min(crate::skesa_v2::local_index::PRE_CALIBRATION_TERMINAL_WINDOW_BASES),
    };
    w.min(500).max(1).min(seed_len)
}

/// Scans canonical `(k=21, w=15)` minimizer occurrences with positions and
/// strand flag `(key, start, raw_is_rc)`.
pub fn minimizer_occurrences(seq: &[u8]) -> Vec<(u64, usize, bool)> {
    if seq.len() < MINIMIZER_K {
        return Vec::new();
    }
    let mask = (1u64 << (2 * MINIMIZER_K)) - 1;
    let rc_shift = (2 * (MINIMIZER_K - 1)) as u32;
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid_run = 0usize;
    // (pos, key, hash, is_rc)
    let mut deque: VecDeque<(usize, u64, u64, bool)> = VecDeque::new();
    let mut out: Vec<(u64, usize, bool)> = Vec::new();
    for (pos, &b) in seq.iter().enumerate() {
        if !is_acgt_ascii(b) {
            fwd = 0;
            rev = 0;
            valid_run = 0;
            deque.clear();
            continue;
        }
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | ((c ^ 3) << rc_shift);
        valid_run += 1;
        if valid_run < MINIMIZER_K {
            continue;
        }
        let start = pos + 1 - MINIMIZER_K;
        let is_rc = rev < fwd;
        let key = if is_rc { rev } else { fwd };
        let hash = splitmix64(key);
        while let Some(&(front_pos, _, _, _)) = deque.front() {
            if front_pos + MINIMIZER_W <= start {
                deque.pop_front();
            } else {
                break;
            }
        }
        while let Some(&(_, back_key, back_hash, _)) = deque.back() {
            if back_hash > hash || (back_hash == hash && back_key > key) {
                deque.pop_back();
            } else {
                break;
            }
        }
        deque.push_back((start, key, hash, is_rc));
        if valid_run >= MINIMIZER_K + MINIMIZER_W - 1 {
            // The emitted minimizer belongs to the complete 15-window ending
            // at `start`; the deque front stores the selected key occurrence
            // position.
            if let Some(&(front_pos, mkey, _, mrc)) = deque.front() {
                out.push((mkey, front_pos, mrc));
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Scans canonical `min_overlap`-mers over ASCII sequence using a compact
/// `u128` rolling key (`k <= 64`).  Non-ACGT bases reset the rolling window.
/// Emits the canonical key (minimum of forward and reverse-complement encodings).
fn scan_canonical_window_u128<F>(seq: &[u8], k: usize, mut emit: F) -> bool
where
    F: FnMut(u128),
{
    if k == 0 || k > 64 || seq.len() < k {
        return false;
    }
    let bits = 2 * k;
    let mask = if bits == 128 {
        u128::MAX
    } else {
        (1u128 << bits) - 1
    };
    let rc_shift = (2 * (k - 1)) as u32;
    let mut fwd = 0u128;
    let mut rev = 0u128;
    let mut valid_run = 0usize;
    let mut any = false;
    for &b in seq {
        if !is_acgt_ascii(b) {
            fwd = 0;
            rev = 0;
            valid_run = 0;
            continue;
        }
        let c = ASCII_TO_2BIT[b as usize] as u128;
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | ((c ^ 3) << rc_shift);
        valid_run += 1;
        if valid_run >= k {
            let key = if rev < fwd { rev } else { fwd };
            emit(key);
            any = true;
        }
    }
    any
}

/// Occurrence list for one minimizer key: inline single entry avoids a heap
/// allocation for the common single-occurrence case.
enum OccList {
    One(u64),
    Many(Vec<u64>),
}

impl OccList {
    #[inline]
    fn push(&mut self, packed: u64) {
        let prev = std::mem::replace(self, OccList::One(0));
        match prev {
            OccList::One(first) => {
                *self = OccList::Many(vec![first, packed]);
            }
            OccList::Many(mut v) => {
                v.push(packed);
                *self = OccList::Many(v);
            }
        }
    }
}

#[inline]
fn packed_q_occ(q_idx: u32, pos: usize) -> u64 {
    debug_assert!(pos <= u32::MAX as usize);
    ((q_idx as u64) << 32) | (pos as u64 & 0xffff_ffff)
}

#[inline]
fn register_collinear_hit(
    delta_first: &mut FxHashMap<(u32, i64), u64>,
    packed: u64,
    key: u64,
    cpos: usize,
) -> bool {
    let q_idx = (packed >> 32) as u32;
    let q_pos = (packed & 0xffff_ffff) as u32;
    let delta = q_pos as i64 - cpos as i64;
    match delta_first.entry((q_idx, delta)) {
        Entry::Vacant(v) => {
            v.insert(key);
            false
        }
        Entry::Occupied(o) => *o.get() != key,
    }
}

/// Per-pass admissibility index over all query sequences.  Semantics are
/// byte-for-byte identical to testing each query with
/// `has_two_collinear_minimizers(q, cand) || has_exact_overlap(q, cand, min_overlap)`
/// but avoids recomputing query minimizers / exact k-mers per candidate.
struct QueryAdmissibilityIndex {
    min_overlap: usize,
    exact_short: Option<FxHashSet<u128>>,
    exact_long: Option<FxHashSet<Kmer9>>,
    min_fwd: FxHashMap<u64, OccList>,
    min_rc: FxHashMap<u64, OccList>,
}

impl QueryAdmissibilityIndex {
    fn build(query_seqs: &[Vec<u8>], min_overlap: usize) -> Self {
        let mut exact_short: Option<FxHashSet<u128>> = None;
        let mut exact_long: Option<FxHashSet<Kmer9>> = None;
        if min_overlap > 0 && min_overlap <= MAX_KMER9_BASES {
            if min_overlap <= 64 {
                let mut set: FxHashSet<u128> = FxHashSet::default();
                for q in query_seqs {
                    scan_canonical_window_u128(q, min_overlap, |key| {
                        set.insert(key);
                    });
                }
                exact_short = Some(set);
            } else {
                let mut set: FxHashSet<Kmer9> = FxHashSet::default();
                for q in query_seqs {
                    scan_canonical_kmer9(q, min_overlap, |_, key, _| {
                        set.insert(key);
                    });
                }
                exact_long = Some(set);
            }
        }
        let mut min_fwd: FxHashMap<u64, OccList> = FxHashMap::default();
        let mut min_rc: FxHashMap<u64, OccList> = FxHashMap::default();
        for (q_idx, q) in query_seqs.iter().enumerate() {
            let q_occ = minimizer_occurrences(q);
            if q_occ.len() < 2 {
                continue;
            }
            let q_idx = q_idx as u32;
            for (key, pos, is_rc) in q_occ {
                let packed = packed_q_occ(q_idx, pos);
                let map = if is_rc { &mut min_rc } else { &mut min_fwd };
                match map.entry(key) {
                    Entry::Vacant(v) => {
                        v.insert(OccList::One(packed));
                    }
                    Entry::Occupied(mut o) => o.get_mut().push(packed),
                }
            }
        }
        Self {
            min_overlap,
            exact_short,
            exact_long,
            min_fwd,
            min_rc,
        }
    }

    fn collinear_orientation_hits(&self, seq: &[u8]) -> bool {
        let occ = minimizer_occurrences(seq);
        if occ.is_empty() {
            return false;
        }
        let mut delta_first: FxHashMap<(u32, i64), u64> = FxHashMap::default();
        for (key, cpos, cflag) in occ {
            let map = if cflag { &self.min_rc } else { &self.min_fwd };
            let Some(list) = map.get(&key) else {
                continue;
            };
            match list {
                OccList::One(packed) => {
                    if register_collinear_hit(&mut delta_first, *packed, key, cpos) {
                        return true;
                    }
                }
                OccList::Many(entries) => {
                    for &packed in entries {
                        if register_collinear_hit(&mut delta_first, packed, key, cpos) {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    fn admits(&self, candidate: &[u8]) -> bool {
        if self.min_overlap > 0 && candidate.len() >= self.min_overlap {
            if let Some(set) = &self.exact_short {
                if !set.is_empty() {
                    let mut found = false;
                    scan_canonical_window_u128(candidate, self.min_overlap, |key| {
                        if !found && set.contains(&key) {
                            found = true;
                        }
                    });
                    if found {
                        return true;
                    }
                }
            } else if let Some(set) = &self.exact_long {
                if !set.is_empty() {
                    let mut found = false;
                    scan_canonical_kmer9(candidate, self.min_overlap, |_, key, _| {
                        if !found && set.contains(&key) {
                            found = true;
                        }
                    });
                    if found {
                        return true;
                    }
                }
            }
        }
        if self.min_fwd.is_empty() && self.min_rc.is_empty() {
            return false;
        }
        if self.collinear_orientation_hits(candidate) {
            return true;
        }
        let rc = reverse_complement_ascii(candidate);
        self.collinear_orientation_hits(&rc)
    }
}

/// Reference brute-force predicate retained for debug-build equivalence checks.
#[cfg(debug_assertions)]
fn has_two_collinear_minimizers(query: &[u8], candidate: &[u8]) -> bool {
    let q_occ = minimizer_occurrences(query);
    if q_occ.len() < 2 {
        return false;
    }
    let mut q_by_key: FxHashMap<u64, Vec<(usize, bool)>> = FxHashMap::default();
    for &(key, pos, is_rc) in &q_occ {
        q_by_key.entry(key).or_default().push((pos, is_rc));
    }
    let check_orientation = |seq: &[u8]| -> bool {
        let c_occ = minimizer_occurrences(seq);
        let mut deltas: FxHashMap<i64, FxHashSet<u64>> = FxHashMap::default();
        for (key, cpos, cflag) in c_occ {
            if let Some(qs) = q_by_key.get(&key) {
                for &(qpos, qflag) in qs {
                    if qflag == cflag {
                        let delta = qpos as i64 - cpos as i64;
                        let entry = deltas.entry(delta).or_default();
                        entry.insert(key);
                        if entry.len() >= 2 {
                            return true;
                        }
                    }
                }
            }
        }
        false
    };
    if check_orientation(candidate) {
        return true;
    }
    let rc = reverse_complement_ascii(candidate);
    check_orientation(&rc)
}

/// Reference brute-force predicate retained for debug-build equivalence checks.
#[cfg(debug_assertions)]
fn has_exact_overlap(query: &[u8], candidate: &[u8], min_overlap: usize) -> bool {
    if min_overlap == 0 || query.len() < min_overlap || candidate.len() < min_overlap {
        return false;
    }
    let mut qkeys: FxHashSet<Kmer9> = FxHashSet::default();
    scan_canonical_kmer9(query, min_overlap, |_, key, _| {
        qkeys.insert(key);
    });
    if qkeys.is_empty() {
        return false;
    }
    let mut found = false;
    scan_canonical_kmer9(candidate, min_overlap, |_, key, _| {
        if qkeys.contains(&key) {
            found = true;
        }
    });
    found
}

/// Reference brute-force predicate retained for debug-build equivalence checks.
#[cfg(debug_assertions)]
fn candidate_admissible(query_seqs: &[Vec<u8>], candidate_seq: &[u8], min_overlap: usize) -> bool {
    for q in query_seqs {
        if has_two_collinear_minimizers(q, candidate_seq)
            || has_exact_overlap(q, candidate_seq, min_overlap)
        {
            return true;
        }
    }
    false
}

// ---------------------------------------------------------------------------
// Local micro-graph
// ---------------------------------------------------------------------------

const MAP_ENTRY_BYTES: usize = (std::mem::size_of::<(Kmer9, u32)>() + 16) * 2;
const SET_ENTRY_BYTES: usize = (std::mem::size_of::<Kmer9>() + 16) * 2;

/// P1-04 explicit hash-table growth projection.  When inserting a new key
/// crosses the 7/8 growth threshold (or the table is still unallocated), the
/// projected capacity is the rehash target `(capacity * 2).max(next_len)`;
/// otherwise it is the existing `max(next_len, capacity)`.
#[inline]
fn projected_hash_capacity(len: usize, capacity: usize, is_new: bool) -> usize {
    let next_len = len.saturating_add(usize::from(is_new));
    if capacity == 0 || next_len > capacity.saturating_mul(7) / 8 {
        capacity.saturating_mul(2).max(next_len)
    } else {
        next_len.max(capacity)
    }
}

struct LocalGraph {
    k: usize,
    transitions: FxHashMap<Kmer9, u32>,
    anchored_transitions: FxHashMap<Kmer9, u32>,
    vertices: FxHashSet<Kmer9>,
    saw_transition_window: bool,
}

impl LocalGraph {
    fn accounted_bytes(&self) -> usize {
        self.transitions
            .len()
            .saturating_mul(MAP_ENTRY_BYTES)
            .saturating_add(
                self.anchored_transitions
                    .len()
                    .saturating_mul(MAP_ENTRY_BYTES),
            )
            .saturating_add(self.vertices.len().saturating_mul(SET_ENTRY_BYTES))
    }
}

fn build_local_graph(
    k: usize,
    task: &TaskRuntime,
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    cfg: &LocalExtensionConfig,
    remaining_arena_budget: usize,
) -> Result<LocalGraph, StopReason> {
    let mut transitions: FxHashMap<Kmer9, u32> = FxHashMap::default();
    let mut anchored_transitions: FxHashMap<Kmer9, u32> = FxHashMap::default();
    let mut vertices: FxHashSet<Kmer9> = FxHashSet::default();
    let mut saw_transition_window = false;
    let mut seq_bufs: [Vec<u8>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut pair_trans: FxHashSet<Kmer9> = FxHashSet::default();
    let mut pair_anchored_trans: FxHashSet<Kmer9> = FxHashSet::default();
    let mut pair_verts: FxHashSet<Kmer9> = FxHashSet::default();
    // P1-04: explicit rehash-capacity arena accounting across all six
    // containers.  `projected` receives projected capacities (entries) after
    // the prospective insert, so crossing the 7/8 growth threshold charges
    // `(capacity * 2).max(next_len)` BEFORE `insert` can trigger reallocation.
    let projected = |transitions_cap: usize,
                     anchored_cap: usize,
                     vertices_cap: usize,
                     p_t_cap: usize,
                     p_a_cap: usize,
                     p_v_cap: usize|
     -> usize {
        transitions_cap
            .saturating_mul(MAP_ENTRY_BYTES)
            .saturating_add(anchored_cap.saturating_mul(MAP_ENTRY_BYTES))
            .saturating_add(vertices_cap.saturating_mul(SET_ENTRY_BYTES))
            .saturating_add(
                p_t_cap
                    .saturating_add(p_a_cap)
                    .saturating_add(p_v_cap)
                    .saturating_mul(SET_ENTRY_BYTES),
            )
    };
    for &pair_id in task.recruited_pairs.iter() {
        pair_trans.clear();
        pair_anchored_trans.clear();
        pair_verts.clear();
        let mut records: [Option<RecordKey>; 3] = [None, None, None];
        let ord0 = pair_id.saturating_mul(2);
        if (ord0 as usize) < pe.mate_count() {
            records[0] = Some(RecordKey::Pe(ord0));
        }
        if ((ord0 + 1) as usize) < pe.mate_count() {
            records[1] = Some(RecordKey::Pe(ord0 + 1));
        }
        if let Some(sr_ord) = sr.sr_ord_for_pair(pair_id) {
            records[2] = Some(RecordKey::Sr(sr_ord));
        }
        for i in 0..3 {
            if let Some(rec) = records[i] {
                decode_record_into(rec, pe, sr, &mut seq_bufs[i]);
            } else {
                seq_bufs[i].clear();
            }
        }
        // P1-01: crediting provenance is per record and was classified once at
        // pair admission: PE partner mates are credited together iff at least
        // one PE mate individually passed the inward unique-flank check; the
        // SR record is credited only when the SR itself individually passed
        // the non-inward check.
        let (pe_anchor_present, sr_anchor_present) = task
            .anchored_pairs
            .get(&pair_id)
            .copied()
            .unwrap_or((false, false));
        for i in 0..3 {
            let Some(rec) = records[i] else {
                continue;
            };
            let credit_anchor = match rec {
                RecordKey::Pe(_) => pe_anchor_present,
                RecordKey::Sr(_) => sr_anchor_present,
            };
            let seq = &seq_bufs[i];
            let mut scan_over_budget = false;
            scan_canonical_kmer9(seq, k + 1, |_, key, _| {
                if scan_over_budget {
                    return;
                }
                saw_transition_window = true;
                let is_new = !pair_trans.contains(&key);
                let proj = projected(
                    projected_hash_capacity(transitions.len(), transitions.capacity(), false),
                    projected_hash_capacity(
                        anchored_transitions.len(),
                        anchored_transitions.capacity(),
                        false,
                    ),
                    projected_hash_capacity(vertices.len(), vertices.capacity(), false),
                    projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), is_new),
                    projected_hash_capacity(
                        pair_anchored_trans.len(),
                        pair_anchored_trans.capacity(),
                        false,
                    ),
                    projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), false),
                );
                if proj > remaining_arena_budget {
                    scan_over_budget = true;
                    return;
                }
                pair_trans.insert(key);
                if credit_anchor {
                    let is_new = !pair_anchored_trans.contains(&key);
                    let proj = projected(
                        projected_hash_capacity(transitions.len(), transitions.capacity(), false),
                        projected_hash_capacity(
                            anchored_transitions.len(),
                            anchored_transitions.capacity(),
                            false,
                        ),
                        projected_hash_capacity(vertices.len(), vertices.capacity(), false),
                        projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), false),
                        projected_hash_capacity(
                            pair_anchored_trans.len(),
                            pair_anchored_trans.capacity(),
                            is_new,
                        ),
                        projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), false),
                    );
                    if proj > remaining_arena_budget {
                        scan_over_budget = true;
                        return;
                    }
                    pair_anchored_trans.insert(key);
                }
            });
            if scan_over_budget {
                return Err(StopReason::ScratchLimit);
            }
            let mut verts_over_budget = false;
            scan_canonical_kmer9(seq, k, |_, key, _| {
                if verts_over_budget {
                    return;
                }
                let is_new = !pair_verts.contains(&key);
                let proj = projected(
                    projected_hash_capacity(transitions.len(), transitions.capacity(), false),
                    projected_hash_capacity(
                        anchored_transitions.len(),
                        anchored_transitions.capacity(),
                        false,
                    ),
                    projected_hash_capacity(vertices.len(), vertices.capacity(), false),
                    projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), false),
                    projected_hash_capacity(
                        pair_anchored_trans.len(),
                        pair_anchored_trans.capacity(),
                        false,
                    ),
                    projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), is_new),
                );
                if proj > remaining_arena_budget {
                    verts_over_budget = true;
                    return;
                }
                pair_verts.insert(key);
            });
            if verts_over_budget {
                return Err(StopReason::ScratchLimit);
            }
        }
        for &key in pair_trans.iter() {
            let is_new = !transitions.contains_key(&key);
            let proj = projected(
                projected_hash_capacity(transitions.len(), transitions.capacity(), is_new),
                projected_hash_capacity(
                    anchored_transitions.len(),
                    anchored_transitions.capacity(),
                    false,
                ),
                projected_hash_capacity(vertices.len(), vertices.capacity(), false),
                projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), false),
                projected_hash_capacity(
                    pair_anchored_trans.len(),
                    pair_anchored_trans.capacity(),
                    false,
                ),
                projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), false),
            );
            if proj > remaining_arena_budget {
                return Err(StopReason::ScratchLimit);
            }
            let entry = transitions.entry(key).or_insert(0u32);
            *entry = entry.saturating_add(1);
            if transitions.len() > cfg.max_transitions {
                return Err(StopReason::GraphLimit);
            }
        }
        for &key in pair_anchored_trans.iter() {
            let is_new = !anchored_transitions.contains_key(&key);
            let proj = projected(
                projected_hash_capacity(transitions.len(), transitions.capacity(), false),
                projected_hash_capacity(
                    anchored_transitions.len(),
                    anchored_transitions.capacity(),
                    is_new,
                ),
                projected_hash_capacity(vertices.len(), vertices.capacity(), false),
                projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), false),
                projected_hash_capacity(
                    pair_anchored_trans.len(),
                    pair_anchored_trans.capacity(),
                    false,
                ),
                projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), false),
            );
            if proj > remaining_arena_budget {
                return Err(StopReason::ScratchLimit);
            }
            let entry = anchored_transitions.entry(key).or_insert(0u32);
            *entry = entry.saturating_add(1);
        }
        for &key in pair_verts.iter() {
            let is_new = !vertices.contains(&key);
            let proj = projected(
                projected_hash_capacity(transitions.len(), transitions.capacity(), false),
                projected_hash_capacity(
                    anchored_transitions.len(),
                    anchored_transitions.capacity(),
                    false,
                ),
                projected_hash_capacity(vertices.len(), vertices.capacity(), is_new),
                projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), false),
                projected_hash_capacity(
                    pair_anchored_trans.len(),
                    pair_anchored_trans.capacity(),
                    false,
                ),
                projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), false),
            );
            if proj > remaining_arena_budget {
                return Err(StopReason::ScratchLimit);
            }
            vertices.insert(key);
            if vertices.len() > cfg.max_vertices {
                return Err(StopReason::GraphLimit);
            }
        }
    }
    Ok(LocalGraph {
        k,
        transitions,
        anchored_transitions,
        vertices,
        saw_transition_window,
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EvalState {
    Empty,
    One(u8),
    Multiple(usize),
}

/// Relative branch-noise suppression predicate (§4.3):
/// `s_main >= 20 && s_err <= max(1, floor(0.03 * s_main))`.
#[inline]
pub fn suppressed_by_relative_noise(support: u32, s_main: u32) -> bool {
    if s_main < 20 {
        return false;
    }
    let floor = ((s_main as u64 * 3) / 100).max(1) as u32;
    support <= floor
}

fn surviving_transitions(graph: &LocalGraph, suffix: &Kmer9) -> ([(u8, u32); 4], usize) {
    let k = graph.k;
    let mut supported: [(u8, u32); 4] = [(0, 0); 4];
    let mut count = 0usize;
    let mut s_main = 0u32;
    for base in 0..4u8 {
        let mut full = *suffix;
        full.push_base(base, k + 1);
        let (canon, _) = full.canonicalize(k + 1);
        let sup = graph.transitions.get(&canon).copied().unwrap_or(0);
        if sup >= 2 {
            supported[count] = (base, sup);
            count += 1;
            if sup > s_main {
                s_main = sup;
            }
        }
    }
    let mut surviving: [(u8, u32); 4] = [(0, 0); 4];
    let mut ns = 0usize;
    for i in 0..count {
        let (base, sup) = supported[i];
        if suppressed_by_relative_noise(sup, s_main) {
            continue;
        }
        surviving[ns] = (base, sup);
        ns += 1;
    }
    (surviving, ns)
}

fn evaluate_transitions(graph: &LocalGraph, suffix: &Kmer9) -> EvalState {
    let (surviving, ns) = surviving_transitions(graph, suffix);
    if ns == 0 {
        EvalState::Empty
    } else if ns == 1 {
        EvalState::One(surviving[0].0)
    } else {
        EvalState::Multiple(ns)
    }
}

fn anchored_transition_support(graph: &LocalGraph, suffix: &Kmer9, base: u8) -> u32 {
    let mut full = *suffix;
    full.push_base(base, graph.k + 1);
    let (canon, _) = full.canonicalize(graph.k + 1);
    graph.anchored_transitions.get(&canon).copied().unwrap_or(0)
}

fn suffix_kmer(seq: &[u8], k: usize) -> Option<Kmer9> {
    if seq.len() < k {
        return None;
    }
    Kmer9::from_ascii(&seq[seq.len() - k..], k)
}

fn vertex_observed(graph: &LocalGraph, seq: &[u8]) -> bool {
    let Some(raw) = suffix_kmer(seq, graph.k) else {
        return false;
    };
    let (canon, _) = raw.canonicalize(graph.k);
    graph.vertices.contains(&canon)
}

// ---------------------------------------------------------------------------
// Docking search
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DockCandidate {
    pub target_end: SeedEnd,
    pub gap: i64,
    pub bridge: Vec<u8>,
    pub agreement_bases: usize,
    pub unique_anchors: usize,
}

fn scan_canonical_31_u64<F>(seq: &[u8], mut emit: F)
where
    F: FnMut(usize, u64, bool),
{
    if seq.len() < 31 {
        return;
    }
    let mask = (1u64 << 62) - 1;
    let rc_shift = 60u32;
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut run = 0usize;
    for (pos, &b) in seq.iter().enumerate() {
        if !is_acgt_ascii(b) {
            fwd = 0;
            rev = 0;
            run = 0;
            continue;
        }
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | ((c ^ 3) << rc_shift);
        run += 1;
        if run >= 31 {
            let start = pos + 1 - 31;
            let is_rc = rev < fwd;
            let key = if is_rc { rev } else { fwd };
            emit(start, key, is_rc);
        }
    }
}

/// Unique-flank anchor classification (`[RT-MA-1]`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AnchorClass {
    Anchored,
    RepeatTailOnly,
    Unanchored,
}

fn aligned_read_matches_source(
    seq: &[u8],
    start_i: usize,
    align_is_rc: bool,
    source_seq: &[u8],
    ov_start: usize,
    ov_end: usize,
) -> bool {
    let len = seq.len();
    for s in ov_start..ov_end {
        let rel = s - start_i;
        let r = if align_is_rc {
            if rel >= len {
                return false;
            }
            len - 1 - rel
        } else {
            rel
        };
        if r >= len {
            return false;
        }
        let rb = seq[r];
        if !is_acgt_ascii(rb) {
            return false;
        }
        let sc = if align_is_rc {
            TWO_BIT_TO_ASCII[(ASCII_TO_2BIT[rb as usize] ^ 3) as usize]
        } else {
            rb
        };
        if sc != source_seq[s] {
            return false;
        }
    }
    true
}

/// Checks whether `seq` has exactly one globally unique, terminally anchored
/// collinear placement on `source_end.seed_id` whose 5' outer anchor lies
/// within `d_anchor` bases of the terminus and whose shared interval (>= 62
/// bases) matches `source_seq` exactly.  Strictly rejects repeat-tail-only and
/// multi-copy evidence (`[RT-MA-1]`).
pub fn check_unique_flank_anchor(
    seq: &[u8],
    source_end: SeedEnd,
    source_seq: &[u8],
    uniq: &SeedUniqIndex,
    d_anchor: usize,
    repeat_tail_31mers: &FxHashSet<u64>,
    require_inward: bool,
) -> AnchorClass {
    if seq.len() < 62 {
        return AnchorClass::Unanchored;
    }
    let l = source_seq.len();
    if l < 31 {
        return AnchorClass::Unanchored;
    }
    let seed_is_rc = source_end.is_rc_orientation();
    let mut grouped: FxHashMap<(bool, i64), (usize, usize)> = FxHashMap::default();
    scan_canonical_31_u64(seq, |rpos, key, read_rc| {
        let Some((uid, upos, urc)) = uniq.unique_kmer(key) else {
            return;
        };
        if uid != source_end.seed_id {
            return;
        }
        if upos + 31 > l {
            return;
        }
        let spos_o = if seed_is_rc { l - 31 - upos } else { upos };
        let s_rc_o = urc ^ seed_is_rc;
        let align_is_rc = read_rc ^ s_rc_o;
        if require_inward && align_is_rc {
            return;
        }
        let offset_in_read = if align_is_rc {
            seq.len() - 31 - rpos
        } else {
            rpos
        };
        let start_i = spos_o as i64 - offset_in_read as i64;
        let entry = grouped
            .entry((align_is_rc, start_i))
            .or_insert((rpos, rpos));
        if rpos < entry.0 {
            entry.0 = rpos;
        }
        if rpos > entry.1 {
            entry.1 = rpos;
        }
    });
    let mut passing = 0usize;
    for ((align_is_rc, start_i), (min_rpos, max_rpos)) in grouped {
        if max_rpos < min_rpos.saturating_add(31) {
            continue;
        }
        if start_i < 0 || start_i >= l as i64 {
            continue;
        }
        let start_u = start_i as usize;
        if l.saturating_sub(start_u) > d_anchor {
            continue;
        }
        let ov_start = start_u;
        let Some(ov_end_signed) = start_u.checked_add(seq.len()) else {
            continue;
        };
        let ov_end = ov_end_signed.min(l);
        if ov_end <= ov_start || ov_end - ov_start < 62 {
            continue;
        }
        if aligned_read_matches_source(seq, start_u, align_is_rc, source_seq, ov_start, ov_end) {
            passing += 1;
        }
    }
    if passing == 1 {
        return AnchorClass::Anchored;
    }
    if !repeat_tail_31mers.is_empty() {
        let mut hits_repeat_tail = false;
        scan_canonical_31_u64(seq, |_, key, _| {
            if !hits_repeat_tail && repeat_tail_31mers.contains(&key) {
                hits_repeat_tail = true;
            }
        });
        if hits_repeat_tail {
            return AnchorClass::RepeatTailOnly;
        }
    }
    AnchorClass::Unanchored
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct PairAnchorInfo {
    class: AnchorClass,
    pe_anchored: bool,
    sr_anchored: bool,
}

/// Classifies a pair as anchored iff R1/R2 (inward PE check) or SR (non-inward
/// SR check) individually passes the unique-flank anchor check.  Evaluates all
/// records without short-circuiting so per-record crediting provenance
/// (`pe_anchored` / `sr_anchored`) is preserved.
fn classify_pair_anchor(
    pair_id: u32,
    source_end: SeedEnd,
    source_seq: &[u8],
    uniq: &SeedUniqIndex,
    d_anchor: usize,
    repeat_tail_31mers: &FxHashSet<u64>,
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
) -> PairAnchorInfo {
    let mut any_repeat_tail_only = false;
    let mut pe_anchored = false;
    let mut sr_anchored = false;
    let mut seq: Vec<u8> = Vec::new();
    let ord0 = pair_id.saturating_mul(2);
    if (ord0 as usize) < pe.mate_count() {
        pe.decode_mate_into(ord0, &mut seq);
        let class = check_unique_flank_anchor(
            &seq,
            source_end,
            source_seq,
            uniq,
            d_anchor,
            repeat_tail_31mers,
            true,
        );
        if class == AnchorClass::Anchored {
            pe_anchored = true;
        } else if class == AnchorClass::RepeatTailOnly {
            any_repeat_tail_only = true;
        }
    }
    if ((ord0 + 1) as usize) < pe.mate_count() {
        seq.clear();
        pe.decode_mate_into(ord0 + 1, &mut seq);
        let class = check_unique_flank_anchor(
            &seq,
            source_end,
            source_seq,
            uniq,
            d_anchor,
            repeat_tail_31mers,
            true,
        );
        if class == AnchorClass::Anchored {
            pe_anchored = true;
        } else if class == AnchorClass::RepeatTailOnly {
            any_repeat_tail_only = true;
        }
    }
    if let Some(sr_ord) = sr.sr_ord_for_pair(pair_id) {
        seq.clear();
        sr.decode_sr_into(sr_ord, &mut seq);
        let class = check_unique_flank_anchor(
            &seq,
            source_end,
            source_seq,
            uniq,
            d_anchor,
            repeat_tail_31mers,
            false,
        );
        if class == AnchorClass::Anchored {
            sr_anchored = true;
        } else if class == AnchorClass::RepeatTailOnly {
            any_repeat_tail_only = true;
        }
    }
    let class = if pe_anchored || sr_anchored {
        AnchorClass::Anchored
    } else if any_repeat_tail_only {
        AnchorClass::RepeatTailOnly
    } else {
        AnchorClass::Unanchored
    };
    PairAnchorInfo {
        class,
        pe_anchored,
        sr_anchored,
    }
}

fn compute_anchor_window_d(seed_len: usize, mu_sigma: Option<(f64, f64)>) -> usize {
    match mu_sigma {
        Some((mu, sigma)) => {
            let raw = mu + 4.0 * sigma;
            let extra = if raw.is_finite() && raw > 0.0 {
                let ceil = raw.ceil();
                if ceil >= usize::MAX as f64 {
                    usize::MAX
                } else {
                    ceil as usize
                }
            } else {
                0
            };
            seed_len.min(extra)
        }
        None => seed_len.min(crate::skesa_v2::local_index::PRE_CALIBRATION_TERMINAL_WINDOW_BASES),
    }
}

fn build_repeat_tail_31mers(
    source_seq: &[u8],
    anchor_window_d: usize,
    uniq: &SeedUniqIndex,
) -> FxHashSet<u64> {
    let mut repeat_tail_31mers: FxHashSet<u64> = FxHashSet::default();
    let l = source_seq.len();
    let start = l.saturating_sub(anchor_window_d);
    let slice = &source_seq[start..];
    scan_canonical_31_u64(slice, |_, key, _| {
        if uniq.unique_kmer(key).is_none() {
            repeat_tail_31mers.insert(key);
        }
    });
    repeat_tail_31mers
}

#[derive(Clone, Debug)]
struct DockGroup {
    target_end: SeedEnd,
    b: i64,
    anchors_prov: Vec<usize>,
    anchors_target: Vec<usize>,
}

fn find_dock_candidates(
    provisional: &[u8],
    source_end: SeedEnd,
    source_len: usize,
    seeds: &[SeedSeq],
    uniq: &SeedUniqIndex,
    dock: &SeedDockIndex,
    cfg: &LocalExtensionConfig,
) -> Result<Vec<DockCandidate>, StopReason> {
    if dock.is_empty() {
        return Ok(Vec::new());
    }
    let scan_extra = DOCK_WINDOW_BASES + 1024;
    let scan_start = provisional.len().saturating_sub(scan_extra);
    let slice = &provisional[scan_start..];
    let mut groups: FxHashMap<(u32, TerminusSide, i64), DockGroup> = FxHashMap::default();
    let mut occ: Vec<(usize, u64, bool)> = Vec::new();
    scan_canonical_31_u64(slice, |local_start, key, prov_rc| {
        occ.push((scan_start + local_start, key, prov_rc));
    });
    for (p, key, prov_rc) in occ {
        let anchors = dock.query(key);
        if anchors.is_empty() {
            continue;
        }
        for a in anchors {
            let same_strand = prov_rc == a.is_rc;
            // Entering a target at its left end requires matching seed forward
            // terminal (DockSide::Left) in the same orientation; entering its
            // right end requires reverse orientation (DockSide::Right).
            let target_side = if same_strand {
                if a.side != DockSide::Left {
                    continue;
                }
                TerminusSide::Left
            } else {
                if a.side != DockSide::Right {
                    continue;
                }
                TerminusSide::Right
            };
            let Some(target_seed) = find_seed(seeds, a.seed_id) else {
                continue;
            };
            if target_seed.is_circular || target_seed.seq.len() < MIN_TRUSTED_SEED_LEN {
                continue;
            }
            let target_end = SeedEnd::new(a.seed_id, target_side);
            if a.seed_id == source_end.seed_id && target_end == source_end {
                continue;
            }
            let target_len = target_seed.seq.len();
            let q = if same_strand {
                a.pos
            } else {
                if target_len < 31 || a.pos + 31 > target_len {
                    continue;
                }
                target_len - 31 - a.pos
            };
            let b = p as i64 - q as i64;
            if b < 0 {
                continue;
            }
            let group = groups
                .entry((a.seed_id, target_side, b))
                .or_insert_with(|| DockGroup {
                    target_end,
                    b,
                    anchors_prov: Vec::new(),
                    anchors_target: Vec::new(),
                });
            group.anchors_prov.push(p);
            group.anchors_target.push(q);
        }
    }

    let mut candidates: Vec<DockCandidate> = Vec::new();
    let mut keys: Vec<(u32, TerminusSide, i64)> = groups.keys().copied().collect();
    keys.sort_unstable();
    for gkey in keys {
        let group = groups.remove(&gkey).unwrap();
        let Some(target_seed) = find_seed(seeds, group.target_end.seed_id) else {
            continue;
        };
        if target_seed.is_circular || target_seed.seq.len() < MIN_TRUSTED_SEED_LEN {
            continue;
        }
        let target_seq = oriented_target_sequence(target_seed, group.target_end);
        let b = group.b as usize;
        if b > provisional.len() {
            continue;
        }
        let overlap_len = provisional.len() - b;
        if overlap_len < cfg.min_dock_agreement || overlap_len > target_seq.len() {
            continue;
        }
        if provisional[b..] != target_seq[..overlap_len] {
            continue;
        }
        // Require at least two nonoverlapping unique terminal anchors in the
        // agreeing interval, consistent in both provisional and target coords.
        let mut prov_positions = group.anchors_prov.clone();
        prov_positions.sort_unstable();
        prov_positions.dedup();
        let mut targ_positions = group.anchors_target.clone();
        targ_positions.sort_unstable();
        targ_positions.dedup();
        let mut nonoverlap = false;
        'outer: for i in 0..prov_positions.len() {
            for j in (i + 1)..prov_positions.len() {
                if prov_positions[j] >= prov_positions[i] + 31
                    && targ_positions[j] >= targ_positions[i] + 31
                {
                    nonoverlap = true;
                    break 'outer;
                }
            }
        }
        if !nonoverlap {
            continue;
        }
        // All anchors used in a group must actually be globally unique and
        // place consistently on the target seed (already enforced by index
        // build; verify each key's unique location still agrees).
        let mut verified_anchor_count = 0usize;
        for &q in &targ_positions {
            if q + 31 > target_seq.len() {
                continue;
            }
            let Some(kmer) = Kmer9::from_ascii(&target_seq[q..q + 31], 31) else {
                continue;
            };
            let (canon, _) = kmer.canonicalize(31);
            let key64 = canon.w[0];
            if let Some((uid, upos, _)) = uniq.unique_kmer(key64) {
                if uid == target_seed.id {
                    let _ = upos;
                    verified_anchor_count += 1;
                }
            }
        }
        if verified_anchor_count < 2 {
            continue;
        }
        let gap = b as i64 - source_len as i64;
        if gap > 0 {
            let bridge = provisional[source_len..b].to_vec();
            if bridge.len() as i64 != gap {
                continue;
            }
        } else if gap < 0 {
            let overlap = (-gap) as usize;
            if b == 0 || b + overlap != source_len {
                continue;
            }
            if target_seq.len() < overlap {
                continue;
            }
            if provisional[b..source_len] != target_seq[..overlap] {
                continue;
            }
            if source_len + 0 >= b + target_seq.len() {
                // Target contained within source (or exactly abutting its
                // start) is an invalid contained docking.
                continue;
            }
        } else if b != source_len {
            continue;
        }
        let bridge = if gap > 0 {
            provisional[source_len..b].to_vec()
        } else {
            Vec::new()
        };
        candidates.push(DockCandidate {
            target_end: group.target_end,
            gap,
            bridge,
            agreement_bases: overlap_len,
            unique_anchors: verified_anchor_count,
        });
    }
    // Deduplicate identical candidates.
    candidates.sort_by(|a, b| {
        (
            a.target_end,
            a.gap,
            &a.bridge,
            a.agreement_bases,
            a.unique_anchors,
        )
            .cmp(&(
                b.target_end,
                b.gap,
                &b.bridge,
                b.agreement_bases,
                b.unique_anchors,
            ))
    });
    candidates.dedup();
    if candidates.len() > 1 {
        return Err(StopReason::AmbiguousDock);
    }
    Ok(candidates)
}

fn oriented_target_sequence(seed: &SeedSeq, target_end: SeedEnd) -> Vec<u8> {
    // Target sequence in extension direction entering at `target_end`.
    inward_seed_sequence(seed, target_end)
}

// ---------------------------------------------------------------------------
// Task state and walk
// ---------------------------------------------------------------------------

struct TaskRuntime {
    source_end: SeedEnd,
    source_seq: Vec<u8>,
    window_w: usize,
    anchor_window_d: usize,
    repeat_tail_31mers: FxHashSet<u64>,
    pass_count: usize,
    recruited_pairs: BTreeSet<u32>,
    anchored_pairs: FxHashMap<u32, (bool, bool)>,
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
                    crate::skesa_v2::local_index::terminal_window_w(source_seq.len(), mu, sigma)
                }
                None => source_seq
                    .len()
                    .min(crate::skesa_v2::local_index::PRE_CALIBRATION_TERMINAL_WINDOW_BASES),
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
            "[SKESA_V2_S2_EXTEND_PASS] pass={} active={} docked={} stopped={} missing_keys={} index_build_ms={} recruit_ms={} walk_ms={} elapsed_ms={} subsampled_tasks={} anchored_pairs_admitted={} repeat_tail_anchors_rejected={} anchor_resolved_branches={} tip_resolved={} bubble_resolved={}",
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
