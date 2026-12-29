//! Route-C-Probe Stage 2: solid-k-mer `CompactExtendMap` and Super-Read closure.
//!
//! Solid k-mers from Stage 1 are compressed into a sorted, read-only
//! `CompactExtendMap` (12 bytes per entry: u64 key + packed u32 metadata) and
//! the Pass-2 table is dropped. Paired-end reads are then closed into
//! Super-Reads under anti-chimera guards G1-G5:
//!
//! - G1: solid anchors at both inward read ends (<= 5 bp inward trim).
//! - G2: strictly one valid path inside `[L_min, L_max]` matching `RC(R2)`
//!   with <= 1 bp mismatch; a second valid path yields `G2Ambiguous`.
//! - G3: tandem-repeat cycle detection along the extension path ->
//!   `G3Tandem`.
//! - G4: at most 64 branch nodes and branch depth <= 6.
//! - G5: every gap k-mer coverage >= `max(2, 0.1 * min(cov_s, cov_t))`.

use crate::common::bitseq::{
    is_acgt_ascii, BitSeqArena, ReadBank, ASCII_TO_2BIT, TWO_BIT_TO_ASCII,
};
use crate::common::kmer::KmerInt;
use crate::engine_v2::kmer_correct::{KmerTable, ENGINE_C_K, G1_MAX_TRIM};
use crate::engine_v2::spill::SrSpillWriter;
use crate::engine_v2::vmhwm_mib;
use rayon::prelude::*;
use tracing::info;

const KMER_MASK_31: u64 = (1u64 << (2 * ENGINE_C_K)) - 1;
/// Bit 63 marks an occupied slot; k=31 canonical k-mers use only bits 0..61.
const SLOT_OCCUPIED_BIT: u64 = 1u64 << 63;
/// Fast multiplicative hash (Fibonacci hashing) for open-addressed tables.
const HASH_MUL: u64 = 0x9E37_79B9_7F4A_7C15;
const HASH_LANE_MASK: u64 = 0x5555_5555_5555_5555;

/// G2 mismatch tolerance between assembled suffix and `RC(R2)`.
pub const G2_MAX_MISMATCH: usize = 1;
/// G4 maximum branch nodes explored per pair.
pub const G4_MAX_BRANCH_NODES: usize = 64;
/// G4 maximum nested branch decisions along one path.
pub const G4_MAX_BRANCH_DEPTH: usize = 6;
/// Upper clamp for the insert-size window.
pub const MAX_INSERT_WINDOW: usize = 1200;

/// Read-only compact map from solid canonical k=31 k-mers to (coverage,
/// oriented 4+4 adjacency bits).
///
/// Implemented as a power-of-2 open-addressed hash table with a multiplicative
/// hash and linear probing (no modulo). `keys` keeps the occupancy bit in bit 63
/// so the zero word is the empty-slot sentinel.
pub struct CompactExtendMap {
    k: usize,
    keys: Vec<u64>,
    /// Low 16 bits: total coverage; bits 16..23: adjacency mask.
    meta: Vec<u32>,
    len: usize,
    mask: usize,
    shift: u32,
    solid_min: u16,
}

#[inline(always)]
fn hash_index_masked(key: u64, shift: u32) -> usize {
    (key.wrapping_mul(HASH_MUL) >> shift) as usize
}

#[inline(always)]
fn contains_raw(keys: &[u64], mask: usize, shift: u32, canonical: u64) -> bool {
    let target = canonical | SLOT_OCCUPIED_BIT;
    let mut idx = hash_index_masked(canonical, shift);
    loop {
        let slot = keys[idx];
        if slot == 0 {
            return false;
        }
        if slot == target {
            return true;
        }
        idx = (idx + 1) & mask;
    }
}

impl CompactExtendMap {
    pub fn k(&self) -> usize {
        self.k
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub fn solid_min(&self) -> u16 {
        self.solid_min
    }

    /// Approximate resident memory of the map in MiB.
    pub fn map_mib(&self) -> f64 {
        (self.keys.capacity() * std::mem::size_of::<u64>()
            + self.meta.capacity() * std::mem::size_of::<u32>()) as f64
            / (1024.0 * 1024.0)
    }

    #[inline(always)]
    fn find_slot(&self, canonical: u64) -> Option<usize> {
        if self.len == 0 {
            return None;
        }
        let target = canonical | SLOT_OCCUPIED_BIT;
        let mask = self.mask;
        let mut idx = hash_index_masked(canonical, self.shift);
        loop {
            let slot = self.keys[idx];
            if slot == 0 {
                return None;
            }
            if slot == target {
                return Some(idx);
            }
            idx = (idx + 1) & mask;
        }
    }

    /// Internal oriented lookup returning `(cov, oriented_out_bits,
    /// opposite_strand_out_bits)`. The opposite strand's outgoing degree is
    /// the incoming degree of the queried orientation.
    #[inline(always)]
    fn lookup_oriented_ext(&self, kmer: u64) -> Option<(u16, u8, u8)> {
        let rc = KmerInt::rev_comp(&kmer, self.k);
        let (canon, is_rev) = if rc < kmer { (rc, true) } else { (kmer, false) };
        let idx = self.find_slot(canon)?;
        let meta = self.meta[idx];
        let cov = (meta & 0xFFFF) as u16;
        let adj = ((meta >> 16) & 0xFF) as u8;
        let (out_bits, opposite_bits) = if is_rev {
            ((adj >> 4) & 0x0F, adj & 0x0F)
        } else {
            (adj & 0x0F, (adj >> 4) & 0x0F)
        };
        Some((cov, out_bits, opposite_bits))
    }

    /// Looks up an oriented k-mer. Returns `(total_cov, outgoing_4bit_bases)`
    /// where the outgoing bits are already oriented to the queried strand.
    #[inline]
    pub fn lookup_oriented(&self, kmer: u64) -> Option<(u16, u8)> {
        let (cov, bits, _) = self.lookup_oriented_ext(kmer)?;
        Some((cov, bits))
    }

    /// True when the k-mer (either strand) is present as a solid k-mer.
    #[inline]
    pub fn contains_solid(&self, kmer: u64) -> bool {
        let rc = KmerInt::rev_comp(&kmer, self.k);
        let canon = if rc < kmer { rc } else { kmer };
        self.find_slot(canon).is_some()
    }
}

/// Compresses solid k-mers of a consumed Pass-2 table directly into a sorted
/// read-only map and drops the Pass-2 table.  No intermediate `entries` vector
/// is allocated: solid entries are counted, the final map arrays are allocated
/// once, then populated by scanning occupied slots.  With the fixed 1 GiB
/// `KmerTable` (2^26 slots) and map capacity <= 2^26 entries (12 bytes each),
/// table plus extension map stays within the 2 GiB budget.
pub fn build_extend_map(table: KmerTable) -> CompactExtendMap {
    let solid_min = table.solid_min();
    let n = table
        .iter_occupied()
        .filter(|slot| table.slot_is_solid(slot))
        .count();
    if n == 0 {
        drop(table);
        return CompactExtendMap {
            k: ENGINE_C_K,
            keys: Vec::new(),
            meta: Vec::new(),
            len: 0,
            mask: 0,
            shift: 0,
            solid_min,
        };
    }
    let mut cap = n.next_power_of_two().max(2);
    while (cap as u128) * 7 < (n as u128) * 10 {
        cap <<= 1;
    }
    let mask = cap - 1;
    let shift = 64 - cap.trailing_zeros();
    let mut keys = vec![0u64; cap];
    let mut meta = vec![0u32; cap];
    for slot in table.iter_occupied() {
        if !table.slot_is_solid(slot) {
            continue;
        }
        let key = slot.key();
        let cov = slot.total_cov();
        let adj = slot.adj_mask();
        let mut idx = hash_index_masked(key, shift);
        loop {
            let existing = keys[idx];
            if existing == 0 {
                keys[idx] = key | SLOT_OCCUPIED_BIT;
                meta[idx] = (cov as u32) | ((adj as u32) << 16);
                break;
            }
            debug_assert_ne!(existing & !SLOT_OCCUPIED_BIT, key);
            idx = (idx + 1) & mask;
        }
    }
    drop(table);
    // Keep only outgoing bases whose successor k-mer is itself solid. Raw
    // Pass-2 adjacency can include a sequencing-error base at the following
    // position; pruning non-solid transitions keeps the read-only graph clean.
    for i in 0..cap {
        let slot = keys[i];
        if slot == 0 {
            continue;
        }
        let key = slot & !SLOT_OCCUPIED_BIT;
        let rc = KmerInt::rev_comp(&key, ENGINE_C_K);
        let adj = ((meta[i] >> 16) & 0xFF) as u8;
        let mut cleaned = 0u8;
        for b in 0..4u8 {
            if adj & (1 << b) != 0 {
                let next = push_base_kmer(key, b);
                let next_canon = next.min(KmerInt::rev_comp(&next, ENGINE_C_K));
                if contains_raw(&keys, mask, shift, next_canon) {
                    cleaned |= 1 << b;
                }
            }
            if adj & (1 << (b + 4)) != 0 {
                let next = push_base_kmer(rc, b);
                let rc_next = KmerInt::rev_comp(&next, ENGINE_C_K);
                let next_canon = next.min(rc_next);
                if contains_raw(&keys, mask, shift, next_canon) {
                    cleaned |= (1 << b) << 4;
                }
            }
        }
        meta[i] = (meta[i] & 0xFFFF) | ((cleaned as u32) << 16);
    }
    CompactExtendMap {
        k: ENGINE_C_K,
        keys,
        meta,
        len: n,
        mask,
        shift,
        solid_min,
    }
}

/// Configuration for Stage 2 Super-Read closure.
#[derive(Clone, Debug)]
pub struct Stage2Config {
    /// Number of leading corrected PE pairs used for insert-size estimation.
    pub sample_pairs: usize,
    /// Hard upper bound on the insert-size window.
    pub max_insert: usize,
}

impl Default for Stage2Config {
    fn default() -> Self {
        Self {
            sample_pairs: 50_000,
            max_insert: MAX_INSERT_WINDOW,
        }
    }
}

/// How a Super-Read was closed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CloseKind {
    /// Paired reads overlap directly (insert < len(R1) + len(R2)).
    Overlap,
    /// Reads are connected across a graph-filled gap.
    Graph,
}

/// Why a corrected PE pair remained unclosed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum UnclosedReason {
    G1NoAnchor,
    G2NoPath,
    G2Ambiguous,
    G3Tandem,
    G4BranchLimit,
    G5LowCoverage,
}

impl UnclosedReason {
    pub fn as_str(&self) -> &'static str {
        match self {
            UnclosedReason::G1NoAnchor => "G1_NO_ANCHOR",
            UnclosedReason::G2NoPath => "G2_NO_PATH",
            UnclosedReason::G2Ambiguous => "G2_AMBIGUOUS",
            UnclosedReason::G3Tandem => "G3_TANDEM",
            UnclosedReason::G4BranchLimit => "G4_BRANCH_LIMIT",
            UnclosedReason::G5LowCoverage => "G5_LOW_COV",
        }
    }
}

/// Result of attempting to close one corrected PE pair.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CloseOutcome {
    Closed { seq: Vec<u8>, kind: CloseKind },
    Unclosed(UnclosedReason),
}

/// Stage-2 summary statistics.
#[derive(Clone, Debug, Default)]
pub struct Stage2Stats {
    pub total_pe: usize,
    pub closed_total: usize,
    pub closed_overlap: usize,
    pub closed_graph: usize,
    pub unclosed_total: usize,
    pub unclosed_g1_no_anchor: usize,
    pub unclosed_g2_no_path: usize,
    pub unclosed_g2_ambiguous: usize,
    pub unclosed_g3_tandem: usize,
    pub unclosed_g4_branch_limit: usize,
    pub unclosed_g5_low_cov: usize,
    pub closed_rate: f64,
    pub p25: usize,
    pub median: usize,
    pub p90: usize,
    pub max_len: usize,
    /// Sorted successful Phase-A closure lengths for Phase-C insert calibration.
    pub insert_samples: Vec<usize>,
    pub mu: f64,
    pub sigma: f64,
    pub read_len: usize,
    pub l_min: usize,
    pub l_max: usize,
    pub map_entries: usize,
    pub map_mib: f64,
    pub vmhwm_mib: f64,
}

#[inline]
fn encode_kmer_checked(seq: &[u8]) -> Option<u64> {
    if seq.len() != ENGINE_C_K || !seq.iter().all(|&b| is_acgt_ascii(b)) {
        return None;
    }
    let mut v = 0u64;
    for &b in seq {
        v = (v << 2) | (ASCII_TO_2BIT[b as usize] as u64);
    }
    Some(v)
}

#[inline]
fn push_base_kmer(kmer: u64, base_code: u8) -> u64 {
    ((kmer << 2) | (base_code as u64)) & KMER_MASK_31
}

/// Counts differing 2-bit bases between two k-mers, returning early above 1.
#[inline]
fn kmer_hamming_gt_one(a: u64, b: u64) -> bool {
    let mut x = a ^ b;
    let mut diff = 0u8;
    for _ in 0..ENGINE_C_K {
        if x & 3 != 0 {
            diff += 1;
            if diff > 1 {
                return true;
            }
        }
        x >>= 2;
    }
    false
}

/// Maximum inward trim for G1 solid anchors. Long reads (>= 150 bp) get a
/// wider trim cap (`read_len / 8`, capped at 25 bp) to tolerate 3' sequencing
/// corruption while short reads keep the conservative `G1_MAX_TRIM` floor.
#[inline]
pub fn g1_max_trim(read_len: usize) -> usize {
    if read_len >= 150 {
        (read_len / 8).min(25)
    } else {
        G1_MAX_TRIM
    }
}

/// G1 suffix solid anchor on R1 with <= `g1_max_trim(seq.len())` bases trimmed inward.
fn find_suffix_anchor(seq: &[u8], map: &CompactExtendMap) -> Option<(usize, u64)> {
    if seq.len() < ENGINE_C_K {
        return None;
    }
    let max_trim = g1_max_trim(seq.len()).min(seq.len() - ENGINE_C_K);
    for trim in 0..=max_trim {
        let start = seq.len() - ENGINE_C_K - trim;
        if let Some(kmer) = encode_kmer_checked(&seq[start..start + ENGINE_C_K]) {
            if map.contains_solid(kmer) {
                return Some((start, kmer));
            }
        }
    }
    None
}

/// G1 prefix solid anchor on `RC(R2)` with <= `g1_max_trim(seq.len())` bases trimmed
/// inward from its 5' (gap-facing) end.
fn find_prefix_anchor(seq: &[u8], map: &CompactExtendMap) -> Option<(usize, u64)> {
    if seq.len() < ENGINE_C_K {
        return None;
    }
    let max_trim = g1_max_trim(seq.len()).min(seq.len() - ENGINE_C_K);
    for trim in 0..=max_trim {
        let start = trim;
        if let Some(kmer) = encode_kmer_checked(&seq[start..start + ENGINE_C_K]) {
            if map.contains_solid(kmer) {
                return Some((start, kmer));
            }
        }
    }
    None
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SearchStop {
    Continue,
    FoundEnough,
}

#[derive(Clone, Copy)]
struct BranchFrame {
    node_kmer: u64,
    remaining_bits: u8,
    child_depth: usize,
    resume_seq_len: usize,
    resume_visited_len: usize,
}

#[derive(Default)]
struct VisitedSet {
    keys: Vec<u64>,
    len: usize,
    mask: usize,
    shift: u32,
}

impl VisitedSet {
    #[inline(always)]
    fn hash_index(&self, key: u64) -> usize {
        hash_index_masked(key, self.shift)
    }

    fn grow_to(&mut self, new_cap: usize) {
        let old = std::mem::replace(&mut self.keys, vec![0u64; new_cap]);
        self.mask = new_cap - 1;
        self.shift = 64 - new_cap.trailing_zeros();
        self.len = 0;
        for slot in old {
            if slot == 0 {
                continue;
            }
            let key = slot & !SLOT_OCCUPIED_BIT;
            let mut idx = self.hash_index(key);
            loop {
                if self.keys[idx] == 0 {
                    self.keys[idx] = slot;
                    self.len += 1;
                    break;
                }
                idx = (idx + 1) & self.mask;
            }
        }
    }

    #[inline]
    fn insert(&mut self, key: u64) {
        if self.keys.is_empty() || (self.len + 1) * 2 > self.keys.len() {
            let new_cap = if self.keys.is_empty() {
                64
            } else {
                self.keys.len() * 2
            };
            self.grow_to(new_cap);
        }
        let target = key | SLOT_OCCUPIED_BIT;
        let mask = self.mask;
        let mut idx = self.hash_index(key);
        loop {
            let slot = self.keys[idx];
            if slot == 0 {
                self.keys[idx] = target;
                self.len += 1;
                return;
            }
            debug_assert_ne!(slot, target);
            idx = (idx + 1) & mask;
        }
    }

    #[inline]
    fn contains(&self, key: u64) -> bool {
        if self.keys.is_empty() {
            return false;
        }
        let target = key | SLOT_OCCUPIED_BIT;
        let mask = self.mask;
        let mut idx = self.hash_index(key);
        loop {
            let slot = self.keys[idx];
            if slot == 0 {
                return false;
            }
            if slot == target {
                return true;
            }
            idx = (idx + 1) & mask;
        }
    }

    #[inline]
    fn remove(&mut self, key: u64) {
        if self.keys.is_empty() || self.len == 0 {
            return;
        }
        let target = key | SLOT_OCCUPIED_BIT;
        let mask = self.mask;
        let mut idx = self.hash_index(key);
        loop {
            let slot = self.keys[idx];
            if slot == 0 {
                return;
            }
            if slot == target {
                break;
            }
            idx = (idx + 1) & mask;
        }
        self.len -= 1;
        // Backward-shift deletion keeps linear probing tombstone-free.
        let mut hole = idx;
        let mut j = (hole + 1) & mask;
        loop {
            let slot = self.keys[j];
            if slot == 0 {
                self.keys[hole] = 0;
                break;
            }
            let k = slot & !SLOT_OCCUPIED_BIT;
            let home = self.hash_index(k);
            if (hole.wrapping_sub(home) & mask) < (j.wrapping_sub(home) & mask) {
                self.keys[hole] = slot;
                hole = j;
            }
            j = (j + 1) & mask;
        }
    }
}

#[derive(Default)]
struct PairScratch {
    seq: Vec<u8>,
    rc_r2: Vec<u8>,
    found0: Vec<u8>,
    found1: Vec<u8>,
    found_count: usize,
    stack: Vec<BranchFrame>,
    visited: VisitedSet,
    /// Active path k-mers in insertion order (parallel to the DFS path).
    visited_list: Vec<u64>,
    branch_nodes: usize,
    tandem: bool,
    branch_guard: bool,
    low_cov: bool,
}

impl PairScratch {
    fn set_rc_r2(&mut self, r2: &[u8]) {
        self.rc_r2.clear();
        self.rc_r2.reserve(r2.len());
        for &b in r2.iter().rev() {
            self.rc_r2.push(match b {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' => b'A',
                _ => b'N',
            });
        }
    }

    fn begin(&mut self, seed: &[u8], anchor_kmer: u64) {
        debug_assert!(self.visited_list.is_empty());
        debug_assert_eq!(self.visited.len, 0);
        self.seq.clear();
        self.seq.extend_from_slice(seed);
        self.found_count = 0;
        self.branch_nodes = 0;
        self.tandem = false;
        self.branch_guard = false;
        self.low_cov = false;
        self.stack.clear();
        self.visited_list.push(anchor_kmer);
        self.visited.insert(anchor_kmer);
    }

    #[inline]
    fn restore_to(&mut self, seq_len: usize, visited_len: usize) {
        while self.visited_list.len() > visited_len {
            let key = self.visited_list.pop().unwrap();
            self.visited.remove(key);
        }
        self.seq.truncate(seq_len);
    }

    fn clear_path(&mut self) {
        self.restore_to(0, 0);
        self.stack.clear();
    }

    #[inline]
    fn check_match(
        &mut self,
        cur_kmer: u64,
        rc_last: u64,
        l_min: usize,
        l_max: usize,
        max_found: usize,
    ) -> SearchStop {
        let len = self.seq.len();
        let rc_len = self.rc_r2.len();
        if len < l_min || len > l_max || len < rc_len {
            return SearchStop::Continue;
        }
        if kmer_hamming_gt_one(cur_kmer, rc_last) {
            return SearchStop::Continue;
        }
        let start = len - rc_len;
        let mut mismatches = 0usize;
        for i in 0..rc_len {
            if self.seq[start + i] != self.rc_r2[i] {
                mismatches += 1;
                if mismatches > G2_MAX_MISMATCH {
                    return SearchStop::Continue;
                }
            }
        }
        if self.found_count == 0 {
            self.found0.clear();
            self.found0.extend_from_slice(&self.seq);
        } else {
            self.found1.clear();
            self.found1.extend_from_slice(&self.seq);
        }
        self.found_count += 1;
        if self.found_count >= max_found {
            SearchStop::FoundEnough
        } else {
            SearchStop::Continue
        }
    }
}

struct WorkerScratch {
    search: PairScratch,
    r1: Vec<u8>,
    r2: Vec<u8>,
}

impl WorkerScratch {
    fn new() -> Self {
        Self {
            search: PairScratch::default(),
            r1: Vec::with_capacity(512),
            r2: Vec::with_capacity(512),
        }
    }
}

/// Lower bound on the number of additional bases needed before the current
/// k-mer can become `rc_last` (with <= 1 mismatch).
#[inline]
fn remaining_min_bases(cur: u64, rc_last: u64) -> usize {
    for d in 0..=ENGINE_C_K {
        let m = ENGINE_C_K - d;
        let bits = 2 * m;
        if bits == 0 {
            return d;
        }
        let mask = (1u64 << bits) - 1;
        let x = (cur & mask) ^ (rc_last >> (2 * d));
        if ((x | (x >> 1)) & (HASH_LANE_MASK & mask)).count_ones() <= 1 {
            return d;
        }
    }
    ENGINE_C_K
}

enum DfsState {
    Enter(u64, usize, Option<(u8, u8)>),
    Resume,
    NodeDone,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum SearchStep {
    Continue,
    Stop,
}

impl SearchStep {
    #[inline]
    fn from_check(stop: SearchStop) -> Self {
        match stop {
            SearchStop::Continue => SearchStep::Continue,
            SearchStop::FoundEnough => SearchStep::Stop,
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn run_search(
    map: &CompactExtendMap,
    l_min: usize,
    l_max: usize,
    cov_threshold: u16,
    max_found: usize,
    seed: &[u8],
    anchor_kmer: u64,
    s: &mut PairScratch,
) {
    let rc_last =
        encode_kmer_checked(&s.rc_r2[s.rc_r2.len() - ENGINE_C_K..]).expect("RC(R2) is ACGT");
    s.begin(seed, anchor_kmer);
    let anchor_stop = s.check_match(anchor_kmer, rc_last, l_min, l_max, max_found);
    if anchor_stop == SearchStop::Continue {
        let mut state = DfsState::Enter(anchor_kmer, 0, None);
        'search: loop {
            match state {
                DfsState::Enter(kmer, depth, cached_lookup) => {
                    let cur_len = s.seq.len();
                    if cur_len >= l_max {
                        state = DfsState::NodeDone;
                        continue;
                    }
                    // Early length pruning: even the shortest possible route
                    // to RC(R2) cannot fit inside L_max.
                    if cur_len + ENGINE_C_K > l_max {
                        let remaining_min = remaining_min_bases(kmer, rc_last);
                        if cur_len + remaining_min > l_max {
                            state = DfsState::NodeDone;
                            continue;
                        }
                    }
                    let (out_bits, _opp_bits) = match cached_lookup {
                        Some(bits) => bits,
                        None => match map.lookup_oriented_ext(kmer) {
                            Some((_cov, out_bits, opp_bits)) => (out_bits, opp_bits),
                            None => {
                                state = DfsState::NodeDone;
                                continue;
                            }
                        },
                    };
                    let bits = out_bits & 0x0F;
                    if bits == 0 {
                        state = DfsState::NodeDone;
                        continue;
                    }
                    let out_deg = bits.count_ones();
                    if out_deg == 1 {
                        // Unbranched chain fast-forward: with out_deg == 1 and
                        // successor in_deg == 1, step in this tight loop without
                        // pushing a DFS stack frame (the successor lookup is
                        // carried into the next iteration).
                        let b = bits.trailing_zeros() as u8;
                        let next_kmer = push_base_kmer(kmer, b);
                        if s.visited.contains(next_kmer) {
                            s.tandem = true;
                            break 'search;
                        }
                        let Some((next_cov, next_out, next_opp)) =
                            map.lookup_oriented_ext(next_kmer)
                        else {
                            state = DfsState::NodeDone;
                            continue;
                        };
                        if next_cov < cov_threshold {
                            s.low_cov = true;
                            state = DfsState::NodeDone;
                            continue;
                        }
                        if s.seq.len() >= l_max {
                            state = DfsState::NodeDone;
                            continue;
                        }
                        // In-degree of the successor is the out-degree of its
                        // reverse complement (the opposite strand bits).
                        let _next_in_deg = (next_opp & 0x0F).count_ones();
                        s.seq.push(TWO_BIT_TO_ASCII[b as usize]);
                        s.visited_list.push(next_kmer);
                        s.visited.insert(next_kmer);
                        let stop = s.check_match(next_kmer, rc_last, l_min, l_max, max_found);
                        if SearchStep::from_check(stop) == SearchStep::Stop {
                            break 'search;
                        }
                        state = DfsState::Enter(next_kmer, depth, Some((next_out, next_opp)));
                        continue;
                    }

                    // Branch node (out-degree > 1): account for G4 guards once.
                    let next_depth = depth + 1;
                    if next_depth > G4_MAX_BRANCH_DEPTH {
                        s.branch_guard = true;
                        break 'search;
                    }
                    s.branch_nodes += 1;
                    if s.branch_nodes > G4_MAX_BRANCH_NODES {
                        s.branch_guard = true;
                        break 'search;
                    }

                    let mut remaining = bits;
                    let mut chosen = None;
                    while remaining != 0 {
                        let b = remaining.trailing_zeros() as u8;
                        remaining &= remaining - 1;
                        let next_kmer = push_base_kmer(kmer, b);
                        if s.visited.contains(next_kmer) {
                            s.tandem = true;
                            break;
                        }
                        if let Some((next_cov, next_out, next_opp)) =
                            map.lookup_oriented_ext(next_kmer)
                        {
                            if next_cov < cov_threshold {
                                s.low_cov = true;
                            } else {
                                chosen = Some((b, remaining, next_kmer, next_out, next_opp));
                                break;
                            }
                        }
                    }
                    if s.tandem {
                        break 'search;
                    }
                    let Some((b, remaining, next_kmer, next_out, next_opp)) = chosen else {
                        state = DfsState::NodeDone;
                        continue;
                    };
                    s.stack.push(BranchFrame {
                        node_kmer: kmer,
                        remaining_bits: remaining,
                        child_depth: next_depth,
                        resume_seq_len: s.seq.len(),
                        resume_visited_len: s.visited_list.len(),
                    });
                    s.seq.push(TWO_BIT_TO_ASCII[b as usize]);
                    s.visited_list.push(next_kmer);
                    s.visited.insert(next_kmer);
                    let stop = s.check_match(next_kmer, rc_last, l_min, l_max, max_found);
                    if SearchStep::from_check(stop) == SearchStep::Stop {
                        break 'search;
                    }
                    state = DfsState::Enter(next_kmer, next_depth, Some((next_out, next_opp)));
                }
                DfsState::Resume => {
                    let Some(frame) = s.stack.last().copied() else {
                        break 'search;
                    };
                    if frame.remaining_bits == 0 {
                        s.stack.pop();
                        state = DfsState::NodeDone;
                        continue;
                    }
                    let mut remaining = frame.remaining_bits;
                    let mut chosen = None;
                    while remaining != 0 {
                        let b = remaining.trailing_zeros() as u8;
                        remaining &= remaining - 1;
                        let next_kmer = push_base_kmer(frame.node_kmer, b);
                        if s.visited.contains(next_kmer) {
                            s.tandem = true;
                            break;
                        }
                        if let Some((next_cov, next_out, next_opp)) =
                            map.lookup_oriented_ext(next_kmer)
                        {
                            if next_cov < cov_threshold {
                                s.low_cov = true;
                            } else {
                                chosen = Some((b, remaining, next_kmer, next_out, next_opp));
                                break;
                            }
                        }
                    }
                    if s.tandem {
                        break 'search;
                    }
                    let Some((b, remaining, next_kmer, next_out, next_opp)) = chosen else {
                        s.stack.pop();
                        state = DfsState::NodeDone;
                        continue;
                    };
                    let frame_mut = s.stack.last_mut().unwrap();
                    frame_mut.remaining_bits = remaining;
                    s.seq.push(TWO_BIT_TO_ASCII[b as usize]);
                    s.visited_list.push(next_kmer);
                    s.visited.insert(next_kmer);
                    let stop = s.check_match(next_kmer, rc_last, l_min, l_max, max_found);
                    if SearchStep::from_check(stop) == SearchStep::Stop {
                        break 'search;
                    }
                    state =
                        DfsState::Enter(next_kmer, frame.child_depth, Some((next_out, next_opp)));
                }
                DfsState::NodeDone => {
                    if let Some(frame) = s.stack.last().copied() {
                        s.restore_to(frame.resume_seq_len, frame.resume_visited_len);
                        state = DfsState::Resume;
                    } else {
                        break 'search;
                    }
                }
            }
        }
    }
    s.clear_path();
}

/// Attempts to close one corrected PE pair under G1-G5.
///
/// `l_min` and `l_max` are the inclusive insert-size window. `r1` and `r2` are
/// the corrected read sequences in their original sequencing orientation.
fn close_superread_pair_with_scratch(
    map: &CompactExtendMap,
    r1: &[u8],
    r2: &[u8],
    l_min: usize,
    l_max: usize,
    s: &mut PairScratch,
) -> CloseOutcome {
    if r1.len() < ENGINE_C_K || r2.len() < ENGINE_C_K || l_min > l_max {
        return CloseOutcome::Unclosed(UnclosedReason::G1NoAnchor);
    }
    if !r1.iter().all(|&b| is_acgt_ascii(b)) || !r2.iter().all(|&b| is_acgt_ascii(b)) {
        return CloseOutcome::Unclosed(UnclosedReason::G1NoAnchor);
    }

    let (anchor1_start, anchor1_kmer) = match find_suffix_anchor(r1, map) {
        Some(a) => a,
        None => return CloseOutcome::Unclosed(UnclosedReason::G1NoAnchor),
    };
    s.set_rc_r2(r2);
    let (_anchor2_start, anchor2_kmer) = match find_prefix_anchor(&s.rc_r2, map) {
        Some(a) => a,
        None => return CloseOutcome::Unclosed(UnclosedReason::G1NoAnchor),
    };

    let cov_s = match map.lookup_oriented(anchor1_kmer) {
        Some((c, _)) => c,
        None => return CloseOutcome::Unclosed(UnclosedReason::G1NoAnchor),
    };
    let cov_t = match map.lookup_oriented(anchor2_kmer) {
        Some((c, _)) => c,
        None => return CloseOutcome::Unclosed(UnclosedReason::G1NoAnchor),
    };
    // G5: gap k-mer coverage >= max(2, 0.1 * min(cov_s, cov_t)).
    let min_anchor_cov = cov_s.min(cov_t) as f64;
    let g5_threshold = (0.1 * min_anchor_cov).max(2.0).ceil() as u16;

    let seed_len = anchor1_start + ENGINE_C_K;
    run_search(
        map,
        l_min,
        l_max,
        g5_threshold,
        2,
        &r1[..seed_len],
        anchor1_kmer,
        s,
    );

    if s.tandem {
        return CloseOutcome::Unclosed(UnclosedReason::G3Tandem);
    }
    if s.found_count >= 2 {
        return CloseOutcome::Unclosed(UnclosedReason::G2Ambiguous);
    }
    if s.found_count != 0 {
        let seq = s.found0.clone();
        // Overlap closure when the insert is shorter than the sum of both
        // read lengths (the reads share fragment sequence); otherwise the gap
        // was filled through the solid graph.
        let kind = if seq.len() < r1.len() + r2.len() {
            CloseKind::Overlap
        } else {
            CloseKind::Graph
        };
        return CloseOutcome::Closed { seq, kind };
    }
    if s.branch_guard {
        return CloseOutcome::Unclosed(UnclosedReason::G4BranchLimit);
    }
    if s.low_cov {
        return CloseOutcome::Unclosed(UnclosedReason::G5LowCoverage);
    }
    CloseOutcome::Unclosed(UnclosedReason::G2NoPath)
}

/// Attempts to close one corrected PE pair under G1-G5.
///
/// `l_min` and `l_max` are the inclusive insert-size window. `r1` and `r2` are
/// the corrected read sequences in their original sequencing orientation.
pub fn close_superread_pair(
    map: &CompactExtendMap,
    r1: &[u8],
    r2: &[u8],
    l_min: usize,
    l_max: usize,
) -> CloseOutcome {
    thread_local! {
        static PAIR_SCRATCH: std::cell::RefCell<PairScratch> =
            std::cell::RefCell::new(PairScratch::default());
    }
    PAIR_SCRATCH.with(|cell| {
        let mut scratch = cell.borrow_mut();
        close_superread_pair_with_scratch(map, r1, r2, l_min, l_max, &mut scratch)
    })
}

/// Lightweight insert-length finder for one pair, used only by the estimator.
fn estimate_pair_insert_len(
    map: &CompactExtendMap,
    r1: &[u8],
    r2: &[u8],
    max_insert: usize,
    s: &mut PairScratch,
) -> Option<usize> {
    if r1.len() < ENGINE_C_K || r2.len() < ENGINE_C_K {
        return None;
    }
    if !r1.iter().all(|&b| is_acgt_ascii(b)) || !r2.iter().all(|&b| is_acgt_ascii(b)) {
        return None;
    }
    let (anchor1_start, anchor1_kmer) = find_suffix_anchor(r1, map)?;
    s.set_rc_r2(r2);
    let _ = find_prefix_anchor(&s.rc_r2, map)?;
    let seed_len = anchor1_start + ENGINE_C_K;
    let l_min = seed_len.max(s.rc_r2.len()).max(1);
    let l_max = max_insert.max(l_min);
    run_search(map, l_min, l_max, 0, 1, &r1[..seed_len], anchor1_kmer, s);
    if s.found_count != 0 {
        Some(s.found0.len())
    } else {
        None
    }
}

fn median_of_sorted(sorted: &[usize]) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let n = sorted.len();
    if n % 2 == 1 {
        sorted[n / 2] as f64
    } else {
        (sorted[n / 2 - 1] as f64 + sorted[n / 2] as f64) / 2.0
    }
}

fn nearest_rank(sorted: &[usize], pct: f64) -> usize {
    if sorted.is_empty() {
        return 0;
    }
    let rank = ((pct / 100.0) * sorted.len() as f64).ceil() as usize;
    let idx = rank.max(1).min(sorted.len()) - 1;
    sorted[idx]
}

fn sample_read_len(bank: &ReadBank, limit: usize) -> usize {
    let mut lens: Vec<usize> = Vec::new();
    let n = bank.pe_forward.len().min(bank.pe_reverse.len());
    for id in 0..n.min(limit.max(1)) as u32 {
        lens.push(bank.pe_forward.get_len(id) as usize);
    }
    if lens.is_empty() {
        return 150;
    }
    lens.sort_unstable();
    median_of_sorted(&lens).round() as usize
}

fn estimate_insert_size(
    map: &CompactExtendMap,
    bank: &ReadBank,
    cfg: &Stage2Config,
) -> (f64, f64, usize, usize) {
    let n_pairs = bank.pe_forward.len().min(bank.pe_reverse.len());
    let sample = cfg.sample_pairs.min(n_pairs);
    let mut r1 = Vec::with_capacity(512);
    let mut r2 = Vec::with_capacity(512);
    let mut lengths: Vec<usize> = Vec::new();
    let mut scratch = PairScratch::default();
    for id in 0..sample as u32 {
        bank.pe_forward.extract_ascii_into(id, &mut r1);
        bank.pe_reverse.extract_ascii_into(id, &mut r2);
        if let Some(len) = estimate_pair_insert_len(map, &r1, &r2, cfg.max_insert, &mut scratch) {
            lengths.push(len);
        }
    }

    let read_len = sample_read_len(bank, cfg.sample_pairs).max(1);
    if lengths.is_empty() {
        let mu = (2.0 * read_len as f64).max(150.0);
        let sigma = (0.5 * read_len as f64).max(10.0);
        return (mu, sigma, read_len, 0);
    }

    lengths.sort_unstable();
    let mu = median_of_sorted(&lengths);
    let mut deviations: Vec<f64> = lengths.iter().map(|&l| (l as f64 - mu).abs()).collect();
    deviations.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mad = median_of_sorted_f64(&deviations);
    let sigma = 1.4826 * mad;
    (mu, sigma, read_len, lengths.len())
}

fn median_of_sorted_f64(sorted: &[f64]) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let n = sorted.len();
    if n % 2 == 1 {
        sorted[n / 2]
    } else {
        (sorted[n / 2 - 1] + sorted[n / 2]) / 2.0
    }
}

/// Checked, bounded incremental capacity growth for an output arena chunk.
fn reserve_arena_delta(
    arena: &mut BitSeqArena,
    add_seqs: usize,
    add_bases: usize,
    label: &str,
) -> std::result::Result<(), String> {
    let current_base = arena.total_bases();
    let total_base = current_base
        .checked_add(add_bases)
        .ok_or_else(|| format!("{label}: base count overflow"))?;
    let needed_words = total_base.div_ceil(32);
    if needed_words > arena.data.len() {
        arena
            .data
            .try_reserve(needed_words - arena.data.len())
            .map_err(|e| format!("{label}: data try_reserve failed: {e}"))?;
    }
    if add_seqs > 0 {
        arena
            .offsets
            .try_reserve(add_seqs)
            .map_err(|e| format!("{label}: offsets try_reserve failed: {e}"))?;
        arena
            .lengths
            .try_reserve(add_seqs)
            .map_err(|e| format!("{label}: lengths try_reserve failed: {e}"))?;
    }
    Ok(())
}

/// Maximum number of PE pairs whose close outcomes are live simultaneously.
pub const STAGE2_BATCH_PAIRS: usize = 8192;

/// Stage 2 entry point: builds the read-only `CompactExtendMap` from the
/// consumed Pass-2 table, estimates the insert-size window from the first
/// `sample_pairs` corrected PE pairs, closes pairs under G1-G5 in ordered
/// batches of at most 8,192 pairs, and returns a new bank.
///
/// Closed Super-Reads are appended to `merged_reads`; unclosed corrected PE
/// pairs are placed in `pe_forward` / `pe_reverse` in original order (so
/// pairing stays 100% 1:1).  Output PE arenas are never pre-allocated for all
/// input pairs; they grow incrementally from actual per-batch outcomes using
/// checked `try_reserve` calls.  The `CompactExtendMap` is dropped before
/// return.
pub fn stage2_build_superreads(
    corrected_bank: ReadBank,
    table: KmerTable,
    cfg: &Stage2Config,
) -> anyhow::Result<(ReadBank, Stage2Stats)> {
    let map = build_extend_map(table);

    let (mu, sigma, read_len, estimated_pairs) = estimate_insert_size(&map, &corrected_bank, cfg);
    let raw_l_min = (mu - 3.5 * sigma).ceil();
    let raw_l_max = (mu + 4.0 * sigma).floor();
    let mut l_min = raw_l_min.max(read_len as f64).max(1.0) as usize;
    let l_max = raw_l_max
        .max(0.0)
        .min(cfg.max_insert.min(MAX_INSERT_WINDOW) as f64) as usize;
    if l_min > l_max {
        l_min = l_max.max(1);
    }

    let ReadBank {
        merged_reads,
        pe_forward,
        pe_reverse,
    } = corrected_bank;
    let n_pairs = pe_forward.len().min(pe_reverse.len());

    // Never pre-allocate output PE arenas for 100% of n_pairs: grow from
    // actual batch outcomes.
    let mut out_bank = ReadBank {
        merged_reads,
        pe_forward: BitSeqArena::new(),
        pe_reverse: BitSeqArena::new(),
    };

    let mut stats = Stage2Stats {
        total_pe: n_pairs,
        mu,
        sigma,
        read_len,
        l_min,
        l_max,
        map_entries: map.len(),
        map_mib: map.map_mib(),
        ..Default::default()
    };
    let mut closed_lengths: Vec<usize> = Vec::new();
    let mut r1 = Vec::with_capacity(512);
    let mut r2 = Vec::with_capacity(512);

    info!(
        "[ENGINE_C_STAGE2] insert-size estimate: mu={:.1} sigma={:.1} read_len={} estimated_pairs={} window=[{},{}] batch_pairs={}",
        mu, sigma, read_len, estimated_pairs, l_min, l_max, STAGE2_BATCH_PAIRS
    );

    // Process ordered batches of at most 8,192 pairs.  Each batch's outcomes
    // are the only CloseOutcome values live at once; indexed Rayon collect
    // preserves pair order within the batch.
    for batch_start in (0..n_pairs).step_by(STAGE2_BATCH_PAIRS) {
        let batch_end = (batch_start + STAGE2_BATCH_PAIRS).min(n_pairs);
        let batch_results: Vec<CloseOutcome> = (batch_start..batch_end)
            .into_par_iter()
            .map_init(WorkerScratch::new, |worker, pair_idx| {
                let id = pair_idx as u32;
                pe_forward.extract_ascii_into(id, &mut worker.r1);
                pe_reverse.extract_ascii_into(id, &mut worker.r2);
                close_superread_pair_with_scratch(
                    &map,
                    &worker.r1,
                    &worker.r2,
                    l_min,
                    l_max,
                    &mut worker.search,
                )
            })
            .collect();

        // Reserve from the actual batch outcomes only (checked, bounded).
        let mut add_merged_seqs = 0usize;
        let mut add_merged_bases = 0usize;
        let mut add_pe_seqs = 0usize;
        let mut add_pe_r1_bases = 0usize;
        let mut add_pe_r2_bases = 0usize;
        for (offset, outcome) in batch_results.iter().enumerate() {
            let pair_idx = batch_start + offset;
            match outcome {
                CloseOutcome::Closed { seq, .. } => {
                    add_merged_seqs += 1;
                    add_merged_bases = add_merged_bases
                        .checked_add(seq.len())
                        .ok_or_else(|| anyhow::anyhow!("merged base count overflow"))?;
                }
                CloseOutcome::Unclosed(_) => {
                    add_pe_seqs += 1;
                    add_pe_r1_bases = add_pe_r1_bases
                        .checked_add(pe_forward.get_len(pair_idx as u32) as usize)
                        .ok_or_else(|| anyhow::anyhow!("PE R1 base count overflow"))?;
                    add_pe_r2_bases = add_pe_r2_bases
                        .checked_add(pe_reverse.get_len(pair_idx as u32) as usize)
                        .ok_or_else(|| anyhow::anyhow!("PE R2 base count overflow"))?;
                }
            }
        }
        reserve_arena_delta(
            &mut out_bank.merged_reads,
            add_merged_seqs,
            add_merged_bases,
            "merged_reads",
        )
        .map_err(|e| anyhow::anyhow!(e))?;
        reserve_arena_delta(
            &mut out_bank.pe_forward,
            add_pe_seqs,
            add_pe_r1_bases,
            "pe_forward",
        )
        .map_err(|e| anyhow::anyhow!(e))?;
        reserve_arena_delta(
            &mut out_bank.pe_reverse,
            add_pe_seqs,
            add_pe_r2_bases,
            "pe_reverse",
        )
        .map_err(|e| anyhow::anyhow!(e))?;

        for (offset, outcome) in batch_results.into_iter().enumerate() {
            let pair_idx = batch_start + offset;
            match outcome {
                CloseOutcome::Closed { seq, kind } => {
                    stats.closed_total += 1;
                    match kind {
                        CloseKind::Overlap => stats.closed_overlap += 1,
                        CloseKind::Graph => stats.closed_graph += 1,
                    }
                    closed_lengths.push(seq.len());
                    out_bank
                        .merged_reads
                        .push_seq_checked(&seq)
                        .expect("closed Super-Read is length-preserving ACGT");
                }
                CloseOutcome::Unclosed(reason) => {
                    stats.unclosed_total += 1;
                    match reason {
                        UnclosedReason::G1NoAnchor => stats.unclosed_g1_no_anchor += 1,
                        UnclosedReason::G2NoPath => stats.unclosed_g2_no_path += 1,
                        UnclosedReason::G2Ambiguous => stats.unclosed_g2_ambiguous += 1,
                        UnclosedReason::G3Tandem => stats.unclosed_g3_tandem += 1,
                        UnclosedReason::G4BranchLimit => stats.unclosed_g4_branch_limit += 1,
                        UnclosedReason::G5LowCoverage => stats.unclosed_g5_low_cov += 1,
                    }
                    pe_forward.extract_ascii_into(pair_idx as u32, &mut r1);
                    pe_reverse.extract_ascii_into(pair_idx as u32, &mut r2);
                    out_bank
                        .pe_forward
                        .push_seq_checked(&r1)
                        .expect("corrected R1 is ACGT");
                    out_bank
                        .pe_reverse
                        .push_seq_checked(&r2)
                        .expect("corrected R2 is ACGT");
                }
            }
        }
    }

    drop(pe_forward);
    drop(pe_reverse);

    closed_lengths.sort_unstable();
    stats.closed_rate = if n_pairs > 0 {
        stats.closed_total as f64 / n_pairs as f64
    } else {
        0.0
    };
    stats.p25 = nearest_rank(&closed_lengths, 25.0);
    stats.median = nearest_rank(&closed_lengths, 50.0);
    stats.p90 = nearest_rank(&closed_lengths, 90.0);
    stats.max_len = closed_lengths.last().copied().unwrap_or(0);
    stats.insert_samples = closed_lengths;
    stats.vmhwm_mib = vmhwm_mib();

    info!(
        "[ENGINE_C_STAGE2] total_pe={} closed_total={} closed_overlap={} closed_graph={} unclosed_total={} unclosed_reasons=G1_NO_ANCHOR:{} G2_NO_PATH:{} G2_AMBIGUOUS:{} G3_TANDEM:{} G4_BRANCH_LIMIT:{} G5_LOW_COV:{} closed_rate={:.6} p25={} median={} p90={} max_len={} mu={:.1} sigma={:.1} read_len={} window=[{},{}] map_entries={} map_mib={:.2} vmhwm_mib={:.1}",
        stats.total_pe,
        stats.closed_total,
        stats.closed_overlap,
        stats.closed_graph,
        stats.unclosed_total,
        stats.unclosed_g1_no_anchor,
        stats.unclosed_g2_no_path,
        stats.unclosed_g2_ambiguous,
        stats.unclosed_g3_tandem,
        stats.unclosed_g4_branch_limit,
        stats.unclosed_g5_low_cov,
        stats.closed_rate,
        stats.p25,
        stats.median,
        stats.p90,
        stats.max_len,
        stats.mu,
        stats.sigma,
        stats.read_len,
        stats.l_min,
        stats.l_max,
        stats.map_entries,
        stats.map_mib,
        stats.vmhwm_mib,
    );

    // Release the read-only extend map before returning; subsequent pipeline
    // stages only need the closed Super-Reads and remaining PE pairs.
    drop(map);

    Ok((out_bank, stats))
}

/// Streaming Stage 2 entry point for `--engine v2`.
///
/// Equivalent to `stage2_build_superreads` for insert calibration, G1-G5
/// closure and 8,192-pair ordered batches, except that closed Super-Reads are
/// emitted in ascending original `pair_id` order directly into an anonymous
/// `FBCBSR01` spill (`SrSpillWriter`) instead of being retained in a giant
/// `ReadBank`.  No global Super-Read deduplication table is built.
///
/// Every parallel iterator in this function must be executed inside the V2
/// dedicated rayon `ThreadPool::install` context (never the global pool).
pub fn stage2_build_superreads_to_sr_writer(
    corrected_bank: ReadBank,
    table: KmerTable,
    cfg: &Stage2Config,
    sr_writer: &mut SrSpillWriter<'_>,
) -> anyhow::Result<Stage2Stats> {
    let map = build_extend_map(table);

    let (mu, sigma, read_len, estimated_pairs) = estimate_insert_size(&map, &corrected_bank, cfg);
    let raw_l_min = (mu - 3.5 * sigma).ceil();
    let raw_l_max = (mu + 4.0 * sigma).floor();
    let mut l_min = raw_l_min.max(read_len as f64).max(1.0) as usize;
    let l_max = raw_l_max
        .max(0.0)
        .min(cfg.max_insert.min(MAX_INSERT_WINDOW) as f64) as usize;
    if l_min > l_max {
        l_min = l_max.max(1);
    }

    let ReadBank {
        merged_reads,
        pe_forward,
        pe_reverse,
    } = corrected_bank;
    let n_pairs = pe_forward.len().min(pe_reverse.len());

    let mut stats = Stage2Stats {
        total_pe: n_pairs,
        mu,
        sigma,
        read_len,
        l_min,
        l_max,
        map_entries: map.len(),
        map_mib: map.map_mib(),
        ..Default::default()
    };
    let mut closed_lengths: Vec<usize> = Vec::new();

    info!(
        "[ENGINE_C_STAGE2] insert-size estimate: mu={:.1} sigma={:.1} read_len={} estimated_pairs={} window=[{},{}] batch_pairs={}",
        mu, sigma, read_len, estimated_pairs, l_min, l_max, STAGE2_BATCH_PAIRS
    );

    for batch_start in (0..n_pairs).step_by(STAGE2_BATCH_PAIRS) {
        let batch_end = (batch_start + STAGE2_BATCH_PAIRS).min(n_pairs);
        let batch_results: Vec<CloseOutcome> = (batch_start..batch_end)
            .into_par_iter()
            .map_init(WorkerScratch::new, |worker, pair_idx| {
                let id = pair_idx as u32;
                pe_forward.extract_ascii_into(id, &mut worker.r1);
                pe_reverse.extract_ascii_into(id, &mut worker.r2);
                close_superread_pair_with_scratch(
                    &map,
                    &worker.r1,
                    &worker.r2,
                    l_min,
                    l_max,
                    &mut worker.search,
                )
            })
            .collect();

        for (offset, outcome) in batch_results.into_iter().enumerate() {
            let pair_idx = batch_start + offset;
            match outcome {
                CloseOutcome::Closed { seq, kind } => {
                    stats.closed_total += 1;
                    match kind {
                        CloseKind::Overlap => stats.closed_overlap += 1,
                        CloseKind::Graph => stats.closed_graph += 1,
                    }
                    closed_lengths.push(seq.len());
                    sr_writer.write_sr(pair_idx as u32, &seq)?;
                }
                CloseOutcome::Unclosed(reason) => {
                    stats.unclosed_total += 1;
                    match reason {
                        UnclosedReason::G1NoAnchor => stats.unclosed_g1_no_anchor += 1,
                        UnclosedReason::G2NoPath => stats.unclosed_g2_no_path += 1,
                        UnclosedReason::G2Ambiguous => stats.unclosed_g2_ambiguous += 1,
                        UnclosedReason::G3Tandem => stats.unclosed_g3_tandem += 1,
                        UnclosedReason::G4BranchLimit => stats.unclosed_g4_branch_limit += 1,
                        UnclosedReason::G5LowCoverage => stats.unclosed_g5_low_cov += 1,
                    }
                }
            }
        }
    }

    drop(pe_forward);
    drop(pe_reverse);
    drop(merged_reads);

    closed_lengths.sort_unstable();
    stats.closed_rate = if n_pairs > 0 {
        stats.closed_total as f64 / n_pairs as f64
    } else {
        0.0
    };
    stats.p25 = nearest_rank(&closed_lengths, 25.0);
    stats.median = nearest_rank(&closed_lengths, 50.0);
    stats.p90 = nearest_rank(&closed_lengths, 90.0);
    stats.max_len = closed_lengths.last().copied().unwrap_or(0);
    stats.insert_samples = closed_lengths;
    stats.vmhwm_mib = vmhwm_mib();

    info!(
        "[ENGINE_C_STAGE2] total_pe={} closed_total={} closed_overlap={} closed_graph={} unclosed_total={} unclosed_reasons=G1_NO_ANCHOR:{} G2_NO_PATH:{} G2_AMBIGUOUS:{} G3_TANDEM:{} G4_BRANCH_LIMIT:{} G5_LOW_COV:{} closed_rate={:.6} p25={} median={} p90={} max_len={} mu={:.1} sigma={:.1} read_len={} window=[{},{}] map_entries={} map_mib={:.2} vmhwm_mib={:.1}",
        stats.total_pe,
        stats.closed_total,
        stats.closed_overlap,
        stats.closed_graph,
        stats.unclosed_total,
        stats.unclosed_g1_no_anchor,
        stats.unclosed_g2_no_path,
        stats.unclosed_g2_ambiguous,
        stats.unclosed_g3_tandem,
        stats.unclosed_g4_branch_limit,
        stats.unclosed_g5_low_cov,
        stats.closed_rate,
        stats.p25,
        stats.median,
        stats.p90,
        stats.max_len,
        stats.mu,
        stats.sigma,
        stats.read_len,
        stats.l_min,
        stats.l_max,
        stats.map_entries,
        stats.map_mib,
        stats.vmhwm_mib,
    );
    info!(
        "[FASTBACT_V2_STAGE2] total_pe={} closed_total={} closed_overlap={} closed_graph={} unclosed_total={} closed_rate={:.6} p25={} median={} p90={} max_len={} mu={:.1} sigma={:.1} read_len={} window=[{},{}] map_entries={} map_mib={:.2} vmhwm_mib={:.1} sr_spill=streamed",
        stats.total_pe,
        stats.closed_total,
        stats.closed_overlap,
        stats.closed_graph,
        stats.unclosed_total,
        stats.closed_rate,
        stats.p25,
        stats.median,
        stats.p90,
        stats.max_len,
        stats.mu,
        stats.sigma,
        stats.read_len,
        stats.l_min,
        stats.l_max,
        stats.map_entries,
        stats.map_mib,
        stats.vmhwm_mib,
    );

    drop(map);
    Ok(stats)
}
