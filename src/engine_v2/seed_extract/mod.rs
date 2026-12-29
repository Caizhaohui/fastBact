//! Clean-room high-k conservative seed extraction (FASTBACT_V2_SPEC_V1_1 §2).
//!
//! This module is completely independent of the legacy graph/resolver code.
//! It consumes validated anonymous PE (`FBCBPE01`) and Super-Read
//! (`FBCBSR01`) spills, runs a two-pass 1 GiB two-bit counting Bloom prefilter
//! with an exact resident high-k counting graph, applies the immutable-count
//! noise filter, extracts shared-k-base branch-vertex linear paths and
//! isolated circles, calibrates single-copy depth C1(k), applies exact linear
//! admission, cross-k reconciliation with base-disjoint residual excision, and
//! quarantines 500..=999 bp isolated islands.

use crate::common::bitseq::{
    is_acgt_ascii, reverse_complement_ascii, ASCII_TO_2BIT, TWO_BIT_TO_ASCII,
};
use crate::common::sketch::splitmix64;
use crate::engine_v2::spill::{SpillReader, SrSpillReader};
use crate::engine_v2::vmhwm_mib;
use anyhow::{bail, ensure, Context, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};
use std::fs::File;
use std::sync::atomic::{AtomicU8, AtomicUsize, Ordering as AtomicOrdering};
use std::sync::Arc;
use std::time::Instant;
use tracing::info;

mod bloom;
mod exact_table;
mod noise_filter;
mod path_extract;

// Public API surface: identical items and visibility to the pre-split flat
// `seed_extract.rs` module.
pub use bloom::{choose_min_bloom_count, CountingBloom2Bit, HIGH_BLOOM_OCC_THRESHOLD};
pub use noise_filter::{calibrate_noise_histogram, is_subordinate_edge, NoiseCalibration};
pub use path_extract::{
    minimal_rotation, SeedExtractConfig, SeedExtractOutcome, SeedKTelemetry, SeedRecord,
};

// Internal wiring: `pub(super)` submodule items are importable here and by
// sibling submodules through `use super::*`.
use bloom::*;
use exact_table::*;
use noise_filter::*;
use path_extract::*;

/// Maximum bases representable in a `PackedKey` (5 x 64 bits = 320 bits).
pub const PACKED_KEY_MAX_BASES: usize = 160;
/// Trusted linear seed minimum length.
pub const MIN_SEED_LEN: usize = 1000;
/// Isolated island reserve minimum length (500..=999 bp).
pub const MIN_ISLAND_LEN: usize = 500;
/// Production Bloom filter size (1 GiB of packed 2-bit counters).
pub const DEFAULT_BLOOM_BYTES: usize = 1usize << 30;
/// Production minimum distinct eligible vertices for C1(k) calibration.
pub const DEFAULT_MIN_CALIB_VERTICES: usize = 10_000;
/// Production resident exact-table cap per key kind (2^23 * 44 B ~= 352 MiB;
/// two kinds together stay within the < 0.8 GiB resident exact graph budget).
pub const DEFAULT_MAX_EXACT_SLOTS_PER_KIND: usize = 1usize << 24;
/// Key-kind domain separation for the counting Bloom filter.
pub const KEY_KIND_VERTEX: u8 = 0;
pub const KEY_KIND_TRANSITION: u8 = 1;

// ---------------------------------------------------------------------------
// Packed exact k-mer keys ([u64; 5], up to 160 bases, low bits significant)
// ---------------------------------------------------------------------------

/// Exact packed canonical k-mer key. The first base occupies the highest
/// significant 2 bits of the low `2 * len` bit field; unused high bits are
/// always zero. Hash collisions are always resolved by full-key equality.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct PackedKey {
    pub w: [u64; 5],
}

impl PackedKey {
    #[inline]
    pub const fn zero() -> Self {
        Self { w: [0; 5] }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.w == [0; 5]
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
        for i in (0..5).rev() {
            let v = self.w[i];
            self.w[i] = (v >> 2) | (carry << 62);
            carry = v & 3;
        }
    }

    #[inline]
    pub fn shift_right2_copy(&self) -> Self {
        let mut out = *self;
        out.shift_right2();
        out
    }

    #[inline]
    pub fn shift_left_by(&mut self, bits: u32) {
        if bits == 0 {
            return;
        }
        let word_shift = (bits / 64) as usize;
        let bit_shift = bits % 64;
        let mut out = [0u64; 5];
        for i in 0..5usize {
            let src = self.w[i];
            if src == 0 {
                continue;
            }
            let dst = i + word_shift;
            if dst < 5 {
                out[dst] |= src << bit_shift;
                if bit_shift != 0 && dst + 1 < 5 {
                    out[dst + 1] |= src >> (64 - bit_shift);
                }
            }
        }
        self.w = out;
    }

    /// Sets the two bits belonging to a base at global bit position `bitpos`
    /// (always even, so the pair never crosses a limb boundary).
    #[inline]
    pub fn set_base_at_bitpos(&mut self, bitpos: usize, code: u8) {
        let word_idx = bitpos / 64;
        let shift = bitpos % 64;
        debug_assert!(word_idx < 5 && shift + 2 <= 64);
        let mask = 3u64 << shift;
        self.w[word_idx] = (self.w[word_idx] & !mask) | (((code & 3) as u64) << shift);
    }

    #[inline]
    pub fn low_base(&self) -> u8 {
        (self.w[0] & 3) as u8
    }

    #[inline]
    pub fn mask_to_bits(&mut self, len_bases: usize) {
        let total_bits = len_bases * 2;
        let full_words = total_bits / 64;
        let rem = total_bits % 64;
        if rem > 0 {
            if full_words < 5 {
                self.w[full_words] &= (1u64 << rem) - 1;
                for limb in self.w.iter_mut().skip(full_words + 1) {
                    *limb = 0;
                }
            }
        } else {
            for limb in self.w.iter_mut().skip(full_words.min(5)) {
                *limb = 0;
            }
        }
    }

    #[inline]
    pub fn masked_copy(&self, len_bases: usize) -> Self {
        let mut out = *self;
        out.mask_to_bits(len_bases);
        out
    }
}

impl Ord for PackedKey {
    fn cmp(&self, other: &Self) -> Ordering {
        for i in (0..5).rev() {
            let c = self.w[i].cmp(&other.w[i]);
            if c != Ordering::Equal {
                return c;
            }
        }
        Ordering::Equal
    }
}

impl PartialOrd for PackedKey {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Reverses the order of 2-bit groups in a 64-bit word (32 bases).
#[inline]
fn reverse_group_order64(mut x: u64) -> u64 {
    // Full 64-bit reversal.
    x = x.swap_bytes();
    x = ((x & 0x0f0f_0f0f_0f0f_0f0f) << 4) | ((x >> 4) & 0x0f0f_0f0f_0f0f_0f0f);
    x = ((x & 0x3333_3333_3333_3333) << 2) | ((x >> 2) & 0x3333_3333_3333_3333);
    x = ((x & 0x5555_5555_5555_5555) << 1) | ((x >> 1) & 0x5555_5555_5555_5555);
    // Bit reversal also reversed bits inside each 2-bit group; swap them back.
    ((x & 0x5555_5555_5555_5555) << 1) | ((x >> 1) & 0x5555_5555_5555_5555)
}

/// Reverse complement of an exact packed key.
pub fn revcomp_key(key: &PackedKey, len_bases: usize) -> PackedKey {
    debug_assert!(len_bases <= PACKED_KEY_MAX_BASES);
    let total_bits = len_bases * 2;
    if total_bits == 0 {
        return PackedKey::zero();
    }
    let nwords = (total_bits + 63) / 64;
    let pad = nwords * 64 - total_bits;
    let mut shifted = key.masked_copy(len_bases);
    if pad > 0 {
        shifted.shift_left_by(pad as u32);
    }
    let mut out = PackedKey::zero();
    for j in 0..nwords {
        let src = shifted.w[nwords - 1 - j];
        out.w[j] = !reverse_group_order64(src);
    }
    out.mask_to_bits(len_bases);
    out
}

/// Canonicalizes `raw` and reports whether `raw` itself is the reverse
/// complement of the canonical form (`raw_is_rc = true`).
#[inline]
pub fn canonicalize_key(raw: &PackedKey, len_bases: usize) -> (PackedKey, bool) {
    let rc = revcomp_key(raw, len_bases);
    if rc < *raw {
        (rc, true)
    } else {
        (*raw, false)
    }
}

/// Rolling exact k-mer window for a fixed length `L <= 152`.
pub struct WindowRoller {
    len: usize,
    m: usize,
    f: PackedKey,
    rc: PackedKey,
}

impl WindowRoller {
    pub fn new(len: usize) -> Self {
        debug_assert!(len >= 1 && len <= PACKED_KEY_MAX_BASES);
        Self {
            len,
            m: 0,
            f: PackedKey::zero(),
            rc: PackedKey::zero(),
        }
    }

    #[inline]
    pub fn reset(&mut self) {
        self.m = 0;
        self.f = PackedKey::zero();
        self.rc = PackedKey::zero();
    }

    /// Pushes one 2-bit base; returns `(canonical_key, raw_is_rc)` once the
    /// window is full. Non-ACGT bases must be handled by calling `reset`.
    #[inline]
    pub fn push(&mut self, code: u8) -> Option<(PackedKey, bool)> {
        let c = code & 3;
        if self.m < self.len {
            self.f.shift_left2_or(c);
            self.rc.set_base_at_bitpos(2 * self.m, 3 - c);
            self.m += 1;
            if self.m == self.len {
                if self.rc < self.f {
                    Some((self.rc, true))
                } else {
                    Some((self.f, false))
                }
            } else {
                None
            }
        } else {
            self.f.shift_left2_or(c);
            self.f.mask_to_bits(self.len);
            self.rc.shift_right2();
            self.rc.set_base_at_bitpos(2 * (self.len - 1), 3 - c);
            self.rc.mask_to_bits(self.len);
            if self.rc < self.f {
                Some((self.rc, true))
            } else {
                Some((self.f, false))
            }
        }
    }
}

/// Decodes a packed key into ASCII bases (length `len_bases`).
pub fn packed_to_ascii(key: &PackedKey, len_bases: usize) -> Vec<u8> {
    let mut out = Vec::with_capacity(len_bases);
    for i in 0..len_bases {
        let idx = len_bases - 1 - i;
        let bitpos = 2 * idx;
        let wi = bitpos / 64;
        let sh = bitpos % 64;
        let code = ((key.w[wi] >> sh) & 3) as usize;
        out.push(TWO_BIT_TO_ASCII[code]);
    }
    out
}

// Pair streaming and per-pair canonical key deduplication
// ---------------------------------------------------------------------------

/// Pairs read sequentially per spill batch (~6 MiB of raw ASCII sequence).
const PAIR_BATCH_SIZE: usize = 16_384;
/// Pairs processed per parallel wave.
const PAR_WAVE_PAIRS: usize = 2048;
/// Pairs scanned sequentially by one rayon task inside a wave.
const PAR_CHUNK_PAIRS: usize = 64;
/// Preallocated chunk result slots (2048 / 64).
const PAR_CHUNK_SLOTS: usize = PAR_WAVE_PAIRS / PAR_CHUNK_PAIRS;

#[derive(Default)]
struct PairRecord {
    r1: Vec<u8>,
    r2: Vec<u8>,
    sr: Vec<u8>,
    has_sr: bool,
}

/// Streaming batch reader for validated `FBCBPE01` / `FBCBSR01` spills.
/// Reuses per-pair decode buffers across batches to avoid per-pair heap
/// allocation in the hot path.
struct PairBatchReader<'a> {
    pe: SpillReader<'a>,
    sr: SrSpillReader<'a>,
    pair_count: u64,
    next_pair_idx: u64,
    sr_pair_id: u32,
    sr_buf: Vec<u8>,
    has_sr: bool,
}

impl<'a> PairBatchReader<'a> {
    fn open(pe_file: &'a mut File, sr_file: &'a mut File) -> Result<Self> {
        let pe = SpillReader::open(pe_file).context("failed to open validated PE spill")?;
        let pair_count = pe.pair_count();
        ensure!(
            pair_count <= (u32::MAX as u64) + 1,
            "PE pair_count {} overflows u32 pair_id provenance",
            pair_count
        );
        let mut sr = SrSpillReader::open(sr_file, pair_count)
            .context("failed to open validated SR spill")?;
        let mut sr_buf: Vec<u8> = Vec::with_capacity(512);
        let mut sr_pair_id: u32 = 0;
        let has_sr = sr.next_sr_into(&mut sr_pair_id, &mut sr_buf)?;
        Ok(Self {
            pe,
            sr,
            pair_count,
            next_pair_idx: 0,
            sr_pair_id,
            sr_buf,
            has_sr,
        })
    }

    fn fill_batch(&mut self, batch: &mut [PairRecord]) -> Result<usize> {
        let mut filled = 0usize;
        while filled < batch.len() && self.next_pair_idx < self.pair_count {
            let pair_idx = self.next_pair_idx;
            let pair_id = pair_idx as u32;
            let rec = &mut batch[filled];
            let more = self
                .pe
                .next_pair_into(&mut rec.r1, &mut rec.r2)
                .with_context(|| format!("failed to decode PE pair {}", pair_idx))?;
            ensure!(
                more,
                "PE spill ended before declared pair_count {}",
                self.pair_count
            );
            let matched_sr = self.has_sr && self.sr_pair_id == pair_id;
            if self.has_sr && self.sr_pair_id < pair_id {
                bail!(
                    "SR provenance order violation at PE pair {}: unmatched SR pair_id {}",
                    pair_id,
                    self.sr_pair_id
                );
            }
            rec.has_sr = matched_sr;
            if matched_sr {
                std::mem::swap(&mut rec.sr, &mut self.sr_buf);
                self.has_sr = self
                    .sr
                    .next_sr_into(&mut self.sr_pair_id, &mut self.sr_buf)?;
            }
            self.next_pair_idx += 1;
            filled += 1;
        }
        Ok(filled)
    }

    fn finish(&mut self) -> Result<()> {
        ensure!(
            !self.has_sr,
            "SR spill has unmatched record with pair_id {} beyond PE pair_count {}",
            self.sr_pair_id,
            self.pair_count
        );
        let mut tmp1 = Vec::new();
        let mut tmp2 = Vec::new();
        ensure!(
            !self.pe.next_pair_into(&mut tmp1, &mut tmp2)?,
            "PE spill unexpectedly yielded extra record beyond declared count"
        );
        Ok(())
    }
}

#[inline]
fn scan_record_keys(
    seq: &[u8],
    rollers: &mut (WindowRoller, WindowRoller),
    verts: &mut Vec<PackedKey>,
    trans: &mut Vec<PackedKey>,
) {
    rollers.0.reset();
    rollers.1.reset();
    for &b in seq {
        if !is_acgt_ascii(b) {
            rollers.0.reset();
            rollers.1.reset();
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        if let Some((key, _)) = rollers.0.push(code) {
            verts.push(key);
        }
        if let Some((key, _)) = rollers.1.push(code) {
            trans.push(key);
        }
    }
}

fn collect_pair_keys(
    r1: &[u8],
    r2: &[u8],
    sr: Option<&[u8]>,
    k: usize,
    verts: &mut Vec<PackedKey>,
    trans: &mut Vec<PackedKey>,
) {
    verts.clear();
    trans.clear();
    let mut rollers = (WindowRoller::new(k), WindowRoller::new(k + 1));
    scan_record_keys(r1, &mut rollers, verts, trans);
    scan_record_keys(r2, &mut rollers, verts, trans);
    if let Some(s) = sr {
        scan_record_keys(s, &mut rollers, verts, trans);
    }
    verts.sort_unstable();
    verts.dedup();
    trans.sort_unstable();
    trans.dedup();
}

/// Set on a collapsed transition tag when BOTH physical orientations
/// (`raw_is_rc == 0/1`) of the same canonical `(k+1)`-mer occur at the same
/// per-pair priority inside one pair (GPT-6.3 RC-symmetry closure item 1,
/// DUALSIGNAL_STRAND_REDTEAM_FINAL). An ambiguous tag still contributes
/// exactly one `count_at` vote per pair; its slot is only excluded from
/// strand-biased branch pruning, because neither strand attribution is
/// trustworthy. Priorities are `0..=2`, so bits `0..=6` stay reserved for
/// `(prio << 1) | raw_is_rc` and bit 7 is always free.
const STRAND_AMBIG_BIT: u8 = 0x80;

/// Pass 2 variant of [`collect_pair_keys`]: tags every transition observation
/// with `(prio << 1) | raw_is_rc` where `prio` is `0` for R1, `1` for R2 and
/// `2` for SR. Sorting by the full `(key, tag)` pair and collapsing each
/// same-key group onto its lowest tag keeps the exact `R1 > R2 > SR` per-pair
/// priority, so a super-read that happens to equal `RC(R2)` can never flip
/// R2's physical strand attribution (DUALSIGNAL_STRAND_SPEC §2).
fn scan_record_keys_stranded(
    seq: &[u8],
    prio: u8,
    rollers: &mut (WindowRoller, WindowRoller),
    verts: &mut Vec<PackedKey>,
    trans: &mut Vec<(PackedKey, u8)>,
) {
    rollers.0.reset();
    rollers.1.reset();
    for &b in seq {
        if !is_acgt_ascii(b) {
            rollers.0.reset();
            rollers.1.reset();
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        if let Some((key, _)) = rollers.0.push(code) {
            verts.push(key);
        }
        if let Some((key, raw_is_rc)) = rollers.1.push(code) {
            trans.push((key, (prio << 1) | (raw_is_rc as u8)));
        }
    }
}

/// Per-pair collapse of the `(prio << 1) | raw_is_rc` strand tags: each
/// same-key group keeps only its lowest `prio = tag >> 1`, and when BOTH
/// physical orientations (`raw_is_rc == 0/1`) occur at that same priority
/// inside the pair, the collapsed tag carries [`STRAND_AMBIG_BIT`]
/// (GPT-6.3 RC-symmetry closure item 1 of DUALSIGNAL_STRAND_REDTEAM_FINAL).
/// Exactly one observation per key per pair survives, so downstream
/// `count_at` votes are 100% preserved.
fn collect_pair_keys_with_strand(
    r1: &[u8],
    r2: &[u8],
    sr: Option<&[u8]>,
    k: usize,
    verts: &mut Vec<PackedKey>,
    trans: &mut Vec<(PackedKey, u8)>,
) {
    verts.clear();
    trans.clear();
    let mut rollers = (WindowRoller::new(k), WindowRoller::new(k + 1));
    scan_record_keys_stranded(r1, 0, &mut rollers, verts, trans);
    scan_record_keys_stranded(r2, 1, &mut rollers, verts, trans);
    if let Some(s) = sr {
        scan_record_keys_stranded(s, 2, &mut rollers, verts, trans);
    }
    verts.sort_unstable();
    verts.dedup();
    trans.sort_unstable();
    // In-place RC-symmetric same-priority collapse: the sorted tag order lets
    // one forward pass rewrite each same-key group onto its lowest priority,
    // flagging mixed forward/RC observations with `STRAND_AMBIG_BIT`.
    let mut write = 0usize;
    let mut read = 0usize;
    while read < trans.len() {
        let key = trans[read].0;
        let mut end = read + 1;
        while end < trans.len() && trans[end].0 == key {
            end += 1;
        }
        let lo = (trans[read].1 >> 1) << 1;
        let hi = lo | 1;
        let mut saw_fwd = false;
        let mut saw_rc = false;
        for &(group_key, tag) in &trans[read..end] {
            debug_assert_eq!(group_key, key);
            if tag == lo {
                saw_fwd = true;
            } else if tag == hi {
                saw_rc = true;
            }
        }
        let tag = if saw_fwd && saw_rc {
            lo | STRAND_AMBIG_BIT
        } else if saw_rc {
            hi
        } else {
            lo
        };
        trans[write] = (key, tag);
        write += 1;
        read = end;
    }
    trans.truncate(write);
}

struct WorkerScratch {
    verts: Vec<PackedKey>,
    trans: Vec<PackedKey>,
}

impl WorkerScratch {
    fn new() -> Self {
        Self {
            verts: Vec::with_capacity(1024),
            trans: Vec::with_capacity(1024),
        }
    }
}

/// Pass 2 scratch: transition keys carry the `(prio << 1) | raw_is_rc` strand
/// tag produced by `collect_pair_keys_with_strand`.
struct WorkerScratchStranded {
    verts: Vec<PackedKey>,
    trans: Vec<(PackedKey, u8)>,
}

impl WorkerScratchStranded {
    fn new() -> Self {
        Self {
            verts: Vec::with_capacity(1024),
            trans: Vec::with_capacity(1024),
        }
    }
}

struct ChunkShardKeys {
    verts: Vec<Vec<PackedKey>>,
    trans: Vec<Vec<(PackedKey, u8)>>,
}

impl ChunkShardKeys {
    fn new(shards: usize) -> Self {
        Self {
            verts: (0..shards).map(|_| Vec::new()).collect(),
            trans: (0..shards).map(|_| Vec::new()).collect(),
        }
    }

    fn clear(&mut self) {
        for v in self.verts.iter_mut() {
            v.clear();
        }
        for v in self.trans.iter_mut() {
            v.clear();
        }
    }
}

/// Pass 1: parallel per-pair canonical key scan with lock-free atomic
/// saturating counter updates on the single 1 GiB counting Bloom filter.
/// Final counter values are order-independent (commutative increments).
fn stream_pair_key_batches_bloom(
    pe_file: &mut File,
    sr_file: &mut File,
    k: usize,
    bloom: &AtomicCountingBloom2Bit,
) -> Result<u64> {
    let mut reader = PairBatchReader::open(pe_file, sr_file)?;
    let pair_count = reader.pair_count;
    let batch_cap = (pair_count.min(PAIR_BATCH_SIZE as u64) as usize).max(1);
    let mut records: Vec<PairRecord> = (0..batch_cap).map(|_| PairRecord::default()).collect();
    loop {
        let n = reader.fill_batch(&mut records)?;
        if n == 0 {
            break;
        }
        for wave in records[..n].chunks(PAR_WAVE_PAIRS) {
            wave.par_chunks(PAR_CHUNK_PAIRS)
                .for_each_init(WorkerScratch::new, |scratch, chunk| {
                    for rec in chunk {
                        let sr = if rec.has_sr {
                            Some(rec.sr.as_slice())
                        } else {
                            None
                        };
                        collect_pair_keys(
                            &rec.r1,
                            &rec.r2,
                            sr,
                            k,
                            &mut scratch.verts,
                            &mut scratch.trans,
                        );
                        for key in scratch.verts.iter() {
                            bloom.increment_parallel(key, k, KEY_KIND_VERTEX);
                        }
                        for key in scratch.trans.iter() {
                            bloom.increment_parallel(key, k + 1, KEY_KIND_TRANSITION);
                        }
                    }
                });
        }
    }
    reader.finish()?;
    Ok(pair_count)
}

/// Pass 2: parallel per-pair key scan routed by shard hash, then one
/// thread-private exact counting table per shard (disjoint key ownership).
/// Final exact counts are merged in canonical key order for bit-reproducibility.
/// Returns the pair count plus the per-shard-merged strand-ambiguous
/// transition vote counts as a `PackedKey -> u32` map (`[RT-ON-1]`,
/// `T2_SPEC` §1.2): same-priority forward/RC mixes collapsed by
/// [`collect_pair_keys_with_strand`] carry [`STRAND_AMBIG_BIT`] and are
/// counted per key here instead of feeding a biased forward/reverse vote
/// into the shard table, so [`build_exact_from_shards`] can settle them
/// order-independently and RC-symmetrically inside the unified sorted merge.
fn stream_pair_key_batches_exact(
    pe_file: &mut File,
    sr_file: &mut File,
    k: usize,
    bloom: &AtomicCountingBloom2Bit,
    shard_bits: u32,
    vtables: &mut [ExactCountTable],
    ttables: &mut [ExactCountTable],
    min_bloom_count: u8,
) -> Result<(u64, FxHashMap<PackedKey, u32>)> {
    let shards = vtables.len();
    let mut reader = PairBatchReader::open(pe_file, sr_file)?;
    let pair_count = reader.pair_count;
    let batch_cap = (pair_count.min(PAIR_BATCH_SIZE as u64) as usize).max(1);
    let mut records: Vec<PairRecord> = (0..batch_cap).map(|_| PairRecord::default()).collect();
    let mut chunk_outputs: Vec<ChunkShardKeys> = (0..PAR_CHUNK_SLOTS)
        .map(|_| ChunkShardKeys::new(shards))
        .collect();
    // Per-shard strand-ambiguous transition vote counts (tiny: 0..a few keys
    // per bacterial genome). Shard ownership is disjoint, so the parallel
    // fill is race-free without any locking.
    let mut ambig_count_shards: Vec<FxHashMap<PackedKey, u32>> =
        (0..shards).map(|_| FxHashMap::default()).collect();
    loop {
        let n = reader.fill_batch(&mut records)?;
        if n == 0 {
            break;
        }
        for wave in records[..n].chunks(PAR_WAVE_PAIRS) {
            let n_chunks = wave.len().div_ceil(PAR_CHUNK_PAIRS);
            let outs = &mut chunk_outputs[..n_chunks];
            wave.par_chunks(PAR_CHUNK_PAIRS)
                .zip(outs.par_iter_mut())
                .for_each_init(WorkerScratchStranded::new, |scratch, (chunk, out)| {
                    out.clear();
                    for rec in chunk {
                        let sr = if rec.has_sr {
                            Some(rec.sr.as_slice())
                        } else {
                            None
                        };
                        collect_pair_keys_with_strand(
                            &rec.r1,
                            &rec.r2,
                            sr,
                            k,
                            &mut scratch.verts,
                            &mut scratch.trans,
                        );
                        for &key in scratch.verts.iter() {
                            let s = shard_index(&key, shard_bits);
                            out.verts[s].push(key);
                        }
                        for &(key, tag) in scratch.trans.iter() {
                            let s = shard_index(&key, shard_bits);
                            out.trans[s].push((key, tag));
                        }
                    }
                });
            let outs_ref: &[ChunkShardKeys] = &*outs;
            vtables
                .par_iter_mut()
                .zip(ttables.par_iter_mut())
                .zip(ambig_count_shards.par_iter_mut())
                .enumerate()
                .try_for_each(|(s, ((vt, tt), ambig))| -> Result<()> {
                    for out in outs_ref.iter() {
                        for &key in out.verts[s].iter() {
                            if bloom.passes_min(&key, k, KEY_KIND_VERTEX, min_bloom_count) {
                                vt.increment(&key)?;
                            }
                        }
                        for &(key, tag) in out.trans[s].iter() {
                            if bloom.passes_min(&key, k + 1, KEY_KIND_TRANSITION, min_bloom_count) {
                                if (tag & STRAND_AMBIG_BIT) != 0 {
                                    // `[RT-ON-1]` (P0_HIGHK_FIX_SPEC §2): an
                                    // ambiguous observation must NOT feed a
                                    // biased forward/reverse vote into the
                                    // table; it is deferred into the per-key
                                    // ambiguous count and settled once,
                                    // canonically, after the shard merge.
                                    let cnt = ambig.entry(key).or_insert(0u32);
                                    *cnt = cnt.saturating_add(1);
                                } else {
                                    // Exact R1 > R2 > SR per-pair priority
                                    // (applied in
                                    // `collect_pair_keys_with_strand`)
                                    // decides the physical strand bit
                                    // carried in `tag`.
                                    tt.increment_strand(&key, (tag & 1) != 0)?;
                                }
                            }
                        }
                    }
                    Ok(())
                })?;
        }
    }
    reader.finish()?;
    // Canonical merge of the per-shard ambiguous vote counts: shard ownership
    // is already disjoint (each key lives in exactly one shard), but summing
    // keeps the merged counts canonical under any future re-sharding. The
    // map is unified into the merged exact table by
    // [`build_exact_from_shards`] (`T2_SPEC` §1.2).
    let mut ambig_counts: FxHashMap<PackedKey, u32> = FxHashMap::default();
    for map in ambig_count_shards {
        for (key, n) in map {
            let cnt = ambig_counts.entry(key).or_insert(0u32);
            *cnt = cnt.saturating_add(n);
        }
    }
    Ok((pair_count, ambig_counts))
}

// ---------------------------------------------------------------------------
// Public driver
// ---------------------------------------------------------------------------

fn measure_median_mate_len(pe_file: &mut File) -> Result<usize> {
    let mut reader = SpillReader::open(pe_file)?;
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    let mut lengths: Vec<usize> = Vec::new();
    loop {
        if !reader.next_pair_into(&mut r1, &mut r2)? {
            break;
        }
        lengths.push(r1.len());
        lengths.push(r2.len());
    }
    if lengths.is_empty() {
        return Ok(0);
    }
    lengths.sort_unstable();
    Ok(lengths[(lengths.len() - 1) / 2])
}

/// Production entry point: computes median mate length from the validated PE
/// spill and extracts trusted seeds/circles and isolated islands.
pub fn extract_seeds_from_spills(
    pe_file: &mut File,
    sr_file: &mut File,
    cfg: &SeedExtractConfig,
) -> Result<SeedExtractOutcome> {
    let median_mate_len = measure_median_mate_len(pe_file)?;
    extract_seeds_from_spills_with_median(pe_file, sr_file, cfg, median_mate_len)
}

/// Entry point with a precomputed median corrected individual-mate length
/// (used by the V2 driver which already owns the corrected bank lengths).
pub fn extract_seeds_from_spills_with_median(
    pe_file: &mut File,
    sr_file: &mut File,
    cfg: &SeedExtractConfig,
    median_mate_len: usize,
) -> Result<SeedExtractOutcome> {
    let schedule = match &cfg.k_schedule_override {
        Some(v) => {
            ensure!(
                !v.is_empty(),
                "seed extraction k schedule override is empty"
            );
            v.clone()
        }
        None => vec![51usize, 81, 127],
    };
    for &k in schedule.iter() {
        ensure!(
            k >= 3 && k % 2 == 1 && k + 1 <= PACKED_KEY_MAX_BASES,
            "invalid scheduled k={} (must be odd >=3 and k+1 <= {})",
            k,
            PACKED_KEY_MAX_BASES
        );
    }

    let mut per_k: Vec<SeedKTelemetry> = Vec::with_capacity(schedule.len());
    let mut all_candidates: Vec<Candidate> = Vec::new();
    let mut islands: Vec<SeedRecord> = Vec::new();
    for &k in schedule.iter() {
        let processed = process_k(pe_file, sr_file, k, cfg)?;
        per_k.push(processed.telemetry);
        all_candidates.extend(processed.candidates);
        islands.extend(processed.islands);
    }

    let seeds = reconcile_candidates(all_candidates, &mut islands)?;
    if seeds.is_empty() {
        bail!(
            "NoTrustedSeeds: no k in schedule {:?} produced an eligible trusted linear seed or verified circle",
            schedule
        );
    }
    Ok(SeedExtractOutcome {
        schedule,
        median_mate_len,
        seeds,
        isolated_islands: islands,
        per_k,
    })
}

// ---------------------------------------------------------------------------
// Unit tests: packed strand counters and deterministic shard merge
// ---------------------------------------------------------------------------

/// Generous per-test exact-table budget: the small tables used in the unit
/// tests below never exhaust the merge-phase allowance, while every
/// reservation stays fully accounted so the tests can assert the `T2_SPEC`
/// §1.1 RAII invariant `budget.used() == 0` after dropping their tables.
#[cfg(test)]
fn test_budget() -> Arc<ExactTableBudget> {
    Arc::new(ExactTableBudget::new(MERGE_EXACT_BUDGET_BYTES))
}

#[cfg(test)]
mod packed_strand_tests {
    use super::*;

    /// S1 closure regression: the packed `(fwd: u16, rev: u16)` strand split
    /// of `ExactCountTable` must saturate independently per half (zero carry
    /// bleed between the u16 halves), keep `count_at` equal to the exact sum
    /// of both halves at saturation, and survive the deterministic
    /// `build_exact_from_shards` merge with `strand_packed == true` and
    /// verbatim packed raw words.
    #[test]
    fn s1_packed_strand_counts_saturation_and_shard_merge() -> Result<()> {
        let salt = 0x5555_6666_7777_8888u64;
        let key_fwd = PackedKey {
            w: [0x0123_4567_89AB_CDEF, 0x1111_1111_1111_1111, 2, 3, 4],
        };
        let key_sat = PackedKey {
            w: [0x0FED_CBA9_8765_4321, 0xCCCC_CCCC_CCCC_CCCC, 5, 6, 7],
        };

        // (a) Reverse-only initialization: `(0, 1)` with `count_at == 1`.
        let budget = test_budget();
        let mut tt = ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
        tt.increment_strand(&key_fwd, true)?;
        let slot = tt.find(&key_fwd).expect("reverse-initialized slot");
        assert_eq!(tt.strand_counts_at(slot), (0, 1));
        assert_eq!(tt.count_at(slot), 1);

        // (b) Forward half saturates at `u16::MAX` with zero carry bleed into
        //     the reverse half.
        for _ in 0..u16::MAX as u32 {
            tt.increment_strand(&key_fwd, false)?;
        }
        assert_eq!(tt.strand_counts_at(slot), (u16::MAX, 1));
        tt.increment_strand(&key_fwd, false)?;
        assert_eq!(
            tt.strand_counts_at(slot),
            (u16::MAX, 1),
            "forward saturation must not bleed into the reverse half"
        );
        assert_eq!(tt.count_at(slot), 65_536);

        // (c) Reverse half saturates too: `(u16::MAX, u16::MAX)` with
        //     `count_at == 131_070` (no whole-word u32 wraparound).
        for _ in 0..(u16::MAX as u32 - 1) {
            tt.increment_strand(&key_fwd, true)?;
        }
        assert_eq!(tt.strand_counts_at(slot), (u16::MAX, u16::MAX));
        tt.increment_strand(&key_fwd, true)?;
        assert_eq!(
            tt.strand_counts_at(slot),
            (u16::MAX, u16::MAX),
            "reverse saturation must freeze both halves"
        );
        assert_eq!(tt.count_at(slot), 131_070);

        // (d) Deterministic shard merge preserves `strand_packed == true` and
        //     the verbatim packed raw counts, including a fully saturated slot
        //     inserted via `insert_known_raw`.
        let mut shard_a =
            ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
        shard_a.increment_strand(&key_fwd, false)?;
        shard_a.increment_strand(&key_fwd, false)?;
        shard_a.increment_strand(&key_fwd, true)?;
        shard_a.increment_strand(&key_fwd, true)?;
        shard_a.increment_strand(&key_fwd, true)?;
        let mut shard_b =
            ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
        shard_b.insert_known_raw(&key_sat, ((u16::MAX as u32) << 16) | (u16::MAX as u32))?;

        let merged = build_exact_from_shards(vec![shard_a, shard_b], 1024, salt, None, &budget)?;
        assert!(merged.strand_packed, "merge must preserve strand packing");
        let merged_fwd = merged.find(&key_fwd).expect("fwd key merged");
        assert_eq!(merged.strand_counts_at(merged_fwd), (2, 3));
        assert_eq!(merged.count_at(merged_fwd), 5);
        let merged_sat = merged.find(&key_sat).expect("saturated key merged");
        assert_eq!(merged.strand_counts_at(merged_sat), (u16::MAX, u16::MAX));
        assert_eq!(merged.count_at(merged_sat), 131_070);

        // RAII hygiene: dropping every surviving table must return the
        // shared test budget to zero (`shard_a`/`shard_b` were moved into
        // the merge and released inside `build_exact_from_shards`).
        drop(merged);
        drop(tt);
        assert_eq!(budget.used(), 0, "all reservations must be released");
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// T2 unit tests (`T2_SPEC` §2): RAII per-round exact-table budget, unified
// sorted-merge collision zero drift, dynamic high-occupancy Bloom gate
// ---------------------------------------------------------------------------

#[cfg(test)]
mod t2_stage1_tests {
    use super::*;

    /// Deterministic distinct-key factory: key `i` packs a bijective mix of
    /// `i` into word 0 (odd multiplier) plus a fixed nonzero suffix, so keys
    /// never collide as values and never hash-start on the zero key.
    fn distinct_key(i: u64) -> PackedKey {
        PackedKey {
            w: [
                i.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1,
                0x1234_5678_9ABC_DEF0 ^ i,
                0x0F1E_2D3C_4B5A_6978,
                0,
                0,
            ],
        }
    }

    /// Brute-force search for two keys whose `hash_packed_key` start slots
    /// collide at `cap` under `salt`. `Ord` on `PackedKey` compares limbs
    /// from `w[4]` down to `w[0]`; with every limb but `w[0]` fixed, the
    /// smaller `w[0]` decides which key sorts first, so the returned pair is
    /// always `(k_small, k_large)` with `k_small < k_large`.
    fn colliding_pair(salt: u64, cap: usize) -> (PackedKey, PackedKey) {
        let mask = cap - 1;
        let mut first_w0 = vec![0u64; cap];
        let mut occupied = vec![false; cap];
        for i in 1..=1_000_000u64 {
            let w0 = i.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
            let key = PackedKey {
                w: [w0, 0x0F1E_2D3C_4B5A_6978, 0xA5A5_5A5A_A5A5_5A5A, 0, 0],
            };
            let slot = (hash_packed_key(&key, salt) as usize) & mask;
            if occupied[slot] {
                let other = PackedKey {
                    w: [
                        first_w0[slot],
                        0x0F1E_2D3C_4B5A_6978,
                        0xA5A5_5A5A_A5A5_5A5A,
                        0,
                        0,
                    ],
                };
                let (k_small, k_large) = if other < key {
                    (other, key)
                } else {
                    (key, other)
                };
                return (k_small, k_large);
            }
            occupied[slot] = true;
            first_w0[slot] = w0;
        }
        panic!("no colliding key pair found for salt {salt:#x} at cap {cap}");
    }

    /// `T2_SPEC` §2.1: the per-`k`-round RAII budget must return to
    /// `used() == 0` after every round's tables and standalone reservations
    /// are dropped — across two sequential rounds, one bounded
    /// `grow_double()` per round, and a mid-round merge-buffer reservation —
    /// an over-budget initial acquisition must fail with `ResourceLimit`
    /// without leaving any partial debit, and a budget-exhausted grow must
    /// leave exactly the surviving table's reservation until it is dropped.
    #[test]
    fn test_exact_table_raii_budget_cross_k_zero_leak() -> Result<()> {
        // One 1024-slot table costs `1024 * 44 = 45_056` bytes; growing to
        // 2048 slots transiently holds both arrays (`45_056 + 90_112`), so a
        // `160 KiB` ceiling comfortably admits a full round.
        const TABLE1: usize = 1024 * 44;
        const TABLE2: usize = 2048 * 44;
        assert_eq!(TABLE1, 45_056);
        assert_eq!(TABLE2, 90_112);
        let budget = Arc::new(ExactTableBudget::new(160 * 1024));

        for round in 0..2u32 {
            let salt = if round == 0 {
                0x0BAD_C0DE_D00D_F00Du64
            } else {
                0x5EED_5EED_5EED_5EEDu64
            };
            let strand_packed = round == 1;
            let mut table = ExactCountTable::try_new_bounded_with_budget(
                1024,
                2048,
                salt,
                strand_packed,
                &budget,
            )?;
            assert_eq!(budget.used(), TABLE1, "round {round}: initial reservation");

            // 870 distinct keys stay inside the initial capacity; the 871st
            // triggers exactly one bounded 1024 -> 2048 grow.
            for i in 0..870u64 {
                table.increment(&distinct_key(i))?;
            }
            assert_eq!(table.capacity(), 1024);
            assert_eq!(budget.used(), TABLE1, "round {round}: no grow yet");
            table.increment(&distinct_key(870))?;
            assert_eq!(table.capacity(), 2048, "round {round}: one bounded grow");
            assert_eq!(table.len(), 871);
            // The grow swapped the old guard for the new one exactly once:
            // the outstanding account is exactly the doubled table.
            assert_eq!(
                budget.used(),
                TABLE2,
                "round {round}: doubled reservation only (old guard dropped exactly once)"
            );
            let slot871 = table
                .find(&distinct_key(870))
                .expect("pending key must be findable after the grow");
            assert_eq!(table.count_at(slot871), 1);

            // A standalone merge-buffer reservation on the same budget.
            let entries_res = BudgetReservation::try_acquire(&budget, TABLE1)?;
            assert_eq!(
                budget.used(),
                TABLE2 + TABLE1,
                "round {round}: merge buffer held"
            );
            drop(entries_res);
            assert_eq!(
                budget.used(),
                TABLE2,
                "round {round}: merge buffer released"
            );

            drop(table);
            assert_eq!(
                budget.used(),
                0,
                "round {round}: table drop must release every byte"
            );
        }

        // Over-budget initial acquisition fails cleanly with `ResourceLimit`
        // and leaves zero partial debit (RAII rollback on the failed path).
        let tiny = Arc::new(ExactTableBudget::new(TABLE1 - 1));
        let err = ExactCountTable::try_new_bounded_with_budget(
            1024,
            2048,
            0x0BAD_C0DE_D00D_F00Du64,
            false,
            &tiny,
        )
        .err()
        .expect("initial acquisition beyond the budget must fail");
        let msg = format!("{err:#}");
        assert!(msg.contains("ResourceLimit"), "unexpected error: {msg}");
        assert_eq!(tiny.used(), 0, "failed acquisition must not debit");

        // Budget-exhausted grow: the pending increment fails with
        // `ResourceLimit`, the table (holding exactly its own reservation)
        // survives, and dropping it returns the budget to zero.
        let exact = Arc::new(ExactTableBudget::new(TABLE1));
        let mut table = ExactCountTable::try_new_bounded_with_budget(
            1024,
            2048,
            0x0BAD_C0DE_D00D_F00Du64,
            false,
            &exact,
        )?;
        for i in 0..870u64 {
            table.increment(&distinct_key(100_000 + i))?;
        }
        let err = table
            .increment(&distinct_key(200_000))
            .err()
            .expect("grow beyond the budget must fail");
        let msg = format!("{err:#}");
        assert!(msg.contains("ResourceLimit"), "unexpected error: {msg}");
        assert_eq!(table.capacity(), 1024, "failed grow must not resize");
        assert_eq!(
            table.len(),
            870,
            "failed grow must not insert the pending key"
        );
        assert_eq!(
            exact.used(),
            TABLE1,
            "failed grow must leave exactly the table reservation"
        );
        drop(table);
        assert_eq!(
            exact.used(),
            0,
            "failed-grow table must still release cleanly"
        );
        Ok(())
    }

    /// `T2_SPEC` §2.2: a colliding (smaller pure-ambiguous, larger normal)
    /// key pair must produce a merged layout that is 100% slot-by-slot equal
    /// to the sorted `insert_known_raw` baseline — the unified single-sort
    /// merge eliminates the `[RT-P0-1]` Blocker-B collision slot swap — and
    /// a single pure-ambiguous key must push an 870/1024 union over the 85%
    /// ceiling into the canonical 871/1024 -> 2048 doubling.
    #[test]
    fn test_non_overflow_collision_zero_drift_with_pure_ambig() -> Result<()> {
        let budget = test_budget();
        let salt = 0xC01D_C01D_C01D_C01Du64;
        let cap = 1024usize;
        let (k_small, k_large) = colliding_pair(salt, cap);
        // Precondition: the pair genuinely starts at the same slot and the
        // smaller key sorts first.
        assert_eq!(
            (hash_packed_key(&k_small, salt) as usize) & (cap - 1),
            (hash_packed_key(&k_large, salt) as usize) & (cap - 1),
            "search must produce a same-start-slot collision pair"
        );
        assert!(k_small < k_large);

        // Baseline: insert both keys in canonical sorted order via
        // `insert_known_raw` — the smaller key is pure-ambiguous, so its
        // settled word is `settle_raw_ambig(0, A)`; the larger key carries a
        // normal `(rev << 16) | fwd` strand word.
        let ambig_a = 7u32;
        let large_raw = 3u32 | (2u32 << 16);
        let mut baseline =
            ExactCountTable::try_new_bounded_with_budget(cap, cap, salt, true, &budget)?;
        baseline.insert_known_raw(&k_small, settle_raw_ambig(0, ambig_a))?;
        baseline.insert_known_raw(&k_large, large_raw)?;
        assert_eq!(baseline.len(), 2);
        let s_small = baseline.find(&k_small).expect("small key in baseline");
        let s_large = baseline.find(&k_large).expect("large key in baseline");
        assert_eq!(baseline.counts[s_small], settle_raw_ambig(0, ambig_a));
        assert_eq!(baseline.counts[s_large], large_raw);
        // The colliding keys occupy the shared start slot and its probe
        // successor — exactly the drift-sensitive configuration.
        assert_eq!(
            s_small,
            (hash_packed_key(&k_small, salt) as usize) & (cap - 1)
        );
        assert_ne!(s_large, s_small);

        // Merged path: the larger key enters a shard as a normal strand key
        // (so the drain order puts it first), the smaller key is
        // pure-ambiguous and arrives only via `ambig_counts` — the exact
        // configuration that used to swap the collision slots.
        let mut shard =
            ExactCountTable::try_new_bounded_with_budget(cap, cap, salt, true, &budget)?;
        shard.increment_strand(&k_large, false)?;
        shard.increment_strand(&k_large, false)?;
        shard.increment_strand(&k_large, false)?;
        shard.increment_strand(&k_large, true)?;
        shard.increment_strand(&k_large, true)?;
        assert_eq!(
            shard.strand_counts_at(shard.find(&k_large).expect("large key in shard")),
            (3, 2)
        );
        let mut ambig_counts: FxHashMap<PackedKey, u32> = FxHashMap::default();
        ambig_counts.insert(k_small, ambig_a);
        let merged = build_exact_from_shards(vec![shard], cap, salt, Some(&ambig_counts), &budget)?;
        assert_eq!(merged.len(), 2);
        assert_eq!(
            merged.capacity(),
            cap,
            "2-entry union must not double merged_cap"
        );
        assert_eq!(
            merged.keys, baseline.keys,
            "slot layout must be slot-by-slot identical to the sorted baseline"
        );
        assert_eq!(
            merged.counts, baseline.counts,
            "counts must be slot-by-slot identical to the sorted baseline"
        );

        // Pure-ambig ceiling crossing: 870 normal keys + 1 pure-ambiguous key
        // form an 871-entry union > 85% of 1024, so the canonical merged_cap
        // must double to 2048 and admit every key.
        let mut shards: Vec<ExactCountTable> = (0..2usize)
            .map(|_| ExactCountTable::try_new_bounded_with_budget(512, 1024, salt, true, &budget))
            .collect::<Result<Vec<_>>>()?;
        for i in 0..870u64 {
            shards[(i % 2) as usize].increment_strand(&distinct_key(50_000 + i), (i % 3) == 0)?;
        }
        let k_pure = distinct_key(999_999);
        let mut ambig2: FxHashMap<PackedKey, u32> = FxHashMap::default();
        ambig2.insert(k_pure, 5u32);
        let merged2 = build_exact_from_shards(shards, cap, salt, Some(&ambig2), &budget)?;
        assert_eq!(merged2.len(), 871);
        assert_eq!(
            merged2.capacity(),
            2048,
            "871-entry union must double the canonical merged_cap"
        );
        let s_pure = merged2
            .find(&k_pure)
            .expect("pure-ambiguous key must be merged in");
        assert_eq!(merged2.strand_counts_at(s_pure), (5, 0));
        assert_eq!(merged2.count_at(s_pure), 5);

        // Slot-by-slot equality with the fully sorted baseline table at the
        // doubled capacity.
        let mut baseline2 =
            ExactCountTable::try_new_bounded_with_budget(2048, 2048, salt, true, &budget)?;
        let mut union: Vec<(PackedKey, u32)> = Vec::with_capacity(871);
        for i in 0..870u64 {
            let raw = if (i % 3) == 0 { 1u32 << 16 } else { 1u32 };
            union.push((distinct_key(50_000 + i), raw));
        }
        union.push((k_pure, settle_raw_ambig(0, 5)));
        union.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        for (key, raw) in union {
            baseline2.insert_known_raw(&key, raw)?;
        }
        assert_eq!(
            merged2.keys, baseline2.keys,
            "doubled merge layout must equal the sorted baseline"
        );
        assert_eq!(merged2.counts, baseline2.counts);

        // RAII hygiene across the whole test.
        drop(merged2);
        drop(baseline2);
        drop(merged);
        drop(baseline);
        assert_eq!(budget.used(), 0, "every reservation must be released");
        Ok(())
    }

    /// `T2_SPEC` §2.3: the dynamic high-occupancy Bloom gate — threshold
    /// comparisons are strict (`0.150000` stays on the legacy floor), and
    /// `passes_min` accepts exactly the counters at or above its floor while
    /// `passes()` delegates to `min_count = 2`.
    #[test]
    fn test_bloom_passes_min_threshold_and_high_occ_gate() -> Result<()> {
        assert_eq!(choose_min_bloom_count(0.149_999), 2);
        assert_eq!(choose_min_bloom_count(HIGH_BLOOM_OCC_THRESHOLD), 2);
        assert_eq!(choose_min_bloom_count(0.150_001), 3);
        assert_eq!(
            choose_min_bloom_count(0.127_149),
            2,
            "9-strain S3 historical maximum must stay on the legacy floor"
        );
        assert_eq!(
            choose_min_bloom_count(0.244_574),
            3,
            "SRR1515967-like occupancy must tighten the gate"
        );

        let bloom = AtomicCountingBloom2Bit::try_with_bytes(4096)?;
        let key = PackedKey {
            w: [0x0123_4567_89AB_CDEF, 0x1111_1111_1111_1111, 2, 3, 4],
        };
        // Zero observations: both floors reject.
        assert!(!bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 2));
        assert!(!bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 3));
        // Two increments: every addressed counter sits at 2 -> the legacy
        // floor passes, the tightened floor rejects.
        bloom.increment_parallel(&key, 31, KEY_KIND_VERTEX);
        bloom.increment_parallel(&key, 31, KEY_KIND_VERTEX);
        assert!(bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 2));
        assert!(
            bloom.passes(&key, 31, KEY_KIND_VERTEX),
            "passes() must delegate to min_count = 2"
        );
        assert!(!bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 3));
        // Third increment: every addressed counter saturates at 3 -> both
        // floors pass.
        bloom.increment_parallel(&key, 31, KEY_KIND_VERTEX);
        assert!(bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 2));
        assert!(bloom.passes_min(&key, 31, KEY_KIND_VERTEX, 3));
        Ok(())
    }

    /// Vote kinds used to replay a per-shard observation stream exactly the
    /// way `stream_pair_key_batches_exact` + the `build_exact_from_shards`
    /// unified settlement process one shard: `Fwd` / `Rev` observations go
    /// through `increment_strand`, `Ambig` observations are deferred into
    /// the ambiguous count and settled inside the canonical merge.
    #[derive(Clone, Copy)]
    enum VotePlan {
        Fwd,
        Rev,
        Ambig,
    }

    fn run_ambig_plan(
        votes: &[VotePlan],
        salt: u64,
        key: &PackedKey,
        budget: &Arc<ExactTableBudget>,
    ) -> Result<ExactCountTable> {
        let mut shard =
            ExactCountTable::try_new_bounded_with_budget(1024, 2048, salt, true, budget)?;
        let mut ambig: FxHashMap<PackedKey, u32> = FxHashMap::default();
        for v in votes {
            match *v {
                VotePlan::Fwd => shard.increment_strand(key, false)?,
                VotePlan::Rev => shard.increment_strand(key, true)?,
                VotePlan::Ambig => {
                    // `[RT-ON-1]`: ambiguous observations never feed a biased
                    // forward/reverse vote into the shard table; they are
                    // deferred to the unified merge settlement.
                    let cnt = ambig.entry(*key).or_insert(0u32);
                    *cnt = cnt.saturating_add(1);
                }
            }
        }
        build_exact_from_shards(vec![shard], 1024, salt, Some(&ambig), budget)
    }

    /// `[RT-ON-1]` (`T2_SPEC` §1.2): ambiguous vote settlement must satisfy
    /// `count_at == min(sat16(F) + sat16(R) + A, 131_070)` for ambiguous
    /// votes arriving first / middle / last / at multiple points, for
    /// forward-saturated, reverse-saturated, dual-saturated and
    /// ambiguous-only keys, and must be 100% RC-symmetric under a global
    /// strand swap.
    #[test]
    fn test_rt_on_1_ambig_saturation_order_independent_rc_symmetric() -> Result<()> {
        const SAT: u32 = u16::MAX as u32;
        const TOTAL_SAT: u32 = 131_070;
        let salt = 0x4242_4242_4242_4242u64;
        let budget = test_budget();
        let key = PackedKey {
            w: [0xDEAD_BEEF_CAFE_F00D, 0x0123_4567_89AB_CDEF, 5, 6, 7],
        };

        // Ambiguous votes first / middle / last / sprinkled at multiple
        // points between forward and reverse observations.
        let plans = |f: u32, r: u32, a: u32| -> Vec<Vec<VotePlan>> {
            let mut first = Vec::new();
            for _ in 0..a {
                first.push(VotePlan::Ambig);
            }
            for _ in 0..f {
                first.push(VotePlan::Fwd);
            }
            for _ in 0..r {
                first.push(VotePlan::Rev);
            }
            let mut middle = Vec::new();
            let f_lo = f / 2;
            for _ in 0..f_lo {
                middle.push(VotePlan::Fwd);
            }
            for _ in 0..a {
                middle.push(VotePlan::Ambig);
            }
            for _ in 0..(f - f_lo) {
                middle.push(VotePlan::Fwd);
            }
            for _ in 0..r {
                middle.push(VotePlan::Rev);
            }
            let mut last = Vec::new();
            for _ in 0..f {
                last.push(VotePlan::Fwd);
            }
            for _ in 0..r {
                last.push(VotePlan::Rev);
            }
            for _ in 0..a {
                last.push(VotePlan::Ambig);
            }
            let mut sprinkled = Vec::with_capacity((f + r + a) as usize);
            let (mut fi, mut ri, mut ai) = (0u32, 0u32, 0u32);
            while fi < f || ri < r || ai < a {
                if fi < f {
                    sprinkled.push(VotePlan::Fwd);
                    fi += 1;
                }
                if ai < a {
                    sprinkled.push(VotePlan::Ambig);
                    ai += 1;
                }
                if ri < r {
                    sprinkled.push(VotePlan::Rev);
                    ri += 1;
                }
            }
            vec![first, middle, last, sprinkled]
        };

        // Settled-half expectation: fill the forward half up to saturation,
        // then spill the remainder into the reverse half (verbatim
        // `T2_SPEC` §1.2 arithmetic, identical to `settle_raw_ambig`).
        let expected = |f: u32, r: u32, a: u32| -> (u16, u16) {
            let fwd0 = f.min(SAT);
            let rev0 = r.min(SAT);
            let take_fwd = a.min(SAT - fwd0);
            let fwd = (fwd0 + take_fwd) as u16;
            let rem = a - take_fwd;
            let rev = (rev0 + rem.min(SAT - rev0)) as u16;
            (fwd, rev)
        };

        let cases: Vec<(u32, u32, u32)> = vec![
            (700, 300, 0),           // no ambiguity: raw word unchanged
            (700, 300, 5),           // ambiguous votes fit in the forward half
            (65_535, 0, 5),          // forward-saturated: spill to reverse
            (65_535, 65_535, 10),    // dual-saturated: count pinned at 131_070
            (100, 200, 65_400),      // large ambiguous block, no spill needed
            (60_000, 5_000, 10_000), // forward fills to 65_535, spill follows
            (0, 0, 5),               // ambiguous-only key (merge-insert path)
            (0, 0, 70_000),          // ambiguous-only key beyond u16::MAX
        ];

        for &(f, r, a) in cases.iter() {
            let (exp_fwd, exp_rev) = expected(f, r, a);
            let exp_total = (f.min(SAT) + r.min(SAT) + a).min(TOTAL_SAT);
            for (pi, plan) in plans(f, r, a).into_iter().enumerate() {
                let tt = run_ambig_plan(&plan, salt, &key, &budget)?;
                let slot = tt
                    .find(&key)
                    .unwrap_or_else(|| panic!("case ({f},{r},{a}) plan {pi}: key must be present"));
                assert_eq!(
                    tt.strand_counts_at(slot),
                    (exp_fwd, exp_rev),
                    "case ({f},{r},{a}) plan {pi}: settled strand halves must be order-independent"
                );
                assert_eq!(
                    tt.count_at(slot),
                    exp_total,
                    "case ({f},{r},{a}) plan {pi}: count_at must equal \
                     min(sat16(F) + sat16(R) + A, 131_070)"
                );
            }
        }

        // RC symmetry: swapping the strand of every observation must leave
        // `count_at` unchanged in every case.
        for &(f, r, a) in cases.iter() {
            let plan_fwd = plans(f, r, a).remove(0);
            let plan_rc = plans(r, f, a).remove(0);
            let tt_fwd = run_ambig_plan(&plan_fwd, salt, &key, &budget)?;
            let tt_rc = run_ambig_plan(&plan_rc, salt, &key, &budget)?;
            let slot_fwd = tt_fwd.find(&key).expect("forward key present");
            let slot_rc = tt_rc.find(&key).expect("rc-swapped key present");
            assert_eq!(
                tt_fwd.count_at(slot_fwd),
                tt_rc.count_at(slot_rc),
                "case ({f},{r},{a}): count_at must be RC-symmetric"
            );
            let (exp_fwd_rc, exp_rev_rc) = expected(r, f, a);
            assert_eq!(
                tt_rc.strand_counts_at(slot_rc),
                (exp_fwd_rc, exp_rev_rc),
                "case ({f},{r},{a}): rc-swapped halves must equal the swapped expectation"
            );
        }

        assert_eq!(
            budget.used(),
            0,
            "every merged table must release its reservation"
        );
        Ok(())
    }

    /// `T2_SPEC` §1.1 regression: bounded `grow_double()` behavior (870/871
    /// triggers 1024 -> 2048; 1740/1741 rejects at `max_cap` with
    /// `ResourceLimit`), duplicate-key stability, packed raw-word fidelity
    /// across rehash, non-overflow baseline layout stability, canonical
    /// `merged_cap` doubling and 4-shard vs 8-shard skewed merge
    /// bit-identicality.
    #[test]
    fn test_exact_table_bounded_grow_and_determinism() -> Result<()> {
        let salt = 0x0BAD_C0DE_D00D_F00Du64;
        let budget = test_budget();

        // ---- (a) 870 distinct keys fit at cap 1024 without growth and
        //         without any extra budget debit ----
        let mut tt =
            ExactCountTable::try_new_bounded_with_budget(1024, 2048, salt, false, &budget)?;
        for i in 0..870u64 {
            tt.increment(&distinct_key(i))?;
        }
        assert_eq!(tt.len, 870);
        assert_eq!(tt.capacity(), 1024);
        assert_eq!(tt.rehash_count, 0);
        assert_eq!(
            budget.used(),
            1024 * 44,
            "filling without hitting the ceiling must not change the reservation"
        );

        // ---- (b) the 871st distinct key triggers exactly one bounded
        //         1024 -> 2048 grow and the pending key is re-probed with
        //         the new mask ----
        let k871 = distinct_key(870);
        tt.increment(&k871)?;
        assert_eq!(tt.capacity(), 2048, "870/871 must trigger one bounded grow");
        assert_eq!(tt.rehash_count, 1);
        assert_eq!(tt.len, 871);
        let slot871 = tt
            .find(&k871)
            .expect("pending key must be findable after the grow (new-mask re-probe)");
        assert_eq!(tt.count_at(slot871), 1);
        assert_eq!(
            budget.used(),
            2048 * 44,
            "net outstanding reservation after one grow must be new_cap * 44 \
             (reserve new_cap * 44, old guard dropped exactly once)"
        );

        // ---- (c) duplicate keys after growth: exact u32 count bump, no
        //         growth, no duplicate entries ----
        let k0 = distinct_key(0);
        tt.increment(&k0)?;
        let slot0 = tt.find(&k0).expect("key 0 must survive the rehash");
        assert_eq!(tt.count_at(slot0), 2);
        assert_eq!(tt.len, 871);
        assert_eq!(tt.rehash_count, 1, "duplicate increments must not grow");

        // ---- (d) every pre-grow key keeps its exact count after the
        //         rehash (raw-word verbatim rehash invariant) ----
        for i in 0..871u64 {
            let key = distinct_key(i);
            let slot = tt
                .find(&key)
                .unwrap_or_else(|| panic!("key {i} lost across the bounded rehash"));
            let expected = if i == 0 { 2 } else { 1 };
            assert_eq!(tt.count_at(slot), expected);
        }

        // ---- (e) 1740 fits (after growth); the 1741st key is rejected at
        //         max_cap with ResourceLimit and nothing changes ----
        let mut tt2 =
            ExactCountTable::try_new_bounded_with_budget(1024, 2048, salt, false, &budget)?;
        for i in 0..1740u64 {
            tt2.increment(&distinct_key(i))?;
        }
        assert_eq!(tt2.capacity(), 2048);
        assert_eq!(tt2.rehash_count, 1);
        assert_eq!(tt2.len, 1740);
        let err = tt2
            .increment(&distinct_key(1740))
            .err()
            .expect("1741st key must be rejected at max_cap 2048");
        let msg = format!("{err:#}");
        assert!(msg.contains("ResourceLimit"), "unexpected error: {msg}");
        assert_eq!(tt2.len, 1740, "rejected insert must not count");
        assert_eq!(tt2.capacity(), 2048, "rejected insert must not grow");
        assert_eq!(tt2.rehash_count, 1);

        // ---- (f) packed raw u32 word fidelity across growth ----
        let salt_p = 0x5151_5151_5151_5151u64;
        let mut tp =
            ExactCountTable::try_new_bounded_with_budget(1024, 2048, salt_p, true, &budget)?;
        let key_p = PackedKey {
            w: [0xA5A5_5A5A_C3C3_3C3C, 7, 8, 9, 10],
        };
        for _ in 0..700 {
            tp.increment_strand(&key_p, false)?;
        }
        for _ in 0..300 {
            tp.increment_strand(&key_p, true)?;
        }
        let slot_p = tp.find(&key_p).expect("packed key present");
        assert_eq!(tp.strand_counts_at(slot_p), (700, 300));
        // Force the bounded grow with distinct filler keys.
        for i in 0..870u64 {
            tp.increment(&distinct_key(10_000 + i))?;
        }
        assert_eq!(tp.capacity(), 2048);
        assert_eq!(tp.rehash_count, 1);
        let slot_p2 = tp.find(&key_p).expect("packed key survives the rehash");
        assert_eq!(
            tp.strand_counts_at(slot_p2),
            (700, 300),
            "packed (fwd << 16) | rev word must be rehashed verbatim"
        );
        assert_eq!(tp.count_at(slot_p2), 1000);

        // ---- (g) non-overflow baseline layout unchanged: a bounded table
        //         that never hits the ceiling is bit-identical to the strict
        //         fixed-capacity table ----
        let mut fixed =
            ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, false, &budget)?;
        let mut bounded =
            ExactCountTable::try_new_bounded_with_budget(1024, 2048, salt, false, &budget)?;
        for i in 0..800u64 {
            let key = distinct_key(20_000 + i);
            fixed.increment(&key)?;
            bounded.increment(&key)?;
        }
        assert_eq!(fixed.keys, bounded.keys, "identical slot layout");
        assert_eq!(fixed.counts, bounded.counts, "identical counts layout");
        assert_eq!(fixed.len, bounded.len);

        // ---- (h) 4-shard vs 8-shard skewed merge bit-identicality: the
        //         same 500-key set in two deliberately different skewed
        //         per-shard distributions merges bit-identically ----
        let key_set: Vec<PackedKey> = (0..500u64).map(distinct_key).collect();
        let mut shards4: Vec<ExactCountTable> = (0..4usize)
            .map(|_| ExactCountTable::try_new_bounded_with_budget(256, 512, salt, false, &budget))
            .collect::<Result<Vec<_>>>()?;
        let dist4 = [200usize, 150, 100, 50];
        {
            let mut idx = 0usize;
            for (s, &n) in dist4.iter().enumerate() {
                for _ in 0..n {
                    shards4[s].increment(&key_set[idx])?;
                    idx += 1;
                }
            }
            assert_eq!(idx, 500);
        }
        let mut shards8: Vec<ExactCountTable> = (0..8usize)
            .map(|_| ExactCountTable::try_new_bounded_with_budget(128, 256, salt, false, &budget))
            .collect::<Result<Vec<_>>>()?;
        let dist8 = [85usize, 80, 75, 70, 65, 60, 50, 15];
        {
            let mut idx = 0usize;
            for (s, &n) in dist8.iter().enumerate() {
                for _ in 0..n {
                    shards8[s].increment(&key_set[idx])?;
                    idx += 1;
                }
            }
            assert_eq!(idx, 500);
        }
        let merged4 = build_exact_from_shards(shards4, 1024, salt, None, &budget)?;
        let merged8 = build_exact_from_shards(shards8, 1024, salt, None, &budget)?;
        assert_eq!(
            merged4.capacity(),
            1024,
            "500 entries <= 85% of 1024: merged_cap must not double"
        );
        assert_eq!(
            merged4.keys, merged8.keys,
            "4-shard vs 8-shard skewed merge layouts must be bit-identical"
        );
        assert_eq!(merged4.counts, merged8.counts);

        // ---- (i) canonical merged_cap doubling: 900 entries > 85% of
        //         total_cap 1024 must double merged_cap to 2048 for both
        //         shardings with bit-identical layouts ----
        let key_set2: Vec<PackedKey> = (0..900u64).map(distinct_key).collect();
        let mut shards4b: Vec<ExactCountTable> = (0..4usize)
            .map(|_| ExactCountTable::try_new_bounded_with_budget(256, 512, salt, false, &budget))
            .collect::<Result<Vec<_>>>()?;
        let dist4b = [300usize, 250, 200, 150];
        {
            let mut idx = 0usize;
            for (s, &n) in dist4b.iter().enumerate() {
                for _ in 0..n {
                    shards4b[s].increment(&key_set2[idx])?;
                    idx += 1;
                }
            }
            assert_eq!(idx, 900);
        }
        let mut shards8b: Vec<ExactCountTable> = (0..8usize)
            .map(|_| ExactCountTable::try_new_bounded_with_budget(128, 256, salt, false, &budget))
            .collect::<Result<Vec<_>>>()?;
        let dist8b = [120usize, 120, 120, 120, 115, 105, 100, 100];
        {
            let mut idx = 0usize;
            for (s, &n) in dist8b.iter().enumerate() {
                for _ in 0..n {
                    shards8b[s].increment(&key_set2[idx])?;
                    idx += 1;
                }
            }
            assert_eq!(idx, 900);
        }
        let merged4b = build_exact_from_shards(shards4b, 1024, salt, None, &budget)?;
        let merged8b = build_exact_from_shards(shards8b, 1024, salt, None, &budget)?;
        assert_eq!(
            merged4b.capacity(),
            2048,
            "900 > 85% of 1024 must double the canonical merged_cap"
        );
        assert_eq!(merged4b.len, 900);
        assert_eq!(
            merged4b.keys, merged8b.keys,
            "doubled merged layouts must be bit-identical across shardings"
        );
        assert_eq!(merged4b.counts, merged8b.counts);

        // RAII hygiene across the whole test.
        drop(merged4b);
        drop(merged8b);
        drop(merged4);
        drop(merged8);
        drop(bounded);
        drop(fixed);
        drop(tp);
        drop(tt2);
        drop(tt);
        assert_eq!(budget.used(), 0, "every reservation must be released");
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Unit tests: typed transition-port decode (`MissingVertex` vs `Invariant`)
// ---------------------------------------------------------------------------

#[cfg(test)]
mod transition_port_tests {
    use super::*;

    /// Deterministic non-palindromic (k+1)-mer: bases `TCTCTC` packed into
    /// word 0 (12 bits, all higher limbs zero).
    fn transition_test_key() -> PackedKey {
        PackedKey {
            w: [0b11_01_11_01_11_01, 0, 0, 0, 0],
        }
    }

    /// Canonical (min(key, revcomp)) prefix and suffix k-mers, derived with
    /// the exact same bit arithmetic as [`decode_transition_ports_typed`].
    fn canonical_ports(k: usize) -> (PackedKey, PackedKey) {
        let tkey = transition_test_key();
        let prefix = tkey.shift_right2_copy();
        let suffix = tkey.masked_copy(k);
        let comp_b = 3 - tkey.low_base();
        let rc_p = revcomp_key(&prefix, k);
        let rc_s = {
            let mut r = rc_p.shift_right2_copy();
            r.set_base_at_bitpos(2 * (k - 1), comp_b);
            r.mask_to_bits(k);
            r
        };
        let canon_p = if rc_p < prefix { rc_p } else { prefix };
        let canon_s = if rc_s < suffix { rc_s } else { suffix };
        (canon_p, canon_s)
    }

    /// S1 closure regression: `decode_transition_ports_typed` must classify a
    /// missing endpoint vertex (the `SRR1515967` failure mode) as skippable
    /// `MissingVertex`, while slot-range breaches and depth < 2 vertices stay
    /// hard `Invariant` errors that propagate and are never swallowed.
    #[test]
    fn test_decode_transition_ports_typed_missing_vertex_vs_invariant() -> Result<()> {
        let k = 5usize;
        let salt = 0x5555_6666_7777_8888u64;
        let budget = test_budget();
        let tkey = transition_test_key();
        let (canon_p, canon_s) = canonical_ports(k);
        assert_ne!(
            canon_p, canon_s,
            "test key must yield distinct port vertices"
        );

        // (a) Missing prefix vertex: empty vtable, empty `slot_to_vid`.
        {
            let vtable =
                ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
            let err = match decode_transition_ports_typed(&tkey, k, &vtable, &[]) {
                Ok(_) => panic!("empty vtable must miss the prefix vertex"),
                Err(e) => e,
            };
            assert_eq!(
                err,
                TransitionPortError::MissingVertex(
                    "internal graph inconsistency: missing prefix vertex"
                )
            );
            assert_eq!(
                err.message(),
                "internal graph inconsistency: missing prefix vertex"
            );
        }

        // (b) Missing suffix vertex: prefix vertex present and mapped to a
        //     valid id, suffix key absent from the vtable.
        {
            let mut vtable =
                ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
            vtable.insert_known_raw(&canon_p, 2)?;
            let slot_to_vid = vec![0u32; vtable.capacity()];
            let err = match decode_transition_ports_typed(&tkey, k, &vtable, &slot_to_vid) {
                Ok(_) => panic!("vtable without the suffix vertex must miss it"),
                Err(e) => e,
            };
            assert_eq!(
                err,
                TransitionPortError::MissingVertex(
                    "internal graph inconsistency: missing suffix vertex"
                )
            );
            assert_eq!(
                err.message(),
                "internal graph inconsistency: missing suffix vertex"
            );
        }

        // (c) Slot out of range: both vertices present, `slot_to_vid`
        //     truncated -> hard `Invariant`, never a skippable classification.
        {
            let mut vtable =
                ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
            vtable.insert_known_raw(&canon_p, 2)?;
            vtable.insert_known_raw(&canon_s, 2)?;
            let err = match decode_transition_ports_typed(&tkey, k, &vtable, &[]) {
                Ok(_) => panic!("truncated slot_to_vid must breach the range invariant"),
                Err(e) => e,
            };
            assert_eq!(
                err,
                TransitionPortError::Invariant(
                    "internal graph inconsistency: prefix slot out of range"
                )
            );
            assert_eq!(
                err.message(),
                "internal graph inconsistency: prefix slot out of range"
            );
        }

        // (d) depth < 2: both vertices present, every slot mapped to
        //     `u32::MAX` -> hard `Invariant`, never a skippable classification.
        {
            let mut vtable =
                ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
            vtable.insert_known_raw(&canon_p, 2)?;
            vtable.insert_known_raw(&canon_s, 2)?;
            let slot_to_vid = vec![u32::MAX; vtable.capacity()];
            let err = match decode_transition_ports_typed(&tkey, k, &vtable, &slot_to_vid) {
                Ok(_) => panic!("u32::MAX vertex id must breach the depth invariant"),
                Err(e) => e,
            };
            assert_eq!(
                err,
                TransitionPortError::Invariant(
                    "internal graph inconsistency: prefix vertex has depth < 2"
                )
            );
            assert_eq!(
                err.message(),
                "internal graph inconsistency: prefix vertex has depth < 2"
            );
        }

        // (e) Symmetric suffix depth < 2: prefix mapped to a valid id, suffix
        //     slot left at `u32::MAX`.
        {
            let mut vtable =
                ExactCountTable::try_new_bounded_with_budget(1024, 1024, salt, true, &budget)?;
            vtable.insert_known_raw(&canon_p, 2)?;
            vtable.insert_known_raw(&canon_s, 2)?;
            let slot_p = vtable.find(&canon_p).expect("prefix vertex slot");
            let mut slot_to_vid = vec![u32::MAX; vtable.capacity()];
            slot_to_vid[slot_p] = 0;
            let err = match decode_transition_ports_typed(&tkey, k, &vtable, &slot_to_vid) {
                Ok(_) => panic!("suffix u32::MAX vertex id must breach the depth invariant"),
                Err(e) => e,
            };
            assert_eq!(
                err,
                TransitionPortError::Invariant(
                    "internal graph inconsistency: suffix vertex has depth < 2"
                )
            );
            assert_eq!(
                err.message(),
                "internal graph inconsistency: suffix vertex has depth < 2"
            );
        }

        // RAII hygiene: every test table was dropped at the end of its block,
        // so the shared test budget must be back to zero.
        assert_eq!(budget.used(), 0, "all reservations must be released");
        Ok(())
    }
}
