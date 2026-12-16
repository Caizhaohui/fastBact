//! Compacted De Bruijn Graph construction with solid k-mer filtering and unitig compaction.

use crate::common::bitseq::{
    reverse_complement_ascii, BitSeqArena, ReadBank, ASCII_TO_2BIT, TWO_BIT_TO_ASCII,
};
use crate::common::circular::canonicalize_circular_seq;
use crate::common::kmer::{KmerInt, NonAcgtWindowTracker};
use crate::common::sketch::CountMinSketch;
use crate::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge, UnitigNode};
use hashbrown::HashMap;
use rayon::prelude::*;
use rustc_hash::FxHasher;
use std::fs::File;
use std::hash::BuildHasherDefault;
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::sync::atomic::AtomicU64;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

type FxHashMap<K, V> = HashMap<K, V, BuildHasherDefault<FxHasher>>;

/// Directed representation of a k-mer: canonical k-mer + orientation flag.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct DirKmer<K: KmerInt> {
    pub kmer: K,
    pub is_rc: bool,
}

impl<K: KmerInt> DirKmer<K> {
    #[inline(always)]
    pub fn new(kmer: K, is_rc: bool) -> Self {
        Self { kmer, is_rc }
    }

    #[inline(always)]
    pub fn twin(self) -> Self {
        Self {
            kmer: self.kmer,
            is_rc: !self.is_rc,
        }
    }
}

/// Frozen solid k-mer record used by the unitig walk.
///
/// Coverage, 8-bit extension mask, visited bits, and explicit prior-contig
/// protection flag (`M1D-02` / `FB-AUD-009.1`).
#[derive(Clone, Copy, Default, Debug)]
pub struct SolidKmerNode {
    pub cov: u16,
    pub mask: u8,
    pub visited: u8,
    /// True when at least one transition on this k-mer was contributed by a
    /// prior-stage contig (replaces synthetic `+100` coverage inflation).
    pub is_prior: bool,
}

/// Prior-stage contig passed into a multi-k cDBG rebuild (`M1D-02` / `FB-AUD-009.1`).
///
/// Transitions in `seq` are protected via an explicit prior-contig flag bit
/// (`KmerAcc::prior_mask` -> `SolidKmerNode::is_prior` -> `UnitigNode::is_prior_contig`)
/// rather than artificially inflating read-derived `kmer_cov` by `+100` or
/// `edge_counts` by `+1000`. Optional `prior_cov` is used strictly as a
/// fallback when zero reads cover a prior-contig k-mer (e.g., interior regions
/// skipped by `filter_active_reads`) and is NEVER added to read-derived coverage.
#[derive(Clone, Copy, Debug)]
pub struct PriorContig<'a> {
    pub seq: &'a [u8],
    pub prior_cov: Option<f32>,
}

/// Maximum exact k-mer multiplicity bin tracked in the adaptive threshold histogram.
pub const KMER_HIST_MAX: usize = 512;
/// Minimum adaptive solid transition threshold (`min_trans_cov(k)` floor).
pub const ADAPTIVE_MIN_TRANS_COV_FLOOR: u16 = 2;
/// Maximum adaptive solid transition threshold (caps high-depth error
/// filtering at 4x so real 5x–11x Illumina AT/GC dropouts and low-copy
/// plasmids are never pruned at 100x–150x sequencing depth). Verified by the
/// M1R review: kept at 4 (lowering to 3 would panic `clamp` for `mode >= 120`
/// where `depth_floor = mode/30` already exceeds 3, and would weaken the
/// committed 100x–150x error-filtering calibration).
pub const ADAPTIVE_MIN_TRANS_COV_CEIL: u16 = 4;
/// Upper bound on the initial sequencing-error descent walk (`err_end`) so
/// low-depth chromosomal peaks (3x–9x, e.g. at k=127) are never stepped past
/// onto a higher-copy plasmid peak.
const ADAPTIVE_ERR_END_MAX: usize = 6;

/// Diagnostic summary of adaptive `min_trans_cov(k)` derived from the read
/// k-mer coverage histogram (`M1D-02` / `FB-AUD-009.1`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AdaptiveThresholdEstimate {
    /// Derived adaptive `min_trans_cov(k)`, bounded in `[2, 4]`.
    pub min_trans_cov: u16,
    /// Primary genomic k-mer coverage mode estimated from the read histogram (0 if none).
    pub genomic_mode: u16,
    /// First error-to-genome valley below the genomic mode (0 if none).
    pub histogram_valley: u16,
    /// Distinct sampled canonical k-mers contributing to the histogram.
    pub sampled_kmers: u64,
    /// Power-of-two k-mer hash sampling stride (`1` = 100%, up to `1024`).
    pub sample_stride: u64,
}

/// Chunked exact-key table for one solid k-mer shard.
///
/// `kmers` is sorted by `Ord` and `nodes[i]` is the payload of `kmers[i]`.
/// A 16-bit prefix directory narrows each lookup to one leading-base bucket
/// before the binary search, so the walk does not scan the whole shard.
pub struct SortedSolidKmerShard<K: KmerInt> {
    kmers: Vec<K>,
    nodes: Vec<SolidKmerNode>,
    /// `prefix_index[p]` is the first key whose 16-bit prefix is `>= p`.
    /// `prefix_index[65536] == kmers.len()`.
    prefix_index: Vec<u32>,
    k: usize,
}

/// Unitig candidate collected before canonical node-ID assignment.
struct RawUnitig {
    ordinal: usize,
    seq: Vec<u8>,
    cov: f32,
    is_circular: bool,
    is_prior_contig: bool,
    closure_support: u32,
}

#[inline(always)]
fn kmer_prefix16<K: KmerInt>(kmer: &K, k: usize) -> u16 {
    kmer.prefix16(k)
}

fn build_prefix_index<K: KmerInt>(kmers: &[K], k: usize) -> Vec<u32> {
    let mut prefix_index = vec![0u32; 65537];
    let n = kmers.len();
    debug_assert!(n <= u32::MAX as usize);
    let mut next = 0usize;
    for p in 0..65536usize {
        while next < n && (kmer_prefix16(&kmers[next], k) as usize) < p {
            next += 1;
        }
        prefix_index[p] = next as u32;
    }
    prefix_index[65536] = n as u32;
    prefix_index
}

/// Lexicographically least rotation start. Linear in `seq.len()`.
fn canonicalize_linear_seq(seq: Vec<u8>) -> Vec<u8> {
    let rc = reverse_complement_ascii(&seq);
    if rc < seq {
        rc
    } else {
        seq
    }
}

// `least_rotation_index`, `min_cyclic_rotation`, and
// `canonicalize_circular_seq` were lifted to `crate::common::circular`
// (M1B-03 / M1B-04, FB-AUD-001.1 / FB-AUD-001.2) so contig curation and the
// multi-k rescue gate share one verified circular-equivalence utility.

impl<K: KmerInt> SortedSolidKmerShard<K> {
    /// Builds a shard from keys already sorted by `Ord`, with aligned payloads.
    pub fn from_sorted(kmers: Vec<K>, nodes: Vec<SolidKmerNode>, k: usize) -> Self {
        assert_eq!(
            kmers.len(),
            nodes.len(),
            "solid k-mer keys and payloads must stay aligned"
        );
        debug_assert!(kmers.windows(2).all(|w| w[0] <= w[1]));
        debug_assert!(kmers
            .windows(2)
            .all(|w| kmer_prefix16(&w[0], k) <= kmer_prefix16(&w[1], k)));
        let prefix_index = build_prefix_index(&kmers, k);
        Self {
            kmers,
            nodes,
            prefix_index,
            k,
        }
    }

    #[inline(always)]
    pub fn len(&self) -> usize {
        self.kmers.len()
    }

    #[inline(always)]
    pub fn is_empty(&self) -> bool {
        self.kmers.is_empty()
    }

    #[inline(always)]
    pub fn k(&self) -> usize {
        self.k
    }

    #[inline(always)]
    pub fn kmers(&self) -> &[K] {
        &self.kmers
    }

    #[inline(always)]
    pub fn nodes(&self) -> &[SolidKmerNode] {
        &self.nodes
    }

    #[inline(always)]
    pub fn prefix_index(&self) -> &[u32] {
        &self.prefix_index
    }

    #[inline(always)]
    fn lookup_index(&self, kmer: &K) -> Option<usize> {
        let p = kmer_prefix16(kmer, self.k) as usize;
        let start = self.prefix_index[p] as usize;
        let end = self.prefix_index[p + 1] as usize;
        debug_assert!(start <= end && end <= self.kmers.len());
        let rel = self.kmers[start..end].binary_search(kmer).ok()?;
        Some(start + rel)
    }

    #[inline(always)]
    pub fn get(&self, kmer: &K) -> Option<&SolidKmerNode> {
        // The index is owned, so the key borrow ends before the payload borrow.
        let idx = self.lookup_index(kmer)?;
        Some(&self.nodes[idx])
    }

    #[inline(always)]
    pub fn get_mut(&mut self, kmer: &K) -> Option<&mut SolidKmerNode> {
        let idx = self.lookup_index(kmer)?;
        Some(&mut self.nodes[idx])
    }
}

/// Prefix-owned streaming aggregator (F28-P0, ruling R3).
///
/// Counting buckets are the high 10 bits of `prefix16`. Worker `me` owns every
/// bucket `b` with `b % workers == me` and updates that bucket through a
/// thread-private map. Foreign events leave in blocks; a full inbox is applied
/// under the steal lock instead of waiting. Owned tables are moved into staging
/// at the end of ingestion. Saturating addition is commutative, and the
/// freeze walks buckets in prefix order, so shard bytes depend only on the
/// multiset of events.
const PREFIX_BITS: usize = 10;
const NUM_BUCKETS: usize = 1 << PREFIX_BITS;
/// Upper bound on one outbound block. The live length is `outbound_block_len`.
const BLOCK: usize = 1024;
const INBOX_CAP: usize = 2;
/// Drain owned inboxes after this many delivered foreign blocks.
const DRAIN_EVERY: usize = 8;
/// Soft per-bucket resident budget. Exceeding it logs a warning and keeps growing.
const BUCKET_RSS_LIMIT: usize = 64 << 20;
/// Total bytes allowed for in-flight outbound blocks across workers and buckets.
const OUTBOUND_BUDGET: usize = 32 << 20;
const NUM_SHARDS: usize = 64;
const READ_CHUNK: u32 = 4096;
/// Pre-size is a fraction of the genome-size hint. hashbrown doubles on demand,
/// so an under-sized start costs a few cheap rehashes while an over-sized start
/// stays resident for the whole ingest.
const PRESIZE_DIV: usize = 8;

/// Coverage stays `u16` and records ONLY read observations. Edge lanes are `u8`
/// because every live `min_trans_cov` is at most 255: a lane that meets that
/// threshold still meets it after saturating at 255, so the frozen mask is
/// unchanged.
///
/// Prior-stage contigs (`M1D-02` / `FB-AUD-009.1`) set `prior_mask` bits
/// directly without inflating `cov` by `+100` or `edge_counts` by `+1000`.
/// Optional `prior_cov` is a fallback used ONLY when `cov == 0` (interior of
/// long resolved prior unitigs whose reads were skipped by `filter_active_reads`).
#[derive(Clone, Copy, Default)]
struct KmerAcc {
    cov: u16,
    prior_cov: u16,
    edge_counts: [u8; 8],
    prior_mask: u8,
}

#[inline(always)]
fn shard_idx<K: KmerInt>(kmer: K) -> usize {
    crate::common::sketch::splitmix64(kmer.to_u64()) as usize & (NUM_SHARDS - 1)
}

#[inline(always)]
fn bucket_of<K: KmerInt>(kmer: K, k: usize) -> usize {
    (kmer.prefix16(k) as usize) >> (16 - PREFIX_BITS)
}

#[inline(always)]
fn bucket_capacity_hint(genome_size: u64) -> usize {
    // Canonical keys, not a 2x raw-base inflation. 0.875 leaves hashbrown's
    // growth headroom so the first insert wave does not immediately rehash.
    let slots = ((1.25 * genome_size as f64) / (NUM_BUCKETS as f64 * 0.875)).ceil() as usize;
    slots.clamp(64, 32_768)
}

#[inline(always)]
fn initial_bucket_capacity(hint: usize) -> usize {
    (hint / PRESIZE_DIV).max(16)
}

#[inline(always)]
fn outbound_block_len<K>(workers: usize) -> usize {
    let event = std::mem::size_of::<(K, u8)>().max(1);
    let denom = workers
        .max(1)
        .saturating_mul(NUM_BUCKETS)
        .saturating_mul(event)
        .max(1);
    (OUTBOUND_BUDGET / denom).clamp(128, BLOCK)
}

#[inline(always)]
fn apply_acc<K: KmerInt>(map: &mut FxHashMap<K, KmerAcc>, kmer: K, edge: u8, dc: u16, de: u16) {
    debug_assert!(edge < 8);
    let acc = map.entry(kmer).or_default();
    acc.cov = acc.cov.saturating_add(dc);
    acc.edge_counts[edge as usize] =
        acc.edge_counts[edge as usize].saturating_add(de.min(u8::MAX as u16) as u8);
}

#[inline(always)]
fn apply_prior<K: KmerInt>(
    map: &mut FxHashMap<K, KmerAcc>,
    kmer: K,
    edge: u8,
    prior_cov_hint: u16,
) {
    debug_assert!(edge < 8);
    let acc = map.entry(kmer).or_default();
    acc.prior_mask |= 1 << edge;
    if prior_cov_hint > acc.prior_cov {
        acc.prior_cov = prior_cov_hint;
    }
}

#[inline(always)]
fn endpoint_edges<K: KmerInt>(
    u_can: K,
    u_rc: bool,
    v_can: K,
    v_rc: bool,
    base: u8,
    pred: u8,
) -> [(K, u8); 2] {
    let edge_u = if !u_rc { base } else { base + 4 };
    let rc_p = 3 - pred;
    let edge_v = if !v_rc { rc_p + 4 } else { rc_p };
    [(u_can, edge_u), (v_can, edge_v)]
}

fn bucket_resident_bytes<K>(map: &FxHashMap<K, KmerAcc>) -> usize {
    let slot = std::mem::size_of::<K>()
        .saturating_add(std::mem::size_of::<KmerAcc>())
        .saturating_add(1);
    map.capacity().saturating_mul(slot)
}

struct PrefixOwners<K: KmerInt> {
    /// Steal fallback. Empty unless an inbox overflow applied a block here.
    maps: Vec<Mutex<FxHashMap<K, KmerAcc>>>,
    /// Owner-local table, moved in at the end of ingestion. No hash merge.
    staged: Vec<Mutex<Option<FxHashMap<K, KmerAcc>>>>,
    inbox: Vec<Mutex<Vec<Vec<(K, u8)>>>>,
    warned: Vec<AtomicBool>,
    steals: AtomicU64,
}

impl<K: KmerInt> PrefixOwners<K> {
    fn new() -> Self {
        Self {
            maps: (0..NUM_BUCKETS)
                .map(|_| Mutex::new(FxHashMap::default()))
                .collect(),
            staged: (0..NUM_BUCKETS).map(|_| Mutex::new(None)).collect(),
            inbox: (0..NUM_BUCKETS)
                .map(|_| Mutex::new(Vec::with_capacity(INBOX_CAP)))
                .collect(),
            warned: (0..NUM_BUCKETS).map(|_| AtomicBool::new(false)).collect(),
            steals: AtomicU64::new(0),
        }
    }

    fn warn_bytes(&self, bucket: usize, bytes: usize) {
        if bytes <= BUCKET_RSS_LIMIT {
            return;
        }
        if self.warned[bucket].swap(true, Ordering::Relaxed) {
            return;
        }
        tracing::warn!(
            "[PREFIX_BUCKET] bucket {} grew to approximately {} bytes (limit {}); continuing to grow",
            bucket,
            bytes,
            BUCKET_RSS_LIMIT
        );
    }

    fn note_bucket_growth(&self, bucket: usize, map: &FxHashMap<K, KmerAcc>) {
        self.warn_bytes(bucket, bucket_resident_bytes(map));
    }

    /// Returns true when the block was applied under the steal lock.
    fn deliver(&self, bucket: usize, block: Vec<(K, u8)>) -> bool {
        {
            let mut inbox = self.inbox[bucket].lock().unwrap();
            if inbox.len() < INBOX_CAP {
                inbox.push(block);
                return false;
            }
        }
        self.steals.fetch_add(1, Ordering::Relaxed);
        let bytes = {
            let mut map = self.maps[bucket].lock().unwrap();
            for (kmer, edge) in block {
                apply_acc(&mut map, kmer, edge, 1, 1);
            }
            bucket_resident_bytes(&map)
        };
        self.warn_bytes(bucket, bytes);
        true
    }
}

fn take_inbox<K>(inbox: &Mutex<Vec<Vec<(K, u8)>>>) -> Vec<Vec<(K, u8)>> {
    let mut guard = inbox.lock().unwrap();
    if guard.is_empty() {
        return Vec::new();
    }
    let mut blocks = Vec::with_capacity(INBOX_CAP);
    std::mem::swap(&mut *guard, &mut blocks);
    blocks
}

struct WorkerAccum<K: KmerInt> {
    me: usize,
    workers: usize,
    k: usize,
    block_len: usize,
    delivered_blocks: usize,
    local_maps: Vec<FxHashMap<K, KmerAcc>>,
    local_outbound: Vec<Vec<(K, u8)>>,
}

impl<K: KmerInt> WorkerAccum<K> {
    fn new(me: usize, workers: usize, k: usize, hint: usize) -> Self {
        debug_assert!(workers >= 1 && me < workers);
        let n_owned = if me >= NUM_BUCKETS {
            0
        } else {
            (NUM_BUCKETS - me + workers - 1) / workers
        };
        let local_maps = (0..n_owned)
            .map(|_| {
                FxHashMap::with_capacity_and_hasher(
                    initial_bucket_capacity(hint),
                    Default::default(),
                )
            })
            .collect();
        let local_outbound = (0..NUM_BUCKETS).map(|_| Vec::new()).collect();
        Self {
            me,
            workers,
            k,
            block_len: outbound_block_len::<K>(workers),
            delivered_blocks: 0,
            local_maps,
            local_outbound,
        }
    }

    #[inline(always)]
    fn observe(&mut self, owners: &PrefixOwners<K>, kmer: K, edge: u8) {
        let b = bucket_of(kmer, self.k);
        if b % self.workers == self.me {
            let idx = b / self.workers;
            apply_acc(&mut self.local_maps[idx], kmer, edge, 1, 1);
            if self.local_maps[idx].len() & 4095 == 0 {
                owners.note_bucket_growth(b, &self.local_maps[idx]);
            }
            return;
        }
        self.local_outbound[b].push((kmer, edge));
        if self.local_outbound[b].len() >= self.block_len {
            let mut block = Vec::with_capacity(self.block_len);
            std::mem::swap(&mut self.local_outbound[b], &mut block);
            let stole = owners.deliver(b, block);
            self.delivered_blocks = self.delivered_blocks.saturating_add(1);
            if stole || self.delivered_blocks % DRAIN_EVERY == 0 {
                self.drain_owned(owners);
            }
        }
    }

    #[inline(always)]
    fn observe_prior(&mut self, owners: &PrefixOwners<K>, kmer: K, edge: u8, prior_cov_hint: u16) {
        let b = bucket_of(kmer, self.k);
        if b % self.workers != self.me {
            return;
        }
        let idx = b / self.workers;
        apply_prior(&mut self.local_maps[idx], kmer, edge, prior_cov_hint);
        if self.local_maps[idx].len() & 4095 == 0 {
            owners.note_bucket_growth(b, &self.local_maps[idx]);
        }
    }

    fn flush_outbound(&mut self, owners: &PrefixOwners<K>) {
        for b in 0..NUM_BUCKETS {
            if self.local_outbound[b].is_empty() {
                continue;
            }
            let mut block = Vec::new();
            std::mem::swap(&mut self.local_outbound[b], &mut block);
            let _stole = owners.deliver(b, block);
        }
    }

    fn drain_owned(&mut self, owners: &PrefixOwners<K>) {
        let mut bucket = self.me;
        for map in &mut self.local_maps {
            let blocks = take_inbox(&owners.inbox[bucket]);
            if !blocks.is_empty() {
                for block in blocks {
                    for (kmer, edge) in block {
                        apply_acc(map, kmer, edge, 1, 1);
                    }
                }
                owners.note_bucket_growth(bucket, map);
            }
            bucket += self.workers;
        }
    }

    /// Moves each non-empty owned table into its staging slot. Empty tables are
    /// dropped here so their eager capacity does not live through the freeze.
    fn merge_into(self, owners: &PrefixOwners<K>) {
        let me = self.me;
        let workers = self.workers;
        for (offset, local) in self.local_maps.into_iter().enumerate() {
            if local.is_empty() {
                continue;
            }
            let bucket = me + offset * workers;
            let mut slot = owners.staged[bucket].lock().unwrap();
            debug_assert!(slot.is_none(), "bucket {bucket} staged twice");
            *slot = Some(local);
        }
    }
}

/// Increments the flush barrier if a worker unwinds before arriving normally.
struct BarrierArrive<'a> {
    flag: &'a AtomicUsize,
    pending: bool,
}

impl Drop for BarrierArrive<'_> {
    fn drop(&mut self) {
        if self.pending {
            self.flag.fetch_add(1, Ordering::Release);
        }
    }
}

fn broadcast_aggregate<K, F>(k: usize, hint: usize, ingest: F) -> PrefixOwners<K>
where
    K: KmerInt,
    F: Fn(&PrefixOwners<K>, &mut WorkerAccum<K>) + Sync,
{
    broadcast_aggregate_with(k, hint, None, ingest)
}

fn broadcast_aggregate_with<K, F>(
    k: usize,
    hint: usize,
    block_len: Option<usize>,
    ingest: F,
) -> PrefixOwners<K>
where
    K: KmerInt,
    F: Fn(&PrefixOwners<K>, &mut WorkerAccum<K>) + Sync,
{
    let owners = PrefixOwners::new();
    let flushed = AtomicUsize::new(0);
    rayon::broadcast(|ctx| {
        let mut worker = WorkerAccum::new(ctx.index(), ctx.num_threads(), k, hint);
        if let Some(len) = block_len {
            worker.block_len = len.clamp(128, BLOCK);
        }
        let workers = worker.workers;
        let mut arrive = BarrierArrive {
            flag: &flushed,
            pending: true,
        };
        ingest(&owners, &mut worker);
        worker.flush_outbound(&owners);
        flushed.fetch_add(1, Ordering::Release);
        arrive.pending = false;
        while flushed.load(Ordering::Acquire) < workers {
            worker.drain_owned(&owners);
            std::thread::yield_now();
        }
        worker.drain_owned(&owners);
        worker.merge_into(&owners);
    });
    owners
}

fn fold_acc<K: KmerInt>(map: &mut FxHashMap<K, KmerAcc>, kmer: K, src: KmerAcc) {
    let dst = map.entry(kmer).or_default();
    dst.cov = dst.cov.saturating_add(src.cov);
    if src.prior_cov > dst.prior_cov {
        dst.prior_cov = src.prior_cov;
    }
    dst.prior_mask |= src.prior_mask;
    for lane in 0..8 {
        dst.edge_counts[lane] = dst.edge_counts[lane].saturating_add(src.edge_counts[lane]);
    }
}

/// Combines the staged owner table with the steal table, if one exists.
/// Saturating addition is commutative, so either table may be the destination.
fn coalesce_bucket<K: KmerInt>(
    staged: Option<FxHashMap<K, KmerAcc>>,
    global: FxHashMap<K, KmerAcc>,
) -> FxHashMap<K, KmerAcc> {
    let Some(mut local) = staged else {
        return global;
    };
    if global.is_empty() {
        return local;
    }
    if local.is_empty() {
        return global;
    }
    if local.len() >= global.len() {
        for (kmer, acc) in global {
            fold_acc(&mut local, kmer, acc);
        }
        local
    } else {
        let mut dst = global;
        for (kmer, acc) in local {
            fold_acc(&mut dst, kmer, acc);
        }
        dst
    }
}

fn solid_node_from_acc(acc: &KmerAcc, min_trans_cov: u16) -> Option<SolidKmerNode> {
    debug_assert!(min_trans_cov <= u8::MAX as u16);
    let mut mask = acc.prior_mask;
    for e in 0..8 {
        if acc.edge_counts[e] as u16 >= min_trans_cov {
            mask |= 1 << e;
        }
    }
    if mask == 0 {
        None
    } else {
        let is_prior = acc.prior_mask != 0;
        let cov = if acc.cov > 0 {
            (acc.cov / 2).max(1)
        } else if acc.prior_cov > 0 {
            acc.prior_cov
        } else {
            1
        };
        Some(SolidKmerNode {
            cov,
            mask,
            visited: 0,
            is_prior,
        })
    }
}

/// Filters one bucket and splits survivors into per-shard slices sorted by `Ord`.
/// The input table is consumed so its allocation dies with this call.
fn shard_slices_from_bucket<K: KmerInt>(
    map: FxHashMap<K, KmerAcc>,
    min_trans_cov: u16,
) -> [Vec<(K, SolidKmerNode)>; NUM_SHARDS] {
    let mut slices: [Vec<(K, SolidKmerNode)>; NUM_SHARDS] = std::array::from_fn(|_| Vec::new());
    for (kmer, acc) in map {
        if let Some(node) = solid_node_from_acc(&acc, min_trans_cov) {
            slices[shard_idx(kmer)].push((kmer, node));
        }
    }
    for slice in &mut slices {
        if slice.len() > 1 {
            slice.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        }
    }
    slices
}

fn freeze_owners<K: KmerInt>(
    owners: PrefixOwners<K>,
    k: usize,
    min_trans_cov: u16,
) -> Vec<SortedSolidKmerShard<K>> {
    let n_steals = owners.steals.load(Ordering::Relaxed);
    let PrefixOwners { maps, staged, .. } = owners;
    // `prefix16` is monotone in `Ord`, and bucket `b` is its high 10 bits, so
    // every key stored in bucket b1 is strictly smaller than every key stored
    // in bucket b2 when b1 < b2. Concatenating per-shard slices in bucket order
    // is therefore a global `Ord` order. No 64-way sort and no giant bags.
    let mut per_bucket: Vec<[Vec<(K, SolidKmerNode)>; NUM_SHARDS]> =
        Vec::with_capacity(NUM_BUCKETS);
    let mut n_keys = 0usize;
    let mut max_len = 0usize;
    let mut max_id = 0usize;
    for (bucket, (map_mutex, staged_mutex)) in maps.into_iter().zip(staged).enumerate() {
        let global = map_mutex.into_inner().unwrap();
        let staged_map = staged_mutex.into_inner().unwrap();
        let map = coalesce_bucket(staged_map, global);
        let len = map.len();
        n_keys += len;
        if len > max_len {
            max_len = len;
            max_id = bucket;
        }
        per_bucket.push(shard_slices_from_bucket(map, min_trans_cov));
    }
    tracing::debug!(
        steals = n_steals,
        "[PREFIX_AGG] k={} buckets={} keys={} max_bucket={} max_bucket_id={} mean_bucket={:.1}",
        k,
        NUM_BUCKETS,
        n_keys,
        max_len,
        max_id,
        n_keys as f64 / NUM_BUCKETS as f64
    );
    (0..NUM_SHARDS)
        .into_par_iter()
        .map(|shard| {
            let total: usize = per_bucket.iter().map(|slices| slices[shard].len()).sum();
            let mut kmers = Vec::new();
            let mut nodes = Vec::new();
            kmers.reserve_exact(total);
            nodes.reserve_exact(total);
            for slices in &per_bucket {
                for &(kmer, node) in &slices[shard] {
                    kmers.push(kmer);
                    nodes.push(node);
                }
            }
            debug_assert!(
                kmers.windows(2).all(|pair| pair[0] < pair[1]),
                "shard {shard} left prefix-bucket order"
            );
            SortedSolidKmerShard::from_sorted(kmers, nodes, k)
        })
        .collect()
}

fn ingest_owned_prior_contig<K: KmerInt>(
    worker: &mut WorkerAccum<K>,
    owners: &PrefixOwners<K>,
    contig: &PriorContig<'_>,
) {
    let seq = contig.seq;
    let k = worker.k;
    if seq.len() < k + 1 {
        return;
    }
    let prior_cov_hint: u16 = contig
        .prior_cov
        .filter(|c| c.is_finite() && *c > 0.0)
        .map(|c| c.round().clamp(1.0, u16::MAX as f32) as u16)
        .unwrap_or(0);
    // M1B-01 (FB-AUD-003.2): rolling windows crossing non-ACGT bases are
    // skipped so ambiguous bases never alias to `A` inside solid transitions.
    let mut tracker = NonAcgtWindowTracker::new();
    tracker.observe_slice(0, &seq[..k]);
    let mut u_fwd = K::from_ascii(&seq[0..k]);
    let mut u_rev = u_fwd.rev_comp(k);
    let (mut u_can, mut u_rc) = if u_rev < u_fwd {
        (u_rev, true)
    } else {
        (u_fwd, false)
    };
    for i in 0..=(seq.len() - k - 1) {
        let base = ASCII_TO_2BIT[seq[i + k] as usize];
        let (v_fwd, v_rev) = K::roll_next(u_fwd, u_rev, base, k);
        let (v_can, v_rc) = if v_rev < v_fwd {
            (v_rev, true)
        } else {
            (v_fwd, false)
        };
        tracker.observe_ascii(i + k, seq[i + k]);
        // u covers [i, i+k); v covers [i+1, i+k+1).
        if tracker.window_start_valid(i) && tracker.window_start_valid(i + 1) {
            let pred = ASCII_TO_2BIT[seq[i] as usize];
            for (kmer, edge) in endpoint_edges(u_can, u_rc, v_can, v_rc, base, pred) {
                // M1D-02 (FB-AUD-009.1): protect prior-contig backbone via
                // explicit `prior_mask` bits rather than inflating read `cov`
                // by `+100` or `edge_counts` by `+1000`.
                worker.observe_prior(owners, kmer, edge, prior_cov_hint);
            }
        }
        u_fwd = v_fwd;
        u_rev = v_rev;
        u_can = v_can;
        u_rc = v_rc;
    }
}

fn ingest_read_range<K: KmerInt>(
    worker: &mut WorkerAccum<K>,
    owners: &PrefixOwners<K>,
    arena: &BitSeqArena,
    start: u32,
    end: u32,
    cms: &CountMinSketch,
    t_solid: u8,
    gate: u8,
) {
    let k = worker.k;
    let mut buf = Vec::with_capacity(300);
    for id in start..end {
        if (arena.get_len(id) as usize) < k + 1 {
            continue;
        }
        arena.extract_ascii_into(id, &mut buf);
        let seq = &buf[..];
        // M1B-01 (FB-AUD-003.2): rolling windows crossing non-ACGT bases are
        // skipped so ambiguous bases never alias to `A` inside solid
        // transitions. Reads reaching this loop come from the 2-bit arena,
        // which cannot store `N`; the guard also covers prior-contig style
        // callers feeding raw ASCII through the same iterator.
        let mut tracker = NonAcgtWindowTracker::new();
        tracker.observe_slice(0, &seq[..k]);
        let mut u_fwd = K::from_ascii(&seq[0..k]);
        let mut u_rev = u_fwd.rev_comp(k);
        let (mut u_can, mut u_rc) = if u_rev < u_fwd {
            (u_rev, true)
        } else {
            (u_fwd, false)
        };
        let mut u_cnt = cms.estimate(u_can.to_u64());
        for i in 0..=(seq.len() - k - 1) {
            let base = ASCII_TO_2BIT[seq[i + k] as usize];
            let (v_fwd, v_rev) = K::roll_next(u_fwd, u_rev, base, k);
            let (v_can, v_rc) = if v_rev < v_fwd {
                (v_rev, true)
            } else {
                (v_fwd, false)
            };
            tracker.observe_ascii(i + k, seq[i + k]);
            let v_cnt = cms.estimate(v_can.to_u64());
            // u covers [i, i+k); v covers [i+1, i+k+1). Both must be ACGT-only.
            if tracker.window_start_valid(i)
                && tracker.window_start_valid(i + 1)
                && u_cnt >= t_solid
                && v_cnt >= t_solid
            {
                let pred = ASCII_TO_2BIT[seq[i] as usize];
                let edges = endpoint_edges(u_can, u_rc, v_can, v_rc, base, pred);
                // Pair admission stays on `t_solid`. An endpoint whose own CMS
                // estimate is below `gate` cannot form a surviving lane.
                if u_cnt >= gate {
                    worker.observe(owners, edges[0].0, edges[0].1);
                }
                if v_cnt >= gate {
                    worker.observe(owners, edges[1].0, edges[1].1);
                }
            }
            u_fwd = v_fwd;
            u_rev = v_rev;
            u_can = v_can;
            u_rc = v_rc;
            u_cnt = v_cnt;
        }
    }
}

/// glibc `mallinfo2` (glibc >= 2.33). Field order matches `<malloc.h>`.
#[cfg(all(target_os = "linux", target_env = "gnu"))]
#[repr(C)]
#[allow(dead_code)]
struct Mallinfo2 {
    arena: usize,
    ordblks: usize,
    smblks: usize,
    hblks: usize,
    hblkhd: usize,
    usmblks: usize,
    fsmblks: usize,
    uordblks: usize,
    fordblks: usize,
    keepcost: usize,
}

#[cfg(all(target_os = "linux", target_env = "gnu"))]
extern "C" {
    fn malloc_trim(pad: usize) -> i32;
    fn mallinfo2() -> Mallinfo2;
}

#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn sample_mallinfo2() -> Mallinfo2 {
    unsafe { mallinfo2() }
}

#[inline(always)]
fn trim_allocator() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    unsafe {
        let _ = malloc_trim(0);
    }
}

/// Read-only snapshot of resident-memory counters from `/proc/self/status`.
///
/// `vm_hwm_kb` is the kernel peak since process launch. It is monotonically
/// non-decreasing. Sampling never writes that counter.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct ProcRssSample {
    /// Instantaneous resident set (`VmRSS`), kilobytes.
    vm_rss_kb: u64,
    /// Process peak resident set since launch (`VmHWM`), kilobytes.
    vm_hwm_kb: u64,
    /// Instantaneous anonymous resident set (`RssAnon`), kilobytes.
    rss_anon_kb: u64,
}

impl ProcRssSample {
    fn vm_rss_mb(self) -> f64 {
        self.vm_rss_kb as f64 / 1024.0
    }

    fn vm_hwm_mb(self) -> f64 {
        self.vm_hwm_kb as f64 / 1024.0
    }

    fn rss_anon_mb(self) -> f64 {
        self.rss_anon_kb as f64 / 1024.0
    }
}

fn status_field_kb(line: &str, key: &str) -> Option<u64> {
    if !line.starts_with(key) {
        return None;
    }
    line.split_whitespace().nth(1)?.parse().ok()
}

/// Reads `VmRSS`, `VmHWM`, and `RssAnon` in one pass.
///
/// This function only reads `/proc/self/status`. It does not reset the
/// process high-water mark, and `malloc_trim` must not be treated as a
/// substitute for that peak: trimming can lower `VmRSS` while `VmHWM` stays.
fn sample_proc_rss() -> ProcRssSample {
    #[cfg(target_os = "linux")]
    {
        if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
            let mut sample = ProcRssSample::default();
            for line in status.lines() {
                if let Some(kb) = status_field_kb(line, "VmRSS:") {
                    sample.vm_rss_kb = kb;
                } else if let Some(kb) = status_field_kb(line, "VmHWM:") {
                    sample.vm_hwm_kb = kb;
                } else if let Some(kb) = status_field_kb(line, "RssAnon:") {
                    sample.rss_anon_kb = kb;
                }
            }
            return sample;
        }
    }
    ProcRssSample::default()
}

/// Logs instantaneous RSS and the untouched process peak.
///
/// `baseline` is an earlier read-only snapshot from the same process.
/// `stage_hwm_delta_mb` is how far the process peak has grown since then.
/// `stage_rss_delta_mb` is the change in instantaneous RSS and may be
/// negative after `malloc_trim`. `vmhwm_mb` remains the whole-process peak
/// in every checkpoint, including post-trim samples.
fn log_build_rss(k: usize, point: &str, baseline: ProcRssSample) -> ProcRssSample {
    let sample = sample_proc_rss();
    let stage_hwm_delta_mb = sample.vm_hwm_kb.saturating_sub(baseline.vm_hwm_kb) as f64 / 1024.0;
    let stage_rss_delta_mb = (sample.vm_rss_kb as i64 - baseline.vm_rss_kb as i64) as f64 / 1024.0;
    // `ProcRssSample` stays a read-only `/proc` snapshot. glibc heap counters
    // are appended only where `mallinfo2` exists, so other targets keep the
    // original line.
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        let heap = sample_mallinfo2();
        tracing::debug!(
            "[BUILD_RSS] k={} point={} vmhwm_mb={:.1} vmrss_mb={:.1} rssanon_mb={:.1} stage_hwm_delta_mb={:.1} stage_rss_delta_mb={:.1} vmhwm_is_process_peak=1 vmrss_is_instantaneous=1 uordblks={} fordblks={} hblkhd={}",
            k,
            point,
            sample.vm_hwm_mb(),
            sample.vm_rss_mb(),
            sample.rss_anon_mb(),
            stage_hwm_delta_mb,
            stage_rss_delta_mb,
            heap.uordblks,
            heap.fordblks,
            heap.hblkhd
        );
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    {
        tracing::debug!(
            "[BUILD_RSS] k={} point={} vmhwm_mb={:.1} vmrss_mb={:.1} rssanon_mb={:.1} stage_hwm_delta_mb={:.1} stage_rss_delta_mb={:.1} vmhwm_is_process_peak=1 vmrss_is_instantaneous=1",
            k,
            point,
            sample.vm_hwm_mb(),
            sample.vm_rss_mb(),
            sample.rss_anon_mb(),
            stage_hwm_delta_mb,
            stage_rss_delta_mb
        );
    }
    sample
}

const HIST_SAMPLE_SHARDS: usize = 16;
const HIST_FLUSH_BUF_LEN: usize = 4096;

#[inline(always)]
fn sample_stride_for_bank(bank: &ReadBank) -> u64 {
    ((bank.total_bases() as u64) / 250_000)
        .max(1)
        .next_power_of_two()
        .clamp(1, 1024)
}

struct SampledKmerCounters<K: KmerInt> {
    stride: u64,
    mask: u64,
    shards: [Mutex<FxHashMap<K, u16>>; HIST_SAMPLE_SHARDS],
}

impl<K: KmerInt> SampledKmerCounters<K> {
    fn new(stride: u64) -> Self {
        debug_assert!(stride.is_power_of_two());
        Self {
            stride,
            mask: stride - 1,
            shards: std::array::from_fn(|_| Mutex::new(FxHashMap::default())),
        }
    }

    fn flush_keys(&self, keys: &mut Vec<K>) {
        if keys.is_empty() {
            return;
        }
        let mut by_shard: [Vec<K>; HIST_SAMPLE_SHARDS] = std::array::from_fn(|_| Vec::new());
        for key in keys.drain(..) {
            // Use bits 16..19 for shard selection so shard distribution is
            // independent of the low-bit sampling mask (`mask <= 1023`).
            let h = crate::common::sketch::splitmix64(key.to_u64());
            let s = ((h >> 16) as usize) & (HIST_SAMPLE_SHARDS - 1);
            by_shard[s].push(key);
        }
        for (s, bucket) in by_shard.into_iter().enumerate() {
            if bucket.is_empty() {
                continue;
            }
            let mut map = self.shards[s].lock().unwrap();
            for key in bucket {
                let entry = map.entry(key).or_insert(0);
                *entry = entry.saturating_add(1);
            }
        }
    }

    fn into_histogram(self) -> ([u64; KMER_HIST_MAX + 1], u64) {
        let mut hist = [0u64; KMER_HIST_MAX + 1];
        let mut overflow = 0u64;
        for shard in self.shards {
            let map = shard.into_inner().unwrap();
            for (_kmer, cnt) in map {
                let c = cnt as usize;
                if c == 0 {
                    continue;
                }
                if c <= KMER_HIST_MAX {
                    hist[c] += 1;
                } else {
                    overflow += 1;
                }
            }
        }
        (hist, overflow)
    }
}

struct SampleFlushGuard<'a, K: KmerInt> {
    counters: Option<&'a SampledKmerCounters<K>>,
    buf: Vec<K>,
}

impl<'a, K: KmerInt> SampleFlushGuard<'a, K> {
    fn new(counters: Option<&'a SampledKmerCounters<K>>) -> Self {
        let cap = if counters.is_some() {
            HIST_FLUSH_BUF_LEN
        } else {
            0
        };
        Self {
            counters,
            buf: Vec::with_capacity(cap),
        }
    }

    #[inline(always)]
    fn observe(&mut self, kmer: K) {
        let Some(counters) = self.counters else {
            return;
        };
        if (crate::common::sketch::splitmix64(kmer.to_u64()) & counters.mask) == 0 {
            self.buf.push(kmer);
            if self.buf.len() >= HIST_FLUSH_BUF_LEN {
                counters.flush_keys(&mut self.buf);
            }
        }
    }
}

impl<K: KmerInt> Drop for SampleFlushGuard<'_, K> {
    fn drop(&mut self) {
        if let Some(counters) = self.counters {
            counters.flush_keys(&mut self.buf);
        }
    }
}

/// Derives adaptive `min_trans_cov(k)` from an exact (or hash-subsampled) read
/// k-mer coverage histogram (`hist[c]` = distinct canonical k-mers observed `c`
/// times, `overflow` = distinct k-mers observed `> KMER_HIST_MAX` times).
///
/// Bounded to `[ADAPTIVE_MIN_TRANS_COV_FLOOR (2), ADAPTIVE_MIN_TRANS_COV_CEIL (4)]`:
/// - At low to moderate sequencing depth (~30x–50x, k-mer mode ~18–47), the
///   depth band keeps `min_trans_cov = 2` so coverage valleys do not fragment
///   the graph.
/// - At higher depth (60x–150x+), the cutoff tracks the first error-to-genome
///   histogram valley clamped to `[(mode/30).clamp(2, 4), (mode/8).clamp(2, 4)]`,
///   giving `3–4` at 60x–80x (k-mer mode ~48–79) and `4` at 100x–150x (filtering
///   recurrent sequencing errors without pruning genuine 5x–11x Illumina AT/GC
///   coverage dropouts or low-copy plasmids).
pub fn derive_adaptive_min_trans_cov_from_hist(
    hist: &[u64; KMER_HIST_MAX + 1],
    overflow: u64,
    sample_stride: u64,
) -> AdaptiveThresholdEstimate {
    let sampled_kmers: u64 = hist[1..].iter().sum::<u64>().saturating_add(overflow);
    if sampled_kmers == 0 {
        return AdaptiveThresholdEstimate {
            min_trans_cov: ADAPTIVE_MIN_TRANS_COV_FLOOR,
            genomic_mode: 0,
            histogram_valley: 0,
            sampled_kmers: 0,
            sample_stride,
        };
    }

    // 1. Walk down the initial sequencing-error descent from c = 1 so the
    //    error spike cannot outvote the broader genomic peak, bounded to
    //    `c < ADAPTIVE_ERR_END_MAX` so a low-depth 3x–9x chromosomal peak
    //    (e.g. at k=127) is never walked past onto a high-copy plasmid peak.
    let mut err_end = 2usize;
    if hist[1] > hist[2] {
        let mut c = 1usize;
        while c < ADAPTIVE_ERR_END_MAX.min(KMER_HIST_MAX) {
            let cur = hist[c];
            let next1 = hist[c + 1];
            let next2 = if c + 2 <= KMER_HIST_MAX {
                hist[c + 2]
            } else {
                next1
            };
            if next1 < cur || (cur > 0 && next2 < cur && next1 <= cur.saturating_add(cur / 10)) {
                c += 1;
            } else {
                break;
            }
        }
        err_end = c.max(2);
    }

    // 2. Locate the primary genomic peak (mode) over `err_end..=KMER_HIST_MAX`
    //    using a proportional ±10% mass window (tie-broken by raw bin height)
    //    so wide high-depth Poisson peaks are never outvoted by narrow error
    //    bins and uniform synthetic fixtures return their exact depth.
    let mut prefix = [0u64; KMER_HIST_MAX + 2];
    for c in 1..=KMER_HIST_MAX {
        prefix[c + 1] = prefix[c].saturating_add(hist[c]);
    }

    let mut best_mode = 0usize;
    let mut best_mass = 0u64;
    let mut best_bin = 0u64;
    for c in err_end..=KMER_HIST_MAX {
        let w = (c / 10).max(1);
        let lo = c.saturating_sub(w).max(err_end);
        let hi = (c + w).min(KMER_HIST_MAX);
        let mass = prefix[hi + 1].saturating_sub(prefix[lo]);
        let bin = hist[c];
        if mass > best_mass || (mass == best_mass && bin > best_bin) {
            best_mass = mass;
            best_bin = bin;
            best_mode = c;
        }
    }

    if overflow > best_mass {
        best_mode = KMER_HIST_MAX;
        best_mass = overflow;
    }

    if best_mass == 0 || best_mode < 4 {
        return AdaptiveThresholdEstimate {
            min_trans_cov: ADAPTIVE_MIN_TRANS_COV_FLOOR,
            genomic_mode: best_mode as u16,
            histogram_valley: 0,
            sampled_kmers,
            sample_stride,
        };
    }

    let mode = best_mode as u16;
    let depth_floor = (mode / 30).clamp(ADAPTIVE_MIN_TRANS_COV_FLOOR, 4);
    let depth_ceil = (mode / 8).clamp(ADAPTIVE_MIN_TRANS_COV_FLOOR, ADAPTIVE_MIN_TRANS_COV_CEIL);

    // 3. Find the first histogram valley below the genomic peak within a
    //    low-copy-plasmid-safe search band (`2..=search_hi`).
    let search_hi = (best_mode / 2).min((depth_ceil as usize) + 4).max(2);
    let valley: u16 = if hist[1] > hist[2] {
        let mut best_v = 2usize;
        let mut best_v_cnt = hist[2];
        for (c, &cnt) in hist.iter().enumerate().take(search_hi + 1).skip(3) {
            if cnt < best_v_cnt {
                best_v = c;
                best_v_cnt = cnt;
            } else if cnt > best_v_cnt.saturating_mul(2).saturating_add(4) {
                break;
            }
        }
        best_v as u16
    } else {
        ADAPTIVE_MIN_TRANS_COV_FLOOR
    };

    let min_trans_cov = valley.clamp(depth_floor, depth_ceil);
    AdaptiveThresholdEstimate {
        min_trans_cov,
        genomic_mode: mode,
        histogram_valley: valley,
        sampled_kmers,
        sample_stride,
    }
}

/// Estimates adaptive `min_trans_cov(k)` directly from the read k-mer coverage
/// histogram of `bank` (reads of length `>= k + 1` only, 100% deterministic
/// across thread counts and read permutations).
pub fn estimate_adaptive_min_trans_cov<K: KmerInt>(
    bank: &ReadBank,
    k: usize,
) -> AdaptiveThresholdEstimate {
    let stride = sample_stride_for_bank(bank);
    let counters = SampledKmerCounters::<K>::new(stride);
    let arenas = [&bank.merged_reads, &bank.pe_forward, &bank.pe_reverse];
    for arena in arenas {
        (0..arena.len() as u32).into_par_iter().for_each_init(
            || {
                (
                    Vec::with_capacity(300),
                    SampleFlushGuard::new(Some(&counters)),
                )
            },
            |(buf, guard), id| {
                if arena.get_len(id) as usize >= k + 1 {
                    arena.extract_ascii_into(id, buf);
                    let seq = &buf[..];
                    let mut tracker = NonAcgtWindowTracker::new();
                    tracker.observe_slice(0, &seq[..k]);
                    let mut fwd = K::from_ascii(&seq[0..k]);
                    let mut rev = fwd.rev_comp(k);
                    let can = if rev < fwd { rev } else { fwd };
                    if tracker.window_start_valid(0) {
                        guard.observe(can);
                    }
                    for i in k..seq.len() {
                        let base = ASCII_TO_2BIT[seq[i] as usize];
                        let (next_fwd, next_rev) = K::roll_next(fwd, rev, base, k);
                        fwd = next_fwd;
                        rev = next_rev;
                        let can = if rev < fwd { rev } else { fwd };
                        tracker.observe_ascii(i, seq[i]);
                        if tracker.window_start_valid(i - k + 1) {
                            guard.observe(can);
                        }
                    }
                }
            },
        );
    }
    let (hist, overflow) = counters.into_histogram();
    derive_adaptive_min_trans_cov_from_hist(&hist, overflow, stride)
}

#[cfg(test)]
fn accumulate_solid_shards<K: KmerInt>(
    bank: &ReadBank,
    contigs: &[Vec<u8>],
    k: usize,
    target_solid_cov: Option<u8>,
    genome_size: Option<u64>,
) -> Vec<SortedSolidKmerShard<K>> {
    let prior: Vec<PriorContig<'_>> = contigs
        .iter()
        .map(|c| PriorContig {
            seq: c.as_slice(),
            prior_cov: None,
        })
        .collect();
    accumulate_solid_shards_internal::<K>(bank, &prior, k, target_solid_cov, genome_size).0
}

fn accumulate_solid_shards_internal<K: KmerInt>(
    bank: &ReadBank,
    contigs: &[PriorContig<'_>],
    k: usize,
    target_solid_cov: Option<u8>,
    genome_size: Option<u64>,
) -> (Vec<SortedSolidKmerShard<K>>, u16) {
    trim_allocator();
    let rss_base = sample_proc_rss();
    log_build_rss(k, "build_start", rss_base);
    let bank_bytes = [&bank.merged_reads, &bank.pe_forward, &bank.pe_reverse]
        .into_iter()
        .map(|arena| arena.data.len() * 8 + arena.offsets.len() * 8 + arena.lengths.len() * 4)
        .sum::<usize>();
    tracing::debug!(
        "[BUILD_INPUT] k={} reads={} bases={} bank_bytes={} contigs={} contig_bytes={}",
        k,
        bank.total_reads(),
        bank.total_bases(),
        bank_bytes,
        contigs.len(),
        contigs.iter().map(|c| c.seq.len()).sum::<usize>()
    );
    let (est_g, source) = if let Some(g) = genome_size {
        (g.max(50_000), "EXPLICIT_PASSED")
    } else {
        let fallback_g = (bank.total_bases() as u64 / 60).max(50_000);
        tracing::warn!(
            "[CMS_FALLBACK] No reliable genome size provided for k={}. Using documented read bases / 60 fallback ({} bp). Prior contigs length sum is NOT assumed to equal genome size.",
            k, fallback_g
        );
        (fallback_g, "FALLBACK_READ_BASES_DIV_60")
    };
    let t_cms = Instant::now();
    let cms = CountMinSketch::for_genome_size(est_g);
    tracing::debug!(
        "[BUILD_CDBG] k={}: CMS sized for {} bp (source: {}, width={}, bytes={} MB)",
        k,
        est_g,
        source,
        cms.width,
        cms.allocated_bytes() / (1024 * 1024)
    );

    let arenas = [&bank.merged_reads, &bank.pe_forward, &bank.pe_reverse];
    let hist_counters = if target_solid_cov.is_none() {
        Some(SampledKmerCounters::<K>::new(sample_stride_for_bank(bank)))
    } else {
        None
    };

    // Pass 1a: Populate CountMinSketch with all canonical read k-mers in
    // parallel, piggybacking hash-subsampled exact k-mer counting (reads of
    // length >= k + 1 only) when deriving adaptive `min_trans_cov(k)`.
    for arena in arenas {
        (0..arena.len() as u32).into_par_iter().for_each_init(
            || {
                (
                    Vec::with_capacity(300),
                    SampleFlushGuard::new(hist_counters.as_ref()),
                )
            },
            |(buf, guard), id| {
                let rlen = arena.get_len(id) as usize;
                if rlen >= k {
                    let sample_read = rlen >= k + 1;
                    arena.extract_ascii_into(id, buf);
                    let seq = &buf[..];
                    // M1B-01 (FB-AUD-003.2): k-mer windows crossing non-ACGT
                    // bases never reach the CMS; ambiguous bases must not
                    // alias to `A` and manufacture solid k-mers.
                    let mut tracker = NonAcgtWindowTracker::new();
                    tracker.observe_slice(0, &seq[..k]);
                    let mut fwd = K::from_ascii(&seq[0..k]);
                    let mut rev = fwd.rev_comp(k);
                    let can = if rev < fwd { rev } else { fwd };
                    if tracker.window_start_valid(0) {
                        cms.add(can.to_u64());
                        if sample_read {
                            guard.observe(can);
                        }
                    }

                    for i in k..seq.len() {
                        let base = ASCII_TO_2BIT[seq[i] as usize];
                        let (next_fwd, next_rev) = K::roll_next(fwd, rev, base, k);
                        fwd = next_fwd;
                        rev = next_rev;
                        let can = if rev < fwd { rev } else { fwd };
                        tracker.observe_ascii(i, seq[i]);
                        if tracker.window_start_valid(i - k + 1) {
                            cms.add(can.to_u64());
                            if sample_read {
                                guard.observe(can);
                            }
                        }
                    }
                }
            },
        );
    }

    // Derive adaptive `min_trans_cov(k)` strictly from read k-mers when no
    // explicit caller/CLI override (`target_solid_cov = Some(t)`) is provided.
    let (t_solid, min_trans_cov) = if let Some(t) = target_solid_cov {
        // M1R Repair 1 (CS-BS01/CS-SE01): `target_solid_cov` is a
        // `min_trans_cov` override, so it must never drag pair admission up
        // with it. `t_solid` stays at the historical solid floor on this
        // branch as well (pre-M1D-02 `target_solid_cov.unwrap_or(2)`
        // semantics), so callers passing the adaptive `min_trans_cov` (e.g.
        // multi-k `Some(adaptive_min_cov)` at 4) cannot starve 2x-3x
        // transitions before edge/unitig pruning applies the override
        // (`gate` / `min_trans_cov`).
        (ADAPTIVE_MIN_TRANS_COV_FLOOR as u8, t as u16)
    } else {
        let counters = hist_counters.expect("hist_counters initialized when target_solid_cov=None");
        let stride = counters.stride;
        let (hist, overflow) = counters.into_histogram();
        let est = derive_adaptive_min_trans_cov_from_hist(&hist, overflow, stride);
        eprintln!(
            "[DIAG_ADAPTIVE] k={} min_trans_cov={} mode={} valley={} sampled={} stride=1/{} hist1..12={:?}",
            k, est.min_trans_cov, est.genomic_mode, est.histogram_valley, est.sampled_kmers, est.sample_stride, &hist[1..=12]
        );
        tracing::info!(
            "[ADAPTIVE_THRESHOLD] k={}: min_trans_cov={} (mode={}, valley={}, sampled_kmers={}, stride=1/{})",
            k,
            est.min_trans_cov,
            est.genomic_mode,
            est.histogram_valley,
            est.sampled_kmers,
            est.sample_stride
        );
        // M1R (CS-BS01/CS-SE01 regression recovery): pair admission keeps the
        // historical solid floor (`t_solid = ADAPTIVE_MIN_TRANS_COV_FLOOR`)
        // instead of tracking the adaptive `min_trans_cov`, restoring the
        // pre-M1D-02 `target_solid_cov.unwrap_or(2)` semantics so
        // low-coverage transitions are never starved before edge/unitig
        // pruning applies the adaptive threshold (`gate`/`min_trans_cov`).
        (ADAPTIVE_MIN_TRANS_COV_FLOOR as u8, est.min_trans_cov)
    };
    // CMS counters saturate at 15, so a higher gate cannot see a larger count.
    let gate = (min_trans_cov as u8).min(15);

    // Pass 1b: Mark prior-contig k-mers in CMS up to `gate` AFTER computing
    // the read-only adaptive histogram, so reads overlapping low-depth prior
    // contigs still pass `gate` and record their exact read coverage in Pass 2
    // without distorting the read histogram or inflating `cov` by `+100`.
    let cms_prior_reps = gate.max(t_solid).min(15);
    for contig in contigs {
        let c = contig.seq;
        if c.len() >= k {
            let mut tracker = NonAcgtWindowTracker::new();
            tracker.observe_slice(0, &c[..k]);
            let mut fwd = K::from_ascii(&c[0..k]);
            let mut rev = fwd.rev_comp(k);
            let can = if rev < fwd { rev } else { fwd };
            if tracker.window_start_valid(0) {
                for _ in 0..cms_prior_reps {
                    cms.add(can.to_u64());
                }
            }
            for i in k..c.len() {
                let base = ASCII_TO_2BIT[c[i] as usize];
                let (next_fwd, next_rev) = K::roll_next(fwd, rev, base, k);
                fwd = next_fwd;
                rev = next_rev;
                let can = if rev < fwd { rev } else { fwd };
                tracker.observe_ascii(i, c[i]);
                if tracker.window_start_valid(i - k + 1) {
                    for _ in 0..cms_prior_reps {
                        cms.add(can.to_u64());
                    }
                }
            }
        }
    }

    tracing::debug!(
        "[BUILD_SPAN] k={} span={} ms={:.1}",
        k,
        "kmer_cms",
        t_cms.elapsed().as_secs_f64() * 1000.0
    );
    log_build_rss(k, "after_cms", rss_base);

    let hint = bucket_capacity_hint(est_g);

    let t_accum = Instant::now();
    let mut read_chunks: Vec<(usize, u32, u32)> = Vec::new();
    for (arena_idx, arena) in arenas.iter().enumerate() {
        let total = arena.len() as u32;
        let mut start = 0u32;
        while start < total {
            let end = start.saturating_add(READ_CHUNK).min(total);
            read_chunks.push((arena_idx, start, end));
            start = end;
        }
    }
    let next_chunk = AtomicUsize::new(0);

    let owners = broadcast_aggregate(k, hint, |owners, worker| {
        for contig in contigs {
            ingest_owned_prior_contig(worker, owners, contig);
        }
        loop {
            let idx = next_chunk.fetch_add(1, Ordering::Relaxed);
            if idx >= read_chunks.len() {
                break;
            }
            let (arena_idx, start, end) = read_chunks[idx];
            ingest_read_range(
                worker,
                owners,
                arenas[arena_idx],
                start,
                end,
                &cms,
                t_solid,
                gate,
            );
            worker.drain_owned(owners);
        }
    });
    let accum_ms = t_accum.elapsed().as_secs_f64() * 1000.0;
    log_build_rss(k, "after_ingest", rss_base);
    // Historical checkpoint name. Original fields stay in place; stage deltas
    // and the peak/instantaneous markers are appended.
    log_build_rss(k, "after_accum", rss_base);
    tracing::debug!(
        "[BUILD_SPAN] k={} span={} ms={:.1}",
        k,
        "kmer_accum",
        accum_ms
    );

    // The sketch is only needed while reads are estimated. Drop it before freeze.
    drop(cms);
    log_build_rss(k, "freeze_start", rss_base);
    let t_freeze = Instant::now();
    let shards = freeze_owners(owners, k, min_trans_cov);
    tracing::debug!(
        "[BUILD_SPAN] k={} span={} ms={:.1}",
        k,
        "kmer_freeze",
        t_freeze.elapsed().as_secs_f64() * 1000.0
    );
    log_build_rss(k, "after_freeze", rss_base);
    trim_allocator();
    // `vmrss_mb` here is post-trim instantaneous RSS. `vmhwm_mb` is still the
    // process peak and is not replaced by the trimmed value.
    log_build_rss(k, "after_freeze_post_trim", rss_base);
    (shards, min_trans_cov)
}

/// Total workspace cap (16 MiB) for bounded endpoint-witness recounting across
/// all concurrent workers, lookup tables, sort/key buffers, and I/O buffers.
const RECOUNT_WORKSPACE_CAP_BYTES: usize = 16 * 1024 * 1024;
/// Maximum inline evidence-store size before spilling ordinal rows to an
/// unlinked `tempfile::tempfile()` scratch descriptor.
const RECOUNT_INLINE_LIMIT_BYTES: usize = 2 * 1024 * 1024;
/// Exact 256 KiB `prefix16` directory (65,536 `u32` bucket starts).
const RECOUNT_PREFIX16_LEN: usize = 65_536;
const RECOUNT_PREFIX16_BYTES: usize = RECOUNT_PREFIX16_LEN * std::mem::size_of::<u32>();
/// Bounded buffered scratch I/O buffer size (64 KiB).
const RECOUNT_IO_BUF_BYTES: usize = 64 * 1024;
/// Fixed row width for one unitig ordinal (16 `u32` slots = 64 bytes).
const RECOUNT_ROW_BYTES: usize = 16 * std::mem::size_of::<u32>();
/// Maximum ordinals buffered per batch row flush (16,384 × 64 B = 1 MiB).
const RECOUNT_MAX_BATCH_ORDS: usize = 16_384;
/// Direct-mapped cache slots for scratch file reads (4,096 × 72 B ≈ 288 KiB).
const RECOUNT_SCRATCH_CACHE_SLOTS: usize = 4_096;
/// Maximum per-worker read extraction buffer during parallel read-bank scans.
/// Reads longer than the per-worker cap are scanned sequentially with a single
/// bounded window buffer after the parallel worker buffers are dropped.
const RECOUNT_MAX_PARALLEL_READ_LEN: usize = 4_096;
/// Hard ceiling on total concurrent parallel worker read buffers (1 MiB).
const RECOUNT_MAX_PARALLEL_WORKER_BYTES: usize = 1024 * 1024;
/// Maximum single-buffer window size (256 KiB) for sequential streaming of
/// oversized reads (`read_len > worker_buf_cap`). Reads longer than this window
/// are decoded in overlapping windows (`k + 1` base overlap) so rolling
/// `(k + 1)`-mer and `(k + 2)`-mer witnesses match whole-read decoding exactly
/// while keeping peak scan workspace strictly bounded.
const RECOUNT_MAX_OVERSIZED_CHUNK_LEN: usize = 256 * 1024;

#[derive(Clone, Copy, Debug)]
struct RecountConfig {
    workspace_cap_bytes: usize,
    inline_limit_bytes: usize,
    max_batch_requests: Option<usize>,
    fail_scratch_io: bool,
}

impl Default for RecountConfig {
    fn default() -> Self {
        Self {
            workspace_cap_bytes: RECOUNT_WORKSPACE_CAP_BYTES,
            inline_limit_bytes: RECOUNT_INLINE_LIMIT_BYTES,
            max_batch_requests: None,
            fail_scratch_io: false,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct RecountStats {
    batches: usize,
    seam_batches: usize,
    linear_batches: usize,
    total_unique_keys: usize,
    scratch_bytes: u64,
    used_scratch_file: bool,
    peak_workspace_bytes: usize,
}

impl RecountStats {
    #[inline(always)]
    fn record_workspace_bytes(&mut self, bytes: usize) {
        if bytes > self.peak_workspace_bytes {
            self.peak_workspace_bytes = bytes;
        }
    }
}

fn format_recount_telemetry(
    k: usize,
    units: usize,
    stats: RecountStats,
    recount_wall_ms: f64,
) -> String {
    format!(
        "[BUILD_RECOUNT] k={} units={} recount_batches={} seam_batches={} linear_batches={} unique_keys={} scratch={} recount_scratch_bytes={} peak_workspace_bytes={} edge_bytes={} node_bytes={} recount_wall_ms={:.1}",
        k,
        units,
        stats.batches,
        stats.seam_batches,
        stats.linear_batches,
        stats.total_unique_keys,
        stats.used_scratch_file,
        stats.scratch_bytes,
        stats.peak_workspace_bytes,
        std::mem::size_of::<GraphEdge>(),
        std::mem::size_of::<UnitigNode>(),
        recount_wall_ms
    )
}

/// Complete canonical read-witness key for exact endpoint recounting.
///
/// Ordered by `(kmer, class, flank)` so `kmer.prefix16(k)` is monotone across
/// the sorted key array and full-width `K` comparisons establish exact key
/// identity (never a hash or `to_u64()`).
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct WitnessKey<K: KmerInt> {
    kmer: K,
    /// `0` = `(k + 1)`-mer witness (`o = k - 1` or circular seam),
    /// `1` = `(k + 2)`-mer witness (`o = k`, `a J b`).
    class: u8,
    /// - class 0: trailing 2-bit base `b` (`0..=3`)
    /// - class 1: `(a << 2) | b` (`0..=15`)
    flank: u8,
}

impl<K: KmerInt> WitnessKey<K> {
    #[inline(always)]
    fn canonical_k1(u_fwd: K, b: u8, v_rev: K, comp_first: u8) -> Self {
        let fwd = (u_fwd, b & 0b11);
        let rev = (v_rev, comp_first & 0b11);
        let (kmer, flank) = if rev < fwd { rev } else { fwd };
        Self {
            kmer,
            class: 0,
            flank,
        }
    }

    #[inline(always)]
    fn canonical_k2(j_fwd: K, j_rev: K, a: u8, b: u8) -> Self {
        let a = a & 0b11;
        let b = b & 0b11;
        let fwd_flank = (a << 2) | b;
        let rev_flank = ((3 - b) << 2) | (3 - a);
        let (kmer, flank) = if (j_rev, rev_flank) < (j_fwd, fwd_flank) {
            (j_rev, rev_flank)
        } else {
            (j_fwd, fwd_flank)
        };
        Self {
            kmer,
            class: 1,
            flank,
        }
    }
}

#[derive(Copy, Clone, Debug)]
struct WitnessRequest<K: KmerInt> {
    key: WitnessKey<K>,
    local_ord: u32,
    slot: u8,
}

#[inline(always)]
fn slot_index(is_rc: bool, class: u8, base: u8) -> usize {
    ((is_rc as usize) << 3) | (((class & 1) as usize) << 2) | ((base & 0b11) as usize)
}

#[inline(always)]
fn checked_witness_count_to_u32(count: u64) -> u32 {
    u32::try_from(count).unwrap_or_else(|_| {
        panic!(
            "M1C-01 invariant failure: exact read witness count {} exceeds u32::MAX ({})",
            count,
            u32::MAX
        )
    })
}

/// Checks whether both endpoint k-mers exist in `shards` and carry both
/// reciprocal solid lane bits for the oriented transition `u -> (u[1..] || b)`.
#[inline(always)]
fn has_solid_transition<K: KmerInt>(
    shards: &[SortedSolidKmerShard<K>],
    k: usize,
    u_fwd: K,
    u_rev: K,
    b: u8,
    first_base: u8,
) -> bool {
    let (u_can, u_rc) = if u_rev < u_fwd {
        (u_rev, true)
    } else {
        (u_fwd, false)
    };
    let (v_fwd, v_rev) = K::roll_next(u_fwd, u_rev, b, k);
    let (v_can, v_rc) = if v_rev < v_fwd {
        (v_rev, true)
    } else {
        (v_fwd, false)
    };
    let [(u_k, u_bit), (v_k, v_bit)] = endpoint_edges(u_can, u_rc, v_can, v_rc, b, first_base);
    let Some(nu) = shards[shard_idx(u_k)].get(&u_k) else {
        return false;
    };
    if (nu.mask & (1 << u_bit)) == 0 {
        return false;
    }
    let Some(nv) = shards[shard_idx(v_k)].get(&v_k) else {
        return false;
    };
    (nv.mask & (1 << v_bit)) != 0
}

#[inline(always)]
#[allow(clippy::ptr_arg)]
fn vec_allocated_bytes<T>(v: &Vec<T>) -> usize {
    v.capacity().saturating_mul(std::mem::size_of::<T>())
}

/// Pushes `item` into `v` while guaranteeing `v.capacity() <= max_len` so
/// geometric `Vec` growth can never overshoot the bounded recount workspace.
#[inline]
fn push_bounded<T>(v: &mut Vec<T>, item: T, max_len: usize) {
    debug_assert!(v.len() < max_len);
    if v.len() == v.capacity() {
        let remaining = max_len.saturating_sub(v.len());
        let grow = v.capacity().max(64).min(remaining).max(1);
        v.reserve_exact(grow);
    }
    v.push(item);
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ScanBufPlan {
    workers: usize,
    worker_buf_cap: usize,
    oversized_buf_cap: usize,
    max_read_len: usize,
    peak_budget_bytes: usize,
}

fn bank_max_scannable_read_len(bank: &ReadBank, k: usize) -> usize {
    let min_len = k + 1;
    [&bank.merged_reads, &bank.pe_forward, &bank.pe_reverse]
        .into_iter()
        .flat_map(|arena| arena.lengths.iter().copied())
        .map(|len| len as usize)
        .filter(|&len| len >= min_len)
        .max()
        .unwrap_or(0)
}

fn recount_scan_buf_plan(bank: &ReadBank, k: usize, workspace_cap_bytes: usize) -> ScanBufPlan {
    let workers = rayon::current_num_threads().max(1);
    let max_read_len = bank_max_scannable_read_len(bank, k);
    if max_read_len == 0 {
        return ScanBufPlan {
            workers,
            worker_buf_cap: 0,
            oversized_buf_cap: 0,
            max_read_len: 0,
            peak_budget_bytes: 0,
        };
    }
    let parallel_total_cap = (workspace_cap_bytes / 8).min(RECOUNT_MAX_PARALLEL_WORKER_BYTES);
    let per_worker_limit = (parallel_total_cap / workers).min(RECOUNT_MAX_PARALLEL_READ_LEN);
    let worker_buf_cap = if per_worker_limit >= k + 1 {
        max_read_len.min(per_worker_limit)
    } else {
        0
    };
    let parallel_bytes = workers.saturating_mul(worker_buf_cap);
    let oversized_buf_cap = if max_read_len > worker_buf_cap {
        let chunk_limit = (workspace_cap_bytes / 8)
            .min(RECOUNT_MAX_OVERSIZED_CHUNK_LEN)
            .max(k + 2);
        max_read_len.min(chunk_limit)
    } else {
        0
    };
    ScanBufPlan {
        workers,
        worker_buf_cap,
        oversized_buf_cap,
        max_read_len,
        peak_budget_bytes: parallel_bytes.max(oversized_buf_cap),
    }
}

/// Decodes bases `[start .. start + len)` of read `id` as uppercase ASCII into
/// `buf` without growing `buf` past its existing capacity when
/// `len <= buf.capacity()`.
#[inline]
fn extract_ascii_window_into(
    arena: &BitSeqArena,
    id: u32,
    start: usize,
    len: usize,
    buf: &mut Vec<u8>,
) {
    let seq_len = arena.lengths[id as usize] as usize;
    assert!(
        start.saturating_add(len) <= seq_len,
        "M1C-01 invariant failure: read window [{start}..+{len}) exceeds read length {seq_len}"
    );
    debug_assert!(len <= buf.capacity());
    buf.clear();
    let base_offset = arena.offsets[id as usize] + start as u64;
    for i in 0..len {
        let gpos = base_offset + i as u64;
        let word_idx = (gpos >> 5) as usize;
        let shift = (gpos & 31) << 1;
        let code = ((arena.data[word_idx] >> shift) & 0b11) as usize;
        buf.push(TWO_BIT_TO_ASCII[code]);
    }
}

/// Computes the exact maximum witness requests per batch so peak simultaneous
/// allocated capacities across both Phase 1 (dedup: caller buffers + `requests`
/// + `unique_keys` + `req_starts` + `req_targets`) and Phase 2 (read scan:
/// caller buffers + `unique_keys` + `req_starts` + `req_targets` + `prefix16`
/// + `counters` + concurrent worker / sequential bounded-window read buffers)
/// stay strictly within `cfg.workspace_cap_bytes`.
fn max_requests_per_batch<K: KmerInt>(
    cfg: RecountConfig,
    caller_fixed_bytes: usize,
    caller_per_req_bytes: usize,
    scan_plan: ScanBufPlan,
) -> usize {
    let phase1_fixed = caller_fixed_bytes.saturating_add(std::mem::size_of::<u32>());
    let phase1_per_req = caller_per_req_bytes
        .saturating_add(std::mem::size_of::<WitnessRequest<K>>())
        .saturating_add(std::mem::size_of::<WitnessKey<K>>())
        .saturating_add(std::mem::size_of::<u32>())
        .saturating_add(std::mem::size_of::<(u32, u8)>());

    let phase2_fixed = caller_fixed_bytes
        .saturating_add(RECOUNT_PREFIX16_BYTES)
        .saturating_add(scan_plan.peak_budget_bytes)
        .saturating_add(std::mem::size_of::<u32>());
    let phase2_per_req = caller_per_req_bytes
        .saturating_add(std::mem::size_of::<WitnessKey<K>>())
        .saturating_add(std::mem::size_of::<u32>())
        .saturating_add(std::mem::size_of::<(u32, u8)>())
        .saturating_add(std::mem::size_of::<AtomicU64>());

    let cap1 = cfg.workspace_cap_bytes.saturating_sub(phase1_fixed) / phase1_per_req.max(1);
    let cap2 = cfg.workspace_cap_bytes.saturating_sub(phase2_fixed) / phase2_per_req.max(1);
    let raw_cap = cap1.min(cap2);
    assert!(
        raw_cap >= 1,
        "M1C-01 invariant failure: recount workspace cap {} B cannot fit fixed overhead (phase1={} B + {} B/req, phase2={} B + {} B/req)",
        cfg.workspace_cap_bytes,
        phase1_fixed,
        phase1_per_req,
        phase2_fixed,
        phase2_per_req
    );
    match cfg.max_batch_requests {
        Some(limit) => limit.max(1).min(raw_cap),
        None => raw_cap,
    }
}

enum EvidenceWriter {
    Inline {
        rows: Vec<[u32; 16]>,
    },
    Scratch {
        writer: BufWriter<File>,
        written_rows: usize,
        fail_io: bool,
    },
}

enum EvidenceStore {
    Inline(Vec<[u32; 16]>),
    Scratch {
        file: File,
        len: usize,
        cache: Vec<(usize, [u32; 16])>,
    },
}

impl EvidenceWriter {
    fn new(total_rows: usize, cfg: RecountConfig) -> Self {
        let needed_bytes = total_rows.saturating_mul(RECOUNT_ROW_BYTES);
        if needed_bytes <= cfg.inline_limit_bytes && !cfg.fail_scratch_io {
            Self::Inline {
                rows: Vec::with_capacity(total_rows),
            }
        } else {
            let file = tempfile::tempfile().unwrap_or_else(|err| {
                panic!("M1C-01 scratch evidence tempfile creation failed: {err}")
            });
            Self::Scratch {
                writer: BufWriter::with_capacity(RECOUNT_IO_BUF_BYTES, file),
                written_rows: 0,
                fail_io: cfg.fail_scratch_io,
            }
        }
    }

    fn is_scratch(&self) -> bool {
        matches!(self, Self::Scratch { .. })
    }

    fn allocated_bytes(&self) -> usize {
        match self {
            Self::Inline { rows } => vec_allocated_bytes(rows),
            Self::Scratch { writer, .. } => writer.capacity(),
        }
    }

    fn push_rows(&mut self, batch_rows: &[[u32; 16]]) {
        match self {
            Self::Inline { rows } => rows.extend_from_slice(batch_rows),
            Self::Scratch {
                writer,
                written_rows,
                fail_io,
            } => {
                if *fail_io {
                    panic!(
                        "M1C-01 scratch evidence write failed at row {}: injected I/O error",
                        *written_rows
                    );
                }
                let mut raw = [0u8; RECOUNT_ROW_BYTES];
                for row in batch_rows {
                    for (i, &val) in row.iter().enumerate() {
                        raw[i * 4..(i + 1) * 4].copy_from_slice(&val.to_le_bytes());
                    }
                    writer.write_all(&raw).unwrap_or_else(|err| {
                        panic!(
                            "M1C-01 scratch evidence write failed at row {}: {err}",
                            *written_rows
                        )
                    });
                    *written_rows += 1;
                }
            }
        }
    }

    fn finish(self, expected_rows: usize) -> (EvidenceStore, u64) {
        match self {
            Self::Inline { rows } => {
                assert_eq!(
                    rows.len(),
                    expected_rows,
                    "M1C-01 invariant failure: inline evidence row count mismatch ({} != {})",
                    rows.len(),
                    expected_rows
                );
                (EvidenceStore::Inline(rows), 0)
            }
            Self::Scratch {
                mut writer,
                written_rows,
                fail_io,
            } => {
                if fail_io {
                    panic!("M1C-01 scratch evidence flush failed: injected I/O error");
                }
                assert_eq!(
                    written_rows, expected_rows,
                    "M1C-01 invariant failure: scratch evidence row count mismatch ({written_rows} != {expected_rows})"
                );
                writer
                    .flush()
                    .unwrap_or_else(|err| panic!("M1C-01 scratch evidence flush failed: {err}"));
                let mut file = writer.into_inner().unwrap_or_else(|err| {
                    panic!("M1C-01 scratch evidence buffer unwrap failed: {err}")
                });
                let expected_bytes = (expected_rows as u64)
                    .checked_mul(RECOUNT_ROW_BYTES as u64)
                    .expect("M1C-01 scratch byte size overflow");
                let actual_bytes = file.seek(SeekFrom::End(0)).unwrap_or_else(|err| {
                    panic!("M1C-01 scratch evidence seek(End) failed: {err}")
                });
                assert_eq!(
                    actual_bytes, expected_bytes,
                    "M1C-01 invariant failure: scratch file length mismatch ({actual_bytes} != {expected_bytes})"
                );
                file.seek(SeekFrom::Start(0)).unwrap_or_else(|err| {
                    panic!("M1C-01 scratch evidence seek(Start) failed: {err}")
                });
                (
                    EvidenceStore::Scratch {
                        file,
                        len: expected_rows,
                        cache: vec![(usize::MAX, [0u32; 16]); RECOUNT_SCRATCH_CACHE_SLOTS],
                    },
                    actual_bytes,
                )
            }
        }
    }
}

impl EvidenceStore {
    fn get_row(&mut self, ordinal: usize) -> [u32; 16] {
        match self {
            Self::Inline(rows) => rows[ordinal],
            Self::Scratch { file, len, cache } => {
                assert!(
                    ordinal < *len,
                    "M1C-01 invariant failure: evidence ordinal {ordinal} out of bounds ({len})"
                );
                let slot = ordinal & (RECOUNT_SCRATCH_CACHE_SLOTS - 1);
                if cache[slot].0 == ordinal {
                    return cache[slot].1;
                }
                let offset = (ordinal as u64)
                    .checked_mul(RECOUNT_ROW_BYTES as u64)
                    .expect("M1C-01 scratch seek offset overflow");
                file.seek(SeekFrom::Start(offset)).unwrap_or_else(|err| {
                    panic!("M1C-01 scratch evidence seek failed at ordinal {ordinal}: {err}")
                });
                let mut raw = [0u8; RECOUNT_ROW_BYTES];
                file.read_exact(&mut raw).unwrap_or_else(|err| {
                    panic!("M1C-01 scratch evidence read failed at ordinal {ordinal}: {err}")
                });
                let mut row = [0u32; 16];
                for (i, out) in row.iter_mut().enumerate() {
                    *out = u32::from_le_bytes(raw[i * 4..(i + 1) * 4].try_into().unwrap());
                }
                cache[slot] = (ordinal, row);
                row
            }
        }
    }

    #[inline(always)]
    fn get_slot(&mut self, ordinal: usize, is_rc: bool, class: u8, base: u8) -> u32 {
        self.get_row(ordinal)[slot_index(is_rc, class, base)]
    }

    fn allocated_bytes(&self) -> usize {
        match self {
            Self::Inline(rows) => vec_allocated_bytes(rows),
            Self::Scratch { cache, .. } => vec_allocated_bytes(cache),
        }
    }
}

struct WorkerBufGuard<'a> {
    buf: Vec<u8>,
    live_bytes: &'a AtomicUsize,
    peak_bytes: &'a AtomicUsize,
}

impl<'a> WorkerBufGuard<'a> {
    fn new(cap: usize, live_bytes: &'a AtomicUsize, peak_bytes: &'a AtomicUsize) -> Self {
        let buf = Vec::with_capacity(cap);
        let bytes = buf.capacity();
        let now = live_bytes.fetch_add(bytes, Ordering::Relaxed) + bytes;
        peak_bytes.fetch_max(now, Ordering::Relaxed);
        Self {
            buf,
            live_bytes,
            peak_bytes,
        }
    }

    #[inline(always)]
    fn sync_capacity(&mut self, prev_cap: usize) {
        let new_cap = self.buf.capacity();
        if new_cap > prev_cap {
            let delta = new_cap - prev_cap;
            let now = self.live_bytes.fetch_add(delta, Ordering::Relaxed) + delta;
            self.peak_bytes.fetch_max(now, Ordering::Relaxed);
        } else if prev_cap > new_cap {
            self.live_bytes
                .fetch_sub(prev_cap - new_cap, Ordering::Relaxed);
        }
    }
}

impl Drop for WorkerBufGuard<'_> {
    fn drop(&mut self) {
        self.live_bytes
            .fetch_sub(self.buf.capacity(), Ordering::Relaxed);
    }
}

/// Counts one bounded batch of canonical witness requests over `bank`
/// (`merged_reads`, `pe_forward`, `pe_reverse`) and calls `on_count(local_ord, slot, count)`
/// for every request in the batch. Returns `(unique_keys, peak_simultaneous_bytes)`
/// where `peak_simultaneous_bytes` includes `caller_live_bytes` and exact allocated
/// `Vec` capacities across every phase of the batch.
///
/// M1R Repair 1 (CS-BS01/CS-SE01): witness counts are measured read votes
/// only. Prior contigs are never scanned here; junctions whose reads were
/// filtered out of the build bank are recovered by recounting against the
/// unfiltered `ReadBank` (`recount_bank`) instead.
fn count_witness_batch<K: KmerInt, F: FnMut(u32, u8, u32)>(
    bank: &ReadBank,
    k: usize,
    mut requests: Vec<WitnessRequest<K>>,
    caller_live_bytes: usize,
    scan_plan: ScanBufPlan,
    mut on_count: F,
) -> (usize, usize) {
    if requests.is_empty() {
        return (0, caller_live_bytes);
    }

    let mut peak_bytes = caller_live_bytes.saturating_add(vec_allocated_bytes(&requests));

    requests.sort_unstable_by(|a, b| a.key.cmp(&b.key));
    requests.shrink_to_fit();
    peak_bytes = peak_bytes.max(caller_live_bytes.saturating_add(vec_allocated_bytes(&requests)));

    // Count distinct keys before allocating so `unique_keys` and `req_starts`
    // hold exact capacity with zero spare overshoot.
    let mut n_unique = 0usize;
    for i in 0..requests.len() {
        if i == 0 || requests[i].key != requests[i - 1].key {
            n_unique += 1;
        }
    }

    let mut unique_keys: Vec<WitnessKey<K>> = Vec::with_capacity(n_unique);
    let mut req_starts: Vec<u32> = Vec::with_capacity(n_unique + 1);
    let mut req_targets: Vec<(u32, u8)> = Vec::with_capacity(requests.len());
    let mut has_class0 = false;
    let mut has_class1 = false;

    for req in &requests {
        if unique_keys.last() != Some(&req.key) {
            unique_keys.push(req.key);
            req_starts.push(req_targets.len() as u32);
            if req.key.class == 0 {
                has_class0 = true;
            } else {
                has_class1 = true;
            }
        }
        req_targets.push((req.local_ord, req.slot));
    }
    req_starts.push(req_targets.len() as u32);

    let phase1_bytes = caller_live_bytes
        .saturating_add(vec_allocated_bytes(&requests))
        .saturating_add(vec_allocated_bytes(&unique_keys))
        .saturating_add(vec_allocated_bytes(&req_starts))
        .saturating_add(vec_allocated_bytes(&req_targets));
    peak_bytes = peak_bytes.max(phase1_bytes);
    drop(requests);

    let n_keys = unique_keys.len();
    assert!(
        n_keys <= u32::MAX as usize,
        "M1C-01 invariant failure: batch key count exceeds u32::MAX"
    );

    // Exact 256 KiB prefix16 directory (65,536 `u32` bucket starts).
    let mut prefix16 = vec![0u32; RECOUNT_PREFIX16_LEN];
    let mut next = 0usize;
    for (p, slot) in prefix16.iter_mut().enumerate() {
        while next < n_keys && (unique_keys[next].kmer.prefix16(k) as usize) < p {
            next += 1;
        }
        *slot = next as u32;
    }

    let mut counters: Vec<AtomicU64> = Vec::with_capacity(n_keys);
    counters.resize_with(n_keys, || AtomicU64::new(0));

    let phase2_tables_bytes = caller_live_bytes
        .saturating_add(vec_allocated_bytes(&unique_keys))
        .saturating_add(vec_allocated_bytes(&req_starts))
        .saturating_add(vec_allocated_bytes(&req_targets))
        .saturating_add(vec_allocated_bytes(&prefix16))
        .saturating_add(vec_allocated_bytes(&counters));

    let scan_seq = |seq: &[u8], emit_from: usize| {
        if seq.len() < k + 1 {
            return;
        }
        let mut tracker = NonAcgtWindowTracker::new();
        tracker.observe_slice(0, &seq[..k]);
        let mut u_fwd = K::from_ascii(&seq[0..k]);
        let mut u_rev = u_fwd.rev_comp(k);

        for i in 0..=(seq.len() - k - 1) {
            let b_next = ASCII_TO_2BIT[seq[i + k] as usize];
            let (v_fwd, v_rev) = K::roll_next(u_fwd, u_rev, b_next, k);
            tracker.observe_ascii(i + k, seq[i + k]);

            if i >= emit_from {
                let u_valid = tracker.window_start_valid(i);
                let v_valid = tracker.window_start_valid(i + 1);
                if u_valid && v_valid {
                    if has_class0 {
                        let first_b = ASCII_TO_2BIT[seq[i] as usize];
                        let wk = WitnessKey::canonical_k1(u_fwd, b_next, v_rev, 3 - first_b);
                        let p = wk.kmer.prefix16(k) as usize;
                        let lo = prefix16[p] as usize;
                        let hi = if p + 1 < RECOUNT_PREFIX16_LEN {
                            prefix16[p + 1] as usize
                        } else {
                            n_keys
                        };
                        if lo < hi {
                            if let Ok(rel) = unique_keys[lo..hi].binary_search(&wk) {
                                let prev = counters[lo + rel].fetch_add(1, Ordering::Relaxed);
                                if prev == u64::MAX {
                                    panic!(
                                        "M1C-01 invariant failure: witness counter overflowed u64"
                                    );
                                }
                            }
                        }
                    }

                    if has_class1 && i >= 1 && tracker.window_start_valid(i - 1) {
                        let prev_b = ASCII_TO_2BIT[seq[i - 1] as usize];
                        let wk = WitnessKey::canonical_k2(u_fwd, u_rev, prev_b, b_next);
                        let p = wk.kmer.prefix16(k) as usize;
                        let lo = prefix16[p] as usize;
                        let hi = if p + 1 < RECOUNT_PREFIX16_LEN {
                            prefix16[p + 1] as usize
                        } else {
                            n_keys
                        };
                        if lo < hi {
                            if let Ok(rel) = unique_keys[lo..hi].binary_search(&wk) {
                                let prev = counters[lo + rel].fetch_add(1, Ordering::Relaxed);
                                if prev == u64::MAX {
                                    panic!(
                                        "M1C-01 invariant failure: witness counter overflowed u64"
                                    );
                                }
                            }
                        }
                    }
                }
            }

            u_fwd = v_fwd;
            u_rev = v_rev;
        }
    };

    // Zero-allocation read-bank chunk schedule across all 3 arenas (`Range<usize>`
    // instead of a materialized `Vec<(usize, u32, u32)>`).
    let arenas = [&bank.merged_reads, &bank.pe_forward, &bank.pe_reverse];
    let chunk_sz = READ_CHUNK as usize;
    let c0 = arenas[0].len().div_ceil(chunk_sz);
    let c1 = arenas[1].len().div_ceil(chunk_sz);
    let c2 = arenas[2].len().div_ceil(chunk_sz);
    let total_chunks = c0 + c1 + c2;

    let live_worker_bytes = AtomicUsize::new(0);
    let peak_worker_bytes = AtomicUsize::new(0);
    let has_oversized = AtomicBool::new(false);
    let worker_buf_cap = scan_plan.worker_buf_cap;

    if total_chunks > 0 && worker_buf_cap > 0 {
        (0..total_chunks).into_par_iter().for_each_init(
            || WorkerBufGuard::new(worker_buf_cap, &live_worker_bytes, &peak_worker_bytes),
            |guard, global_chunk| {
                let (arena_idx, local_chunk) = if global_chunk < c0 {
                    (0usize, global_chunk)
                } else if global_chunk < c0 + c1 {
                    (1usize, global_chunk - c0)
                } else {
                    (2usize, global_chunk - c0 - c1)
                };
                let arena = arenas[arena_idx];
                let total = arena.len();
                let start = (local_chunk * chunk_sz) as u32;
                let end = ((local_chunk + 1) * chunk_sz).min(total) as u32;
                for id in start..end {
                    let read_len = arena.get_len(id) as usize;
                    if read_len < k + 1 {
                        continue;
                    }
                    if read_len > worker_buf_cap {
                        has_oversized.store(true, Ordering::Relaxed);
                        continue;
                    }
                    let prev_cap = guard.buf.capacity();
                    arena.extract_ascii_into(id, &mut guard.buf);
                    guard.sync_capacity(prev_cap);
                    scan_seq(&guard.buf, 0);
                }
            },
        );
    } else if total_chunks > 0 && scan_plan.max_read_len > k {
        has_oversized.store(true, Ordering::Relaxed);
    }

    let parallel_buf_peak = peak_worker_bytes.load(Ordering::Relaxed);
    peak_bytes = peak_bytes.max(phase2_tables_bytes.saturating_add(parallel_buf_peak));

    // Oversized reads (> `worker_buf_cap`) run sequentially AFTER all parallel
    // worker buffers have been dropped, using one bounded window buffer
    // (`<= RECOUNT_MAX_OVERSIZED_CHUNK_LEN`) with `k + 1` base overlap across
    // chunk boundaries so rolling `(k + 1)`-mer and `(k + 2)`-mer witnesses
    // match whole-read decoding exactly.
    if has_oversized.load(Ordering::Relaxed) {
        let win_cap = scan_plan.oversized_buf_cap;
        assert!(
            win_cap >= k + 1,
            "M1C-01 invariant failure: oversized scan window {win_cap} B < k + 1 ({})",
            k + 1
        );
        let mut oversized_buf = Vec::with_capacity(win_cap);
        let mut oversized_peak = oversized_buf.capacity();
        for arena in arenas {
            let total = arena.len() as u32;
            for id in 0..total {
                let read_len = arena.get_len(id) as usize;
                if read_len < k + 1 || read_len <= worker_buf_cap {
                    continue;
                }
                if read_len <= win_cap {
                    arena.extract_ascii_into(id, &mut oversized_buf);
                    oversized_peak = oversized_peak.max(oversized_buf.capacity());
                    scan_seq(&oversized_buf, 0);
                } else {
                    assert!(
                        win_cap >= k + 2,
                        "M1C-01 invariant failure: multi-window oversized scan buffer {win_cap} B < k + 2 ({})",
                        k + 2
                    );
                    let overlap = k + 1;
                    let mut win_start = 0usize;
                    while win_start < read_len {
                        let win_end = win_start.saturating_add(win_cap).min(read_len);
                        let win_len = win_end - win_start;
                        extract_ascii_window_into(
                            arena,
                            id,
                            win_start,
                            win_len,
                            &mut oversized_buf,
                        );
                        oversized_peak = oversized_peak.max(oversized_buf.capacity());
                        scan_seq(&oversized_buf, usize::from(win_start > 0));
                        if win_end == read_len {
                            break;
                        }
                        win_start = win_end - overlap;
                    }
                }
            }
        }
        peak_bytes = peak_bytes.max(phase2_tables_bytes.saturating_add(oversized_peak));
    }

    // M1R Repair 1 (CS-BS01/CS-SE01): prior contigs are no longer scanned as
    // synthetic junction witnesses here — counting prior contigs as read
    // votes violates the measured-read support contract. Junctions whose
    // reads were filtered out of the build bank are instead recovered by
    // recounting against the unfiltered `ReadBank` (`recount_bank` in
    // `build_cdbg_with_recount_config`).
    drop(prefix16);
    drop(unique_keys);

    for key_idx in 0..n_keys {
        let count = checked_witness_count_to_u32(counters[key_idx].load(Ordering::Relaxed));
        let r_start = req_starts[key_idx] as usize;
        let r_end = req_starts[key_idx + 1] as usize;
        for &(local_ord, slot) in &req_targets[r_start..r_end] {
            on_count(local_ord, slot, count);
        }
    }

    (n_keys, peak_bytes)
}

/// Attempts a directed cycle proof starting from `(start_kmer, +)`.
///
/// Requires 1-in, 1-out solid lanes at every visited handle, at least one
/// transition, exact directed return to `(start_kmer, +)`, and matching
/// `path_seq[L..L + k] == path_seq[..k]`. Return to `(start_kmer, -)`,
/// premature visitation, or missing/branching successor fails the proof and
/// rolls back all visited marks made during the probe so representable linear
/// paths remain available to the linear walk.
fn probe_directed_cycle<K: KmerInt>(
    shards: &mut [SortedSolidKmerShard<K>],
    start_kmer: K,
    k: usize,
) -> Option<(Vec<u8>, f32, bool)> {
    let s0 = shard_idx(start_kmer);
    let n0 = *shards[s0].get(&start_kmer)?;
    let fwd_out = n0.mask & 0x0F;
    let fwd_in = (n0.mask >> 4) & 0x0F;
    if fwd_out.count_ones() != 1 || fwd_in.count_ones() != 1 {
        return None;
    }
    let b0 = fwd_out.trailing_zeros() as u8;
    if (n0.visited & (1 << b0)) != 0 {
        return None;
    }

    let start_dir = DirKmer::new(start_kmer, false);
    let mut probe_marks: Vec<(usize, K, u8)> = Vec::new();
    let mark_bit = |shards: &mut [SortedSolidKmerShard<K>],
                    marks: &mut Vec<(usize, K, u8)>,
                    kmer: K,
                    bit: u8|
     -> bool {
        let s = shard_idx(kmer);
        let Some(node) = shards[s].get_mut(&kmer) else {
            return false;
        };
        let mask = 1u8 << bit;
        if (node.visited & mask) != 0 {
            return false;
        }
        node.visited |= mask;
        marks.push((s, kmer, mask));
        true
    };
    let rollback = |shards: &mut [SortedSolidKmerShard<K>], marks: Vec<(usize, K, u8)>| {
        for (s, kmer, mask) in marks.into_iter().rev() {
            if let Some(node) = shards[s].get_mut(&kmer) {
                node.visited &= !mask;
            }
        }
    };

    let mut path_seq = start_kmer.to_ascii(k);
    let mut curr = start_dir;
    let mut total_cov = 0u64;
    let mut cov_points = 0u64;
    let mut has_prior = false;

    loop {
        let s_c = shard_idx(curr.kmer);
        let Some(&n_c) = shards[s_c].get(&curr.kmer) else {
            rollback(shards, probe_marks);
            return None;
        };
        let c_out_mask = if !curr.is_rc {
            n_c.mask & 0x0F
        } else {
            (n_c.mask >> 4) & 0x0F
        };
        let c_in_mask = if !curr.is_rc {
            (n_c.mask >> 4) & 0x0F
        } else {
            n_c.mask & 0x0F
        };
        if c_in_mask.count_ones() != 1 || c_out_mask.count_ones() != 1 {
            rollback(shards, probe_marks);
            return None;
        }
        let next_b = c_out_mask.trailing_zeros() as u8;
        let edge_bit = if !curr.is_rc { next_b } else { next_b + 4 };
        if !mark_bit(shards, &mut probe_marks, curr.kmer, edge_bit) {
            rollback(shards, probe_marks);
            return None;
        }

        let (c_fwd, c_rev) = if !curr.is_rc {
            (curr.kmer, curr.kmer.rev_comp(k))
        } else {
            (curr.kmer.rev_comp(k), curr.kmer)
        };
        let first_b = c_fwd.to_ascii(k)[0];
        let rc_p = 3 - ASCII_TO_2BIT[first_b as usize];

        let (n_fwd, n_rev) = K::roll_next(c_fwd, c_rev, next_b, k);
        let (n_can, n_is_rc) = if n_rev < n_fwd {
            (n_rev, true)
        } else {
            (n_fwd, false)
        };
        let next_curr = DirKmer::new(n_can, n_is_rc);

        let twin_e = if !next_curr.is_rc { rc_p + 4 } else { rc_p };
        let s_next = shard_idx(next_curr.kmer);
        let Some(&n_next) = shards[s_next].get(&next_curr.kmer) else {
            rollback(shards, probe_marks);
            return None;
        };
        if (n_next.mask & (1 << twin_e)) == 0 {
            rollback(shards, probe_marks);
            return None;
        }
        if !(next_curr.kmer == curr.kmer && twin_e == edge_bit)
            && !mark_bit(shards, &mut probe_marks, next_curr.kmer, twin_e)
        {
            rollback(shards, probe_marks);
            return None;
        }

        if n_c.is_prior && n_next.is_prior {
            has_prior = true;
        }

        path_seq.push(match next_b {
            0 => b'A',
            1 => b'C',
            2 => b'G',
            _ => b'T',
        });
        total_cov += n_c.cov as u64;
        cov_points += 1;

        curr = next_curr;

        if curr == start_dir {
            let period_len = cov_points as usize;
            if period_len >= 1
                && path_seq.len() == k + period_len
                && path_seq[period_len..period_len + k] == path_seq[..k]
            {
                let seq = canonicalize_circular_seq(&path_seq[..period_len]);
                let cov = (total_cov as f32 / cov_points as f32).max(1.0);
                return Some((seq, cov, has_prior));
            }
            rollback(shards, probe_marks);
            return None;
        }
        if curr == start_dir.twin() {
            rollback(shards, probe_marks);
            return None;
        }
    }
}

/// A k-mer is exclusive to the unitig spelling it when no other unitig can
/// share it, i.e. when it is not a fork: `in_deg <= 1 && out_deg <= 1`.
/// In- and out-degree swap under reverse complement, so the canonical forward
/// mask answers for both orientations.
#[inline(always)]
fn is_exclusive_kmer(mask: u8) -> bool {
    (mask & 0x0F).count_ones() <= 1 && ((mask >> 4) & 0x0F).count_ones() <= 1
}

/// Per-unitig k-mer coverage accumulators filled by `walk_linear_extension`
/// (M6B-2).
///
/// A walked unitig spells `1 + ext.len()` k-mers: its start k-mer, every
/// internal 1-in/1-out k-mer, and the terminal k-mer reached by the last
/// appended base. Only the *exclusive* k-mers ([`is_exclusive_kmer`]:
/// internal k-mers plus non-branching dead-end endpoints) describe the
/// unitig's own depth. A fork k-mer is shared by every unitig meeting at it,
/// so its depth says nothing about any single one of them; it is kept only in
/// the full-path `all_*` sums, the fallback for a unitig that owns no
/// exclusive k-mer at all (a `k + 1` `fork -> fork` bridge).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct UnitigCovAcc {
    excl_cov_sum: u64,
    excl_count: u64,
    all_cov_sum: u64,
    all_count: u64,
}

impl UnitigCovAcc {
    /// Records one spelled k-mer of coverage `cov`.
    #[inline(always)]
    fn push(&mut self, cov: u16, exclusive: bool) {
        if exclusive {
            self.excl_cov_sum += cov as u64;
            self.excl_count += 1;
        }
        self.all_cov_sum += cov as u64;
        self.all_count += 1;
    }

    /// Folds in the accumulators of a second walk over the same unitig (the
    /// backward extension of a residual linear path).
    #[inline(always)]
    fn merge(&mut self, other: &Self) {
        self.excl_cov_sum += other.excl_cov_sum;
        self.excl_count += other.excl_count;
        self.all_cov_sum += other.all_cov_sum;
        self.all_count += other.all_count;
    }

    /// Mean k-mer coverage: over the exclusive k-mers when the unitig has
    /// any, otherwise over the full path. Never divides by zero; an empty
    /// accumulator yields `0.0`, which the callers' `.max(1.0)` floor turns
    /// into the historical `1.0` default.
    fn mean(&self) -> f32 {
        if self.excl_count > 0 {
            self.excl_cov_sum as f32 / self.excl_count as f32
        } else if self.all_count > 0 {
            self.all_cov_sum as f32 / self.all_count as f32
        } else {
            0.0
        }
    }
}

/// Extends linearly forward from `(start_dir, first_b)` after marking that
/// initial transition and its twin, stopping at any boundary, missing node, or
/// already-visited transition. Returns appended bases, per-k-mer coverage
/// accumulators, and whether any walked transition connected two prior-contig
/// k-mers.
///
/// Coverage accounting is direction-symmetric (M6B-2). Every k-mer the walked
/// path spells is recorded in `all_*`: the start k-mer (only when
/// `include_start` is set; the residual backward walk leaves it to the forward
/// walk that already counted it), each internal k-mer, and the terminal k-mer
/// at the boundary where the walk stops. Only non-branching k-mers also feed
/// `excl_*`; shared fork k-mers never do, so a dead-end stub reports its own
/// depth whether it was walked from the fork or from the dead end.
fn walk_linear_extension<K: KmerInt>(
    shards: &mut [SortedSolidKmerShard<K>],
    k: usize,
    start_dir: DirKmer<K>,
    first_b: u8,
    include_start: bool,
) -> (Vec<u8>, UnitigCovAcc, bool) {
    let s_u = shard_idx(start_dir.kmer);
    let node_u = *shards[s_u].get(&start_dir.kmer).unwrap();
    let edge_bit_u = if !start_dir.is_rc {
        first_b
    } else {
        first_b + 4
    };
    shards[s_u].get_mut(&start_dir.kmer).unwrap().visited |= 1 << edge_bit_u;

    let (fwd, rev) = if !start_dir.is_rc {
        (start_dir.kmer, start_dir.kmer.rev_comp(k))
    } else {
        (start_dir.kmer.rev_comp(k), start_dir.kmer)
    };
    let first_base_ascii = fwd.to_ascii(k)[0];
    let rc_first = 3 - ASCII_TO_2BIT[first_base_ascii as usize];

    let (next_fwd, next_rev) = K::roll_next(fwd, rev, first_b, k);
    let (next_can, next_is_rc) = if next_rev < next_fwd {
        (next_rev, true)
    } else {
        (next_fwd, false)
    };
    let mut curr = DirKmer::new(next_can, next_is_rc);

    let twin_edge = if !curr.is_rc { rc_first + 4 } else { rc_first };
    let mut has_prior = false;
    if let Some(n_curr) = shards[shard_idx(curr.kmer)].get_mut(&curr.kmer) {
        n_curr.visited |= 1 << twin_edge;
        if node_u.is_prior && n_curr.is_prior {
            has_prior = true;
        }
    }

    let mut ext = Vec::new();
    ext.push(match first_b {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        _ => b'T',
    });
    let mut cov_acc = UnitigCovAcc::default();
    if include_start {
        cov_acc.push(node_u.cov, is_exclusive_kmer(node_u.mask));
    }

    loop {
        let s_c = shard_idx(curr.kmer);
        let n_c = match shards[s_c].get(&curr.kmer) {
            Some(&n) => n,
            None => break,
        };
        let c_out_mask = if !curr.is_rc {
            n_c.mask & 0x0F
        } else {
            (n_c.mask >> 4) & 0x0F
        };
        let c_in_mask = if !curr.is_rc {
            (n_c.mask >> 4) & 0x0F
        } else {
            n_c.mask & 0x0F
        };
        let in_deg = c_in_mask.count_ones();
        let out_deg = c_out_mask.count_ones();
        if in_deg == 1 && out_deg == 1 {
            let next_b = c_out_mask.trailing_zeros() as u8;
            let edge_bit = if !curr.is_rc { next_b } else { next_b + 4 };
            // Internal k-mers are exclusive to this unitig. The base appended
            // for the previous transition already spells `curr`, so it counts
            // whether the walk continues through it or stops at its
            // already-visited outgoing edge.
            cov_acc.push(n_c.cov, true);
            if (n_c.visited & (1 << edge_bit)) != 0 {
                break;
            }
            shards[s_c].get_mut(&curr.kmer).unwrap().visited |= 1 << edge_bit;

            let (c_fwd, c_rev) = if !curr.is_rc {
                (curr.kmer, curr.kmer.rev_comp(k))
            } else {
                (curr.kmer.rev_comp(k), curr.kmer)
            };
            let first_char = c_fwd.to_ascii(k)[0];
            let rc_p = 3 - ASCII_TO_2BIT[first_char as usize];

            let (n_fwd, n_rev) = K::roll_next(c_fwd, c_rev, next_b, k);
            let (n_can, n_is_rc) = if n_rev < n_fwd {
                (n_rev, true)
            } else {
                (n_fwd, false)
            };
            let next_curr = DirKmer::new(n_can, n_is_rc);

            let twin_e = if !next_curr.is_rc { rc_p + 4 } else { rc_p };
            if let Some(n_next) = shards[shard_idx(next_curr.kmer)].get_mut(&next_curr.kmer) {
                n_next.visited |= 1 << twin_e;
                if n_c.is_prior && n_next.is_prior {
                    has_prior = true;
                }
            }

            ext.push(match next_b {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            });

            curr = next_curr;
        } else {
            // `curr` is the terminal k-mer at a branch or dead-end boundary.
            // It is spelled by the last appended base and therefore belongs
            // to the path: a dead end is exclusive, a fork k-mer is shared.
            cov_acc.push(n_c.cov, in_deg <= 1 && out_deg <= 1);
            break;
        }
    }

    (ext, cov_acc, has_prior)
}

/// Recovers any representable linear paths remaining unvisited after failed
/// circular closure probes (e.g., wrong-strand hairpin returns or broken
/// 1-in, 1-out components).
fn walk_residual_linear<K: KmerInt>(
    shards: &mut [SortedSolidKmerShard<K>],
    k: usize,
    raw_unitigs: &mut Vec<RawUnitig>,
) {
    for s in 0..NUM_SHARDS {
        let kmers_in_shard: Vec<K> = shards[s].kmers().to_vec();
        for kmer in kmers_in_shard {
            for is_rc in [false, true] {
                for b in 0..4u8 {
                    let Some(&node_u) = shards[s].get(&kmer) else {
                        break;
                    };
                    let out_mask = if !is_rc {
                        node_u.mask & 0x0F
                    } else {
                        (node_u.mask >> 4) & 0x0F
                    };
                    let visited = if !is_rc {
                        node_u.visited & 0x0F
                    } else {
                        (node_u.visited >> 4) & 0x0F
                    };
                    if (out_mask & (1 << b)) == 0 || (visited & (1 << b)) != 0 {
                        continue;
                    }
                    let u = DirKmer::new(kmer, is_rc);
                    let mut center = kmer.to_ascii(k);
                    if is_rc {
                        center = reverse_complement_ascii(&center);
                    }
                    let (fwd_ext, mut cov_acc, mut has_prior) =
                        walk_linear_extension(shards, k, u, b, true);

                    // If the starting k-mer also has an unvisited incoming 1-in/1-out
                    // branch on its twin side, extend backward as well.
                    let mut prefix = Vec::new();
                    if let Some(&node_after) = shards[s].get(&kmer) {
                        let rev_out = if !u.twin().is_rc {
                            node_after.mask & 0x0F
                        } else {
                            (node_after.mask >> 4) & 0x0F
                        };
                        let rev_in = if !u.twin().is_rc {
                            (node_after.mask >> 4) & 0x0F
                        } else {
                            node_after.mask & 0x0F
                        };
                        let rev_vis = if !u.twin().is_rc {
                            node_after.visited & 0x0F
                        } else {
                            (node_after.visited >> 4) & 0x0F
                        };
                        if rev_in.count_ones() == 1 && rev_out.count_ones() == 1 {
                            let back_b = rev_out.trailing_zeros() as u8;
                            if (rev_vis & (1 << back_b)) == 0 {
                                let (back_ext, back_acc, back_prior) =
                                    walk_linear_extension(shards, k, u.twin(), back_b, false);
                                prefix = reverse_complement_ascii(&back_ext);
                                cov_acc.merge(&back_acc);
                                has_prior |= back_prior;
                            }
                        }
                    }

                    let mut path_seq =
                        Vec::with_capacity(prefix.len() + center.len() + fwd_ext.len());
                    path_seq.extend_from_slice(&prefix);
                    path_seq.extend_from_slice(&center);
                    path_seq.extend_from_slice(&fwd_ext);

                    let ordinal = raw_unitigs.len();
                    raw_unitigs.push(RawUnitig {
                        ordinal,
                        seq: canonicalize_linear_seq(path_seq),
                        cov: cov_acc.mean().max(1.0),
                        is_circular: false,
                        is_prior_contig: has_prior,
                        closure_support: 0,
                    });
                }
            }
        }
    }
}

/// Opens a topologically closed circular candidate whose canonical seam failed
/// evidence qualification (`REV-02`). Cuts immediately before the first stored
/// k-mer, spells `L + k - 1` bases, and applies ordinary linear canonicalization.
fn open_failed_circle_seq(bare_period: &[u8], k: usize) -> Vec<u8> {
    let period_len = bare_period.len();
    assert!(
        period_len >= 1,
        "M1C-02 invariant failure: circular bare period must be non-empty"
    );
    let mut open_seq = Vec::with_capacity(period_len + k.saturating_sub(1));
    open_seq.extend_from_slice(bare_period);
    for j in 0..k.saturating_sub(1) {
        open_seq.push(bare_period[j % period_len]);
    }
    canonicalize_linear_seq(open_seq)
}

/// Generates the canonical seam witness key for a circular candidate with bare
/// period `seq` if both reciprocal solid lanes of the cyclic `k + 1` seam
/// window (`-1, 0, ..., k - 1` mod `L`) are present in `shards`.
fn circular_seam_witness<K: KmerInt>(
    shards: &[SortedSolidKmerShard<K>],
    k: usize,
    bare_period: &[u8],
) -> Option<WitnessKey<K>> {
    let period_len = bare_period.len();
    if period_len == 0 {
        return None;
    }
    let mut window = Vec::with_capacity(k + 1);
    window.push(bare_period[period_len - 1]);
    for j in 0..k {
        window.push(bare_period[j % period_len]);
    }
    let u_fwd = K::from_ascii_checked(&window[0..k])?;
    let u_rev = u_fwd.rev_comp(k);
    let first_b = ASCII_TO_2BIT[window[0] as usize];
    let last_b = ASCII_TO_2BIT[window[k] as usize];
    if !has_solid_transition(shards, k, u_fwd, u_rev, last_b, first_b) {
        return None;
    }
    let (_v_fwd, v_rev) = K::roll_next(u_fwd, u_rev, last_b, k);
    Some(WitnessKey::canonical_k1(u_fwd, last_b, v_rev, 3 - first_b))
}

/// Phase A (while `shards` are live): verify circular seams with exact read
/// witness recounting. Any circle whose seam fails lane or count qualification
/// is opened into its `(L + k - 1)`-base linear spelling (`REV-02`) before the
/// ordinary endpoint pass runs.
fn qualify_circular_seams<K: KmerInt>(
    shards: &[SortedSolidKmerShard<K>],
    bank: &ReadBank,
    k: usize,
    min_trans_cov: u16,
    raw_unitigs: &mut [RawUnitig],
    cfg: RecountConfig,
    stats: &mut RecountStats,
) {
    if !raw_unitigs.iter().any(|u| u.is_circular) {
        return;
    }

    // Stream directly over `raw_unitigs` without materializing an all-circle
    // `Vec<usize>`. Each pending seam holds one `usize` ordinal plus one `u32`
    // count slot while `count_witness_batch` runs.
    let scan_plan = recount_scan_buf_plan(bank, k, cfg.workspace_cap_bytes);
    let seam_per_req_bytes = std::mem::size_of::<usize>() + std::mem::size_of::<u32>();
    let max_reqs = max_requests_per_batch::<K>(cfg, 0, seam_per_req_bytes, scan_plan);

    let mut pending_indices: Vec<usize> = Vec::new();
    let mut batch_reqs: Vec<WitnessRequest<K>> = Vec::new();

    let flush_seam_batch = |batch_reqs: &mut Vec<WitnessRequest<K>>,
                            pending_indices: &mut Vec<usize>,
                            raw_unitigs: &mut [RawUnitig],
                            stats: &mut RecountStats| {
        if pending_indices.is_empty() {
            return;
        }
        let mut counts = vec![0u32; pending_indices.len()];
        let caller_live =
            vec_allocated_bytes(pending_indices).saturating_add(vec_allocated_bytes(&counts));
        if !batch_reqs.is_empty() {
            let reqs = std::mem::take(batch_reqs);
            // M1R Repair 1: seam qualification counts measured reads from
            // the build `bank` only; prior contigs are never witnesses.
            let (uniq, batch_peak) = count_witness_batch(
                bank,
                k,
                reqs,
                caller_live,
                scan_plan,
                |local_idx, _slot, cnt| {
                    counts[local_idx as usize] = cnt;
                },
            );
            assert!(
                batch_peak <= cfg.workspace_cap_bytes,
                "M1C-01 invariant failure: seam recount workspace {batch_peak} B exceeded cap {} B",
                cfg.workspace_cap_bytes
            );
            stats.batches += 1;
            stats.seam_batches += 1;
            stats.total_unique_keys += uniq;
            stats.record_workspace_bytes(batch_peak);
        } else {
            stats.record_workspace_bytes(caller_live);
        }
        for (local_idx, &raw_idx) in pending_indices.iter().enumerate() {
            let count = counts[local_idx];
            if count > 0 && count >= min_trans_cov as u32 {
                raw_unitigs[raw_idx].closure_support = count;
            } else {
                let open_seq = open_failed_circle_seq(&raw_unitigs[raw_idx].seq, k);
                raw_unitigs[raw_idx].seq = open_seq;
                raw_unitigs[raw_idx].is_circular = false;
                raw_unitigs[raw_idx].closure_support = 0;
            }
        }
        pending_indices.clear();
    };

    for raw_idx in 0..raw_unitigs.len() {
        if !raw_unitigs[raw_idx].is_circular {
            continue;
        }
        if let Some(key) = circular_seam_witness(shards, k, &raw_unitigs[raw_idx].seq) {
            if batch_reqs.len() >= max_reqs {
                flush_seam_batch(&mut batch_reqs, &mut pending_indices, raw_unitigs, stats);
            }
            let local_idx = pending_indices.len() as u32;
            push_bounded(&mut pending_indices, raw_idx, max_reqs);
            push_bounded(
                &mut batch_reqs,
                WitnessRequest {
                    key,
                    local_ord: local_idx,
                    slot: 0,
                },
                max_reqs,
            );
            let accum_live = vec_allocated_bytes(&pending_indices)
                .saturating_add(vec_allocated_bytes(&batch_reqs));
            stats.record_workspace_bytes(accum_live);
        } else {
            let open_seq = open_failed_circle_seq(&raw_unitigs[raw_idx].seq, k);
            raw_unitigs[raw_idx].seq = open_seq;
            raw_unitigs[raw_idx].is_circular = false;
            raw_unitigs[raw_idx].closure_support = 0;
        }
    }

    flush_seam_batch(&mut batch_reqs, &mut pending_indices, raw_unitigs, stats);
}

/// Emits up to 16 lane-verified endpoint witness requests for one linear unitig.
fn emit_linear_endpoint_requests<K: KmerInt>(
    shards: &[SortedSolidKmerShard<K>],
    k: usize,
    seq: &[u8],
    local_ord: u32,
    out: &mut Vec<WitnessRequest<K>>,
) {
    if seq.len() < k {
        return;
    }
    // Only the trailing `min(seq.len(), k + 1)` bases of each orientation are
    // read, so compute the RC tail from the prefix of `seq` instead of copying
    // an entire multi-megabase unitig.
    let tail_len = (k + 1).min(seq.len());
    let fwd_tail = &seq[seq.len() - tail_len..];
    let rc_tail = reverse_complement_ascii(&seq[..tail_len]);
    for (is_rc, oriented) in [(false, fwd_tail), (true, rc_tail.as_slice())] {
        let len = oriented.len();
        let tail_k = &oriented[len - k..len];
        let Some(u_fwd) = K::from_ascii_checked(tail_k) else {
            continue;
        };
        let u_rev = u_fwd.rev_comp(k);
        let first_b = ASCII_TO_2BIT[tail_k[0] as usize];

        // Class 0: o = k - 1, (k + 1)-mer witness `u || b`.
        for b in 0..4u8 {
            if has_solid_transition(shards, k, u_fwd, u_rev, b, first_b) {
                let (_v_fwd, v_rev) = K::roll_next(u_fwd, u_rev, b, k);
                out.push(WitnessRequest {
                    key: WitnessKey::canonical_k1(u_fwd, b, v_rev, 3 - first_b),
                    local_ord,
                    slot: slot_index(is_rc, 0, b) as u8,
                });
            }
        }

        // Class 1: o = k, (k + 2)-mer witness `a || J || b`.
        if len > k {
            let a = ASCII_TO_2BIT[oriented[len - k - 1] as usize];
            let last_of_j = ASCII_TO_2BIT[oriented[len - 1] as usize];
            let Some(prev_fwd) = K::from_ascii_checked(&oriented[len - k - 1..len - 1]) else {
                continue;
            };
            let prev_rev = prev_fwd.rev_comp(k);
            // Constituent transition 1: `a J` (from `a || J[..k-1]` by `J[k-1]` to `J`).
            if has_solid_transition(shards, k, prev_fwd, prev_rev, last_of_j, a) {
                for b in 0..4u8 {
                    // Constituent transition 2: `J b`.
                    if has_solid_transition(shards, k, u_fwd, u_rev, b, first_b) {
                        out.push(WitnessRequest {
                            key: WitnessKey::canonical_k2(u_fwd, u_rev, a, b),
                            local_ord,
                            slot: slot_index(is_rc, 1, b) as u8,
                        });
                    }
                }
            }
        }
    }
}

/// Phase B (while `shards` are live): recount all lane-verified endpoint
/// witnesses for linear unitigs in bounded batches (<= 16 MiB) and persist
/// ordinal-indexed 16-slot `u32` rows across `drop(shards)`.
///
/// M1R Repair 1 (CS-BS01/CS-SE01): `bank` is the recount bank and may be the
/// unfiltered `ReadBank` even when `shards` were built from a filtered
/// active bank (multi-k). Witness counts are measured read votes only:
/// prior contigs are never scanned as witnesses, so junctions whose reads
/// were stripped from the build bank by `filter_active_reads` are recovered
/// by passing the unfiltered bank here (true measured read support).
fn recount_linear_endpoints<K: KmerInt>(
    shards: &[SortedSolidKmerShard<K>],
    bank: &ReadBank,
    k: usize,
    raw_unitigs: &[RawUnitig],
    cfg: RecountConfig,
    stats: &mut RecountStats,
) -> EvidenceStore {
    let total_rows = raw_unitigs.len();
    let mut writer = EvidenceWriter::new(total_rows, cfg);
    stats.used_scratch_file = writer.is_scratch();

    let mut scratch_unitig_reqs: Vec<WitnessRequest<K>> = Vec::with_capacity(16);
    let max_batch_ords = total_rows.min(RECOUNT_MAX_BATCH_ORDS);
    let batch_rows_budget = max_batch_ords.saturating_mul(RECOUNT_ROW_BYTES);
    let caller_fixed_bytes = writer
        .allocated_bytes()
        .saturating_add(vec_allocated_bytes(&scratch_unitig_reqs))
        .saturating_add(batch_rows_budget);
    let scan_plan = recount_scan_buf_plan(bank, k, cfg.workspace_cap_bytes);
    let max_reqs = max_requests_per_batch::<K>(cfg, caller_fixed_bytes, 0, scan_plan);

    stats.record_workspace_bytes(
        writer
            .allocated_bytes()
            .saturating_add(vec_allocated_bytes(&scratch_unitig_reqs)),
    );

    let mut batch_reqs: Vec<WitnessRequest<K>> = Vec::new();
    let mut batch_ord_count = 0usize;

    let flush_batch = |batch_reqs: &mut Vec<WitnessRequest<K>>,
                       batch_ord_count: &mut usize,
                       writer: &mut EvidenceWriter,
                       scratch_req_bytes: usize,
                       stats: &mut RecountStats| {
        if *batch_ord_count == 0 {
            return;
        }
        let mut rows = vec![[0u32; 16]; *batch_ord_count];
        let caller_live = writer
            .allocated_bytes()
            .saturating_add(scratch_req_bytes)
            .saturating_add(vec_allocated_bytes(&rows));
        if !batch_reqs.is_empty() {
            let reqs = std::mem::take(batch_reqs);
            let (uniq, batch_peak) = count_witness_batch(
                bank,
                k,
                reqs,
                caller_live,
                scan_plan,
                |local_ord, slot, cnt| {
                    rows[local_ord as usize][slot as usize] = cnt;
                },
            );
            assert!(
                batch_peak <= cfg.workspace_cap_bytes,
                "M1C-01 invariant failure: linear recount workspace {batch_peak} B exceeded cap {} B",
                cfg.workspace_cap_bytes
            );
            stats.batches += 1;
            stats.linear_batches += 1;
            stats.total_unique_keys += uniq;
            stats.record_workspace_bytes(batch_peak);
        } else {
            stats.record_workspace_bytes(caller_live);
        }
        writer.push_rows(&rows);
        *batch_ord_count = 0;
    };

    for raw in raw_unitigs {
        scratch_unitig_reqs.clear();
        if !raw.is_circular {
            emit_linear_endpoint_requests(shards, k, &raw.seq, 0, &mut scratch_unitig_reqs);
        }
        let scratch_req_bytes = vec_allocated_bytes(&scratch_unitig_reqs);

        // Handle ultra-tiny test batch caps (e.g. max_reqs < 16) by allowing a
        // single unitig's requests to spill across sub-batches if needed while
        // keeping the normal production path (max_reqs >= 16) at exact unitig
        // boundaries.
        if scratch_unitig_reqs.len() > max_reqs {
            flush_batch(
                &mut batch_reqs,
                &mut batch_ord_count,
                &mut writer,
                scratch_req_bytes,
                stats,
            );
            let mut row = [0u32; 16];
            let caller_live = writer.allocated_bytes().saturating_add(scratch_req_bytes);
            for chunk in scratch_unitig_reqs.chunks(max_reqs) {
                let (uniq, batch_peak) = count_witness_batch(
                    bank,
                    k,
                    chunk.to_vec(),
                    caller_live,
                    scan_plan,
                    |_ord, slot, cnt| {
                        row[slot as usize] = cnt;
                    },
                );
                assert!(
                    batch_peak <= cfg.workspace_cap_bytes,
                    "M1C-01 invariant failure: sub-batch linear recount workspace {batch_peak} B exceeded cap {} B",
                    cfg.workspace_cap_bytes
                );
                stats.batches += 1;
                stats.linear_batches += 1;
                stats.total_unique_keys += uniq;
                stats.record_workspace_bytes(batch_peak);
            }
            writer.push_rows(&[row]);
            continue;
        }

        if batch_ord_count >= max_batch_ords
            || (!batch_reqs.is_empty() && batch_reqs.len() + scratch_unitig_reqs.len() > max_reqs)
        {
            flush_batch(
                &mut batch_reqs,
                &mut batch_ord_count,
                &mut writer,
                scratch_req_bytes,
                stats,
            );
        }

        let local_ord = batch_ord_count as u32;
        for req in &scratch_unitig_reqs {
            push_bounded(
                &mut batch_reqs,
                WitnessRequest {
                    key: req.key,
                    local_ord,
                    slot: req.slot,
                },
                max_reqs,
            );
        }
        batch_ord_count += 1;
        let accum_live = writer
            .allocated_bytes()
            .saturating_add(scratch_req_bytes)
            .saturating_add(vec_allocated_bytes(&batch_reqs));
        stats.record_workspace_bytes(accum_live);
    }

    let scratch_req_bytes = vec_allocated_bytes(&scratch_unitig_reqs);
    flush_batch(
        &mut batch_reqs,
        &mut batch_ord_count,
        &mut writer,
        scratch_req_bytes,
        stats,
    );
    drop(batch_reqs);
    drop(scratch_unitig_reqs);
    let (store, scratch_bytes) = writer.finish(total_rows);
    stats.scratch_bytes = scratch_bytes;
    stats.record_workspace_bytes(store.allocated_bytes());
    store
}

/// Assigns final canonical node IDs, installs verified `0M` symmetric circular
/// self-loops, links distinct physical linear unitigs using exact measured
/// reciprocal read evidence, and sorts all outgoing lists by `(target, overlap_k)`.
fn finalize_and_link_unitigs(
    mut raw_unitigs: Vec<RawUnitig>,
    mut evidence: EvidenceStore,
    k: usize,
    min_trans_cov: u16,
) -> CdbgGraph {
    raw_unitigs.sort_by(|a, b| {
        a.seq
            .cmp(&b.seq)
            .then_with(|| a.is_circular.cmp(&b.is_circular))
            .then_with(|| a.ordinal.cmp(&b.ordinal))
    });

    let mut graph = CdbgGraph::new(k);
    graph.set_min_trans_cov(Some(min_trans_cov));
    let mut node_ordinals: Vec<usize> = Vec::with_capacity(raw_unitigs.len());
    for (idx, raw) in raw_unitigs.into_iter().enumerate() {
        let node_id = idx as u32;
        let seq_id = graph.arena.push_seq(&raw.seq);
        let mut node = UnitigNode::new(node_id, seq_id, raw.seq.len() as u32, raw.cov);
        node.is_prior_contig = raw.is_prior_contig;
        if raw.is_circular {
            assert!(
                raw.closure_support > 0 && raw.closure_support >= min_trans_cov as u32,
                "M1C-02 invariant failure: circular node {node_id} missing qualified seam support ({})",
                raw.closure_support
            );
            node.is_circular = true;
            node.edges_fwd.push(GraphEdge::with_support(
                DirUnitigId::new(node_id, false),
                0,
                raw.closure_support,
            ));
            node.edges_rev.push(GraphEdge::with_support(
                DirUnitigId::new(node_id, true),
                0,
                raw.closure_support,
            ));
        }
        graph.nodes.push(node);
        node_ordinals.push(raw.ordinal);
    }

    let num_nodes = graph.nodes.len() as u32;
    let min_cov = min_trans_cov as u32;

    // 6. Connect ordinary edges between distinct physical LINEAR unitigs for
    //    both exact overlap classes (`o = k` and `o = k - 1`), installing each
    //    reciprocal pair once with its exact measured read witness support.
    for &ov_len in &[k, k.saturating_sub(1)] {
        if ov_len == 0 {
            continue;
        }
        let class: u8 = if ov_len == k { 1 } else { 0 };
        let min_seq_len = ov_len + 1;
        let mut prefix_map: FxHashMap<Vec<u8>, smallvec::SmallVec<[DirUnitigId; 4]>> =
            FxHashMap::default();

        for id in 0..num_nodes {
            if graph.nodes[id as usize].is_circular {
                continue;
            }
            let fwd_seq = graph.get_unitig_seq(id);
            if fwd_seq.len() >= min_seq_len {
                prefix_map
                    .entry(fwd_seq[..ov_len].to_vec())
                    .or_default()
                    .push(DirUnitigId::new(id, false));

                let rc_seq = graph.get_stranded_seq(DirUnitigId::new(id, true));
                prefix_map
                    .entry(rc_seq[..ov_len].to_vec())
                    .or_default()
                    .push(DirUnitigId::new(id, true));
            }
        }

        for id in 0..num_nodes {
            if graph.nodes[id as usize].is_circular {
                continue;
            }
            let fwd_seq = graph.get_unitig_seq(id);
            if fwd_seq.len() < min_seq_len {
                continue;
            }
            let rc_seq = graph.get_stranded_seq(DirUnitigId::new(id, true));

            for (src_rc, seq_x) in [(false, fwd_seq.as_slice()), (true, rc_seq.as_slice())] {
                let x = DirUnitigId::new(id, src_rc);
                let suffix = &seq_x[seq_x.len() - ov_len..];
                let Some(targets) = prefix_map.get(suffix) else {
                    continue;
                };
                let b_yx = 3 - ASCII_TO_2BIT[seq_x[seq_x.len() - ov_len - 1] as usize];

                for &y in targets {
                    if y.id() == id {
                        continue;
                    }
                    let y_twin = y.twin();
                    let x_twin = x.twin();
                    // Reciprocal owner selection in numeric handle order.
                    if (x, y) > (y_twin, x_twin) {
                        continue;
                    }

                    let seq_y = graph.get_stranded_seq(y);
                    debug_assert_eq!(&seq_x[seq_x.len() - ov_len..], &seq_y[..ov_len]);
                    let b_xy = ASCII_TO_2BIT[seq_y[ov_len] as usize];

                    let count_xy =
                        evidence.get_slot(node_ordinals[id as usize], src_rc, class, b_xy);
                    let count_yx = evidence.get_slot(
                        node_ordinals[y.id() as usize],
                        y_twin.is_rc(),
                        class,
                        b_yx,
                    );
                    assert_eq!(
                        count_xy, count_yx,
                        "M1C-01 invariant failure: reciprocal witness count mismatch for {:?} -> {:?} (ov={}, {} != {})",
                        x, y, ov_len, count_xy, count_yx
                    );

                    if count_xy > 0 && count_xy >= min_cov {
                        let ov_u8 = ov_len as u8;
                        let fwd_edge = GraphEdge::with_support(y, ov_u8, count_xy);
                        let rev_edge = GraphEdge::with_support(x_twin, ov_u8, count_xy);

                        let src_edges = graph.nodes[x.id() as usize].edges_mut(x.is_rc());
                        assert!(
                            !src_edges
                                .iter()
                                .any(|e| e.target == y && e.overlap_k == ov_u8),
                            "M1C-01 invariant failure: duplicate directed edge {:?} -> {:?} (ov={ov_u8})",
                            x,
                            y
                        );
                        src_edges.push(fwd_edge);

                        if (x, y) != (y_twin, x_twin) {
                            let dst_edges =
                                graph.nodes[y_twin.id() as usize].edges_mut(y_twin.is_rc());
                            assert!(
                                !dst_edges
                                    .iter()
                                    .any(|e| e.target == x_twin && e.overlap_k == ov_u8),
                                "M1C-01 invariant failure: duplicate reciprocal edge {:?} -> {:?} (ov={ov_u8})",
                                y_twin,
                                x_twin
                            );
                            dst_edges.push(rev_edge);
                        }
                    }
                }
            }
        }
    }

    for node in &mut graph.nodes {
        node.edges_fwd.sort_by_key(|e| (e.target, e.overlap_k));
        node.edges_rev.sort_by_key(|e| (e.target, e.overlap_k));
    }

    graph
}

/// Builds a Compacted De Bruijn Graph (cDBG) from the `ReadBank`.
pub fn build_cdbg<K: KmerInt>(
    bank: &ReadBank,
    k: usize,
    target_solid_cov: Option<u8>,
) -> CdbgGraph {
    build_cdbg_with_contigs_ext::<K>(bank, &[], k, target_solid_cov, None)
}

/// Builds a Compacted De Bruijn Graph (cDBG) from the `ReadBank` with calibrated genome size.
pub fn build_cdbg_ext<K: KmerInt>(
    bank: &ReadBank,
    k: usize,
    target_solid_cov: Option<u8>,
    genome_size: Option<u64>,
) -> CdbgGraph {
    build_cdbg_with_contigs_ext::<K>(bank, &[], k, target_solid_cov, genome_size)
}

/// Builds a Compacted De Bruijn Graph (cDBG) from the `ReadBank` and optional prior contigs.
pub fn build_cdbg_with_contigs<K: KmerInt>(
    bank: &ReadBank,
    contigs: &[Vec<u8>],
    k: usize,
    target_solid_cov: Option<u8>,
) -> CdbgGraph {
    build_cdbg_with_contigs_ext::<K>(bank, contigs, k, target_solid_cov, None)
}

/// Builds a Compacted De Bruijn Graph (cDBG) from the `ReadBank`, optional prior contigs,
/// and calibrated genome size.
///
/// When `target_solid_cov` is `None`, `min_trans_cov(k)` is derived adaptively
/// from the read k-mer coverage histogram (`M1D-02` / `FB-AUD-009.1`). Passing
/// `Some(t)` respects the explicit caller/CLI override verbatim.
pub fn build_cdbg_with_contigs_ext<K: KmerInt>(
    bank: &ReadBank,
    contigs: &[Vec<u8>],
    k: usize,
    target_solid_cov: Option<u8>,
    genome_size: Option<u64>,
) -> CdbgGraph {
    let prior: Vec<PriorContig<'_>> = contigs
        .iter()
        .map(|c| PriorContig {
            seq: c.as_slice(),
            prior_cov: None,
        })
        .collect();
    build_cdbg_with_prior_contigs_ext::<K>(bank, &prior, k, target_solid_cov, genome_size, None)
}

/// Builds a Compacted De Bruijn Graph (cDBG) from the `ReadBank`, prior-stage
/// contigs with optional inherited coverage fallback, and calibrated genome size.
///
/// Prior-contig transitions are protected via explicit `prior_mask` /
/// `is_prior_contig` flags rather than synthetic `+100` coverage inflation.
///
/// M1R Repair 1 (CS-BS01/CS-SE01): `recount_bank` selects the `ReadBank` used
/// for linear endpoint witness recounting (measured read votes only; prior
/// contigs are never witnesses). `None` recounts against `bank` itself.
/// Multi-k callers pass the unfiltered `ReadBank` so junctions whose reads
/// were stripped from the filtered build bank by `filter_active_reads` keep
/// their true measured read support.
pub fn build_cdbg_with_prior_contigs_ext<K: KmerInt>(
    bank: &ReadBank,
    contigs: &[PriorContig<'_>],
    k: usize,
    target_solid_cov: Option<u8>,
    genome_size: Option<u64>,
    recount_bank: Option<&ReadBank>,
) -> CdbgGraph {
    build_cdbg_with_recount_config::<K>(
        bank,
        contigs,
        k,
        target_solid_cov,
        genome_size,
        RecountConfig::default(),
        recount_bank,
    )
    .0
}

fn build_cdbg_with_recount_config<K: KmerInt>(
    bank: &ReadBank,
    contigs: &[PriorContig<'_>],
    k: usize,
    target_solid_cov: Option<u8>,
    genome_size: Option<u64>,
    recount_cfg: RecountConfig,
    recount_bank: Option<&ReadBank>,
) -> (CdbgGraph, RecountStats) {
    let t_build = Instant::now();
    let rss_base = sample_proc_rss();
    let (mut shards, min_trans_cov) =
        accumulate_solid_shards_internal::<K>(bank, contigs, k, target_solid_cov, genome_size);
    let t_walk = Instant::now();

    // Steps 4 and 5 collect candidates with deterministic walk ordinals. Node
    // IDs are assigned only after the canonical sequence sort so shard walk
    // order cannot leak into the graph.
    let mut raw_unitigs: Vec<RawUnitig> = Vec::new();

    // 4. Compaction: Collect all boundary directed k-mers (in_deg != 1 || out_deg != 1)
    let mut boundary_nodes = Vec::new();
    for shard in &shards {
        for (&kmer, node) in shard.kmers().iter().zip(shard.nodes().iter()) {
            let fwd_out = (node.mask & 0x0F).count_ones() as u8;
            let fwd_in = ((node.mask >> 4) & 0x0F).count_ones() as u8;
            if fwd_in != 1 || fwd_out != 1 {
                boundary_nodes.push(DirKmer::new(kmer, false));
            }

            let rev_out = ((node.mask >> 4) & 0x0F).count_ones() as u8;
            let rev_in = (node.mask & 0x0F).count_ones() as u8;
            if rev_in != 1 || rev_out != 1 {
                boundary_nodes.push(DirKmer::new(kmer, true));
            }
        }
    }

    for u in boundary_nodes {
        let s_u = shard_idx(u.kmer);

        for b in 0..4u8 {
            let node_u = match shards[s_u].get(&u.kmer) {
                Some(&n) => n,
                None => break,
            };

            let u_out_mask = if !u.is_rc {
                node_u.mask & 0x0F
            } else {
                (node_u.mask >> 4) & 0x0F
            };
            let u_visited = if !u.is_rc {
                node_u.visited & 0x0F
            } else {
                (node_u.visited >> 4) & 0x0F
            };

            if (u_out_mask & (1 << b)) != 0 && (u_visited & (1 << b)) == 0 {
                let mut path_seq = u.kmer.to_ascii(k);
                if u.is_rc {
                    path_seq = reverse_complement_ascii(&path_seq);
                }
                let (ext, cov_acc, has_prior) = walk_linear_extension(&mut shards, k, u, b, true);
                path_seq.extend_from_slice(&ext);

                let final_seq = canonicalize_linear_seq(path_seq);
                let cov = cov_acc.mean().max(1.0);
                let ordinal = raw_unitigs.len();
                raw_unitigs.push(RawUnitig {
                    ordinal,
                    seq: final_seq,
                    cov,
                    is_circular: false,
                    is_prior_contig: has_prior,
                    closure_support: 0,
                });
            }
        }
    }

    // 5. Walk isolated circular components with directed (K, +) closure proof
    //    and rollback on failure.
    for s in 0..NUM_SHARDS {
        let kmers_in_shard: Vec<K> = shards[s].kmers().to_vec();
        for kmer in kmers_in_shard {
            if let Some((seq, cov, has_prior)) = probe_directed_cycle(&mut shards, kmer, k) {
                let ordinal = raw_unitigs.len();
                raw_unitigs.push(RawUnitig {
                    ordinal,
                    seq,
                    cov,
                    is_circular: true,
                    is_prior_contig: has_prior,
                    closure_support: 0,
                });
            }
        }
    }

    // 5b. Recover any representable linear paths left unvisited after failed
    //     circular closure probes (e.g., wrong-strand returns).
    walk_residual_linear(&mut shards, k, &mut raw_unitigs);

    tracing::debug!(
        "[BUILD_SPAN] k={} span={} ms={:.1}",
        k,
        "kmer_walk",
        t_walk.elapsed().as_secs_f64() * 1000.0
    );

    // 5c. Exact bounded endpoint-witness recounting WHILE `shards` are live:
    //     first qualify circular seams (opening failed circles to `L + k - 1`
    //     linear unitigs), then recount linear endpoint witnesses within the
    //     16 MiB cap and persist rows across `drop(shards)`.
    let t_recount = Instant::now();
    let mut recount_stats = RecountStats::default();
    qualify_circular_seams(
        &shards,
        bank,
        k,
        min_trans_cov,
        &mut raw_unitigs,
        recount_cfg,
        &mut recount_stats,
    );
    let evidence = recount_linear_endpoints(
        &shards,
        // M1R Repair 1 (CS-BS01/CS-SE01): recount linear endpoint witnesses
        // against the caller-selected recount bank (defaults to the build
        // `bank`). Multi-k passes the unfiltered `ReadBank` here so
        // junction-spanning reads stripped by `filter_active_reads` still
        // contribute their true measured read support.
        recount_bank.unwrap_or(bank),
        k,
        &raw_unitigs,
        recount_cfg,
        &mut recount_stats,
    );
    let recount_wall_ms = t_recount.elapsed().as_secs_f64() * 1000.0;
    eprintln!(
        "{}",
        format_recount_telemetry(k, raw_unitigs.len(), recount_stats, recount_wall_ms)
    );

    drop(shards);
    log_build_rss(k, "after_walk", rss_base);

    // Canonical sequence order is the node-ID order. Circular self-loops and
    // verified ordinary links are installed using exact measured read support.
    let t_overlap = Instant::now();
    let graph = finalize_and_link_unitigs(raw_unitigs, evidence, k, min_trans_cov);

    let overlap_ms = t_overlap.elapsed().as_secs_f64() * 1000.0;
    let total_ms = t_build.elapsed().as_secs_f64() * 1000.0;
    tracing::debug!(
        "[BUILD_SPAN] k={} span={} ms={:.1}",
        k,
        "kmer_overlap",
        overlap_ms
    );
    tracing::debug!(
        "[BUILD_SPAN] k={} span={} ms={:.1}",
        k,
        "build_total",
        total_ms
    );
    log_build_rss(k, "build_end", rss_base);
    trim_allocator();
    // Post-trim instantaneous RSS must not be logged as the whole-process peak.
    log_build_rss(k, "build_end_post_trim", rss_base);

    (graph, recount_stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::bitseq::{reverse_complement_ascii, ReadBank, ASCII_TO_2BIT};
    use crate::common::circular::{least_rotation_index, min_cyclic_rotation};
    use crate::common::kmer::KmerInt;
    use crate::common::sketch::splitmix64;
    use crate::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge};
    use crate::graph::simplify::{clip_tips_with_params, simplify_graph_with, SimplifyParams};
    use std::collections::{BTreeMap, BTreeSet};

    #[test]
    fn test_verification_gate_circular_repeat_compaction() {
        // Verification Gate for Phase 3:
        // Construct cDBG from simulated reads (with 1% random sequencing errors)
        // of a 10 kb circular sequence containing one 200 bp exact repeat:
        // Verify that singleton error k-mers are filtered out and the graph compacts into
        // exactly 3 unitigs (the repeat unitig with in-degree 2 / out-degree 2, plus 2 flanking unique unitigs).

        let k = 31;
        let repeat_len = 200;
        let flank1_len = 4800;
        let flank2_len = 4800;

        let alphabet = [b'A', b'C', b'G', b'T'];

        // Generate synthetic components using splitmix64
        let gen_seq = |seed: u64, len: usize| -> Vec<u8> {
            let mut buf = Vec::with_capacity(len);
            for i in 0..len {
                let r = splitmix64(seed + i as u64);
                buf.push(alphabet[(r % 4) as usize]);
            }
            buf
        };

        let repeat = gen_seq(0x1111_2222_3333_4444, repeat_len);
        let flank1 = gen_seq(0x5555_6666_7777_8888, flank1_len);
        let flank2 = gen_seq(0x9999_AAAA_BBBB_CCCC, flank2_len);

        // Circular genome: R -> F1 -> R -> F2 -> (circular loop back to R)
        let mut genome = Vec::new();
        genome.extend_from_slice(&repeat);
        genome.extend_from_slice(&flank1);
        genome.extend_from_slice(&repeat);
        genome.extend_from_slice(&flank2);

        let g_len = genome.len(); // 10,000 bp
        assert_eq!(g_len, 10_000);

        // Simulate 40x depth of 150bp reads with 1% random error
        let mut bank = ReadBank::new();
        let num_reads = (g_len * 40) / 150;

        let mut read_rng: u64 = 0xFEEDBEEF;
        for i in 0..num_reads {
            read_rng = splitmix64(read_rng + i as u64);
            let start = (read_rng as usize) % g_len;

            let mut read = Vec::with_capacity(150);
            for j in 0..150 {
                let base = genome[(start + j) % g_len];
                let err_roll = splitmix64(read_rng ^ (j as u64)) % 100;
                if err_roll == 0 {
                    let base_idx = match base {
                        b'A' => 0,
                        b'C' => 1,
                        b'G' => 2,
                        _ => 3,
                    };
                    let alt_offset = 1 + (splitmix64(read_rng + (j as u64) * 31) % 3) as usize;
                    let new_base = alphabet[(base_idx + alt_offset) % 4];
                    read.push(new_base);
                } else {
                    read.push(base);
                }
            }
            bank.merged_reads.push_seq(&read);
        }

        // Build cDBG with solid cutoff = 5 (filters errors while keeping 40x genome)
        let graph = build_cdbg::<u64>(&bank, k, Some(5));

        for (i, n) in graph.nodes.iter().enumerate() {
            eprintln!("node {} len {} circular={}", i, n.seq_len, n.is_circular);
        }

        // Assert that exactly 3 unitigs are produced!
        assert_eq!(
            graph.num_active_nodes(),
            3,
            "cDBG must compact into exactly 3 unitigs: repeat + 2 flanking regions. Found {}",
            graph.num_active_nodes()
        );
    }

    fn expected_prefix16(seq: &[u8]) -> u16 {
        let k = seq.len();
        let take = k.min(8);
        let mut val: u16 = 0;
        for &b in &seq[..take] {
            val = (val << 2) | (ASCII_TO_2BIT[b as usize] as u16);
        }
        if k < 8 {
            val <<= 2 * (8 - k);
        }
        val
    }

    fn random_seqs(k: usize, n: usize, seed: u64) -> Vec<Vec<u8>> {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut seqs = Vec::with_capacity(n);
        let mut seen = std::collections::BTreeSet::new();
        let mut state = seed;
        let mut guard = 0usize;
        while seqs.len() < n && guard < n * 40 + 100 {
            guard += 1;
            let mut seq = vec![b'A'; k];
            for i in 0..k {
                state = splitmix64(state.wrapping_add(i as u64 + 1));
                seq[i] = alphabet[(state % 4) as usize];
            }
            if seen.insert(seq.clone()) {
                seqs.push(seq);
            }
        }
        assert_eq!(seqs.len(), n, "failed to sample {n} distinct {k}-mers");
        seqs
    }

    fn shared_prefix_seqs(k: usize, groups: usize, per_group: usize) -> Vec<Vec<u8>> {
        assert!(k > 8, "shared 8-base prefixes need k > 8");
        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut seqs = Vec::new();
        for g in 0..groups {
            let mut prefix = [b'A'; 8];
            let mut x = g + 1;
            for slot in &mut prefix {
                *slot = alphabet[x % 4];
                x /= 4;
            }
            for p in 0..per_group {
                let mut seq = vec![b'T'; k];
                seq[..8].copy_from_slice(&prefix);
                let mut tail = p;
                for i in (8..k).rev() {
                    seq[i] = alphabet[tail % 4];
                    tail /= 4;
                }
                seqs.push(seq);
            }
        }
        seqs.sort();
        seqs.dedup();
        seqs
    }

    fn mixed_seqs(k: usize, extra: usize, seed: u64) -> Vec<Vec<u8>> {
        let mut seqs = shared_prefix_seqs(k, 8, 4);
        seqs.extend(random_seqs(k, extra, seed));
        seqs.sort();
        seqs.dedup();
        seqs
    }

    fn check_prefix_shard<K: KmerInt>(k: usize, seqs: &[Vec<u8>]) {
        assert!(seqs.len() > 4, "k={k} needs keys to hold out");
        let mut seqs = seqs.to_vec();
        seqs.sort();
        seqs.dedup();
        let absent_b = seqs.pop().unwrap();
        let absent_a = seqs.pop().unwrap();
        let absent = [absent_a, absent_b];

        for seq in seqs.iter().chain(absent.iter()) {
            assert_eq!(seq.len(), k);
            let key = K::from_ascii(seq);
            assert_eq!(
                key.prefix16(k),
                expected_prefix16(seq),
                "prefix16 mismatch at k={k}"
            );
            assert_eq!(kmer_prefix16(&key, k), key.prefix16(k));
        }

        let mut keys: Vec<K> = seqs.iter().map(|seq| K::from_ascii(seq)).collect();
        keys.sort();
        keys.dedup();
        for pair in keys.windows(2) {
            assert!(pair[0] <= pair[1]);
            assert!(pair[0].prefix16(k) <= pair[1].prefix16(k));
        }

        let nodes: Vec<SolidKmerNode> = (0..keys.len())
            .map(|i| SolidKmerNode {
                cov: i as u16,
                mask: 0x11,
                visited: 0,
                is_prior: false,
            })
            .collect();
        let mut shard = SortedSolidKmerShard::from_sorted(keys.clone(), nodes, k);
        assert_eq!(shard.k(), k);
        assert_eq!(shard.len(), keys.len());
        assert_eq!(shard.prefix_index().len(), 65537);
        assert_eq!(shard.prefix_index()[65536] as usize, shard.len());
        assert!(shard.prefix_index().windows(2).all(|w| w[0] <= w[1]));

        let mut saw_multi = false;
        for p in 0..65536usize {
            let start = shard.prefix_index()[p] as usize;
            let end = shard.prefix_index()[p + 1] as usize;
            if end - start >= 2 {
                saw_multi = true;
            }
            if k <= 8 {
                assert!(end - start <= 1, "k={k} prefixes must be unique");
            }
            for key in &shard.kmers()[start..end] {
                assert_eq!(key.prefix16(k) as usize, p);
            }
        }
        if k > 8 {
            assert!(saw_multi, "k={k} should share a 16-bit prefix");
        }

        for (i, key) in shard.kmers().iter().enumerate() {
            let p = key.prefix16(k) as usize;
            let start = shard.prefix_index()[p] as usize;
            let end = shard.prefix_index()[p + 1] as usize;
            let rel = shard.kmers()[start..end].binary_search(key).unwrap();
            assert_eq!(start + rel, i);
            assert_eq!(shard.get(key).unwrap().cov as usize, i);
            assert_eq!(shard.kmers().binary_search(key).unwrap(), i);
        }

        let first = shard.kmers()[0];
        shard.get_mut(&first).unwrap().visited = 0xA5;
        shard.get_mut(&first).unwrap().mask = 0x3C;
        assert_eq!(shard.get(&first).unwrap().visited, 0xA5);
        assert_eq!(shard.get(&first).unwrap().mask, 0x3C);
        if shard.len() > 1 {
            assert_eq!(shard.get(&shard.kmers()[1]).unwrap().visited, 0);
        }

        for seq in &absent {
            let key = K::from_ascii(seq);
            assert!(shard.get(&key).is_none(), "absent key must miss at k={k}");
            assert!(
                shard.get_mut(&key).is_none(),
                "absent key must miss get_mut at k={k}"
            );
            let p = key.prefix16(k) as usize;
            let start = shard.prefix_index()[p] as usize;
            let end = shard.prefix_index()[p + 1] as usize;
            assert!(shard.kmers()[start..end].binary_search(&key).is_err());
        }
    }

    #[test]
    fn test_prefix_index_lookup_small_and_large_k() {
        let mut empty = SortedSolidKmerShard::<u64>::from_sorted(Vec::new(), Vec::new(), 31);
        assert!(empty.is_empty());
        assert_eq!(empty.k(), 31);
        assert_eq!(empty.prefix_index().len(), 65537);
        assert!(empty.prefix_index().iter().all(|&i| i == 0));
        assert!(empty.get(&0u64).is_none());
        assert!(empty.get_mut(&0u64).is_none());

        check_prefix_shard::<u64>(4, &random_seqs(4, 80, 1));
        check_prefix_shard::<u64>(8, &random_seqs(8, 120, 2));
        check_prefix_shard::<u64>(9, &mixed_seqs(9, 40, 3));
        check_prefix_shard::<u64>(31, &mixed_seqs(31, 50, 4));

        check_prefix_shard::<u128>(5, &random_seqs(5, 60, 5));
        check_prefix_shard::<u128>(33, &mixed_seqs(33, 36, 6));
        check_prefix_shard::<u128>(63, &mixed_seqs(63, 24, 7));

        check_prefix_shard::<[u64; 4]>(7, &random_seqs(7, 50, 8));
        check_prefix_shard::<[u64; 4]>(65, &mixed_seqs(65, 24, 9));
        check_prefix_shard::<[u64; 4]>(97, &mixed_seqs(97, 16, 10));
        check_prefix_shard::<[u64; 4]>(127, &mixed_seqs(127, 12, 11));

        let seq31 = &random_seqs(31, 1, 31)[0];
        let k31 = <u64 as KmerInt>::from_ascii(seq31);
        assert_eq!(k31.prefix16(31), (k31 >> (2 * 31 - 16)) as u16);
        assert_eq!(k31.prefix16(31), expected_prefix16(seq31));

        let seq63 = &random_seqs(63, 1, 63)[0];
        let k63 = <u128 as KmerInt>::from_ascii(seq63);
        assert_eq!(k63.prefix16(63), (k63 >> (2 * 63 - 16)) as u16);
        assert_eq!(k63.prefix16(63), expected_prefix16(seq63));
    }

    fn independent_linear_canonical(seq: &[u8]) -> Vec<u8> {
        let rc = reverse_complement_ascii(seq);
        if rc.as_slice() < seq {
            rc
        } else {
            seq.to_vec()
        }
    }

    fn tile_reads(seq: &[u8], read_len: usize) -> Vec<Vec<u8>> {
        let mut reads = Vec::new();
        if seq.len() < read_len {
            return reads;
        }
        for start in 0..=(seq.len() - read_len) {
            reads.push(seq[start..start + read_len].to_vec());
        }
        reads
    }

    fn shuffle_reads(reads: &mut [Vec<u8>], seed: u64) {
        let mut state = seed;
        for i in (1..reads.len()).rev() {
            state = splitmix64(state);
            let j = (state as usize) % (i + 1);
            reads.swap(i, j);
        }
    }

    fn disjoint_linear_sequences(k: usize, n_seq: usize, len: usize) -> Vec<Vec<u8>> {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut used = std::collections::BTreeSet::new();
        let mut seqs: Vec<Vec<u8>> = Vec::new();
        let mut seed = 0xC0FFEE_u64;
        let mut attempts = 0u32;
        while seqs.len() < n_seq {
            attempts += 1;
            assert!(
                attempts < 20_000,
                "could not draw disjoint linear sequences"
            );
            seed = splitmix64(seed);
            let mut seq = Vec::with_capacity(len);
            let mut state = seed;
            for _ in 0..len {
                state = splitmix64(state);
                seq.push(alphabet[(state % 4) as usize]);
            }
            let kmers: Vec<Vec<u8>> = seq.windows(k).map(|w| w.to_vec()).collect();
            let mut local = std::collections::BTreeSet::new();
            if !kmers.iter().all(|kmer| local.insert(kmer.clone())) {
                continue;
            }
            if kmers.iter().any(|kmer| used.contains(kmer)) {
                continue;
            }
            let can = independent_linear_canonical(&seq);
            if seqs
                .iter()
                .any(|other| independent_linear_canonical(other) == can)
            {
                continue;
            }
            for kmer in kmers {
                used.insert(kmer);
            }
            seqs.push(seq);
        }
        seqs
    }

    fn graph_snapshot(
        graph: &CdbgGraph,
    ) -> Vec<(
        Vec<u8>,
        u32,
        bool,
        Vec<(u32, bool, u8, u32)>,
        Vec<(u32, bool, u8, u32)>,
    )> {
        (0..graph.nodes.len())
            .map(|i| {
                let node = &graph.nodes[i];
                assert_eq!(node.id, i as u32);
                let seq = graph.get_unitig_seq(node.id);
                let pack = |edges: &[_]| {
                    edges
                        .iter()
                        .map(|e: &GraphEdge| {
                            (e.target.id(), e.target.is_rc(), e.overlap_k, e.support)
                        })
                        .collect::<Vec<_>>()
                };
                (
                    seq,
                    node.kmer_cov.to_bits(),
                    node.is_circular,
                    pack(&node.edges_fwd),
                    pack(&node.edges_rev),
                )
            })
            .collect()
    }

    fn assemble_reads(reads: &[Vec<u8>], k: usize) -> CdbgGraph {
        let mut bank = ReadBank::new();
        for read in reads {
            bank.merged_reads.push_seq(read);
            bank.merged_reads.push_seq(read);
        }
        build_cdbg::<u64>(&bank, k, Some(2))
    }

    #[test]
    fn test_canonical_unitig_ids_stable_across_shuffled_inputs() {
        let k = 21usize;
        let molecules = disjoint_linear_sequences(k, 3, 100);
        let mut expected: Vec<Vec<u8>> = molecules
            .iter()
            .map(|seq| independent_linear_canonical(seq))
            .collect();
        expected.sort();
        assert!(expected.windows(2).all(|w| w[0] < w[1]));

        let mut reads = Vec::new();
        for seq in &molecules {
            reads.extend(tile_reads(seq, 60));
        }

        let original = assemble_reads(&reads, k);
        let seqs: Vec<Vec<u8>> = (0..original.nodes.len() as u32)
            .map(|id| original.get_unitig_seq(id))
            .collect();
        assert_eq!(
            seqs, expected,
            "node IDs must follow canonical unitig sequence order"
        );
        assert!(original.nodes.iter().all(|node| !node.is_circular));
        let baseline = graph_snapshot(&original);

        for seed in [0x1111_u64, 0xABCD_2222, 0x7777_3333] {
            let mut shuffled = reads.clone();
            shuffle_reads(&mut shuffled, seed);
            let graph = assemble_reads(&shuffled, k);
            assert_eq!(
                graph_snapshot(&graph),
                baseline,
                "shuffled read order changed canonical unitig IDs or edges"
            );
        }
    }

    fn brute_min_rotation(seq: &[u8]) -> Vec<u8> {
        let n = seq.len();
        if n == 0 {
            return Vec::new();
        }
        let mut best = seq.to_vec();
        for i in 1..n {
            let mut rot = Vec::with_capacity(n);
            rot.extend_from_slice(&seq[i..]);
            rot.extend_from_slice(&seq[..i]);
            if rot < best {
                best = rot;
            }
        }
        best
    }

    fn brute_canonical_circular(seq: &[u8]) -> Vec<u8> {
        let fwd = brute_min_rotation(seq);
        let rev = brute_min_rotation(&reverse_complement_ascii(seq));
        if rev < fwd {
            rev
        } else {
            fwd
        }
    }

    fn for_each_dna(len: usize, mut visit: impl FnMut(&[u8])) {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut buf = vec![b'A'; len];
        fn rec(buf: &mut [u8], i: usize, alphabet: &[u8; 4], visit: &mut impl FnMut(&[u8])) {
            if i == buf.len() {
                visit(buf);
                return;
            }
            for &base in alphabet {
                buf[i] = base;
                rec(buf, i + 1, alphabet, visit);
            }
        }
        rec(&mut buf, 0, &alphabet, &mut visit);
    }

    fn repeat_free_circle(k: usize, len: usize, seed: u64) -> Vec<u8> {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut state = seed;
        for _attempt in 0..200 {
            state = splitmix64(state);
            let mut seq = Vec::with_capacity(len);
            let mut draw = state;
            for _ in 0..len {
                draw = splitmix64(draw);
                seq.push(alphabet[(draw % 4) as usize]);
            }
            let mut kmers = Vec::with_capacity(len);
            for i in 0..len {
                let mut kmer = Vec::with_capacity(k);
                for j in 0..k {
                    kmer.push(seq[(i + j) % len]);
                }
                kmers.push(kmer);
            }
            kmers.sort();
            let n = kmers.len();
            kmers.dedup();
            if kmers.len() == n {
                return seq;
            }
        }
        panic!("failed to draw a repeat-free circular sequence");
    }

    fn assemble_circle(genome: &[u8], k: usize) -> CdbgGraph {
        let read_len = k + 20;
        let mut bank = ReadBank::new();
        for start in 0..genome.len() {
            let mut read = Vec::with_capacity(read_len);
            for j in 0..read_len {
                read.push(genome[(start + j) % genome.len()]);
            }
            bank.merged_reads.push_seq(&read);
        }
        build_cdbg::<u64>(&bank, k, Some(2))
    }

    #[test]
    fn test_circular_unitig_minimal_rotation_normalization() {
        assert_eq!(canonicalize_circular_seq(b"CGTTTAAA"), b"AAACGTTT".to_vec());
        assert_eq!(brute_canonical_circular(b"CGTTTAAA"), b"AAACGTTT".to_vec());
        assert_eq!(least_rotation_index(b"CGTTTAAA"), 5);

        for len in 1..=5 {
            for_each_dna(len, |seq| {
                assert_eq!(min_cyclic_rotation(seq), brute_min_rotation(seq));
                assert_eq!(
                    canonicalize_circular_seq(seq),
                    brute_canonical_circular(seq)
                );
            });
        }
        for i in 0..40u64 {
            let seq = random_seqs(30 + (i as usize % 20), 1, 0x5100 + i)
                .pop()
                .unwrap();
            assert_eq!(min_cyclic_rotation(&seq), brute_min_rotation(&seq));
            assert_eq!(
                canonicalize_circular_seq(&seq),
                brute_canonical_circular(&seq)
            );
        }

        let k = 11usize;
        for seed in [0x41_u64, 0x42, 0x43, 0x44, 0x45] {
            let genome = repeat_free_circle(k, 48, seed);
            let expected = brute_canonical_circular(&genome);
            let graph = assemble_circle(&genome, k);
            assert_eq!(
                graph.nodes.len(),
                1,
                "repeat-free circle must compact to one unitig, seed={seed}"
            );
            let node = &graph.nodes[0];
            assert_eq!(node.id, 0);
            assert!(node.is_circular);
            let seq = graph.get_unitig_seq(0);
            assert_eq!(
                seq, expected,
                "circular unitig must use the canonical rotation, seed={seed}"
            );
            assert_eq!(seq, brute_min_rotation(&seq));
            let self_dir = DirUnitigId::new(0, false);
            assert!(
                node.edges_fwd.iter().any(|edge| edge.target == self_dir),
                "circular unitig must carry the forward self-loop"
            );
        }
    }

    fn with_threads<T: Send>(threads: usize, body: impl FnOnce() -> T + Send) -> T {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(body)
    }

    // ------------------------------------------------------------------
    // M1B-01 (FB-AUD-003.2): non-ACGT k-mer windows never reach the
    // CMS / solid-transition set.
    // ------------------------------------------------------------------

    #[test]
    fn test_m1b_prior_contig_n_windows_never_reach_solid_set() {
        // A prior contig whose every k-mer window crosses an ambiguous base
        // must contribute zero k-mers. With the pre-M1B N -> A aliasing the
        // contig degenerated into a pure A-run and manufactured a solid
        // A-homopolymer circular unitig.
        let k = 31;
        let reference = dna_seq(300, 0x3C_0001);
        let mut bank = ReadBank::new();
        // Tile the full 300 bp reference inclusively at >= 2x depth everywhere
        // (including the terminal bases) so `min_cov = Some(2)` retains the
        // complete 300 bp clean unitig.
        for _ in 0..2 {
            for start in (0..=reference.len() - 100).step_by(5) {
                bank.merged_reads.push_seq(&reference[start..start + 100]);
            }
        }

        let mut n_contig = vec![b'A'; 30];
        n_contig.push(b'N');
        n_contig.extend_from_slice(&[b'A'; 30]);

        let graph = build_cdbg_with_contigs::<u64>(&bank, &[n_contig], k, Some(2));

        let is_homopolymer = |seq: &[u8]| !seq.is_empty() && seq.iter().all(|&b| b == seq[0]);
        assert!(
            is_homopolymer(b"A"),
            "predicate must catch 1-base bare homopolymer cycles (e.g., A^k self-loop)"
        );
        let active: Vec<Vec<u8>> = graph
            .nodes
            .iter()
            .filter(|n| !n.is_deleted)
            .map(|n| graph.get_unitig_seq(n.id))
            .collect();
        assert!(
            !active.is_empty(),
            "clean reads must still produce unitigs (non-vacuous)"
        );
        for seq in &active {
            assert!(
                !is_homopolymer(seq),
                "spurious homopolymer unitig formed: {}",
                String::from_utf8_lossy(seq)
            );
            assert!(!seq.contains(&b'N'), "ambiguous base leaked into a unitig");
        }
        assert_eq!(
            active.len(),
            1,
            "only the clean reference unitig must exist (no spurious homopolymer cycle)"
        );
        assert!(
            active.iter().any(|seq| seq.len() >= 300),
            "the clean reference unitig must survive"
        );
    }

    #[test]
    fn test_m1b_n_free_clean_reads_unaffected_by_window_guards() {
        // Rollback guard: for ACGT-only reads the guarded iterators admit
        // exactly the same windows as before (a tiled circle still compacts
        // to one bare circular unitig of the full period).
        let k = 21;
        let circle = dna_seq(400, 0x3C_0002);
        let doubled: Vec<u8> = circle.iter().chain(circle.iter()).cloned().collect();
        let mut bank = ReadBank::new();
        for start in 0..circle.len() {
            bank.merged_reads.push_seq(&doubled[start..start + 100]);
        }
        let graph = build_cdbg::<u64>(&bank, k, Some(2));
        assert_eq!(graph.nodes.len(), 1, "pure circle must stay one unitig");
        assert!(graph.nodes[0].is_circular);
        assert_eq!(graph.nodes[0].seq_len, 400);
        assert_eq!(graph.get_unitig_seq(0).len(), 400);
    }

    fn dna_seq(len: usize, seed: u64) -> Vec<u8> {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut state = seed;
        let mut seq = vec![b'A'; len];
        for base in &mut seq {
            state = splitmix64(state);
            *base = alphabet[(state % 4) as usize];
        }
        seq
    }

    fn payload_vectors<K: KmerInt>(shards: &[SortedSolidKmerShard<K>]) -> Vec<Vec<(K, u16, u8)>> {
        assert_eq!(shards.len(), NUM_SHARDS);
        shards
            .iter()
            .enumerate()
            .map(|(s, shard)| {
                assert_eq!(shard.prefix_index().len(), 65_537);
                assert_eq!(shard.prefix_index()[65536] as usize, shard.len());
                assert!(shard.prefix_index().windows(2).all(|w| w[0] <= w[1]));
                if shard.is_empty() {
                    assert!(shard.prefix_index().iter().all(|&i| i == 0));
                }
                let mut rows = Vec::with_capacity(shard.len());
                for (i, (kmer, node)) in shard.kmers().iter().zip(shard.nodes().iter()).enumerate()
                {
                    assert_eq!(node.visited, 0);
                    assert_ne!(node.mask, 0);
                    assert_eq!(shard_idx(*kmer), s);
                    let p = kmer.prefix16(shard.k()) as usize;
                    let start = shard.prefix_index()[p] as usize;
                    let end = shard.prefix_index()[p + 1] as usize;
                    assert!(start <= i && i < end, "prefix directory missed a key");
                    rows.push((*kmer, node.cov, node.mask));
                }
                assert!(rows.windows(2).all(|w| w[0].0 < w[1].0));
                rows
            })
            .collect()
    }

    fn oracle_records<K: KmerInt>(
        events: &[(K, u8)],
        priors: &[(K, u8)],
        min_trans: u16,
    ) -> Vec<Vec<(K, u16, u8)>> {
        let mut cov: BTreeMap<K, u32> = BTreeMap::new();
        let mut lanes: BTreeMap<K, [u32; 8]> = BTreeMap::new();
        let mut prior_masks: BTreeMap<K, u8> = BTreeMap::new();
        for &(kmer, edge) in events {
            *cov.entry(kmer).or_insert(0) += 1;
            lanes.entry(kmer).or_default()[edge as usize] += 1;
        }
        for &(kmer, edge) in priors {
            cov.entry(kmer).or_insert(0);
            *prior_masks.entry(kmer).or_insert(0) |= 1 << edge;
        }
        let mut shards = vec![Vec::new(); NUM_SHARDS];
        for (kmer, total_cov) in cov {
            let counts = lanes.remove(&kmer).unwrap_or([0; 8]);
            let mut mask = prior_masks.remove(&kmer).unwrap_or(0);
            for e in 0..8 {
                let saturated = std::cmp::min(counts[e], u16::MAX as u32) as u16;
                if saturated >= min_trans {
                    mask |= 1 << e;
                }
            }
            if mask == 0 {
                continue;
            }
            let c_sat = std::cmp::min(total_cov, u16::MAX as u32) as u16;
            let final_cov = if c_sat > 0 { (c_sat / 2).max(1) } else { 1 };
            shards[shard_idx(kmer)].push((kmer, final_cov, mask));
        }
        for shard in &mut shards {
            shard.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        }
        shards
    }

    fn stream_events<K: KmerInt>(
        k: usize,
        threads: usize,
        events: &[(K, u8)],
        priors: &[(K, u8)],
        drain_every: Option<usize>,
        min_trans: u16,
        block_len: Option<usize>,
    ) -> Vec<Vec<(K, u16, u8)>> {
        stream_events_with_hint(
            k,
            threads,
            events,
            priors,
            drain_every,
            min_trans,
            block_len,
            64,
        )
    }

    fn stream_events_with_hint<K: KmerInt>(
        k: usize,
        threads: usize,
        events: &[(K, u8)],
        priors: &[(K, u8)],
        drain_every: Option<usize>,
        min_trans: u16,
        block_len: Option<usize>,
        hint: usize,
    ) -> Vec<Vec<(K, u16, u8)>> {
        with_threads(threads, || {
            let owners = broadcast_aggregate_with(k, hint, block_len, |owners, worker| {
                for &(kmer, edge) in priors {
                    worker.observe_prior(owners, kmer, edge, 0);
                }
                let mut seen = 0usize;
                for (i, &(kmer, edge)) in events.iter().enumerate() {
                    if i % worker.workers == worker.me {
                        worker.observe(owners, kmer, edge);
                        seen += 1;
                        if let Some(step) = drain_every {
                            if step > 0 && seen % step == 0 {
                                worker.drain_owned(owners);
                            }
                        }
                    }
                }
            });
            payload_vectors(&freeze_owners(owners, k, min_trans))
        })
    }

    fn distinct_kmers<K: KmerInt>(k: usize, n: usize, seed: u64, skip: &BTreeSet<K>) -> Vec<K> {
        let mut out = Vec::with_capacity(n);
        let mut seen = skip.clone();
        let mut state = seed;
        let mut guard = 0usize;
        while out.len() < n {
            guard += 1;
            assert!(guard < n * 50 + 1000, "failed to draw distinct k-mers");
            state = splitmix64(state);
            let key = K::from_ascii(&dna_seq(k, state));
            if seen.insert(key) {
                out.push(key);
            }
        }
        out
    }

    fn reference_solid_shards<K: KmerInt>(
        bank: &ReadBank,
        contigs: &[Vec<u8>],
        k: usize,
        target_solid_cov: Option<u8>,
        genome_size: Option<u64>,
    ) -> Vec<SortedSolidKmerShard<K>> {
        let est_g = if let Some(g) = genome_size {
            g.max(50_000)
        } else {
            (bank.total_bases() as u64 / 60).max(50_000)
        };
        let cms = CountMinSketch::for_genome_size(est_g);
        let arenas = [&bank.merged_reads, &bank.pe_forward, &bank.pe_reverse];
        for arena in arenas {
            let mut buf = Vec::with_capacity(300);
            for id in 0..arena.len() as u32 {
                if (arena.get_len(id) as usize) < k {
                    continue;
                }
                arena.extract_ascii_into(id, &mut buf);
                let seq = &buf[..];
                let mut fwd = K::from_ascii(&seq[0..k]);
                let mut rev = fwd.rev_comp(k);
                let can = if rev < fwd { rev } else { fwd };
                cms.add(can.to_u64());
                for i in k..seq.len() {
                    let base = ASCII_TO_2BIT[seq[i] as usize];
                    let (next_fwd, next_rev) = K::roll_next(fwd, rev, base, k);
                    fwd = next_fwd;
                    rev = next_rev;
                    let can = if rev < fwd { rev } else { fwd };
                    cms.add(can.to_u64());
                }
            }
        }
        let (t_solid, min_trans_cov) = if let Some(t) = target_solid_cov {
            // M1R Repair 1: mirror production - explicit `min_trans_cov`
            // overrides keep pair admission on the solid floor (2) instead
            // of the override value.
            (ADAPTIVE_MIN_TRANS_COV_FLOOR as u8, t as u16)
        } else {
            let est = estimate_adaptive_min_trans_cov::<K>(bank, k);
            // M1R: mirror production - pair admission stays on the solid
            // floor instead of tracking the adaptive `min_trans_cov`.
            (ADAPTIVE_MIN_TRANS_COV_FLOOR as u8, est.min_trans_cov)
        };
        let cms_prior_reps = (min_trans_cov as u8).min(15).max(t_solid).min(15);
        for c in contigs {
            if c.len() < k {
                continue;
            }
            let mut fwd = K::from_ascii(&c[0..k]);
            let mut rev = fwd.rev_comp(k);
            let can = if rev < fwd { rev } else { fwd };
            for _ in 0..cms_prior_reps {
                cms.add(can.to_u64());
            }
            for i in k..c.len() {
                let base = ASCII_TO_2BIT[c[i] as usize];
                let (next_fwd, next_rev) = K::roll_next(fwd, rev, base, k);
                fwd = next_fwd;
                rev = next_rev;
                let can = if rev < fwd { rev } else { fwd };
                for _ in 0..cms_prior_reps {
                    cms.add(can.to_u64());
                }
            }
        }

        let mut acc: FxHashMap<K, KmerAcc> = FxHashMap::default();
        for c in contigs {
            if c.len() < k + 1 {
                continue;
            }
            let mut u_fwd = K::from_ascii(&c[0..k]);
            let mut u_rev = u_fwd.rev_comp(k);
            let (mut u_can, mut u_rc) = if u_rev < u_fwd {
                (u_rev, true)
            } else {
                (u_fwd, false)
            };
            for i in 0..=(c.len() - k - 1) {
                let base = ASCII_TO_2BIT[c[i + k] as usize];
                let (v_fwd, v_rev) = K::roll_next(u_fwd, u_rev, base, k);
                let (v_can, v_rc) = if v_rev < v_fwd {
                    (v_rev, true)
                } else {
                    (v_fwd, false)
                };
                let edge_u = if !u_rc { base } else { base + 4 };
                apply_prior(&mut acc, u_can, edge_u, 0);
                let pred = ASCII_TO_2BIT[c[i] as usize];
                let rc_p = 3 - pred;
                let edge_v = if !v_rc { rc_p + 4 } else { rc_p };
                apply_prior(&mut acc, v_can, edge_v, 0);
                u_fwd = v_fwd;
                u_rev = v_rev;
                u_can = v_can;
                u_rc = v_rc;
            }
        }
        for arena in arenas {
            let mut buf = Vec::with_capacity(300);
            for id in 0..arena.len() as u32 {
                if (arena.get_len(id) as usize) < k + 1 {
                    continue;
                }
                arena.extract_ascii_into(id, &mut buf);
                let seq = &buf[..];
                let mut u_fwd = K::from_ascii(&seq[0..k]);
                let mut u_rev = u_fwd.rev_comp(k);
                let (mut u_can, mut u_rc) = if u_rev < u_fwd {
                    (u_rev, true)
                } else {
                    (u_fwd, false)
                };
                let mut u_cnt = cms.estimate(u_can.to_u64());
                for i in 0..=(seq.len() - k - 1) {
                    let base = ASCII_TO_2BIT[seq[i + k] as usize];
                    let (v_fwd, v_rev) = K::roll_next(u_fwd, u_rev, base, k);
                    let (v_can, v_rc) = if v_rev < v_fwd {
                        (v_rev, true)
                    } else {
                        (v_fwd, false)
                    };
                    let v_cnt = cms.estimate(v_can.to_u64());
                    if u_cnt >= t_solid && v_cnt >= t_solid {
                        let edge_u = if !u_rc { base } else { base + 4 };
                        apply_acc(&mut acc, u_can, edge_u, 1, 1);
                        let pred = ASCII_TO_2BIT[seq[i] as usize];
                        let rc_p = 3 - pred;
                        let edge_v = if !v_rc { rc_p + 4 } else { rc_p };
                        apply_acc(&mut acc, v_can, edge_v, 1, 1);
                    }
                    u_fwd = v_fwd;
                    u_rev = v_rev;
                    u_can = v_can;
                    u_rc = v_rc;
                    u_cnt = v_cnt;
                }
            }
        }

        let mut bags: Vec<Vec<(K, KmerAcc)>> = (0..NUM_SHARDS).map(|_| Vec::new()).collect();
        for (kmer, rec) in acc {
            bags[shard_idx(kmer)].push((kmer, rec));
        }
        bags.into_iter()
            .map(|bag| {
                let mut entries: Vec<(K, SolidKmerNode)> = Vec::with_capacity(bag.len());
                for (kmer, rec) in bag {
                    if let Some(node) = solid_node_from_acc(&rec, min_trans_cov) {
                        entries.push((kmer, node));
                    }
                }
                entries.sort_unstable_by(|a, b| a.0.cmp(&b.0));
                let (kmers, nodes): (Vec<K>, Vec<SolidKmerNode>) = entries.into_iter().unzip();
                SortedSolidKmerShard::from_sorted(kmers, nodes, k)
            })
            .collect()
    }

    fn fill_bank(reads: &[Vec<u8>], copies: usize) -> ReadBank {
        let mut bank = ReadBank::new();
        for (i, read) in reads.iter().enumerate() {
            for _ in 0..copies {
                match i % 3 {
                    0 => {
                        bank.merged_reads.push_seq(read);
                    }
                    1 => {
                        bank.pe_forward.push_seq(read);
                    }
                    _ => {
                        bank.pe_reverse.push_seq(read);
                    }
                }
            }
        }
        bank
    }

    #[test]
    fn test_endpoint_edges_match_historical_formula() {
        for u_rc in [false, true] {
            for v_rc in [false, true] {
                for base in 0..4u8 {
                    for pred in 0..4u8 {
                        let edges = endpoint_edges(1u64, u_rc, 2u64, v_rc, base, pred);
                        let edge_u = if !u_rc { base } else { base + 4 };
                        let rc_p = 3 - pred;
                        let edge_v = if !v_rc { rc_p + 4 } else { rc_p };
                        assert_eq!(edges, [(1u64, edge_u), (2u64, edge_v)]);
                    }
                }
            }
        }
    }

    #[test]
    fn test_bucket_of_is_prefix16_high_bits() {
        let seq = dna_seq(31, 0xBEEF);
        let kmer = <u64 as KmerInt>::from_ascii(&seq);
        assert_eq!(
            bucket_of(kmer, 31),
            (kmer.prefix16(31) as usize) >> (16 - PREFIX_BITS)
        );
        assert!(bucket_of(kmer, 31) < NUM_BUCKETS);
    }

    fn assert_counter_matches_reference<K: KmerInt>(k: usize, salt: u64) {
        let min_trans = 3u16;
        let mut reserved = BTreeSet::new();
        let specials = distinct_kmers::<K>(k, 6, salt, &reserved);
        for key in &specials {
            reserved.insert(*key);
        }
        let randoms = distinct_kmers::<K>(k, 24, salt ^ 0xA5A5, &reserved);
        let saturate = specials[0];
        let exact = specials[1];
        let dropped = specials[2];
        let kept3 = specials[3];
        let prior_only = specials[4];
        let two_lane = specials[5];
        let sat_edge = 1u8;
        let exact_edge = 4u8;
        let drop_edge = 2u8;
        let keep_edge = 6u8;

        let mut events = Vec::new();
        for _ in 0..70_000 {
            events.push((saturate, sat_edge));
        }
        for _ in 0..7_168 {
            events.push((exact, exact_edge));
        }
        events.push((dropped, drop_edge));
        events.push((dropped, drop_edge));
        for _ in 0..3 {
            events.push((kept3, keep_edge));
        }
        events.push((two_lane, 1));
        events.push((two_lane, 1));
        for (i, key) in randoms.iter().enumerate() {
            let edge = (i % 8) as u8;
            for _ in 0..5 {
                events.push((*key, edge));
            }
        }
        let priors = vec![
            (saturate, sat_edge),
            (exact, exact_edge),
            (prior_only, 0),
            (two_lane, 0),
        ];
        let expected = oracle_records::<K>(&events, &priors, min_trans);
        let expect_one = |rows: &Vec<Vec<(K, u16, u8)>>, key: K| -> (u16, u8) {
            let mut found = None;
            for shard in rows {
                for &(cand, cov, mask) in shard {
                    if cand == key {
                        assert!(found.is_none(), "key landed in two shards");
                        found = Some((cov, mask));
                    }
                }
            }
            found.expect("key missing from frozen table")
        };
        assert_eq!(
            expect_one(&expected, saturate),
            (u16::MAX / 2, 1 << sat_edge)
        );
        assert_eq!(
            expect_one(&expected, exact),
            (7_168u16 / 2, 1 << exact_edge)
        );
        assert!(expected.iter().flatten().all(|&(key, _, _)| key != dropped));
        assert_eq!(
            expect_one(&expected, kept3),
            ((3u16 / 2).max(1), 1 << keep_edge)
        );
        assert_eq!(expect_one(&expected, prior_only), (1, 1 << 0));
        assert_eq!(expect_one(&expected, two_lane), (1, 1 << 0));

        let mut reversed = events.clone();
        reversed.reverse();
        for threads in [1usize, 3, 8] {
            let got = stream_events::<K>(k, threads, &events, &priors, None, min_trans, None);
            assert_eq!(got, expected, "k={k} threads={threads} direct");
            let again = stream_events::<K>(k, threads, &events, &priors, None, min_trans, None);
            assert_eq!(again, got, "k={k} threads={threads} repeat");
        }
        for threads in [1usize, 8] {
            let drained =
                stream_events::<K>(k, threads, &events, &priors, Some(256), min_trans, None);
            assert_eq!(drained, expected, "k={k} threads={threads} drained");
            let flipped = stream_events::<K>(k, threads, &reversed, &priors, None, min_trans, None);
            assert_eq!(flipped, expected, "k={k} threads={threads} reversed");
        }
    }

    #[test]
    fn test_streaming_counter_matches_reference_all_k() {
        assert_counter_matches_reference::<u64>(21, 0x2100);
        assert_counter_matches_reference::<u64>(31, 0x3100);
        assert_counter_matches_reference::<u128>(33, 0x3300);
        assert_counter_matches_reference::<[u64; 4]>(65, 0x6500);
    }

    #[test]
    fn test_streaming_saturation_includes_contig_weights() {
        let mut map = FxHashMap::default();
        let kmer = <u64 as KmerInt>::from_ascii(&dna_seq(31, 9));
        // Contig weights sit on top of a near-full lane and must saturate, not wrap.
        apply_acc(&mut map, kmer, 3, u16::MAX - 50, u16::MAX - 500);
        apply_acc(&mut map, kmer, 3, 100, 1_000);
        assert_eq!(map[&kmer].cov, u16::MAX);
        // Edge lanes saturate at 255. The frozen mask still matches a `u16`
        // lane whenever `min_trans_cov` is at most 255.
        assert_eq!(map[&kmer].edge_counts[3], u8::MAX);

        let priors = [(kmer, 3u8)];
        let mut events = Vec::new();
        for _ in 0..70_000 {
            events.push((kmer, 3u8));
        }
        let expected = oracle_records(&events, &priors, 3);
        for threads in [1usize, 8] {
            let got = stream_events(31, threads, &events, &priors, None, 3, None);
            assert_eq!(got, expected, "threads={threads}");
            let (_, cov, mask) = *got.iter().flatten().find(|row| row.0 == kmer).unwrap();
            assert_eq!(cov, u16::MAX / 2);
            assert_eq!(mask, 1 << 3);
        }
    }

    /// `u8` lane saturation keeps the same mask and coverage as `u16` lanes
    /// for every threshold at most 255, including `de = 1000` and folded partials.
    #[test]
    fn test_u8_lane_saturation_matches_u16_when_threshold_at_most_255() {
        fn mask_u16(lanes: &[u16; 8], min_trans: u16) -> u8 {
            let mut mask = 0u8;
            for e in 0..8 {
                if lanes[e] >= min_trans {
                    mask |= 1 << e;
                }
            }
            mask
        }

        let thresholds = [1u16, 2, 3, 4, 15, 255];
        let deltas = [0u16, 1, 2, 3, 4, 15, 16, 100, 200, 255, 256, 1000, u16::MAX];
        let key = 0xA11CE_u64;

        for &de in &deltas {
            for edge in 0..8u8 {
                for reps in [1u16, 2, 3, 7, 40, 300] {
                    let mut lanes = [0u16; 8];
                    let mut cov16 = 0u16;
                    let mut map = FxHashMap::default();
                    for _ in 0..reps {
                        lanes[edge as usize] = lanes[edge as usize].saturating_add(de);
                        cov16 = cov16.saturating_add(1);
                        apply_acc(&mut map, key, edge, 1, de);
                    }
                    let acc = map[&key];
                    assert_eq!(acc.cov, cov16);
                    for &t in &thresholds {
                        let got = solid_node_from_acc(&acc, t).map(|node| (node.cov, node.mask));
                        let mask = mask_u16(&lanes, t);
                        let expect = if mask == 0 {
                            None
                        } else {
                            Some(((cov16 / 2).max(1), mask))
                        };
                        assert_eq!(got, expect, "de={de} edge={edge} reps={reps} t={t}");
                    }
                }
            }
        }

        let mut state = 0xF30A_u64;
        for trial in 0..64 {
            let mut lanes_a = [0u16; 8];
            let mut lanes_b = [0u16; 8];
            let mut cov_a = 0u16;
            let mut cov_b = 0u16;
            let mut map_a: FxHashMap<u64, KmerAcc> = FxHashMap::default();
            let mut map_b: FxHashMap<u64, KmerAcc> = FxHashMap::default();
            for step in 0..128 {
                state = splitmix64(state);
                let edge = (state % 8) as u8;
                let mut de = deltas[(state as usize / 8) % deltas.len()];
                let dc = [1u16, 100, u16::MAX][(state as usize / 64) % 3];
                if trial % 5 == 0 && step % 3 == 0 {
                    de = 1000;
                }
                if step % 2 == 0 {
                    lanes_a[edge as usize] = lanes_a[edge as usize].saturating_add(de);
                    cov_a = cov_a.saturating_add(dc);
                    apply_acc(&mut map_a, key, edge, dc, de);
                } else {
                    lanes_b[edge as usize] = lanes_b[edge as usize].saturating_add(de);
                    cov_b = cov_b.saturating_add(dc);
                    apply_acc(&mut map_b, key, edge, dc, de);
                }
            }
            let mut lanes = [0u16; 8];
            for e in 0..8 {
                lanes[e] = lanes_a[e].saturating_add(lanes_b[e]);
            }
            let cov16 = cov_a.saturating_add(cov_b);
            let mut folded: FxHashMap<u64, KmerAcc> = FxHashMap::default();
            if let Some(acc) = map_a.remove(&key) {
                fold_acc(&mut folded, key, acc);
            }
            if let Some(acc) = map_b.remove(&key) {
                fold_acc(&mut folded, key, acc);
            }
            let acc = folded[&key];
            assert_eq!(acc.cov, cov16, "trial {trial}");
            for &t in &thresholds {
                let got = solid_node_from_acc(&acc, t).map(|node| (node.cov, node.mask));
                let mask = mask_u16(&lanes, t);
                let expect = if mask == 0 {
                    None
                } else {
                    Some(((cov16 / 2).max(1), mask))
                };
                assert_eq!(got, expect, "trial={trial} t={t}");
            }
        }
    }

    #[test]
    fn test_streaming_empty_and_tiny_inputs() {
        let empty = ReadBank::new();
        let empty_prod = with_threads(4, || {
            accumulate_solid_shards::<u64>(&empty, &[], 21, None, Some(50_000))
        });
        let empty_ref = reference_solid_shards::<u64>(&empty, &[], 21, None, Some(50_000));
        assert_eq!(payload_vectors(&empty_prod), payload_vectors(&empty_ref));
        assert!(empty_prod.iter().all(|shard| shard.is_empty()));

        let mut short = ReadBank::new();
        short.merged_reads.push_seq(b"ACGTACGTACGT");
        let short_prod = with_threads(1, || {
            accumulate_solid_shards::<u64>(&short, &[], 21, Some(1), Some(50_000))
        });
        let short_ref = reference_solid_shards::<u64>(&short, &[], 21, Some(1), Some(50_000));
        assert!(short_prod.iter().all(|shard| shard.is_empty()));
        assert_eq!(payload_vectors(&short_prod), payload_vectors(&short_ref));

        let contig = dna_seq(80, 0xC0);
        let contig_only = ReadBank::new();
        let contig_ref = reference_solid_shards::<u64>(
            &contig_only,
            &[contig.clone()],
            21,
            Some(2),
            Some(80_000),
        );
        assert!(contig_ref.iter().any(|shard| !shard.is_empty()));
        for threads in [1usize, 8] {
            let got = with_threads(threads, || {
                accumulate_solid_shards::<u64>(
                    &contig_only,
                    &[contig.clone()],
                    21,
                    Some(2),
                    Some(80_000),
                )
            });
            assert_eq!(
                payload_vectors(&got),
                payload_vectors(&contig_ref),
                "contig-only threads={threads}"
            );
        }

        let reads = vec![dna_seq(21 + 1, 0x11), dna_seq(30, 0x12)];
        let tiny_bank = fill_bank(&reads, 1);
        let tiny_ref = reference_solid_shards::<u64>(&tiny_bank, &[], 21, Some(1), Some(50_000));
        let tiny_prod = with_threads(2, || {
            accumulate_solid_shards::<u64>(&tiny_bank, &[], 21, Some(1), Some(50_000))
        });
        assert_eq!(payload_vectors(&tiny_prod), payload_vectors(&tiny_ref));
    }

    fn assert_pipeline_matches_reference<K: KmerInt>(k: usize, seed: u64) {
        let mut reads = Vec::new();
        for i in 0..5u64 {
            reads.push(dna_seq(k + 36, seed + i * 19));
        }
        let contig = dna_seq(k + 28, seed ^ 0x5A5A);
        let bank = fill_bank(&reads, 3);
        let reference =
            reference_solid_shards::<K>(&bank, &[contig.clone()], k, Some(2), Some(80_000));
        let expected = payload_vectors(&reference);
        assert!(expected.iter().any(|shard| !shard.is_empty()));
        for threads in [1usize, 8] {
            let got = with_threads(threads, || {
                accumulate_solid_shards::<K>(&bank, &[contig.clone()], k, Some(2), Some(80_000))
            });
            assert_eq!(payload_vectors(&got), expected, "k={k} threads={threads}");
            let again = with_threads(threads, || {
                accumulate_solid_shards::<K>(&bank, &[contig.clone()], k, Some(2), Some(80_000))
            });
            assert_eq!(
                payload_vectors(&again),
                expected,
                "k={k} threads={threads} repeat"
            );
        }
        let mut flipped = reads.clone();
        flipped.reverse();
        let shuffled = fill_bank(&flipped, 3);
        let shuffled_got = with_threads(8, || {
            accumulate_solid_shards::<K>(&shuffled, &[contig.clone()], k, Some(2), Some(80_000))
        });
        assert_eq!(
            payload_vectors(&shuffled_got),
            expected,
            "k={k} shuffled reads"
        );
    }

    #[test]
    fn test_streaming_pipeline_matches_single_threaded_reference() {
        assert_pipeline_matches_reference::<u64>(21, 0x21);
        assert_pipeline_matches_reference::<u64>(31, 0x31);
        assert_pipeline_matches_reference::<u128>(33, 0x33);
        assert_pipeline_matches_reference::<[u64; 4]>(65, 0x65);

        let molecules = disjoint_linear_sequences(21, 3, 100);
        let mut reads = Vec::new();
        for seq in &molecules {
            reads.extend(tile_reads(seq, 60));
        }
        let g1 = with_threads(1, || assemble_reads(&reads, 21));
        let g8 = with_threads(8, || assemble_reads(&reads, 21));
        assert_eq!(graph_snapshot(&g1), graph_snapshot(&g8));
    }

    #[test]
    fn test_deliver_full_inbox_fallback_merges_three_blocks() {
        let k = 31usize;
        let edge = 2u8;
        let shared = <u64 as KmerInt>::from_ascii(&dna_seq(k, 0xA11));
        let only_a = <u64 as KmerInt>::from_ascii(&dna_seq(k, 0xA12));
        let only_b = <u64 as KmerInt>::from_ascii(&dna_seq(k, 0xA13));
        let only_c = <u64 as KmerInt>::from_ascii(&dna_seq(k, 0xA14));
        assert_eq!(
            [shared, only_a, only_b, only_c]
                .iter()
                .collect::<BTreeSet<_>>()
                .len(),
            4
        );
        assert_eq!(INBOX_CAP, 2);
        let bucket = 7usize;
        assert!(bucket < NUM_BUCKETS);

        let owners = PrefixOwners::<u64>::new();
        // Two hits per key. Frozen coverage is `acc.cov / 2`, so the payload of a
        // full three-block sum is shared=3 and each exclusive key=1.
        let block_a = vec![
            (shared, edge),
            (shared, edge),
            (only_a, edge),
            (only_a, edge),
        ];
        let block_b = vec![
            (shared, edge),
            (shared, edge),
            (only_b, edge),
            (only_b, edge),
        ];
        let block_c = vec![
            (shared, edge),
            (shared, edge),
            (only_c, edge),
            (only_c, edge),
        ];

        assert!(!owners.deliver(bucket, block_a.clone()));
        assert!(!owners.deliver(bucket, block_b.clone()));
        assert_eq!(owners.steals.load(Ordering::Relaxed), 0);
        assert_eq!(owners.inbox[bucket].lock().unwrap().len(), INBOX_CAP);

        assert!(owners.deliver(bucket, block_c.clone()));
        assert_eq!(owners.inbox[bucket].lock().unwrap().len(), INBOX_CAP);
        assert_eq!(owners.steals.load(Ordering::Relaxed), 1);
        {
            let inbox = owners.inbox[bucket].lock().unwrap();
            assert_eq!(inbox[0], block_a);
            assert_eq!(inbox[1], block_b);
            assert!(inbox.iter().all(|block| block != &block_c));
        }
        {
            let map = owners.maps[bucket].lock().unwrap();
            assert_eq!(map.len(), 2);
            assert_eq!(map[&shared].cov, 2);
            assert_eq!(map[&shared].edge_counts[edge as usize], 2);
            assert_eq!(map[&only_c].cov, 2);
            assert_eq!(map[&only_c].edge_counts[edge as usize], 2);
            assert!(!map.contains_key(&only_a));
            assert!(!map.contains_key(&only_b));
        }

        let mut owner = WorkerAccum::<u64>::new(0, 1, k, 4);
        owner.drain_owned(&owners);
        owner.merge_into(&owners);
        assert!(owners.inbox[bucket].lock().unwrap().is_empty());
        {
            let staged = owners.staged[bucket].lock().unwrap();
            let local = staged.as_ref().expect("drained inbox must be staged");
            assert_eq!(local[&shared].cov, 4);
            assert_eq!(local[&shared].edge_counts[edge as usize], 4);
            assert_eq!(local[&only_a].cov, 2);
            assert_eq!(local[&only_b].cov, 2);
            assert!(!local.contains_key(&only_c));
        }
        {
            let map = owners.maps[bucket].lock().unwrap();
            assert_eq!(map[&shared].cov, 2);
            assert!(map.contains_key(&only_c));
            assert!(!map.contains_key(&only_a));
        }

        let shards = freeze_owners(owners, k, 1);
        let rows = payload_vectors(&shards);
        let find = |key: u64| -> (u16, u8) {
            let mut found = None;
            for shard in &rows {
                for &(cand, cov, mask) in shard {
                    if cand == key {
                        assert!(found.is_none(), "key landed in two shards");
                        found = Some((cov, mask));
                    }
                }
            }
            found.expect("coalesced key missing from freeze payload")
        };
        assert_eq!(find(shared), (3, 1 << edge));
        for key in [only_a, only_b, only_c] {
            assert_eq!(find(key), (1, 1 << edge));
        }
        assert_eq!(rows.iter().map(|shard| shard.len()).sum::<usize>(), 4);
    }

    fn assert_multichunk_pipeline_matches_reference<K: KmerInt>(k: usize, seed: u64) {
        let n_reads = 10_000usize;
        let copies = 2usize;
        let mut reads = Vec::with_capacity(n_reads);
        for i in 0..n_reads as u64 {
            reads.push(dna_seq(k + 4, seed.wrapping_add(i.wrapping_mul(0x9E37))));
        }
        let contig = dna_seq(k + 8, seed ^ 0x5A5A);
        let fill_one_arena = |order: &[Vec<u8>]| {
            let mut bank = ReadBank::new();
            for read in order {
                for _ in 0..copies {
                    bank.merged_reads.push_seq(read);
                }
            }
            bank
        };
        let bank = fill_one_arena(&reads);
        assert!(bank.pe_forward.is_empty());
        assert!(bank.pe_reverse.is_empty());
        assert!(bank.merged_reads.len() >= n_reads);
        let total = bank.merged_reads.len() as u32;
        let mut chunks = 0u32;
        let mut start = 0u32;
        while start < total {
            chunks += 1;
            start = start.saturating_add(READ_CHUNK).min(total);
        }
        assert!(
            chunks >= 3,
            "atomic chunk counter must hand out >= 3 ranges, got {chunks}"
        );

        let reference =
            reference_solid_shards::<K>(&bank, &[contig.clone()], k, Some(2), Some(80_000));
        let expected = payload_vectors(&reference);
        assert!(expected.iter().any(|shard| !shard.is_empty()));

        for threads in [1usize, 8] {
            let got = with_threads(threads, || {
                accumulate_solid_shards::<K>(&bank, &[contig.clone()], k, Some(2), Some(80_000))
            });
            assert_eq!(payload_vectors(&got), expected, "k={k} threads={threads}");
        }

        let mut reversed = reads;
        reversed.reverse();
        let rev_bank = fill_one_arena(&reversed);
        for threads in [1usize, 8] {
            let got = with_threads(threads, || {
                accumulate_solid_shards::<K>(&rev_bank, &[contig.clone()], k, Some(2), Some(80_000))
            });
            assert_eq!(
                payload_vectors(&got),
                expected,
                "k={k} threads={threads} reversed"
            );
        }
    }

    #[test]
    fn test_streaming_multichunk_pipeline_matches_reference() {
        assert_multichunk_pipeline_matches_reference::<u64>(21, 0x21_0000);
        assert_multichunk_pipeline_matches_reference::<[u64; 4]>(65, 0x65_0000);
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn test_proc_status_mb_linux_vmhwm() {
        let sample = sample_proc_rss();
        assert!(sample.vm_hwm_kb > 0);
        assert!(sample.vm_hwm_mb() > 0.0);
        assert!(sample.vm_hwm_kb >= sample.vm_rss_kb);
        assert_eq!(status_field_kb("NoSuchKey: 1 kB", "VmHWM:"), None);
        assert_eq!(status_field_kb("VmHWM: not-a-number kB", "VmHWM:"), None);
        assert_eq!(status_field_kb("VmHWM:\t12345 kB", "VmHWM:"), Some(12345));

        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        {
            // Below glibc's default mmap threshold, so this lives in `uordblks`.
            let ballast = vec![1u8; 64 * 1024];
            std::hint::black_box(ballast.as_ptr());
            let heap = sample_mallinfo2();
            assert!(
                heap.uordblks > ballast.len(),
                "mallinfo2 uordblks={} fordblks={} hblkhd={} did not see the live heap",
                heap.uordblks,
                heap.fordblks,
                heap.hblkhd
            );
            drop(ballast);
        }
    }

    #[test]
    fn test_telemetry_queries_do_not_decrease_vmhwm() {
        let src_path = concat!(env!("CARGO_MANIFEST_DIR"), "/src/graph/build.rs");
        let src = std::fs::read_to_string(src_path).expect("read assembly source");
        let hwm_reset_file = ["clear", "_", "refs"].concat();
        let hwm_reset_fn = ["reset", "_proc_", "hwm"].concat();
        let proc_write = ["std::fs::", "write"].concat();
        assert!(
            !src.contains(&hwm_reset_file),
            "assembly telemetry must not reference the kernel HWM reset file"
        );
        assert!(
            !src.contains(&hwm_reset_fn),
            "assembly telemetry must not keep a high-water reset helper"
        );
        assert!(
            !src.contains(&proc_write),
            "assembly telemetry must stay read-only"
        );

        let before = sample_proc_rss();
        assert!(before.vm_rss_mb().is_finite() && before.vm_rss_mb() >= 0.0);
        assert!(before.vm_hwm_mb().is_finite() && before.vm_hwm_mb() >= 0.0);
        assert!(before.rss_anon_mb().is_finite() && before.rss_anon_mb() >= 0.0);
        assert!(before.vm_hwm_kb >= before.vm_rss_kb);

        let mut ballast = vec![0u8; 64 * 1024 * 1024];
        for page in ballast.chunks_mut(4096) {
            page[0] = 1;
        }
        std::hint::black_box(ballast.as_ptr());
        let raised = sample_proc_rss();
        assert!(raised.vm_hwm_kb >= before.vm_hwm_kb);
        assert!(raised.vm_hwm_kb >= raised.vm_rss_kb);

        for point in ["build_start", "after_cms", "after_freeze", "build_end"] {
            let logged = log_build_rss(21, point, before);
            let now = sample_proc_rss();
            assert!(
                logged.vm_hwm_kb >= raised.vm_hwm_kb,
                "telemetry at {point} reported VmHWM {} below captured peak {}",
                logged.vm_hwm_kb,
                raised.vm_hwm_kb
            );
            assert!(
                now.vm_hwm_kb >= raised.vm_hwm_kb,
                "telemetry at {point} decreased VmHWM from {} to {}",
                raised.vm_hwm_kb,
                now.vm_hwm_kb
            );
            assert!(logged.vm_hwm_kb >= logged.vm_rss_kb);
            assert!(now.vm_hwm_kb >= logged.vm_hwm_kb);
        }

        let peak_kb = sample_proc_rss().vm_hwm_kb;
        drop(ballast);
        trim_allocator();
        let after_trim = sample_proc_rss();
        let logged = log_build_rss(21, "post_malloc_trim", before);
        let after_log = sample_proc_rss();
        assert!(
            after_trim.vm_hwm_kb >= peak_kb,
            "malloc_trim decreased VmHWM from {peak_kb} to {}",
            after_trim.vm_hwm_kb
        );
        assert!(
            logged.vm_hwm_kb >= peak_kb,
            "post-trim telemetry reported VmHWM {} below process peak {peak_kb}",
            logged.vm_hwm_kb
        );
        assert!(
            after_log.vm_hwm_kb >= peak_kb,
            "post-trim telemetry decreased VmHWM from {peak_kb} to {}",
            after_log.vm_hwm_kb
        );
        assert!(after_log.vm_hwm_kb >= logged.vm_hwm_kb);
        assert!(logged.vm_hwm_kb >= logged.vm_rss_kb);
        // When the logged instantaneous RSS sits below the captured peak,
        // the reported peak must remain VmHWM rather than that lower RSS.
        if logged.vm_rss_kb.saturating_add(4096) < peak_kb {
            assert!(
                logged.vm_hwm_kb > logged.vm_rss_kb,
                "post-trim sample collapsed the process peak onto instantaneous RSS: rss={} hwm={}",
                logged.vm_rss_kb,
                logged.vm_hwm_kb
            );
        }
    }

    #[test]
    fn test_capacity_and_outbound_bounds() {
        let hint = bucket_capacity_hint(5_000_000);
        let expect = ((1.25 * 5_000_000.0) / (NUM_BUCKETS as f64 * 0.875)).ceil() as usize;
        assert_eq!(hint, expect);
        assert!((64..=32_768).contains(&hint));
        assert_eq!(bucket_capacity_hint(100_000_000), 32_768);
        assert_eq!(bucket_capacity_hint(0), 64);

        assert_eq!(initial_bucket_capacity(0), 16);
        assert_eq!(initial_bucket_capacity(hint), (hint / PRESIZE_DIV).max(16));
        assert!(initial_bucket_capacity(hint) < hint);

        assert_eq!(outbound_block_len::<u64>(1), 1024);
        assert_eq!(outbound_block_len::<u64>(8), 256);
        let wide = outbound_block_len::<u64>(64);
        assert!((128..=1024).contains(&wide));
        assert_eq!(wide, 128);
        // Eight workers land inside the clamp, so the soft budget holds.
        let bytes =
            8 * NUM_BUCKETS * outbound_block_len::<u64>(8) * std::mem::size_of::<(u64, u8)>();
        assert!(bytes <= OUTBOUND_BUDGET);
        // The 128-event floor is allowed to exceed that budget at 64 workers.
        let floored = 64 * NUM_BUCKETS * wide * std::mem::size_of::<(u64, u8)>();
        assert!(floored > OUTBOUND_BUDGET);

        let k = 31usize;
        let keys = distinct_kmers::<u64>(k, 24, 0xB10C, &BTreeSet::new());
        let mut events = Vec::new();
        for (i, key) in keys.iter().enumerate() {
            for _ in 0..5 {
                events.push((*key, (i % 8) as u8));
            }
        }
        let priors = [(keys[0], 0u8)];
        let expected = oracle_records(&events, &priors, 3);
        for threads in [1usize, 8] {
            for block in [128usize, 1024] {
                let got = stream_events(k, threads, &events, &priors, None, 3, Some(block));
                assert_eq!(got, expected, "threads={threads} block={block}");
            }
        }
        for hint_try in [0usize, hint / PRESIZE_DIV, 32_768] {
            for threads in [1usize, 8] {
                let got =
                    stream_events_with_hint(k, threads, &events, &priors, None, 3, None, hint_try);
                assert_eq!(got, expected, "threads={threads} hint={hint_try}");
            }
        }
    }

    #[test]
    fn test_target_solid_cov_none_matches_unpruned_survivors() {
        let k = 21usize;
        let mut reads = Vec::new();
        let mut keyed_reads = Vec::new();
        for (mult, seed) in [(1u64, 0x1111u64), (2, 0x2222), (3, 0x3333), (4, 0x4444)] {
            let read = dna_seq(k + 1, seed);
            let fwd = <u64 as KmerInt>::from_ascii(&read[..k]);
            let rev = fwd.rev_comp(k);
            let can = if rev < fwd { rev } else { fwd };
            let base = ASCII_TO_2BIT[read[k] as usize];
            let (v_fwd, v_rev) = <u64 as KmerInt>::roll_next(fwd, rev, base, k);
            let v_can = if v_rev < v_fwd { v_rev } else { v_fwd };
            assert_ne!(can, v_can, "seed {seed:#x} collapsed both windows");
            keyed_reads.push((mult, can, v_can));
            for _ in 0..mult {
                reads.push(read.clone());
            }
        }
        let contig = dna_seq(k + 12, 0xC0FF);
        let bank = fill_bank(&reads, 1);
        let adaptive_min = estimate_adaptive_min_trans_cov::<u64>(&bank, k).min_trans_cov as u64;
        assert_eq!(
            adaptive_min, ADAPTIVE_MIN_TRANS_COV_FLOOR as u64,
            "tiny low-depth fixture should use the adaptive floor (2)"
        );
        let mut present = Vec::new();
        let mut absent = Vec::new();
        for (mult, can, v_can) in keyed_reads {
            if mult >= adaptive_min {
                present.push(can);
                present.push(v_can);
            } else {
                absent.push(can);
                absent.push(v_can);
            }
        }
        let reference =
            reference_solid_shards::<u64>(&bank, &[contig.clone()], k, None, Some(80_000));
        let expected = payload_vectors(&reference);
        assert!(expected.iter().any(|shard| !shard.is_empty()));
        for threads in [1usize, 3, 8] {
            let got = with_threads(threads, || {
                accumulate_solid_shards::<u64>(&bank, &[contig.clone()], k, None, Some(80_000))
            });
            assert_eq!(
                payload_vectors(&got),
                expected,
                "threads={threads} pruned admission"
            );
        }
        let flat: Vec<u64> = expected.iter().flatten().map(|row| row.0).collect();
        for key in present {
            assert!(
                flat.contains(&key),
                "multiplicity >= {adaptive_min} must survive"
            );
        }
        for key in &absent {
            assert!(
                !flat.contains(key),
                "multiplicity < {adaptive_min} must be absent from both paths"
            );
        }

        let mut random_reads = Vec::new();
        for i in 0..12u64 {
            let read = dna_seq(k + 6, 0xA000 + i);
            for _ in 0..(1 + (i % 4)) {
                random_reads.push(read.clone());
            }
        }
        let random_bank = fill_bank(&random_reads, 1);
        let random_expected = payload_vectors(&reference_solid_shards::<u64>(
            &random_bank,
            &[],
            k,
            None,
            Some(50_000),
        ));
        for threads in [1usize, 8] {
            let got = with_threads(threads, || {
                accumulate_solid_shards::<u64>(&random_bank, &[], k, None, Some(50_000))
            });
            assert_eq!(
                payload_vectors(&got),
                random_expected,
                "random None threads={threads}"
            );
        }
    }

    // ------------------------------------------------------------------
    // Wave M1C tests: Fixture #3 (M1C-01), Fixture #4 (M1C-02), REV-02,
    // and REV-03 (scratch I/O & u32 overflow failure modes).
    // ------------------------------------------------------------------

    fn assert_valid_built_graph(graph: &CdbgGraph) {
        let n = graph.nodes.len();
        for (idx, node) in graph.nodes.iter().enumerate() {
            let id = idx as u32;
            assert_eq!(node.id, id);
            assert!(!node.is_deleted);
            let seq = graph.get_unitig_seq(id);
            assert_eq!(seq.len(), node.seq_len as usize);
            if node.is_circular {
                assert_eq!(node.edges_fwd.len(), 1);
                assert_eq!(node.edges_rev.len(), 1);
                assert_eq!(node.edges_fwd[0].target, DirUnitigId::new(id, false));
                assert_eq!(node.edges_rev[0].target, DirUnitigId::new(id, true));
                assert_eq!(node.edges_fwd[0].overlap_k, 0);
                assert_eq!(node.edges_rev[0].overlap_k, 0);
                assert!(node.edges_fwd[0].support > 0);
                assert_eq!(node.edges_fwd[0].support, node.edges_rev[0].support);
                continue;
            }
            for is_rc in [false, true] {
                let x = DirUnitigId::new(id, is_rc);
                let sx = graph.get_stranded_seq(x);
                let edges = node.edges(is_rc);
                assert!(
                    edges
                        .windows(2)
                        .all(|w| (w[0].target, w[0].overlap_k) < (w[1].target, w[1].overlap_k)),
                    "outgoing edges must be strictly sorted and unique on {:?}",
                    x
                );
                for e in edges {
                    let y = e.target;
                    let tid = y.id() as usize;
                    assert!(tid < n && !graph.nodes[tid].is_deleted);
                    assert!(!graph.nodes[tid].is_circular);
                    assert_ne!(
                        y.id(),
                        id,
                        "ordinary linear builder must not emit self-loops"
                    );
                    let recip = graph.nodes[tid]
                        .find_edge(y.twin().is_rc(), x.twin(), e.overlap_k)
                        .unwrap_or_else(|| {
                            panic!(
                                "missing reciprocal edge for {:?} -> {:?} (ov={})",
                                x, y, e.overlap_k
                            )
                        });
                    assert_eq!(recip.support, e.support);
                    assert!(e.support > 0);
                    let sy = graph.get_stranded_seq(y);
                    let ov = e.overlap_k as usize;
                    assert!(ov == graph.k - 1 || ov == graph.k);
                    assert_eq!(&sx[sx.len() - ov..], &sy[..ov]);
                }
            }
        }
    }

    /// Helper: runs the production recount + linker over controlled `raw_unitigs`
    /// and solid `shards` (constructed from `shard_seqs` with guaranteed lanes).
    fn run_controlled_linker<K: KmerInt>(
        k: usize,
        shard_seqs: &[&[u8]],
        raw_seqs: &[(&[u8], bool)],
        bank: &ReadBank,
        min_trans_cov: u16,
        cfg: RecountConfig,
    ) -> (CdbgGraph, RecountStats) {
        let mut prior_vecs: Vec<Vec<u8>> = shard_seqs.iter().map(|s| s.to_vec()).collect();
        let empty = ReadBank::new();
        let shards = accumulate_solid_shards::<K>(
            &empty,
            &prior_vecs,
            k,
            Some(min_trans_cov as u8),
            Some(50_000),
        );
        let _ = &mut prior_vecs;

        let mut raw_unitigs: Vec<RawUnitig> = raw_seqs
            .iter()
            .enumerate()
            .map(|(ordinal, &(seq, is_circ))| RawUnitig {
                ordinal,
                seq: if is_circ {
                    canonicalize_circular_seq(seq)
                } else {
                    canonicalize_linear_seq(seq.to_vec())
                },
                cov: 20.0,
                is_circular: is_circ,
                is_prior_contig: false,
                closure_support: 0,
            })
            .collect();

        let mut stats = RecountStats::default();
        qualify_circular_seams(
            &shards,
            bank,
            k,
            min_trans_cov,
            &mut raw_unitigs,
            cfg,
            &mut stats,
        );
        let evidence = recount_linear_endpoints(&shards, bank, k, &raw_unitigs, cfg, &mut stats);
        drop(shards);
        let graph = finalize_and_link_unitigs(raw_unitigs, evidence, k, min_trans_cov);
        (graph, stats)
    }

    #[test]
    fn test_m1c01_fixture3_observed_junction_and_support_semantics() {
        // M1C-01 Fixture #3 (k=3): hold `AAC` and `ACG` endpoints fixed with
        // independently solid endpoint k-mers and solid lane `AACG` in shards.
        let k = 3usize;
        let find_oriented_edge =
            |g: &CdbgGraph, src_seq: &[u8], dst_seq: &[u8], ov: u8| -> Option<u32> {
                for id in 0..g.nodes.len() as u32 {
                    for is_rc in [false, true] {
                        let h = DirUnitigId::new(id, is_rc);
                        if g.get_stranded_seq(h) == src_seq {
                            for e in g.nodes[id as usize].edges(is_rc) {
                                if e.overlap_k == ov && g.get_stranded_seq(e.target) == dst_seq {
                                    return Some(e.support);
                                }
                            }
                        }
                    }
                }
                None
            };

        // (1) Zero `AACG` read observations (even though prior-supported shards have the lane!):
        //     ZERO arcs emitted!
        let empty_bank = ReadBank::new();
        let (g0, _) = run_controlled_linker::<u64>(
            k,
            &[b"AACG"],
            &[(b"AAC", false), (b"ACG", false)],
            &empty_bank,
            3,
            RecountConfig::default(),
        );
        assert_valid_built_graph(&g0);
        assert_eq!(find_oriented_edge(&g0, b"AAC", b"ACG", 2), None);
        assert!(g0
            .nodes
            .iter()
            .all(|n| n.edges_fwd.is_empty() && n.edges_rev.is_empty()));

        // (2) Threshold minus one (2) -> zero arcs; threshold (3) -> present (support == 3).
        let mut b2 = ReadBank::new();
        for _ in 0..2 {
            b2.merged_reads.push_seq(b"AACG");
        }
        let (g2, _) = run_controlled_linker::<u64>(
            k,
            &[b"AACG"],
            &[(b"AAC", false), (b"ACG", false)],
            &b2,
            3,
            RecountConfig::default(),
        );
        assert_eq!(find_oriented_edge(&g2, b"AAC", b"ACG", 2), None);

        b2.merged_reads.push_seq(b"CGTT"); // 3rd occurrence on RC strand!
        let (g3, _) = run_controlled_linker::<u64>(
            k,
            &[b"AACG"],
            &[(b"AAC", false), (b"ACG", false)],
            &b2,
            3,
            RecountConfig::default(),
        );
        assert_valid_built_graph(&g3);
        assert_eq!(find_oriented_edge(&g3, b"AAC", b"ACG", 2), Some(3));
        assert_eq!(find_oriented_edge(&g3, b"CGT", b"GTT", 2), Some(3));

        // (3) 27 mixed forward/RC occurrences across merged + pe_forward + pe_reverse -> support == 27.
        let mut b27 = ReadBank::new();
        for _ in 0..10 {
            b27.merged_reads.push_seq(b"AACG");
        }
        for _ in 0..9 {
            b27.pe_forward.push_seq(b"CGTT");
        }
        for _ in 0..8 {
            b27.pe_reverse.push_seq(b"AACG");
        }
        let (g27, _) = run_controlled_linker::<u64>(
            k,
            &[b"AACG"],
            &[(b"AAC", false), (b"ACG", false)],
            &b27,
            3,
            RecountConfig::default(),
        );
        assert_valid_built_graph(&g27);
        assert_eq!(find_oriented_edge(&g27, b"AAC", b"ACG", 2), Some(27));
        assert_eq!(find_oriented_edge(&g27, b"CGT", b"GTT", 2), Some(27));

        // (4) Exact storage of 255, 256, and 65,536 (widened u32 support!).
        for target_count in [255u32, 256u32, 65_536u32] {
            let mut b = ReadBank::new();
            // Pack 256 copies of `AACG` separated by non-AACG spacer or individual reads.
            for _ in 0..target_count {
                b.merged_reads.push_seq(b"AACG");
            }
            let (g, _) = run_controlled_linker::<u64>(
                k,
                &[b"AACG"],
                &[(b"AAC", false), (b"ACG", false)],
                &b,
                3,
                RecountConfig::default(),
            );
            assert_valid_built_graph(&g);
            assert_eq!(
                find_oriented_edge(&g, b"AAC", b"ACG", 2),
                Some(target_count),
                "support {target_count} must be stored exactly without u8/u16 saturation"
            );
        }

        // (5) Self-RC (k+1)-mer witness (`ACGT` at k=3): counted ONCE per offset, not twice!
        let mut b_pal = ReadBank::new();
        for _ in 0..11 {
            b_pal.merged_reads.push_seq(b"ACGT");
        }
        let (g_pal, _) = run_controlled_linker::<u64>(
            k,
            &[b"ACGT"],
            &[(b"ACG", false), (b"CGT", false)],
            &b_pal,
            3,
            RecountConfig::default(),
        );
        // Note: `ACG` and `CGT` are twins of each other (`RC(ACG) = CGT`), so canonicalize_linear_seq
        // maps both to `ACG`; use distinct unitigs `TACG` and `CGTA`? Wait: RC(TACG) = CGTA!
        // Use distinct non-twin unitigs `AACG` (ends with `ACG`) and `CGTT`? RC(AACG) = CGTT!
        // Use `CACG` (ends with `ACG`) and `CGTC` (starts with `CGT`, RC = `GACG` != `CACG`)!
        let _ = g_pal;
        let (g_pal, _) = run_controlled_linker::<u64>(
            k,
            &[b"CACGT", b"ACGTC"],
            &[(b"CACG", false), (b"CGTC", false)],
            &b_pal,
            3,
            RecountConfig::default(),
        );
        assert_valid_built_graph(&g_pal);
        assert_eq!(
            find_oriented_edge(&g_pal, b"CACG", b"CGTC", 2),
            Some(11),
            "self-RC window ACGT must be counted once per offset (11, not 22)"
        );

        // (6) Read & mate boundary isolation: `AAC` in pe_forward + `G` in pe_reverse
        //     must produce ZERO `AACG` observations.
        let mut b_bound = ReadBank::new();
        for _ in 0..20 {
            b_bound.pe_forward.push_seq(b"TTAAC");
            b_bound.pe_reverse.push_seq(b"GCCGG");
        }
        let (g_bound, _) = run_controlled_linker::<u64>(
            k,
            &[b"AACG"],
            &[(b"AAC", false), (b"ACG", false)],
            &b_bound,
            3,
            RecountConfig::default(),
        );
        assert_eq!(find_oriented_edge(&g_bound, b"AAC", b"ACG", 2), None);

        // (7) o = k witness (`TAAC -> AACG` at k=3, witness `TAACG`):
        //     `TAACA` and `CAACG` support constituent lanes `TAAC` and `AACG` independently
        //     and must yield ZERO `o = k` arcs! Adding 27 complete `TAACG` witnesses yields 27.
        let mut b_sep = ReadBank::new();
        for _ in 0..20 {
            b_sep.merged_reads.push_seq(b"TAACA");
            b_sep.merged_reads.push_seq(b"CAACG");
        }
        let (g_sep, _) = run_controlled_linker::<u64>(
            k,
            &[b"TAACA", b"CAACG"],
            &[(b"TAAC", false), (b"AACG", false)],
            &b_sep,
            3,
            RecountConfig::default(),
        );
        assert_valid_built_graph(&g_sep);
        assert_eq!(
            find_oriented_edge(&g_sep, b"TAAC", b"AACG", 3),
            None,
            "separate TAACA and CAACG must supply zero complete TAACG witnesses"
        );

        for _ in 0..14 {
            b_sep.merged_reads.push_seq(b"TAACG");
        }
        for _ in 0..13 {
            b_sep.pe_reverse.push_seq(b"CGTTA"); // RC(TAACG)
        }
        let (g_k, _) = run_controlled_linker::<u64>(
            k,
            &[b"TAACA", b"CAACG"],
            &[(b"TAAC", false), (b"AACG", false)],
            &b_sep,
            3,
            RecountConfig::default(),
        );
        assert_valid_built_graph(&g_k);
        assert_eq!(find_oriented_edge(&g_k, b"TAAC", b"AACG", 3), Some(27));
        assert_eq!(find_oriented_edge(&g_k, b"CGTT", b"GTTA", 3), Some(27));

        // (8) Prior-only vs prior+read through full `build_cdbg_with_contigs_ext`:
        //     prior contigs contribute zero edge observations!
        let mut bank_pr = ReadBank::new();
        for _ in 0..5 {
            bank_pr.merged_reads.push_seq(b"TTTAACA");
            bank_pr.merged_reads.push_seq(b"CAAACGG");
        }
        let g_prior_only = build_cdbg_with_contigs::<u64>(
            &ReadBank::new(),
            &[
                b"TTTAACGGG".to_vec(),
                b"TTTAACTTT".to_vec(),
                b"CCCAACGGG".to_vec(),
            ],
            3,
            Some(3),
        );
        assert_valid_built_graph(&g_prior_only);
        assert!(
            g_prior_only
                .nodes
                .iter()
                .all(|n| n.edges_fwd.is_empty() && n.edges_rev.is_empty()),
            "prior-only input with zero reads must emit zero edges"
        );

        // (9) Forced scratch replay (`inline_limit_bytes = 0`, `max_batch_requests = Some(2)`)
        //     and thread-count equivalence (`-t 1` vs `-t 4`) + wide `K` (`u128`, `[u64; 4]`).
        let scratch_cfg = RecountConfig {
            workspace_cap_bytes: RECOUNT_WORKSPACE_CAP_BYTES,
            inline_limit_bytes: 0,
            max_batch_requests: Some(2),
            fail_scratch_io: false,
        };
        let (g_scratch, st_scratch) = run_controlled_linker::<u64>(
            k,
            &[b"TAACA", b"CAACG"],
            &[(b"TAAC", false), (b"AACG", false)],
            &b_sep,
            3,
            scratch_cfg,
        );
        assert!(st_scratch.used_scratch_file);
        assert!(st_scratch.batches > 1, "expected forced multi-batch replay");
        assert!(st_scratch.scratch_bytes > 0);
        assert_eq!(graph_snapshot(&g_scratch), graph_snapshot(&g_k));

        let snap_t1 = with_threads(1, || {
            graph_snapshot(
                &run_controlled_linker::<u64>(
                    k,
                    &[b"TAACA", b"CAACG"],
                    &[(b"TAAC", false), (b"AACG", false)],
                    &b_sep,
                    3,
                    scratch_cfg,
                )
                .0,
            )
        });
        let snap_t4 = with_threads(4, || {
            graph_snapshot(
                &run_controlled_linker::<u64>(
                    k,
                    &[b"TAACA", b"CAACG"],
                    &[(b"TAAC", false), (b"AACG", false)],
                    &b_sep,
                    3,
                    scratch_cfg,
                )
                .0,
            )
        });
        assert_eq!(
            snap_t1, snap_t4,
            "recount must be identical across thread counts"
        );

        // Wide K (`u128` at k=35, `[u64; 4]` at k=79): full-width key comparison
        // distinguishes two junctions sharing identical 8-base (prefix16) headers!
        for (k_wide, use_u256) in [(35usize, false), (79usize, true)] {
            let shared_prefix = b"ACGTACGT";
            let mut u_seq = shared_prefix.to_vec();
            u_seq.extend_from_slice(&dna_seq(
                k_wide - shared_prefix.len(),
                0x5500 + k_wide as u64,
            ));
            let mut v_seq = u_seq[1..].to_vec();
            v_seq.push(b'G');
            // Decoy with same 8-base prefix16 but different suffix base before G.
            let mut decoy = u_seq.clone();
            decoy[k_wide - 1] = if decoy[k_wide - 1] == b'A' {
                b'C'
            } else {
                b'A'
            };
            let mut decoy_w = decoy.clone();
            decoy_w.push(b'G');
            let mut true_w = u_seq.clone();
            true_w.push(b'G');

            let mut wb = ReadBank::new();
            for _ in 0..9 {
                wb.merged_reads.push_seq(&true_w);
            }
            for _ in 0..17 {
                wb.merged_reads.push_seq(&decoy_w);
            }

            let g_wide = if use_u256 {
                run_controlled_linker::<[u64; 4]>(
                    k_wide,
                    &[&true_w, &decoy_w],
                    &[(&u_seq, false), (&v_seq, false)],
                    &wb,
                    3,
                    scratch_cfg,
                )
                .0
            } else {
                run_controlled_linker::<u128>(
                    k_wide,
                    &[&true_w, &decoy_w],
                    &[(&u_seq, false), (&v_seq, false)],
                    &wb,
                    3,
                    scratch_cfg,
                )
                .0
            };
            assert_valid_built_graph(&g_wide);
            assert_eq!(
                find_oriented_edge(&g_wide, &u_seq, &v_seq, (k_wide - 1) as u8),
                Some(9),
                "wide k={k_wide} full-width key must count only exact witness (9, not decoy 17)"
            );
        }
    }

    #[test]
    fn test_m1r_unfiltered_recount_bank_recovers_true_measured_junction_support() {
        // M1R Repair 1 (CS-BS01/CS-SE01 regression recovery): witness counts
        // are measured read votes only. At the multi-k stage the shards are
        // built from `active_bank` (filtered) plus prior contigs, but
        // `recount_linear_endpoints` recounts against the unfiltered
        // `ReadBank` (recount_bank), so junction-spanning reads stripped from
        // `active_bank` by `filter_active_reads` still contribute their true
        // measured support. Prior contigs themselves are NEVER counted as
        // votes (measured-read support contract).
        let k = 3usize;
        let min_trans_cov = 2u16;

        // Shard priors realize the solid junction lane `TAA -> AAC` (plus its
        // `CTA -> TAA` / `GTA -> TAA` flanks). Both prior contigs contain the
        // witness (k+1)-mer `TAAC`, so if prior contigs were (incorrectly)
        // counted as votes they would inflate the junction support and would
        // also keep it alive under the filtered bank alone.
        let prior_vecs: Vec<Vec<u8>> = vec![b"CTAACGT".to_vec(), b"GTAACGT".to_vec()];
        let empty = ReadBank::new();
        let shards = accumulate_solid_shards::<u64>(
            &empty,
            &prior_vecs,
            k,
            Some(min_trans_cov as u8),
            Some(50_000),
        );

        let make_raw_unitigs = || {
            [(b"CTAA".as_slice(), false), (b"AACGT".as_slice(), false)]
                .iter()
                .enumerate()
                .map(|(ordinal, &(seq, is_circ))| RawUnitig {
                    ordinal,
                    seq: if is_circ {
                        canonicalize_circular_seq(seq)
                    } else {
                        canonicalize_linear_seq(seq.to_vec())
                    },
                    cov: 20.0,
                    is_circular: is_circ,
                    is_prior_contig: false,
                    closure_support: 0,
                })
                .collect::<Vec<RawUnitig>>()
        };

        // The unfiltered bank holds two junction-spanning reads (each
        // contains the witness `TAAC` exactly once = exactly `min_trans_cov`
        // true measured votes). `filter_active_reads` stripped both from
        // `active_bank`, which keeps only reads that never span the TAA|AAC
        // junction: none contains the witness `TAAC` or its RC `GTTA`.
        let mut unfiltered_bank = ReadBank::new();
        unfiltered_bank.merged_reads.push_seq(b"CTAACGTT");
        unfiltered_bank.pe_forward.push_seq(b"AGTAACGC");
        let mut active_bank = ReadBank::new();
        active_bank.merged_reads.push_seq(b"CCCAA");
        active_bank.pe_forward.push_seq(b"TTTGG");

        let find_oriented_edge =
            |g: &CdbgGraph, src_seq: &[u8], dst_seq: &[u8], ov: u8| -> Option<u32> {
                for id in 0..g.nodes.len() as u32 {
                    for is_rc in [false, true] {
                        let h = DirUnitigId::new(id, is_rc);
                        if g.get_stranded_seq(h) == src_seq {
                            for e in g.nodes[id as usize].edges(is_rc) {
                                if e.overlap_k == ov && g.get_stranded_seq(e.target) == dst_seq {
                                    return Some(e.support);
                                }
                            }
                        }
                    }
                }
                None
            };

        // Recounting against the unfiltered bank (recount_bank) preserves the
        // `CTAA -> AACGT` (o = k - 1) junction link with true measured
        // support == 2: one witness per junction-spanning read, zero from the
        // prior contigs.
        let mut stats = RecountStats::default();
        let ev_unfiltered = recount_linear_endpoints(
            &shards,
            &unfiltered_bank,
            k,
            &make_raw_unitigs(),
            RecountConfig::default(),
            &mut stats,
        );
        // Regression contrast: recounting only the filtered `active_bank`
        // (pre-repair behavior at the multi-k stage) yields 0 measured votes
        // and falsely drops the junction link.
        let ev_filtered = recount_linear_endpoints(
            &shards,
            &active_bank,
            k,
            &make_raw_unitigs(),
            RecountConfig::default(),
            &mut stats,
        );
        drop(shards);

        let g_unfiltered =
            finalize_and_link_unitigs(make_raw_unitigs(), ev_unfiltered, k, min_trans_cov);
        assert_valid_built_graph(&g_unfiltered);
        assert_eq!(
            find_oriented_edge(&g_unfiltered, b"CTAA", b"AACGT", 2),
            Some(2),
            "unfiltered recount bank must preserve the filtered junction link with true measured support"
        );
        // Reciprocal (reverse-strand) view of the same link.
        assert_eq!(
            find_oriented_edge(&g_unfiltered, b"ACGTT", b"TTAG", 2),
            Some(2),
            "reciprocal measured junction arc must carry the same support"
        );

        let g_filtered =
            finalize_and_link_unitigs(make_raw_unitigs(), ev_filtered, k, min_trans_cov);
        assert_valid_built_graph(&g_filtered);
        assert_eq!(
            find_oriented_edge(&g_filtered, b"CTAA", b"AACGT", 2),
            None,
            "filtered-bank-only recount must drop the junction (0 measured votes < 2)"
        );
    }

    #[test]
    #[should_panic(expected = "injected I/O error")]
    fn test_m1c01_rev03_scratch_io_failure_panics_visibly() {
        let mut bank = ReadBank::new();
        for _ in 0..5 {
            bank.merged_reads.push_seq(b"AACG");
        }
        let fail_cfg = RecountConfig {
            workspace_cap_bytes: RECOUNT_WORKSPACE_CAP_BYTES,
            inline_limit_bytes: 0,
            max_batch_requests: None,
            fail_scratch_io: true,
        };
        let _ = run_controlled_linker::<u64>(
            3,
            &[b"AACG"],
            &[(b"AAC", false), (b"ACG", false)],
            &bank,
            3,
            fail_cfg,
        );
    }

    #[test]
    #[should_panic(expected = "exceeds u32::MAX")]
    fn test_m1c01_rev03_u32_overflow_panics_visibly() {
        assert_eq!(checked_witness_count_to_u32(65_536), 65_536);
        assert!(GraphEdge::try_from_measured(DirUnitigId::new(0, false), 2, 65_536).is_ok());
        assert!(
            GraphEdge::try_from_measured(DirUnitigId::new(0, false), 2, u32::MAX as u64 + 1)
                .is_err()
        );
        let _ = checked_witness_count_to_u32(u32::MAX as u64 + 1);
    }

    #[test]
    fn test_m1c02_fixture4_bare_and_bordered_circles_and_open_fallback() {
        // (1) Pure cycle `AACG` at k=3 with seam count varied independently of mean depth:
        //     Canonical period is `AACG`. Cyclic k+1 seam window at [-1,0,1,2] mod 4 is `GAAC`.
        //     Give `GAAC` count 17 while the other 3 transitions (`AACG`, `ACGA`, `CGAA`) get 40!
        let mut b = ReadBank::new();
        for _ in 0..17 {
            b.merged_reads.push_seq(b"GAAC");
        }
        for _ in 0..40 {
            b.merged_reads.push_seq(b"AACG");
            b.merged_reads.push_seq(b"ACGA");
            b.merged_reads.push_seq(b"CGAA");
        }
        let g = build_cdbg::<u64>(&b, 3, Some(3));
        assert_valid_built_graph(&g);
        assert_eq!(g.nodes.len(), 1);
        let c = &g.nodes[0];
        assert!(c.is_circular);
        assert_eq!(g.get_unitig_seq(0), b"AACG");
        assert_eq!(
            c.edges_fwd.as_slice(),
            &[GraphEdge::with_support(DirUnitigId::new(0, false), 0, 17)]
        );
        assert_eq!(
            c.edges_rev.as_slice(),
            &[GraphEdge::with_support(DirUnitigId::new(0, true), 0, 17)]
        );
        // Two laps in either direction spell 8 bases.
        let mut two_fwd = g.get_stranded_seq(DirUnitigId::new(0, false));
        two_fwd.extend_from_slice(&g.get_stranded_seq(DirUnitigId::new(0, false))[0..]);
        let mut two_rev = g.get_stranded_seq(DirUnitigId::new(0, true));
        two_rev.extend_from_slice(&g.get_stranded_seq(DirUnitigId::new(0, true))[0..]);
        assert_eq!(two_fwd.len(), 8);
        assert_eq!(two_rev.len(), 8);
        assert_eq!(two_rev, reverse_complement_ascii(&two_fwd));

        // (2) L = 1 circle with `AAAA` witnesses at k=3 -> bare period `A`, two 0M loops.
        let mut b_l1 = ReadBank::new();
        for _ in 0..13 {
            b_l1.merged_reads.push_seq(b"AAAA");
        }
        let g_l1 = build_cdbg::<u64>(&b_l1, 3, Some(3));
        assert_valid_built_graph(&g_l1);
        assert_eq!(g_l1.nodes.len(), 1);
        assert!(g_l1.nodes[0].is_circular);
        assert_eq!(g_l1.get_unitig_seq(0), b"A");
        assert_eq!(
            g_l1.nodes[0].edges_fwd.as_slice(),
            &[GraphEdge::with_support(DirUnitigId::new(0, false), 0, 13)]
        );
        assert_eq!(
            g_l1.nodes[0].edges_rev.as_slice(),
            &[GraphEdge::with_support(DirUnitigId::new(0, true), 0, 13)]
        );

        // (3) Bordered circle `ACGAC` (prefix `AC` == suffix `AC`!) injected before
        //     ordinary linking with measured seam support 10: must NOT double-insert
        //     into `20/10` asymmetry! Both loops must remain `(0M, 10)`.
        //     Canonical rotation of `ACGAC`: min({ACGAC, CGACA, GACAC, ACACG, CACGA},
        //     RC={GTCGT, TCGTC, CGTCG, GTCGT, ...}) = `ACACG` (border `AC`? Wait:
        //     `ACACG` has prefix `AC`, suffix `CG`; to test an actual bordered canonical
        //     sequence, check `ACGAC` directly with seam `CACG` at count 10 and also
        //     `ACGA`... wait: `ACACA` has canonical `ACACA`, prefix `AC` == suffix `CA`?
        //     No: `AC` == `AC` on `ACGAC` before canonicalization, and `AAAAC`?
        //     For canonical sequence with prefix(2) == suffix(2), take `AAAAC` -> no,
        //     `AACAA` -> min rotation is `AAAAC`; in `ACACGAC`, prefix(2)=`AC` == suffix(2)=`AC`!
        //     Let's test `ACGAC` directly (via `RawUnitig` with `seq = b"ACGAC"`, `is_circular = true`)
        //     to directly reproduce the M0 bordered-circle injection before ordinary linking!
        let mut b_border = ReadBank::new();
        // Seam of `ACGAC` at k=3 is positions [-1, 0, 1, 2] mod 5 = `CACG`.
        for _ in 0..10 {
            b_border.merged_reads.push_seq(b"CACG");
        }
        // Also supply `ACGA` (k+1 border witness) 10x to prove circular exclusion blocks ordinary linking!
        for _ in 0..10 {
            b_border.merged_reads.push_seq(b"ACGA");
        }
        let shards_b = accumulate_solid_shards::<u64>(
            &ReadBank::new(),
            &[b"CACGACGA".to_vec()],
            3,
            Some(3),
            Some(50_000),
        );
        let mut raw_border = vec![RawUnitig {
            ordinal: 0,
            seq: b"ACGAC".to_vec(),
            cov: 10.0,
            is_circular: true,
            is_prior_contig: false,
            closure_support: 0,
        }];
        let mut st = RecountStats::default();
        qualify_circular_seams(
            &shards_b,
            &b_border,
            3,
            3,
            &mut raw_border,
            RecountConfig::default(),
            &mut st,
        );
        let ev_b = recount_linear_endpoints(
            &shards_b,
            &b_border,
            3,
            &raw_border,
            RecountConfig::default(),
            &mut st,
        );
        drop(shards_b);
        let g_border = finalize_and_link_unitigs(raw_border, ev_b, 3, 3);
        assert_valid_built_graph(&g_border);
        assert_eq!(g_border.nodes.len(), 1);
        assert!(g_border.nodes[0].is_circular);
        assert_eq!(
            g_border.nodes[0].edges_fwd.as_slice(),
            &[GraphEdge::with_support(DirUnitigId::new(0, false), 0, 10)],
            "bordered circle must not double-insert fwd loop to 20"
        );
        assert_eq!(
            g_border.nodes[0].edges_rev.as_slice(),
            &[GraphEdge::with_support(DirUnitigId::new(0, true), 0, 10)]
        );

        // (4) Wrong-strand return with recoverable linear evidence (`TCGAATTCGA` at k=3:
        //     all 3 canonical k-mers CGA, GAA, AAT are 1-in, 1-out with hairpin returns
        //     `AAT+ -> AAT-` and `CGA- -> CGA+`): directed closure MUST fail and roll back,
        //     and the residual linear walk recovers linear `AATTCGA` (`is_circular == false`)!
        let mut b_ws = ReadBank::new();
        for _ in 0..8 {
            b_ws.merged_reads.push_seq(b"TCGAATTCGA");
        }
        let g_ws = build_cdbg::<u64>(&b_ws, 3, Some(3));
        assert_valid_built_graph(&g_ws);
        assert!(
            g_ws.nodes.iter().all(|n| !n.is_circular),
            "wrong-strand return must NEVER produce a circular unitig"
        );
        assert_eq!(g_ws.nodes.len(), 1);
        assert_eq!(g_ws.get_unitig_seq(0), b"AATTCGA");

        // (5) Under-supported seam open fallback (`REV-02`), including `L < k`:
        //     - `S = AACG` (L=4, k=3): prior-supported lanes keep the topological circle,
        //       seam `GAAC` has 0 reads (< 3) -> opens to `AACGAA` (L+k-1 = 6 bp, linear = `AACGAA`,
        //       all 4 solid 3-mers preserved, is_circular=false, zero self-loops, ordinary-link eligible!).
        //     - `S = A` (L=1 < k=3): opens to `AAA` (L+k-1 = 3 bp, NOT bare `A`!).
        //     - `S = AC` (L=2 < k=3): opens to `ACAC` (L+k-1 = 4 bp, both 3-mers `ACA` & `CAC` preserved!).
        let mut b_open = ReadBank::new();
        // Supply read evidence for an external link from opened `AACGAA` -> `AAATT`?
        // Opened `AACGAA` has canonical `min(AACGAA, TTCGTT) = AACGAA`, ends with `GAA`;
        // external linear `AATT` starts with `AA` (2-base overlap `AA` with `AACGAA`!).
        // Witness for `AACGAA -> AATT` over `AA` is `GAAT`!
        for _ in 0..6 {
            b_open.merged_reads.push_seq(b"AACG");
            b_open.merged_reads.push_seq(b"ACGA");
            b_open.merged_reads.push_seq(b"CGAA");
            b_open.merged_reads.push_seq(b"GAAT"); // links opened `AACGAA` -> `AATT`!
        }
        let (g_open, _) = run_controlled_linker::<u64>(
            3,
            &[b"AACGAAC", b"AACGAATT"],
            &[(b"AACG", true), (b"AATT", false)],
            &b_open,
            3,
            RecountConfig::default(),
        );
        assert_valid_built_graph(&g_open);
        assert!(g_open.nodes.iter().all(|n| !n.is_circular));
        let opened_node = g_open
            .nodes
            .iter()
            .find(|n| g_open.get_unitig_seq(n.id) == b"AACGAA")
            .expect("failed seam on AACG must open to L+k-1 = 6 bp linear AACGAA");
        assert!(
            opened_node
                .edges_fwd
                .iter()
                .any(|e| g_open.get_stranded_seq(e.target) == b"AATT"
                    && e.overlap_k == 2
                    && e.support == 6),
            "opened failed circle must be eligible for ordinary linking to distinct nodes"
        );

        // `L = 1 < k = 3` (`S = "A"` -> `"AAA"`) and `L = 2 < k = 3` (`S = "AC"` -> `"ACAC"`):
        let (g_l1_open, _) = run_controlled_linker::<u64>(
            3,
            &[b"AAAA"],
            &[(b"A", true)],
            &ReadBank::new(),
            3,
            RecountConfig::default(),
        );
        assert_valid_built_graph(&g_l1_open);
        assert_eq!(g_l1_open.nodes.len(), 1);
        assert!(!g_l1_open.nodes[0].is_circular);
        assert_eq!(g_l1_open.get_unitig_seq(0), b"AAA");
        assert!(g_l1_open.nodes[0].edges_fwd.is_empty());
        assert!(g_l1_open.nodes[0].edges_rev.is_empty());

        let (g_l2_open, _) = run_controlled_linker::<u64>(
            3,
            &[b"ACACA"],
            &[(b"AC", true)],
            &ReadBank::new(),
            3,
            RecountConfig::default(),
        );
        assert_valid_built_graph(&g_l2_open);
        assert_eq!(g_l2_open.nodes.len(), 1);
        assert!(!g_l2_open.nodes[0].is_circular);
        assert_eq!(g_l2_open.get_unitig_seq(0), b"ACAC");
        assert!(g_l2_open.nodes[0].edges_fwd.is_empty());
        assert!(g_l2_open.nodes[0].edges_rev.is_empty());
    }

    #[test]
    fn test_m1c01_production_sized_recount_batch_at_16mib_cap() {
        // Finding 1 (`M1C-01` / `NOTE-02`): exercise production-sized recount
        // batches at the exact 16 MiB cap (`RecountConfig::default()`) with
        // wide `K = [u64; 4]` (40B scanner keys, 48B witness requests),
        // multi-threaded worker buffers + oversized reads (> 4 KiB), both
        // seam and linear (inline + scratch) passes, and telemetry formatting.
        assert_eq!(RECOUNT_WORKSPACE_CAP_BYTES, 16 * 1024 * 1024);
        assert_eq!(std::mem::size_of::<WitnessKey<[u64; 4]>>(), 40);
        assert_eq!(std::mem::size_of::<WitnessRequest<[u64; 4]>>(), 48);
        assert_eq!(std::mem::size_of::<(u32, u8)>(), 8);
        assert_eq!(std::mem::size_of::<AtomicU64>(), 8);

        let k = 79usize;
        let bases = [b'A', b'C', b'G', b'T'];
        // Strongly C-skewed 60-bp core prevents any accidental RC or spacer collision.
        let core60 = b"CCCGCCCACCCGTCCCGCCCACCCGTCCCGCCCACCCGTCCCGCCCACCCGTCCCGCCCA";
        assert_eq!(core60.len(), 60);

        let encode_base4 = |mut v: usize, digits: usize, out: &mut Vec<u8>| {
            for _ in 0..digits {
                out.push(bases[v & 0b11]);
                v >>= 2;
            }
        };

        let make_circle_seq = |idx: usize| -> Vec<u8> {
            let mut seq = Vec::with_capacity(k);
            encode_base4(idx, 18, &mut seq);
            seq.extend_from_slice(core60);
            seq.push(b'C');
            debug_assert_eq!(seq.len(), k);
            seq
        };

        let make_linear_seq = |idx: usize| -> Vec<u8> {
            let mut seq = Vec::with_capacity(k + 1);
            encode_base4(idx, 10, &mut seq);
            seq.extend_from_slice(core60);
            encode_base4(idx, 10, &mut seq);
            debug_assert_eq!(seq.len(), k + 1);
            seq
        };

        let build_shards_from_buckets = |mut buckets: Vec<Vec<[u64; 4]>>| {
            buckets
                .drain(..)
                .map(|mut kmers| {
                    kmers.sort_unstable();
                    kmers.dedup();
                    let nodes = vec![
                        SolidKmerNode {
                            cov: 10,
                            mask: 0xFF,
                            visited: 0,
                            is_prior: false,
                        };
                        kmers.len()
                    ];
                    SortedSolidKmerShard::from_sorted(kmers, nodes, k)
                })
                .collect::<Vec<_>>()
        };

        // Construct a ReadBank with short reads and a 24 KiB oversized read
        // (> RECOUNT_MAX_PARALLEL_READ_LEN) to verify bounded worker buffers
        // plus exact sequential oversized fallback.
        let mut bank = ReadBank::new();

        let c0_seq = make_circle_seq(0);
        let mut c0_seam = Vec::with_capacity(k + 1);
        c0_seam.push(c0_seq[k - 1]);
        c0_seam.extend_from_slice(&c0_seq);
        for _ in 0..7 {
            bank.pe_reverse.push_seq(&c0_seam);
        }

        let c1_seq = make_circle_seq(1);
        let mut c1_seam = Vec::with_capacity(k + 1);
        c1_seam.push(c1_seq[k - 1]);
        c1_seam.extend_from_slice(&c1_seq);

        let l0_seq = make_linear_seq(0);
        let mut l0_witness = l0_seq.clone();
        l0_witness.push(b'A'); // base 0: triggers both class-0 and class-1 on fwd
        for _ in 0..9 {
            bank.merged_reads.push_seq(&l0_witness);
        }

        let l1_seq = make_linear_seq(1);
        let mut l1_witness = l1_seq.clone();
        l1_witness.push(b'C'); // base 1: triggers both class-0 and class-1 on fwd

        let mut oversized_read = vec![b'T'; 24 * 1024];
        let mut pos = 128usize;
        for _ in 0..5 {
            oversized_read[pos..pos + c1_seam.len()].copy_from_slice(&c1_seam);
            pos += c1_seam.len() + 64;
        }
        for _ in 0..6 {
            oversized_read[pos..pos + l1_witness.len()].copy_from_slice(&l1_witness);
            pos += l1_witness.len() + 64;
        }
        bank.pe_forward.push_seq(&oversized_read);

        with_threads(4, || {
            let cfg = RecountConfig::default();
            let scan_plan = recount_scan_buf_plan(&bank, k, cfg.workspace_cap_bytes);
            assert!(
                scan_plan.max_read_len == 24 * 1024
                    && scan_plan.worker_buf_cap <= RECOUNT_MAX_PARALLEL_READ_LEN,
                "oversized read must trigger bounded parallel worker cap + single-buffer fallback"
            );

            // (1) Production-sized circular seam pass at the exact 16 MiB cap:
            //     `seam_max_reqs + 1024` distinct circles force >= 2 batches
            //     with batch 1 right at the 16 MiB ceiling.
            let seam_per_req = std::mem::size_of::<usize>() + std::mem::size_of::<u32>();
            let seam_max_reqs = max_requests_per_batch::<[u64; 4]>(cfg, 0, seam_per_req, scan_plan);
            assert!(seam_max_reqs >= 100_000);

            let n_circles = seam_max_reqs + 1_024;
            let mut seam_buckets: Vec<Vec<[u64; 4]>> =
                (0..NUM_SHARDS).map(|_| Vec::new()).collect();
            let mut circ_unitigs: Vec<RawUnitig> = Vec::with_capacity(n_circles);
            let mut seam_win = vec![0u8; k + 1];
            for idx in 0..n_circles {
                let seq = make_circle_seq(idx);
                seam_win[0] = seq[k - 1];
                seam_win[1..].copy_from_slice(&seq);
                let u_fwd = <[u64; 4]>::from_ascii(&seam_win[..k]);
                let u_rev = u_fwd.rev_comp(k);
                let u_can = if u_rev < u_fwd { u_rev } else { u_fwd };
                let last_b = ASCII_TO_2BIT[seam_win[k] as usize];
                let (v_fwd, v_rev) = <[u64; 4]>::roll_next(u_fwd, u_rev, last_b, k);
                let v_can = if v_rev < v_fwd { v_rev } else { v_fwd };
                seam_buckets[shard_idx(u_can)].push(u_can);
                seam_buckets[shard_idx(v_can)].push(v_can);
                circ_unitigs.push(RawUnitig {
                    ordinal: idx,
                    seq,
                    cov: 10.0,
                    is_circular: true,
                    is_prior_contig: false,
                    closure_support: 0,
                });
            }
            let seam_shards = build_shards_from_buckets(seam_buckets);

            let mut seam_stats = RecountStats::default();
            qualify_circular_seams(
                &seam_shards,
                &bank,
                k,
                3,
                &mut circ_unitigs,
                cfg,
                &mut seam_stats,
            );
            assert!(
                seam_stats.seam_batches >= 2,
                "expected >= 2 seam batches at 16 MiB cap, got {}",
                seam_stats.seam_batches
            );
            assert_eq!(seam_stats.batches, seam_stats.seam_batches);
            assert!(
                seam_stats.peak_workspace_bytes <= RECOUNT_WORKSPACE_CAP_BYTES,
                "seam peak {} B exceeded 16 MiB cap",
                seam_stats.peak_workspace_bytes
            );
            assert!(
                seam_stats.peak_workspace_bytes > 15 * 1024 * 1024,
                "seam batch should exercise near-cap 16 MiB workspace, got {} B",
                seam_stats.peak_workspace_bytes
            );
            assert!(circ_unitigs[0].is_circular && circ_unitigs[0].closure_support == 7);
            assert!(circ_unitigs[1].is_circular && circ_unitigs[1].closure_support == 5);
            assert!(
                !circ_unitigs[2].is_circular
                    && circ_unitigs[2].closure_support == 0
                    && circ_unitigs[2].seq.len() == k + k - 1
            );
            drop(circ_unitigs);
            drop(seam_shards);

            // (2) Production-sized linear recount at the exact 16 MiB cap in
            //     BOTH Inline mode (11,000 distinct unitigs -> 176,000 distinct
            //     requests) and Scratch mode (33,000 unitigs > 2 MiB inline cap).
            let n_distinct_linear = 11_000usize;
            let mut lin_buckets: Vec<Vec<[u64; 4]>> = (0..NUM_SHARDS).map(|_| Vec::new()).collect();
            let mut distinct_seqs: Vec<Vec<u8>> = Vec::with_capacity(n_distinct_linear);
            for idx in 0..n_distinct_linear {
                let seq = make_linear_seq(idx);
                let prev_fwd = <[u64; 4]>::from_ascii(&seq[..k]);
                let prev_rev = prev_fwd.rev_comp(k);
                let prev_can = if prev_rev < prev_fwd {
                    prev_rev
                } else {
                    prev_fwd
                };
                let u_fwd = <[u64; 4]>::from_ascii(&seq[1..k + 1]);
                let u_rev = u_fwd.rev_comp(k);
                let u_can = if u_rev < u_fwd { u_rev } else { u_fwd };
                lin_buckets[shard_idx(prev_can)].push(prev_can);
                lin_buckets[shard_idx(u_can)].push(u_can);
                for b in 0..4u8 {
                    let (vf, vr) = <[u64; 4]>::roll_next(u_fwd, u_rev, b, k);
                    let vc = if vr < vf { vr } else { vf };
                    lin_buckets[shard_idx(vc)].push(vc);
                    let (rf, rr) = <[u64; 4]>::roll_next(prev_rev, prev_fwd, b, k);
                    let rc = if rr < rf { rr } else { rf };
                    lin_buckets[shard_idx(rc)].push(rc);
                }
                distinct_seqs.push(seq);
            }
            let lin_shards = build_shards_from_buckets(lin_buckets);

            // (2a) Inline mode at 16 MiB cap.
            let lin_inline: Vec<RawUnitig> = distinct_seqs
                .iter()
                .enumerate()
                .map(|(ordinal, seq)| RawUnitig {
                    ordinal,
                    seq: seq.clone(),
                    cov: 10.0,
                    is_circular: false,
                    is_prior_contig: false,
                    closure_support: 0,
                })
                .collect();
            let mut inline_stats = RecountStats::default();
            let mut ev_inline = recount_linear_endpoints(
                &lin_shards,
                &bank,
                k,
                &lin_inline,
                cfg,
                &mut inline_stats,
            );
            assert!(!inline_stats.used_scratch_file);
            assert_eq!(inline_stats.scratch_bytes, 0);
            assert!(
                inline_stats.linear_batches >= 2,
                "176k unique requests must span >= 2 batches at 16 MiB cap, got {}",
                inline_stats.linear_batches
            );
            assert!(
                inline_stats.peak_workspace_bytes <= RECOUNT_WORKSPACE_CAP_BYTES,
                "inline peak {} B exceeded 16 MiB cap",
                inline_stats.peak_workspace_bytes
            );
            assert!(
                inline_stats.peak_workspace_bytes > 15 * 1024 * 1024,
                "inline batch should exercise near-cap 16 MiB workspace, got {} B",
                inline_stats.peak_workspace_bytes
            );
            assert_eq!(ev_inline.get_slot(0, false, 0, 0), 9);
            assert_eq!(ev_inline.get_slot(0, false, 1, 0), 9);
            assert_eq!(ev_inline.get_slot(0, false, 0, 1), 0);
            assert_eq!(ev_inline.get_slot(1, false, 0, 1), 6);
            assert_eq!(ev_inline.get_slot(1, false, 1, 1), 6);
            assert_eq!(ev_inline.get_slot(1, false, 0, 0), 0);
            drop(ev_inline);
            drop(lin_inline);

            // (2b) Scratch-file spill mode at 16 MiB cap (33,000 * 64 B > 2 MiB).
            let total_scratch_rows = n_distinct_linear * 3;
            let mut lin_scratch: Vec<RawUnitig> = Vec::with_capacity(total_scratch_rows);
            for rep in 0..3 {
                for (i, seq) in distinct_seqs.iter().enumerate() {
                    lin_scratch.push(RawUnitig {
                        ordinal: rep * n_distinct_linear + i,
                        seq: seq.clone(),
                        cov: 10.0,
                        is_circular: false,
                        is_prior_contig: false,
                        closure_support: 0,
                    });
                }
            }
            let mut scratch_stats = RecountStats::default();
            let mut ev_scratch = recount_linear_endpoints(
                &lin_shards,
                &bank,
                k,
                &lin_scratch,
                cfg,
                &mut scratch_stats,
            );
            assert!(scratch_stats.used_scratch_file);
            assert_eq!(
                scratch_stats.scratch_bytes,
                (total_scratch_rows * RECOUNT_ROW_BYTES) as u64
            );
            assert!(
                scratch_stats.linear_batches >= 4,
                "528k requests must span >= 4 batches at 16 MiB cap, got {}",
                scratch_stats.linear_batches
            );
            assert!(
                scratch_stats.peak_workspace_bytes <= RECOUNT_WORKSPACE_CAP_BYTES,
                "scratch peak {} B exceeded 16 MiB cap",
                scratch_stats.peak_workspace_bytes
            );
            assert!(
                scratch_stats.peak_workspace_bytes > 15 * 1024 * 1024,
                "scratch batch should exercise near-cap 16 MiB workspace, got {} B",
                scratch_stats.peak_workspace_bytes
            );
            assert_eq!(ev_scratch.get_slot(0, false, 0, 0), 9);
            assert_eq!(ev_scratch.get_slot(1, false, 1, 1), 6);
            assert_eq!(ev_scratch.get_slot(2 * n_distinct_linear, false, 0, 0), 9);
            assert_eq!(
                ev_scratch.get_slot(2 * n_distinct_linear + 1, false, 1, 1),
                6
            );

            // (3) Recount telemetry formatting contract.
            let telemetry = format_recount_telemetry(k, total_scratch_rows, scratch_stats, 42.5);
            assert!(telemetry.contains("[BUILD_RECOUNT]"));
            assert!(telemetry.contains(&format!("recount_batches={}", scratch_stats.batches)));
            assert!(telemetry.contains(&format!(
                "recount_scratch_bytes={}",
                scratch_stats.scratch_bytes
            )));
            assert!(telemetry.contains("recount_wall_ms=42.5"));
            assert!(telemetry.contains(&format!(
                "peak_workspace_bytes={}",
                scratch_stats.peak_workspace_bytes
            )));
        });
    }

    #[test]
    fn test_m1c01_oversized_read_exceeding_16mib_respects_cap_and_exact_witnesses() {
        // M1C R2 Finding 1 regression: a ReadBank record strictly larger than
        // the 16 MiB recount workspace cap (16,777,217 bases) must stream in
        // bounded overlapping windows (`<= RECOUNT_MAX_OVERSIZED_CHUNK_LEN`),
        // enforce the 16 MiB cap unconditionally (no bypass), and report exact
        // circular-seam, linear class-0 (`k + 1`), and linear class-1 (`k + 2`)
        // witness counts across chunk boundaries.
        const HUGE_READ_LEN: usize = RECOUNT_WORKSPACE_CAP_BYTES + 1;
        let k = 21usize;

        let c_seq = b"CACGAGCGCTCGAGCGACAGC".to_vec();
        assert_eq!(c_seq.len(), k);
        let mut c_seam = Vec::with_capacity(k + 1);
        c_seam.push(c_seq[k - 1]);
        c_seam.extend_from_slice(&c_seq);
        let c_seam_rc = reverse_complement_ascii(&c_seam);

        let l_seq = b"GCACGTACGATCGATCGTACGC".to_vec();
        assert_eq!(l_seq.len(), k + 1);
        let mut l_w_c = l_seq.clone();
        l_w_c.push(b'C'); // base 1: triggers class-0 and class-1 on fwd
        let l_w_c_rc = reverse_complement_ascii(&l_w_c);
        let mut l_w_g_k1 = l_seq[1..].to_vec();
        l_w_g_k1.push(b'G'); // base 2: surrounded by 'T' != l_seq[0] ('G'), class-0 only

        let mut bank = ReadBank::new();
        // Short reads exercise parallel worker buffers before the sequential
        // bounded-window oversized read scan runs.
        for _ in 0..2 {
            bank.merged_reads.push_seq(&c_seam);
        }

        // Construct a 16,777,217-base all-'T' (`0b11`) record in `pe_forward`
        // and patch exact witness sequences at start, chunk-boundary, and tail
        // offsets.
        let num_words = HUGE_READ_LEN.div_ceil(32);
        let mut data = vec![!0u64; num_words];
        let rem_bases = HUGE_READ_LEN % 32;
        if rem_bases != 0 {
            data[num_words - 1] = (1u64 << (rem_bases * 2)) - 1;
        }
        bank.pe_forward = BitSeqArena {
            data,
            offsets: vec![0],
            lengths: vec![HUGE_READ_LEN as u32],
        };

        let patch_arena_ascii = |arena: &mut BitSeqArena, id: u32, pos: usize, seq: &[u8]| {
            let base_offset = arena.offsets[id as usize] + pos as u64;
            for (i, &b) in seq.iter().enumerate() {
                let gpos = base_offset + i as u64;
                let word_idx = (gpos >> 5) as usize;
                let shift = (gpos & 31) << 1;
                let code = ASCII_TO_2BIT[b as usize] as u64;
                arena.data[word_idx] =
                    (arena.data[word_idx] & !(0b11u64 << shift)) | (code << shift);
            }
        };

        // Window boundaries produced by `win_cap = RECOUNT_MAX_OVERSIZED_CHUNK_LEN`
        // and `overlap = k + 1`: window `m` ends at `win_cap + m * (win_cap - overlap)`.
        let win_cap = RECOUNT_MAX_OVERSIZED_CHUNK_LEN;
        let overlap = k + 1;
        let step = win_cap - overlap;
        let b0 = win_cap;
        let b1 = win_cap + step;
        let b2 = win_cap + 2 * step;
        let b3 = win_cap + 3 * step;
        let b4 = win_cap + 4 * step;
        let b5 = win_cap + 5 * step;

        // 5 circular-seam placements in the >16 MiB read (plus 2 short reads = 7).
        let tail_c_pos = HUGE_READ_LEN - c_seam.len();
        patch_arena_ascii(&mut bank.pe_forward, 0, 0, &c_seam);
        patch_arena_ascii(&mut bank.pe_forward, 0, b0 - (k + 1), &c_seam);
        patch_arena_ascii(&mut bank.pe_forward, 0, b1 - k, &c_seam);
        patch_arena_ascii(&mut bank.pe_forward, 0, b2 - (k / 2), &c_seam_rc);
        patch_arena_ascii(&mut bank.pe_forward, 0, tail_c_pos, &c_seam);

        // 5 linear class-0 + class-1 (`C`) placements spanning window ends and
        // exact `(k + 1)`-overlap seams (forward + RC + tail).
        let tail_l_pos = HUGE_READ_LEN - 1024 - l_w_c.len();
        patch_arena_ascii(&mut bank.pe_forward, 0, 128, &l_w_c);
        patch_arena_ascii(&mut bank.pe_forward, 0, b3 - (k + 2), &l_w_c);
        patch_arena_ascii(&mut bank.pe_forward, 0, b4 - (k + 1), &l_w_c);
        patch_arena_ascii(&mut bank.pe_forward, 0, b5 - (k + 1), &l_w_c_rc);
        patch_arena_ascii(&mut bank.pe_forward, 0, tail_l_pos, &l_w_c);

        // 3 linear class-0-only (`G`) placements (flanked by 'T' != l_seq[0]).
        patch_arena_ascii(&mut bank.pe_forward, 0, 512, &l_w_g_k1);
        patch_arena_ascii(&mut bank.pe_forward, 0, b4 + 1024, &l_w_g_k1);
        patch_arena_ascii(&mut bank.pe_forward, 0, HUGE_READ_LEN - 2048, &l_w_g_k1);

        let pe_fwd = &bank.pe_forward;
        let seam_slice = pe_fwd.extract_subseq_ascii(0, b4 - (k + 1), l_w_c.len());
        assert_eq!(seam_slice, l_w_c);

        // Populate solid shards for both the circular seam and all 16 linear endpoints.
        let mut buckets: Vec<Vec<u64>> = (0..NUM_SHARDS).map(|_| Vec::new()).collect();
        let mut push_canon = |km: u64| {
            let rc = km.rev_comp(k);
            let can = if rc < km { rc } else { km };
            buckets[shard_idx(can)].push(can);
        };
        push_canon(<u64 as KmerInt>::from_ascii(&c_seam[..k]));
        push_canon(<u64 as KmerInt>::from_ascii(&c_seam[1..k + 1]));

        let prev_fwd = <u64 as KmerInt>::from_ascii(&l_seq[..k]);
        let prev_rev = prev_fwd.rev_comp(k);
        let u_fwd = <u64 as KmerInt>::from_ascii(&l_seq[1..k + 1]);
        let u_rev = u_fwd.rev_comp(k);
        push_canon(prev_fwd);
        push_canon(u_fwd);
        for b in 0..4u8 {
            let (vf, _) = u64::roll_next(u_fwd, u_rev, b, k);
            push_canon(vf);
            let (rf, _) = u64::roll_next(prev_rev, prev_fwd, b, k);
            push_canon(rf);
        }
        let shards: Vec<SortedSolidKmerShard<u64>> = buckets
            .into_iter()
            .map(|mut kmers| {
                kmers.sort_unstable();
                kmers.dedup();
                let nodes = vec![
                    SolidKmerNode {
                        cov: 10,
                        mask: 0xFF,
                        visited: 0,
                        is_prior: false,
                    };
                    kmers.len()
                ];
                SortedSolidKmerShard::from_sorted(kmers, nodes, k)
            })
            .collect();

        with_threads(4, || {
            let cfg = RecountConfig::default();
            let scan_plan = recount_scan_buf_plan(&bank, k, cfg.workspace_cap_bytes);
            assert_eq!(scan_plan.max_read_len, HUGE_READ_LEN);
            assert_eq!(scan_plan.oversized_buf_cap, RECOUNT_MAX_OVERSIZED_CHUNK_LEN);
            assert!(
                scan_plan.peak_budget_bytes
                    <= RECOUNT_MAX_PARALLEL_WORKER_BYTES.max(RECOUNT_MAX_OVERSIZED_CHUNK_LEN)
            );

            // Wide `[u64; 4]` batch planner must also fit cleanly under 16 MiB.
            let wide_max = max_requests_per_batch::<[u64; 4]>(
                cfg,
                RECOUNT_INLINE_LIMIT_BYTES + RECOUNT_MAX_BATCH_ORDS * RECOUNT_ROW_BYTES,
                0,
                scan_plan,
            );
            assert!(wide_max >= 100_000);

            let mut circ = vec![RawUnitig {
                ordinal: 0,
                seq: c_seq.clone(),
                cov: 10.0,
                is_circular: true,
                is_prior_contig: false,
                closure_support: 0,
            }];
            let mut seam_stats = RecountStats::default();
            qualify_circular_seams(&shards, &bank, k, 3, &mut circ, cfg, &mut seam_stats);
            assert_eq!(seam_stats.seam_batches, 1);
            assert!(
                seam_stats.peak_workspace_bytes <= cfg.workspace_cap_bytes,
                "seam recount peak {} B exceeded 16 MiB cap",
                seam_stats.peak_workspace_bytes
            );
            assert!(circ[0].is_circular);
            assert_eq!(circ[0].closure_support, 7);

            let lin_unitigs = vec![RawUnitig {
                ordinal: 0,
                seq: l_seq.clone(),
                cov: 10.0,
                is_circular: false,
                is_prior_contig: false,
                closure_support: 0,
            }];
            let mut lin_stats = RecountStats::default();
            let mut ev =
                recount_linear_endpoints(&shards, &bank, k, &lin_unitigs, cfg, &mut lin_stats);
            assert_eq!(lin_stats.linear_batches, 1);
            assert!(
                lin_stats.peak_workspace_bytes <= cfg.workspace_cap_bytes,
                "linear recount peak {} B exceeded 16 MiB cap",
                lin_stats.peak_workspace_bytes
            );
            assert_eq!(ev.get_slot(0, false, 0, 1), 5);
            assert_eq!(ev.get_slot(0, false, 1, 1), 5);
            assert_eq!(ev.get_slot(0, false, 0, 2), 3);
            assert_eq!(ev.get_slot(0, false, 1, 2), 0);
            assert_eq!(ev.get_slot(0, false, 0, 0), 0);
        });
    }

    #[test]
    fn test_m1d02_adaptive_min_trans_cov_30x_vs_150x_and_low_copy_plasmid() {
        // M1D-02 (FB-AUD-009.1): verify adaptive `min_trans_cov(k)` derived from
        // the read k-mer coverage histogram:
        //   (a) stays at the floor (2) at 30x depth so valleys do not collapse;
        //   (b) scales upward with depth at 150x (filtering recurrent error k-mers)
        //       while staying safely below a ~0.27x low-copy plasmid (~40x reads);
        //   (c) is strictly deterministic across thread counts (`-t 1` vs `-t 4`).
        let k = 31usize;
        let read_len = 150usize;
        let alphabet = [b'A', b'C', b'G', b'T'];
        let chrom = dna_seq(10_000, 0xD002_0001);
        let plasmid = dna_seq(2_000, 0xD002_0002);

        let sim_circular_reads = |bank: &mut ReadBank, genome: &[u8], depth: usize, seed: u64| {
            let n_reads = (genome.len() * depth) / read_len;
            let mut rng = seed;
            let mut read = Vec::with_capacity(read_len);
            for i in 0..n_reads {
                rng = splitmix64(rng.wrapping_add(i as u64).wrapping_add(1));
                let start = (rng as usize) % genome.len();
                read.clear();
                for j in 0..read_len {
                    let base = genome[(start + j) % genome.len()];
                    if splitmix64(rng ^ ((j as u64).wrapping_mul(0x9E37_79B9))) % 100 == 0 {
                        let idx = ASCII_TO_2BIT[base as usize] as usize;
                        let alt = 1 + (splitmix64(rng.wrapping_add(j as u64 * 31)) % 3) as usize;
                        read.push(alphabet[(idx + alt) % 4]);
                    } else {
                        read.push(base);
                    }
                }
                bank.merged_reads.push_seq(&read);
            }
        };

        let mut bank_30x = ReadBank::new();
        sim_circular_reads(&mut bank_30x, &chrom, 30, 0x3030_0001);

        let mut bank_150x = ReadBank::new();
        sim_circular_reads(&mut bank_150x, &chrom, 150, 0x1500_0001);
        // Low-copy plasmid (~0.27x of 150x chromosome depth).
        sim_circular_reads(&mut bank_150x, &plasmid, 40, 0x1500_0002);

        let est_30x = estimate_adaptive_min_trans_cov::<u64>(&bank_30x, k);
        let est_150x_t1 = with_threads(1, || estimate_adaptive_min_trans_cov::<u64>(&bank_150x, k));
        let est_150x_t4 = with_threads(4, || estimate_adaptive_min_trans_cov::<u64>(&bank_150x, k));
        assert_eq!(
            est_150x_t1, est_150x_t4,
            "adaptive threshold estimate must be deterministic across thread counts"
        );

        assert_eq!(
            est_30x.min_trans_cov, ADAPTIVE_MIN_TRANS_COV_FLOOR,
            "30x fixture must use floor min_trans_cov=2 (got {:?})",
            est_30x
        );
        assert!(
            (10..=28).contains(&est_30x.genomic_mode),
            "30x genomic k-mer mode out of expected band: {:?}",
            est_30x
        );
        assert!(
            est_150x_t1.min_trans_cov > est_30x.min_trans_cov,
            "150x adaptive min_trans_cov ({}) must exceed 30x ({})",
            est_150x_t1.min_trans_cov,
            est_30x.min_trans_cov
        );
        assert!(
            (4..=ADAPTIVE_MIN_TRANS_COV_CEIL).contains(&est_150x_t1.min_trans_cov),
            "150x adaptive min_trans_cov must stay in [4, {}] (got {:?})",
            ADAPTIVE_MIN_TRANS_COV_CEIL,
            est_150x_t1
        );
        assert!(
            (65..=125).contains(&est_150x_t1.genomic_mode),
            "150x genomic k-mer mode out of expected band: {:?}",
            est_150x_t1
        );

        // Verify full adaptive cDBG builds cleanly at 30x and 150x (preserving the
        // low-copy plasmid) with `-t 1 == -t 4` bit-identity.
        let g_30x = build_cdbg::<u64>(&bank_30x, k, None);
        assert_valid_built_graph(&g_30x);
        assert!(
            g_30x.total_active_bases() >= 9_500,
            "30x adaptive build must preserve the 10 kb chromosome without collapse (got {} bp)",
            g_30x.total_active_bases()
        );

        let g_150x_t1 = with_threads(1, || build_cdbg::<u64>(&bank_150x, k, None));
        let g_150x_t4 = with_threads(4, || build_cdbg::<u64>(&bank_150x, k, None));
        assert_valid_built_graph(&g_150x_t1);
        assert_eq!(
            graph_snapshot(&g_150x_t1),
            graph_snapshot(&g_150x_t4),
            "adaptive cDBG build must be bit-identical across thread counts"
        );

        let graph_has_marker = |g: &CdbgGraph, marker: &[u8]| -> bool {
            let rc = reverse_complement_ascii(marker);
            g.nodes.iter().any(|n| {
                if n.is_deleted {
                    return false;
                }
                let seq = g.get_unitig_seq(n.id);
                let mut doubled = seq.clone();
                if n.is_circular {
                    doubled.extend_from_slice(&seq);
                }
                doubled
                    .windows(marker.len())
                    .any(|w| w == marker || w == rc.as_slice())
            })
        };
        let chrom_marker = &chrom[4_000..4_060];
        let plasmid_marker = &plasmid[900..960];
        assert!(
            graph_has_marker(&g_150x_t1, chrom_marker),
            "150x adaptive build must retain chromosome sequence"
        );
        assert!(
            graph_has_marker(&g_150x_t1, plasmid_marker),
            "150x adaptive build must retain low-copy plasmid sequence"
        );
    }

    #[test]
    fn test_m1d02_prior_contig_protection_without_cov_inflation() {
        // M1D-02 (FB-AUD-009.1): prior contigs are protected via explicit
        // `prior_mask` -> `is_prior` -> `is_prior_contig` flags without adding
        // `+100` to read-derived `kmer_cov`. `prior_cov` is used strictly as a
        // fallback when zero reads cover a prior-contig k-mer.
        let k = 31usize;
        let prior_with_reads = dna_seq(500, 0x9A01_0001);
        let prior_interior_only = dna_seq(500, 0x9A01_0002);
        let prior_no_hint = dna_seq(500, 0x9A01_0003);
        let read_only = dna_seq(500, 0x9A01_0004);

        let mut bank = ReadBank::new();
        for _ in 0..12 {
            bank.merged_reads.push_seq(&prior_with_reads);
            bank.merged_reads.push_seq(&read_only);
        }

        let priors = [
            PriorContig {
                seq: prior_with_reads.as_slice(),
                prior_cov: Some(20.0),
            },
            PriorContig {
                seq: prior_interior_only.as_slice(),
                prior_cov: Some(25.0),
            },
            PriorContig {
                seq: prior_no_hint.as_slice(),
                prior_cov: None,
            },
        ];

        let g_t1 = with_threads(1, || {
            build_cdbg_with_prior_contigs_ext::<u64>(&bank, &priors, k, Some(4), Some(50_000), None)
        });
        let g_t4 = with_threads(4, || {
            build_cdbg_with_prior_contigs_ext::<u64>(&bank, &priors, k, Some(4), Some(50_000), None)
        });
        assert_valid_built_graph(&g_t1);
        assert_eq!(
            graph_snapshot(&g_t1),
            graph_snapshot(&g_t4),
            "prior-contig build must be deterministic across thread counts"
        );
        assert_eq!(
            g_t1.nodes.len(),
            4,
            "all 3 prior contigs (including 0-read ones) and 1 read-only contig must survive"
        );

        let find_node = |raw_seq: &[u8]| -> &UnitigNode {
            let canon = canonicalize_linear_seq(raw_seq.to_vec());
            g_t1.nodes
                .iter()
                .find(|n| !n.is_deleted && g_t1.get_unitig_seq(n.id) == canon)
                .expect("expected unitig missing from built graph")
        };

        let n_prior_reads = find_node(&prior_with_reads);
        assert!(
            n_prior_reads.is_prior_contig,
            "read-covered prior contig must set is_prior_contig=true"
        );
        assert!(
            (11.0..=12.5).contains(&n_prior_reads.kmer_cov),
            "read-covered prior contig must report true ~12x read depth without +100 inflation (got {:.2})",
            n_prior_reads.kmer_cov
        );

        let n_prior_interior = find_node(&prior_interior_only);
        assert!(
            n_prior_interior.is_prior_contig,
            "0-read prior contig must set is_prior_contig=true"
        );
        assert!(
            (24.5..=25.5).contains(&n_prior_interior.kmer_cov),
            "0-read prior contig must fall back to authentic prior_cov=25.0 without +100 inflation (got {:.2})",
            n_prior_interior.kmer_cov
        );

        let n_prior_no_hint = find_node(&prior_no_hint);
        assert!(
            n_prior_no_hint.is_prior_contig,
            "0-read hintless prior contig must set is_prior_contig=true"
        );
        assert!(
            (0.9..=1.1).contains(&n_prior_no_hint.kmer_cov),
            "0-read hintless prior contig must default to 1.0 without +100 inflation (got {:.2})",
            n_prior_no_hint.kmer_cov
        );

        let n_read_only = find_node(&read_only);
        assert!(
            !n_read_only.is_prior_contig,
            "pure read-only contig must keep is_prior_contig=false"
        );
        assert!(
            (11.0..=12.5).contains(&n_read_only.kmer_cov),
            "read-only contig must report true ~12x read depth (got {:.2})",
            n_read_only.kmer_cov
        );
    }

    #[test]
    fn test_m1d02_adaptive_bounds_calibration_and_plasmid_peak_guard() {
        // M1D-02 (FB-AUD-009.1) calibration regression suite:
        //   (a) depth calibration stays at 2 for 30x-50x, 3 for ~70x-80x, and
        //       4..=5 for 100x-150x (never 11-12, avoiding Illumina AT/GC
        //       dropout over-pruning on CS-BS01/CS-SE01);
        //   (b) bounded `err_end` walk never walks past a low-depth 3x-9x
        //       chromosomal distribution onto a high-copy plasmid peak
        //       (CS-SA01_30x/50x/100x at k=127).
        assert_eq!(ADAPTIVE_MIN_TRANS_COV_CEIL, 4);

        let make_peak_hist = |mode: usize, valley_at: usize| -> [u64; KMER_HIST_MAX + 1] {
            let mut hist = [0u64; KMER_HIST_MAX + 1];
            // Decaying sequencing-error tail reaching a minimum at `valley_at`.
            for c in 1..=valley_at.min(KMER_HIST_MAX) {
                let shift = ((c - 1) * 3).min(60);
                hist[c] = (1_000_000u64 >> shift).max(10);
            }
            // Broad genomic peak centered at `mode`.
            let sigma = ((mode as f64).sqrt()).max(2.0);
            for c in (valley_at + 1)..=KMER_HIST_MAX {
                let z = (c as f64 - mode as f64) / sigma;
                let count = (200_000.0 * (-0.5 * z * z).exp()) as u64;
                hist[c] = hist[c].saturating_add(count);
            }
            hist
        };

        let est_mode20 = derive_adaptive_min_trans_cov_from_hist(&make_peak_hist(20, 5), 0, 1);
        assert_eq!(est_mode20.min_trans_cov, 2, "30x mode=20: {:?}", est_mode20);

        let est_mode40 = derive_adaptive_min_trans_cov_from_hist(&make_peak_hist(40, 6), 0, 1);
        assert_eq!(est_mode40.min_trans_cov, 4, "50x mode=40: {:?}", est_mode40);

        let est_mode55 = derive_adaptive_min_trans_cov_from_hist(&make_peak_hist(55, 6), 0, 1);
        assert_eq!(
            est_mode55.min_trans_cov, 4,
            "mode=55 must yield min_trans_cov=4: {:?}",
            est_mode55
        );

        let est_mode60 = derive_adaptive_min_trans_cov_from_hist(&make_peak_hist(60, 6), 0, 1);
        assert_eq!(
            est_mode60.min_trans_cov, 4,
            "60x-80x mode=60: {:?}",
            est_mode60
        );

        let est_mode80 = derive_adaptive_min_trans_cov_from_hist(&make_peak_hist(80, 7), 0, 1);
        assert_eq!(est_mode80.min_trans_cov, 4, "80x mode=80: {:?}", est_mode80);

        // CS-BS01 (mode=100) and CS-SE01 (mode=150): capped at 5, never 11..12.
        let est_bs01 = derive_adaptive_min_trans_cov_from_hist(&make_peak_hist(100, 9), 0, 1);
        assert!(
            (3..=ADAPTIVE_MIN_TRANS_COV_CEIL).contains(&est_bs01.min_trans_cov),
            "CS-BS01 mode=100 must stay in [3, 5] (got {:?})",
            est_bs01
        );

        let est_se01 = derive_adaptive_min_trans_cov_from_hist(&make_peak_hist(150, 11), 0, 1);
        assert!(
            (4..=ADAPTIVE_MIN_TRANS_COV_CEIL).contains(&est_se01.min_trans_cov),
            "CS-SE01 mode=150 must stay in [4, 5] (got {:?})",
            est_se01
        );

        // Low-error 150x histogram (valley=3) still respects depth_floor = 4.
        let est_se01_clean = derive_adaptive_min_trans_cov_from_hist(&make_peak_hist(150, 3), 0, 1);
        assert_eq!(
            est_se01_clean.min_trans_cov, 4,
            "150x clean histogram should use depth_floor=4 (got {:?})",
            est_se01_clean
        );

        // CS-SA01 k=127 regression: low-depth chromosomal Poisson(4) / Poisson(7) /
        // Poisson(14) merged with an error spike so `hist` is monotonically
        // decreasing through the chromosomal shoulder, plus a high-copy plasmid
        // peak at c=62 / 90 / 224.
        let poisson_pmf = |k: usize, lambda: f64| -> f64 {
            let mut log_fact = 0.0f64;
            for i in 2..=k {
                log_fact += (i as f64).ln();
            }
            ((k as f64) * lambda.ln() - lambda - log_fact).exp()
        };

        for (chrom_lambda, plasmid_mode, label) in [
            (4.0f64, 62usize, "CS-SA01_30x_k127"),
            (7.0f64, 90usize, "CS-SA01_50x_k127"),
            (14.0f64, 224usize, "CS-SA01_100x_k127"),
        ] {
            let mut hist = [0u64; KMER_HIST_MAX + 1];
            // Error spike at c=1..3
            hist[1] = 1_200_000;
            hist[2] = 650_000;
            hist[3] = 200_000;
            // 2.8 Mbp chromosome at low k=127 depth
            for c in 1..=60 {
                let cnt = (2_800_000.0 * poisson_pmf(c, chrom_lambda)) as u64;
                hist[c] = hist[c].saturating_add(cnt);
            }
            // 30 kb high-copy plasmid peak at `plasmid_mode`
            let p_sigma = (plasmid_mode as f64).sqrt();
            for c in 20..=KMER_HIST_MAX {
                let z = (c as f64 - plasmid_mode as f64) / p_sigma;
                let cnt = (3_000.0 * (-0.5 * z * z).exp()) as u64;
                hist[c] = hist[c].saturating_add(cnt);
            }

            let est = derive_adaptive_min_trans_cov_from_hist(&hist, 0, 1);
            assert!(
                (est.genomic_mode as usize) < plasmid_mode / 2,
                "{label}: err_end must not walk past chromosomal peak onto plasmid mode={plasmid_mode} (got {:?})",
                est
            );
            assert_eq!(
                est.min_trans_cov, ADAPTIVE_MIN_TRANS_COV_FLOOR,
                "{label}: low-depth k=127 chromosome must keep min_trans_cov=2 (got {:?})",
                est
            );
        }
    }

    // ------------------------------------------------------------------
    // M6B-2: exclusive k-mer coverage of linear unitigs.
    //
    // `walk_linear_extension` used to seed the unitig mean with the start
    // k-mer and to drop the terminal one. A `k+1` stub therefore reported the
    // shared fork depth when the compaction pass happened to start at the fork
    // and its own depth when it started at the dead end. The fixtures below
    // freeze real read banks into solid shards with exact per-k-mer depths and
    // pin the walk direction explicitly.
    // ------------------------------------------------------------------

    /// `ReadBank` holding `copies` identical reads of each molecule.
    fn m6b2_bank(molecules: &[(&[u8], usize)]) -> ReadBank {
        let mut bank = ReadBank::new();
        for &(molecule, copies) in molecules {
            for _ in 0..copies {
                bank.merged_reads.push_seq(molecule);
            }
        }
        bank
    }

    /// Frozen coverage of the solid k-mer `seq` after a real accumulate pass.
    /// A k-mer internal to a read is observed twice and a read-end k-mer once;
    /// freezing halves the observation count.
    fn m6b2_frozen_kmer_cov(bank: &ReadBank, k: usize, seq: &[u8]) -> u16 {
        let shards = accumulate_solid_shards::<u64>(bank, &[], k, Some(2), None);
        let (can, _) = <u64 as KmerInt>::from_ascii(seq).canonical(k);
        shards[shard_idx(can)]
            .get(&can)
            .expect("k-mer must be solid")
            .cov
    }

    /// The stored `DirKmer` that spells `seq` forward.
    fn m6b2_dir_kmer(seq: &[u8]) -> DirKmer<u64> {
        let (can, is_rc) = <u64 as KmerInt>::from_ascii(seq).canonical(seq.len());
        DirKmer::new(can, is_rc)
    }

    /// `walk_linear_extension` over freshly frozen shards, started at `start`
    /// (spelled forward) and leaving through the lane for 2-bit `next_base`.
    fn m6b2_directed_walk(
        bank: &ReadBank,
        k: usize,
        start: &[u8],
        next_base: u8,
    ) -> (Vec<u8>, UnitigCovAcc) {
        let mut shards = accumulate_solid_shards::<u64>(bank, &[], k, Some(2), None);
        let (ext, cov_acc, _) =
            walk_linear_extension(&mut shards, k, m6b2_dir_kmer(start), next_base, true);
        (ext, cov_acc)
    }

    /// Order in which the compaction pass of `build_cdbg_with_recount_config`
    /// (step 4) reaches boundary k-mers: shards by index, k-mers in `Ord`
    /// order, `+` before `-`. A unitig is spelled from whichever of its two
    /// boundary ends is reached first, which is what decides the walk
    /// direction of a stub.
    fn m6b2_boundary_reach_order(dir: DirKmer<u64>) -> (usize, u64, bool) {
        (shard_idx(dir.kmer), dir.kmer, dir.is_rc)
    }

    /// The live unitig spelling `seq` (either strand), found independently of
    /// node IDs.
    fn m6b2_unitig_spelling<'a>(graph: &'a CdbgGraph, seq: &[u8]) -> &'a UnitigNode {
        let canonical = canonicalize_linear_seq(seq.to_vec());
        graph
            .nodes
            .iter()
            .find(|node| !node.is_deleted && graph.get_unitig_seq(node.id) == canonical)
            .unwrap_or_else(|| panic!("no live unitig spells {}", String::from_utf8_lossy(seq)))
    }

    /// Deep backbone `<stem><G><tail>` (990 reads) plus a `k+1` dead-end stub
    /// `<stem><T>` (10 reads that end one base after the shared fork k-mer).
    /// The fork `C` is internal to all 1000 reads; the dead end `D` is the last
    /// k-mer of the 10 stub reads. They freeze at `C = 1000` and `D = 5`.
    struct M6b2K1Stub {
        bank: ReadBank,
        stem_len: usize,
        backbone: Vec<u8>,
        stub: Vec<u8>,
    }

    fn m6b2_k1_stub(seed: u64) -> M6b2K1Stub {
        let stem = dna_seq(200, seed);
        let mut backbone = stem.clone();
        backbone.push(b'G');
        backbone.extend_from_slice(&dna_seq(200, seed ^ 0x5EED_5EED));
        let mut stub = stem;
        stub.push(b'T');
        M6b2K1Stub {
            bank: m6b2_bank(&[(&backbone, 990), (&stub, 10)]),
            stem_len: 200,
            backbone,
            stub,
        }
    }

    #[test]
    fn test_m6b2_direction_symmetry_k1_stub_reports_dead_end_only_and_is_clipped() {
        // M6B-2 direction symmetry. A `k+1` stub owns exactly one k-mer, its
        // dead end. Pre-fix, a walk from the fork reported the fork alone
        // (`C = 1000`) and a walk from the dead end the dead end alone
        // (`D = 5`), so the same unitig was kept or clipped depending on
        // which boundary the compaction pass reached first.
        let k = 21;
        let two_bit = |base: u8| ASCII_TO_2BIT[base as usize];

        // One fixture per walk direction (index 0: the dead end is reached
        // first, index 1: the fork is reached first).
        let mut drawn: [Option<M6b2K1Stub>; 2] = [None, None];
        for attempt in 0..64u64 {
            let fx = m6b2_k1_stub(0x6B02_0001 + attempt);
            let plus = &fx.stub[fx.stub.len() - k - 1..];
            let fork_first = m6b2_boundary_reach_order(m6b2_dir_kmer(&plus[..k]))
                < m6b2_boundary_reach_order(m6b2_dir_kmer(&plus[1..]).twin());
            let slot = &mut drawn[usize::from(fork_first)];
            if slot.is_none() {
                assert_eq!(
                    (
                        m6b2_frozen_kmer_cov(&fx.bank, k, &plus[..k]),
                        m6b2_frozen_kmer_cov(&fx.bank, k, &plus[1..]),
                    ),
                    (1000, 5),
                    "fixture must freeze fork C = 1000 and dead-end D = 5"
                );
                *slot = Some(fx);
            }
            if drawn.iter().all(Option::is_some) {
                break;
            }
        }
        let [dead_end_first, fork_first] = drawn;
        let dead_end_first =
            dead_end_first.expect("a stub walked dead-end -> fork must be drawable");
        let fork_first = fork_first.expect("a stub walked fork -> dead-end must be drawable");

        // (a) The walk itself, started at either end of the same stub on
        //     fresh frozen shards. On the - strand the stub is `A + rc(C)`,
        //     so its dead end is the start k-mer.
        let plus = &fork_first.stub[fork_first.stub.len() - k - 1..];
        let minus = reverse_complement_ascii(plus);
        let from_fork = m6b2_directed_walk(&fork_first.bank, k, &plus[..k], two_bit(plus[k]));
        let from_dead_end = m6b2_directed_walk(&fork_first.bank, k, &minus[..k], two_bit(minus[k]));
        let dead_end_only = UnitigCovAcc {
            excl_cov_sum: 5,
            excl_count: 1,
            all_cov_sum: 1005,
            all_count: 2,
        };
        assert_eq!(from_fork.0.as_slice(), &plus[k..]);
        assert_eq!(from_dead_end.0.as_slice(), &minus[k..]);
        assert_eq!(from_fork.1, dead_end_only, "fork -> dead-end walk");
        assert_eq!(from_dead_end.1, dead_end_only, "dead-end -> fork walk");
        assert_eq!(from_fork.1.mean(), 5.0);
        assert_eq!(from_dead_end.1.mean(), 5.0);

        // (b) The built graph and the sibling tip test (`2 * tip_cov < alt`).
        let params = SimplifyParams::default();
        assert!(params.use_sibling_tip_test);
        assert_eq!(params.tip_relative_coverage, 2.0);
        let mut reported = Vec::new();
        for (label, fx) in [
            ("dead-end -> fork", &dead_end_first),
            ("fork -> dead-end", &fork_first),
        ] {
            let plus = &fx.stub[fx.stub.len() - k - 1..];
            let mut graph = build_cdbg::<u64>(&fx.bank, k, Some(2));
            assert_valid_built_graph(&graph);
            assert_eq!(
                graph.nodes.len(),
                3,
                "{label}: stem unitig, stub and backbone continuation"
            );

            let stub = m6b2_unitig_spelling(&graph, plus);
            assert_eq!(stub.seq_len, (k + 1) as u32, "{label}");
            assert_eq!(
                stub.kmer_cov, 5.0,
                "{label}: the stub must report its own depth, never the shared fork depth"
            );
            reported.push(stub.kmer_cov);

            // The alternative continuation out of the same fork stays at
            // backbone depth: 200 internal tail k-mers at 990 plus the
            // read-end k-mer at 495, over 201 exclusive k-mers.
            let continuation = m6b2_unitig_spelling(&graph, &fx.backbone[fx.stem_len - k..]);
            let expected = ((200 * 990 + 495) as f32) / 201.0;
            assert!(
                (continuation.kmer_cov - expected).abs() < 1e-3,
                "{label}: continuation coverage {} != {expected}",
                continuation.kmer_cov
            );

            let stub_id = stub.id;
            let (removed, bp) = clip_tips_with_params(&mut graph, &params);
            assert_eq!(
                (removed, bp),
                (1, k + 1),
                "{label}: 2 * 5.0 < {expected} must clip exactly the stub"
            );
            assert!(graph.nodes[stub_id as usize].is_deleted, "{label}");
            assert_eq!(graph.num_active_nodes(), 2, "{label}");
        }
        assert_eq!(reported, [5.0, 5.0]);
    }

    #[test]
    fn test_m6b2_fork_to_fork_bridge_falls_back_to_full_path_mean() {
        // M6B-2 fallback. `<stem><G><tail>` (990 reads) and the shallow arm
        // `<stem><T><C1[1..]><G><tail>` (10 reads) form a bubble whose short
        // arm is the `k+1` bridge `C1 -> C2`. A third molecule
        // `<lead><b><C1[1..]><G><tail>` (200 reads, `b != C1[0]`) enters `C2`
        // without passing `C1`, so the two forks freeze at different depths
        // (`C1 = 1000`, `C2 = 1200`). Both ends of the bridge are forks: it
        // owns no exclusive k-mer and must take the full-path mean.
        let k = 21;
        let two_bit = |base: u8| ASCII_TO_2BIT[base as usize];
        let stem = dna_seq(200, 0x6B02_0011);
        let tail = dna_seq(200, 0x6B02_0012);
        let c1 = stem[stem.len() - k..].to_vec();
        let mut main = stem.clone();
        main.push(b'G');
        main.extend_from_slice(&tail);
        let mut alt = stem.clone();
        alt.push(b'T');
        alt.extend_from_slice(&c1[1..]);
        alt.push(b'G');
        alt.extend_from_slice(&tail);
        let join = *b"ACGT".iter().find(|&&b| b != c1[0]).expect("four bases");
        let mut extra = dna_seq(150, 0x6B02_0013);
        extra.push(join);
        extra.extend_from_slice(&c1[1..]);
        extra.push(b'G');
        extra.extend_from_slice(&tail);
        let bank = m6b2_bank(&[(&main, 990), (&alt, 10), (&extra, 200)]);

        let bridge = main[stem.len() - k..stem.len() + 1].to_vec();
        let rc_bridge = reverse_complement_ascii(&bridge);
        assert_eq!(m6b2_frozen_kmer_cov(&bank, k, &bridge[..k]), 1000);
        assert_eq!(m6b2_frozen_kmer_cov(&bank, k, &bridge[1..]), 1200);

        // (a) The walk, started at either fork: no exclusive k-mer, both fork
        //     k-mers in the full-path sum, a finite two-k-mer mean.
        for (label, spelled) in [("C1 -> C2", &bridge), ("C2 -> C1", &rc_bridge)] {
            let (ext, cov_acc) = m6b2_directed_walk(&bank, k, &spelled[..k], two_bit(spelled[k]));
            assert_eq!(ext.as_slice(), &spelled[k..], "{label}");
            assert_eq!(
                cov_acc.excl_count, 0,
                "{label}: fork -> fork owns no exclusive k-mer"
            );
            assert_eq!(cov_acc.excl_cov_sum, 0, "{label}");
            assert_eq!(cov_acc.all_count, 2, "{label}");
            assert_eq!(cov_acc.all_cov_sum, 2200, "{label}");
            assert_eq!(cov_acc.mean(), 1100.0, "{label}");
        }
        // Never a division by zero: an accumulator without any spelled k-mer
        // stays finite and is floored to the historical 1.0 by the callers.
        assert_eq!(UnitigCovAcc::default().mean(), 0.0);
        assert_eq!(UnitigCovAcc::default().mean().max(1.0), 1.0);

        // (b) The built graph: the bridge is an internal edge at full-path
        //     depth that neither the sibling tip test nor the complete isolate
        //     simplification cycle prunes.
        let arm = alt[stem.len() - k..stem.len() + k + 1].to_vec();
        let mut graph = build_cdbg::<u64>(&bank, k, Some(2));
        assert_valid_built_graph(&graph);
        assert_eq!(
            graph.nodes.len(),
            5,
            "stem unitig, bridge, long arm, joining unitig and tail unitig"
        );
        let bridge_id = m6b2_unitig_spelling(&graph, &bridge).id;
        {
            let node = &graph.nodes[bridge_id as usize];
            assert_eq!(node.seq_len, (k + 1) as u32);
            assert!(
                !node.edges_fwd.is_empty() && !node.edges_rev.is_empty(),
                "the bridge is an internal edge, not a dead end"
            );
            assert_eq!(node.kmer_cov, 1100.0);
        }
        assert_eq!(
            m6b2_unitig_spelling(&graph, &arm).kmer_cov,
            10.0,
            "the long arm keeps its own depth"
        );

        let params = SimplifyParams::default();
        assert_eq!(clip_tips_with_params(&mut graph, &params), (0, 0));
        simplify_graph_with(&mut graph, &params);
        let bridge_node = &graph.nodes[bridge_id as usize];
        assert!(
            !bridge_node.is_deleted,
            "the bridge must survive simplification"
        );
        assert_eq!(bridge_node.kmer_cov, 1100.0);
        assert_eq!(graph.num_active_nodes(), 5);
    }

    #[test]
    fn test_m6b2_exclusive_cov_ignores_fork_depth_for_k2_stub_and_snp_bubble_arm() {
        // M6B-2 contamination. Both fixtures hang shallow sequence off a
        // 1000x fork k-mer `C`; only the k-mers the shallow unitig owns may
        // enter its coverage.
        let k = 21;
        let two_bit = |base: u8| ASCII_TO_2BIT[base as usize];

        // (a) `k+2` stub: `<stem><TA>` (10 reads) leaves two k-mers after the
        //     fork. The first is internal to the stub reads (depth 10) and the
        //     dead end is their last k-mer (depth 5). Pre-fix the mean was
        //     seeded with the fork: `(1000 + 10) / 2 = 505`.
        let stem = dna_seq(200, 0x6B02_0021);
        let mut backbone = stem.clone();
        backbone.push(b'G');
        backbone.extend_from_slice(&dna_seq(200, 0x6B02_0022));
        let mut stub = stem;
        stub.extend_from_slice(b"TA");
        let bank = m6b2_bank(&[(&backbone, 990), (&stub, 10)]);
        let stub_seq = &stub[stub.len() - k - 2..];
        let fork = stub_seq[..k].to_vec();
        assert_eq!(
            [
                m6b2_frozen_kmer_cov(&bank, k, &fork),
                m6b2_frozen_kmer_cov(&bank, k, &stub_seq[1..k + 1]),
                m6b2_frozen_kmer_cov(&bank, k, &stub_seq[2..]),
            ],
            [1000, 10, 5],
            "fixture must freeze fork C = 1000 and the two stub k-mers at 10 / 5"
        );
        let (ext, cov_acc) = m6b2_directed_walk(&bank, k, &fork, two_bit(b'T'));
        let rc_stub = reverse_complement_ascii(stub_seq);
        let (rc_ext, rc_cov_acc) = m6b2_directed_walk(&bank, k, &rc_stub[..k], two_bit(rc_stub[k]));
        let expected_k2_acc = UnitigCovAcc {
            excl_cov_sum: 15,
            excl_count: 2,
            all_cov_sum: 1015,
            all_count: 3,
        };
        assert_eq!(ext.as_slice(), &stub_seq[k..]);
        assert_eq!(rc_ext.as_slice(), &rc_stub[k..]);
        assert_eq!(
            cov_acc, expected_k2_acc,
            "fork -> dead-end walk over the k+2 stub"
        );
        assert_eq!(
            rc_cov_acc, expected_k2_acc,
            "dead-end -> fork walk over the k+2 stub"
        );
        assert_eq!(cov_acc.mean(), 7.5);
        assert_eq!(rc_cov_acc.mean(), 7.5);

        let mut graph = build_cdbg::<u64>(&bank, k, Some(2));
        assert_valid_built_graph(&graph);
        assert_eq!(graph.nodes.len(), 3);
        let stub_id = m6b2_unitig_spelling(&graph, stub_seq).id;
        assert_eq!(graph.nodes[stub_id as usize].seq_len, (k + 2) as u32);
        assert_eq!(
            graph.nodes[stub_id as usize].kmer_cov, 7.5,
            "k+2 stub must report (10 + 5) / 2, not the fork-seeded 505"
        );
        let params = SimplifyParams::default();
        assert_eq!(clip_tips_with_params(&mut graph, &params), (1, k + 2));
        assert!(graph.nodes[stub_id as usize].is_deleted);

        // (b) Single-SNP bubble: `<stem><T><tail>` (5 reads) against
        //     `<stem><G><tail>` (995 reads). Either arm is spelled between the
        //     two shared fork k-mers and owns exactly its k internal k-mers,
        //     all at its own allele depth. Pre-fix the shallow arm started at
        //     the fork and reported `(1000 + 21 * 5) / 22 = 50.23`.
        let stem = dna_seq(200, 0x6B02_0023);
        let arm_at = stem.len() - k;
        let tail = dna_seq(200, 0x6B02_0024);
        let mut main = stem.clone();
        main.push(b'G');
        main.extend_from_slice(&tail);
        let mut variant = stem;
        variant.push(b'T');
        variant.extend_from_slice(&tail);
        let bank = m6b2_bank(&[(&main, 995), (&variant, 5)]);
        let main_arm = main[arm_at..arm_at + 2 * k + 1].to_vec();
        let snp_arm = variant[arm_at..arm_at + 2 * k + 1].to_vec();
        assert_eq!(
            [
                m6b2_frozen_kmer_cov(&bank, k, &main_arm[..k]),
                m6b2_frozen_kmer_cov(&bank, k, &main_arm[k + 1..]),
            ],
            [1000, 1000],
            "fixture must freeze both fork k-mers at 1000"
        );

        // The walk, each arm started at either fork.
        for (label, arm, depth) in [("shallow", &snp_arm, 5u64), ("deep", &main_arm, 995u64)] {
            let rc_arm = reverse_complement_ascii(arm);
            let from_fork = m6b2_directed_walk(&bank, k, &arm[..k], two_bit(arm[k]));
            let from_merge = m6b2_directed_walk(&bank, k, &rc_arm[..k], two_bit(rc_arm[k]));
            for ((ext, cov_acc), expected_ext) in
                [(from_fork, &arm[k..]), (from_merge, &rc_arm[k..])]
            {
                assert_eq!(ext.len(), k + 1, "{label} arm");
                assert_eq!(ext.as_slice(), expected_ext, "{label} arm");
                assert_eq!(cov_acc.excl_count, k as u64, "{label} arm");
                assert_eq!(cov_acc.excl_cov_sum, depth * k as u64, "{label} arm");
                assert_eq!(cov_acc.all_count, (k + 2) as u64, "{label} arm");
                assert_eq!(cov_acc.all_cov_sum, 2000 + depth * k as u64, "{label} arm");
                assert_eq!(
                    cov_acc.mean(),
                    depth as f32,
                    "{label} arm must keep its own depth"
                );
            }
        }

        let graph = build_cdbg::<u64>(&bank, k, Some(2));
        assert_valid_built_graph(&graph);
        assert_eq!(
            graph.nodes.len(),
            4,
            "stem unitig, two arms and tail unitig"
        );
        assert_eq!(
            m6b2_unitig_spelling(&graph, &snp_arm).kmer_cov,
            5.0,
            "the shallow SNP arm must not inherit the fork depth"
        );
        assert_eq!(
            m6b2_unitig_spelling(&graph, &main_arm).kmer_cov,
            995.0,
            "the deep SNP arm keeps the backbone depth"
        );
    }
}
