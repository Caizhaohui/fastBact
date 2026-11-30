//! Compacted De Bruijn Graph construction with solid k-mer filtering and unitig compaction.

use crate::common::bitseq::{reverse_complement_ascii, BitSeqArena, ReadBank, ASCII_TO_2BIT};
use crate::common::circular::canonicalize_circular_seq;
use crate::common::kmer::{KmerInt, NonAcgtWindowTracker};
use crate::common::sketch::CountMinSketch;
use crate::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge, UnitigNode};
use hashbrown::HashMap;
use rayon::prelude::*;
use rustc_hash::FxHasher;
use std::hash::BuildHasherDefault;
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
/// Four bytes: coverage, 8-bit extension mask, and visited bits.
#[derive(Clone, Copy, Default, Debug)]
pub struct SolidKmerNode {
    pub cov: u16,
    pub mask: u8,
    pub visited: u8,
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
    seq: Vec<u8>,
    cov: f32,
    is_circular: bool,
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

/// Coverage stays `u16`. Edge lanes are `u8` because every live `min_trans_cov`
/// is at most 255: a lane that meets that threshold still meets it after
/// saturating at 255, so the frozen mask is unchanged.
#[derive(Clone, Copy, Default)]
struct KmerAcc {
    cov: u16,
    edge_counts: [u8; 8],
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
    fn observe_weighted(&mut self, owners: &PrefixOwners<K>, kmer: K, edge: u8, dc: u16, de: u16) {
        let b = bucket_of(kmer, self.k);
        if b % self.workers != self.me {
            return;
        }
        let idx = b / self.workers;
        apply_acc(&mut self.local_maps[idx], kmer, edge, dc, de);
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
    let mut mask = 0u8;
    for e in 0..8 {
        if acc.edge_counts[e] as u16 >= min_trans_cov {
            mask |= 1 << e;
        }
    }
    if mask == 0 {
        None
    } else {
        Some(SolidKmerNode {
            cov: (acc.cov / 2).max(1),
            mask,
            visited: 0,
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
    seq: &[u8],
) {
    let k = worker.k;
    if seq.len() < k + 1 {
        return;
    }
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
                // Prior-contig backbone: the historical weights, applied once.
                worker.observe_weighted(owners, kmer, edge, 100, 1000);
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

fn accumulate_solid_shards<K: KmerInt>(
    bank: &ReadBank,
    contigs: &[Vec<u8>],
    k: usize,
    target_solid_cov: Option<u8>,
    genome_size: Option<u64>,
) -> Vec<SortedSolidKmerShard<K>> {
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
        contigs.iter().map(|c| c.len()).sum::<usize>()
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

    // Pass 1: Populate CountMinSketch with all canonical k-mers using rolling updates in parallel
    for arena in arenas {
        (0..arena.len() as u32).into_par_iter().for_each_init(
            || Vec::with_capacity(300),
            |buf, id| {
                if arena.get_len(id) as usize >= k {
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
                        }
                    }
                }
            },
        );
    }

    // Also populate with prior contigs (with guaranteed solid weight)
    for c in contigs {
        if c.len() >= k {
            let mut tracker = NonAcgtWindowTracker::new();
            tracker.observe_slice(0, &c[..k]);
            let mut fwd = K::from_ascii(&c[0..k]);
            let mut rev = fwd.rev_comp(k);
            let can = if rev < fwd { rev } else { fwd };
            if tracker.window_start_valid(0) {
                for _ in 0..10 {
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
                    for _ in 0..10 {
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

    // Adaptive solid threshold. Mask threshold stays on the historical rule.
    let t_solid = target_solid_cov.unwrap_or(2);
    let min_trans_cov = if let Some(t) = target_solid_cov {
        t as u16
    } else {
        3
    };
    // CMS counters saturate at 15, so a higher gate cannot see a larger count.
    let gate = (min_trans_cov as u8).min(15);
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
    shards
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
pub fn build_cdbg_with_contigs_ext<K: KmerInt>(
    bank: &ReadBank,
    contigs: &[Vec<u8>],
    k: usize,
    target_solid_cov: Option<u8>,
    genome_size: Option<u64>,
) -> CdbgGraph {
    let t_build = Instant::now();
    let rss_base = sample_proc_rss();
    let mut shards = accumulate_solid_shards::<K>(bank, contigs, k, target_solid_cov, genome_size);
    let t_walk = Instant::now();

    // Steps 4 and 5 collect candidates. Node IDs are assigned only after the
    // canonical sequence sort so shard walk order cannot leak into the graph.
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
                let edge_bit_u = if !u.is_rc { b } else { b + 4 };
                shards[s_u].get_mut(&u.kmer).unwrap().visited |= 1 << edge_bit_u;

                let mut path_seq = u.kmer.to_ascii(k);
                if u.is_rc {
                    path_seq = reverse_complement_ascii(&path_seq);
                }

                let (fwd, rev) = if !u.is_rc {
                    (u.kmer, u.kmer.rev_comp(k))
                } else {
                    (u.kmer.rev_comp(k), u.kmer)
                };
                let first_b = fwd.to_ascii(k)[0];
                let rc_first = 3 - ASCII_TO_2BIT[first_b as usize];

                let (next_fwd, next_rev) = K::roll_next(fwd, rev, b, k);
                let (next_can, next_is_rc) = if next_rev < next_fwd {
                    (next_rev, true)
                } else {
                    (next_fwd, false)
                };
                let mut curr = DirKmer::new(next_can, next_is_rc);

                let twin_edge = if !curr.is_rc { rc_first + 4 } else { rc_first };
                if let Some(n_curr) = shards[shard_idx(curr.kmer)].get_mut(&curr.kmer) {
                    n_curr.visited |= 1 << twin_edge;
                }

                path_seq.push(match b {
                    0 => b'A',
                    1 => b'C',
                    2 => b'G',
                    _ => b'T',
                });
                let mut total_cov = node_u.cov as u64;
                let mut cov_points = 1u64;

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

                    if c_in_mask.count_ones() == 1 && c_out_mask.count_ones() == 1 {
                        let next_b = c_out_mask.trailing_zeros() as u8;
                        let edge_bit = if !curr.is_rc { next_b } else { next_b + 4 };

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
                        if let Some(n_next) =
                            shards[shard_idx(next_curr.kmer)].get_mut(&next_curr.kmer)
                        {
                            n_next.visited |= 1 << twin_e;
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
                    } else {
                        break;
                    }
                }

                let final_seq = canonicalize_linear_seq(path_seq);
                let cov = (total_cov as f32 / cov_points as f32).max(1.0);
                raw_unitigs.push(RawUnitig {
                    seq: final_seq,
                    cov,
                    is_circular: false,
                });
            }
        }
    }

    // 5. Walk isolated circular components (plasmids with all 1-in, 1-out)
    for s in 0..NUM_SHARDS {
        let kmers_in_shard: Vec<K> = shards[s].kmers().to_vec();
        for kmer in kmers_in_shard {
            let n = match shards[s].get(&kmer) {
                Some(&node) => node,
                None => continue,
            };

            let fwd_out = n.mask & 0x0F;
            let fwd_in = (n.mask >> 4) & 0x0F;
            if fwd_out.count_ones() == 1 && fwd_in.count_ones() == 1 {
                let b = fwd_out.trailing_zeros() as u8;
                if (n.visited & (1 << b)) == 0 {
                    shards[s].get_mut(&kmer).unwrap().visited |= 1 << b;

                    let start_kmer = kmer;
                    let mut path_seq = kmer.to_ascii(k);

                    let fwd = kmer;
                    let rev = kmer.rev_comp(k);
                    let (next_fwd, next_rev) = K::roll_next(fwd, rev, b, k);
                    let (next_can, next_is_rc) = if next_rev < next_fwd {
                        (next_rev, true)
                    } else {
                        (next_fwd, false)
                    };
                    let mut curr = DirKmer::new(next_can, next_is_rc);

                    let first_char = fwd.to_ascii(k)[0];
                    let rc_first = 3 - ASCII_TO_2BIT[first_char as usize];
                    let twin_edge = if !curr.is_rc { rc_first + 4 } else { rc_first };
                    if let Some(n_curr) = shards[shard_idx(curr.kmer)].get_mut(&curr.kmer) {
                        n_curr.visited |= 1 << twin_edge;
                    }

                    path_seq.push(match b {
                        0 => b'A',
                        1 => b'C',
                        2 => b'G',
                        _ => b'T',
                    });
                    let mut total_cov = n.cov as u64;
                    let mut cov_points = 1u64;

                    while curr.kmer != start_kmer {
                        let s_c = shard_idx(curr.kmer);
                        let n_c = match shards[s_c].get(&curr.kmer) {
                            Some(&nc) => nc,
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

                        if c_in_mask.count_ones() == 1 && c_out_mask.count_ones() == 1 {
                            let next_b = c_out_mask.trailing_zeros() as u8;
                            let edge_bit = if !curr.is_rc { next_b } else { next_b + 4 };

                            if (n_c.visited & (1 << edge_bit)) != 0 {
                                break;
                            }
                            shards[s_c].get_mut(&curr.kmer).unwrap().visited |= 1 << edge_bit;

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
                            if let Some(n_next) =
                                shards[shard_idx(next_curr.kmer)].get_mut(&next_curr.kmer)
                            {
                                n_next.visited |= 1 << twin_e;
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
                        } else {
                            break;
                        }
                    }

                    // Only add if it closed a genuine circular loop
                    if curr.kmer == start_kmer && path_seq.len() > k {
                        if path_seq.len() > k && path_seq[path_seq.len() - k..] == path_seq[..k] {
                            path_seq.truncate(path_seq.len() - k);
                        } else if path_seq.len() > k - 1
                            && path_seq[path_seq.len() - (k - 1)..] == path_seq[..(k - 1)]
                        {
                            path_seq.truncate(path_seq.len() - (k - 1));
                        }

                        let seq = canonicalize_circular_seq(&path_seq);
                        let cov = (total_cov as f32 / cov_points as f32).max(1.0);
                        raw_unitigs.push(RawUnitig {
                            seq,
                            cov,
                            is_circular: true,
                        });
                    }
                }
            }
        }
    }

    tracing::debug!(
        "[BUILD_SPAN] k={} span={} ms={:.1}",
        k,
        "kmer_walk",
        t_walk.elapsed().as_secs_f64() * 1000.0
    );
    drop(shards);
    log_build_rss(k, "after_walk", rss_base);

    // Canonical sequence order is the node-ID order. Circular self-loops are
    // attached here, before the overlap pass, using those final IDs.
    let t_overlap = Instant::now();
    raw_unitigs.sort_by(|a, b| a.seq.cmp(&b.seq));
    let mut graph = CdbgGraph::new(k);
    for (idx, raw) in raw_unitigs.into_iter().enumerate() {
        let node_id = idx as u32;
        let seq_id = graph.arena.push_seq(&raw.seq);
        let mut node = UnitigNode::new(node_id, seq_id, raw.seq.len() as u32, raw.cov);
        if raw.is_circular {
            node.is_circular = true;
            let self_dir = DirUnitigId::new(node_id, false);
            node.add_edge(false, GraphEdge::new(self_dir, (k - 1) as u8, 10));
        }
        graph.nodes.push(node);
    }

    // 6. Connect graph edges between unitigs by exact k and (k - 1) sequence overlap
    for &ov_len in &[k, k.saturating_sub(1)] {
        if ov_len == 0 {
            continue;
        }
        let mut prefix_map: FxHashMap<Vec<u8>, smallvec::SmallVec<[DirUnitigId; 4]>> =
            FxHashMap::default();

        for id in 0..graph.nodes.len() as u32 {
            let fwd_seq = graph.get_unitig_seq(id);
            if fwd_seq.len() >= ov_len {
                let fwd_prefix = fwd_seq[..ov_len].to_vec();
                prefix_map
                    .entry(fwd_prefix)
                    .or_default()
                    .push(DirUnitigId::new(id, false));

                let rc_seq = graph.get_stranded_seq(DirUnitigId::new(id, true));
                let rc_prefix = rc_seq[..ov_len].to_vec();
                prefix_map
                    .entry(rc_prefix)
                    .or_default()
                    .push(DirUnitigId::new(id, true));
            }
        }

        for id in 0..graph.nodes.len() as u32 {
            let fwd_seq = graph.get_unitig_seq(id);
            let rc_seq = graph.get_stranded_seq(DirUnitigId::new(id, true));

            if fwd_seq.len() >= ov_len {
                let fwd_suffix = &fwd_seq[fwd_seq.len() - ov_len..];
                if let Some(targets) = prefix_map.get(fwd_suffix) {
                    for &target in targets {
                        if target.id() != id || graph.nodes[id as usize].is_circular {
                            graph.nodes[id as usize]
                                .add_edge(false, GraphEdge::new(target, ov_len as u8, 10));
                        }
                    }
                }

                let rc_suffix = &rc_seq[rc_seq.len() - ov_len..];
                if let Some(targets) = prefix_map.get(rc_suffix) {
                    for &target in targets {
                        if target.id() != id || graph.nodes[id as usize].is_circular {
                            graph.nodes[id as usize]
                                .add_edge(true, GraphEdge::new(target, ov_len as u8, 10));
                        }
                    }
                }
            }
        }
    }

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

    graph
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::bitseq::{reverse_complement_ascii, ReadBank, ASCII_TO_2BIT};
    use crate::common::circular::{least_rotation_index, min_cyclic_rotation};
    use crate::common::kmer::KmerInt;
    use crate::common::sketch::splitmix64;
    use crate::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge};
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
        Vec<(u32, bool, u8, u16)>,
        Vec<(u32, bool, u8, u16)>,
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
        let mut bump = |kmer: K, edge: u8, dc: u32, de: u32| {
            *cov.entry(kmer).or_insert(0) += dc;
            lanes.entry(kmer).or_default()[edge as usize] += de;
        };
        for &(kmer, edge) in events {
            bump(kmer, edge, 1, 1);
        }
        for &(kmer, edge) in priors {
            bump(kmer, edge, 100, 1000);
        }
        let mut shards = vec![Vec::new(); NUM_SHARDS];
        for (kmer, total_cov) in cov {
            let counts = lanes.remove(&kmer).unwrap_or([0; 8]);
            let mut mask = 0u8;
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
            shards[shard_idx(kmer)].push((kmer, (c_sat / 2).max(1), mask));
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
                    if bucket_of(kmer, k) % worker.workers == worker.me {
                        worker.observe_weighted(owners, kmer, edge, 100, 1000);
                    }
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
        for c in contigs {
            if c.len() < k {
                continue;
            }
            let mut fwd = K::from_ascii(&c[0..k]);
            let mut rev = fwd.rev_comp(k);
            let can = if rev < fwd { rev } else { fwd };
            for _ in 0..10 {
                cms.add(can.to_u64());
            }
            for i in k..c.len() {
                let base = ASCII_TO_2BIT[c[i] as usize];
                let (next_fwd, next_rev) = K::roll_next(fwd, rev, base, k);
                fwd = next_fwd;
                rev = next_rev;
                let can = if rev < fwd { rev } else { fwd };
                for _ in 0..10 {
                    cms.add(can.to_u64());
                }
            }
        }

        let t_solid = target_solid_cov.unwrap_or(2);
        let min_trans_cov = if let Some(t) = target_solid_cov {
            t as u16
        } else {
            3
        };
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
                apply_acc(&mut acc, u_can, edge_u, 100, 1000);
                let pred = ASCII_TO_2BIT[c[i] as usize];
                let rc_p = 3 - pred;
                let edge_v = if !v_rc { rc_p + 4 } else { rc_p };
                apply_acc(&mut acc, v_can, edge_v, 100, 1000);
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
                    let mut mask = 0u8;
                    for e in 0..8 {
                        if rec.edge_counts[e] as u16 >= min_trans_cov {
                            mask |= 1 << e;
                        }
                    }
                    if mask != 0 {
                        entries.push((
                            kmer,
                            SolidKmerNode {
                                cov: (rec.cov / 2).max(1),
                                mask,
                                visited: 0,
                            },
                        ));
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
            ((7_168u32 + 100) as u16 / 2, 1 << exact_edge)
        );
        assert!(expected.iter().flatten().all(|&(key, _, _)| key != dropped));
        assert_eq!(
            expect_one(&expected, kept3),
            ((3u16 / 2).max(1), 1 << keep_edge)
        );
        assert_eq!(expect_one(&expected, prior_only), (100 / 2, 1 << 0));
        assert_eq!(expect_one(&expected, two_lane), ((100 + 2) / 2, 1 << 0));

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
        let mut present = Vec::new();
        let mut absent = Vec::new();
        for (mult, seed) in [(1u64, 0x1111u64), (2, 0x2222), (3, 0x3333), (4, 0x4444)] {
            let read = dna_seq(k + 1, seed);
            let fwd = <u64 as KmerInt>::from_ascii(&read[..k]);
            let rev = fwd.rev_comp(k);
            let can = if rev < fwd { rev } else { fwd };
            let base = ASCII_TO_2BIT[read[k] as usize];
            let (v_fwd, v_rev) = <u64 as KmerInt>::roll_next(fwd, rev, base, k);
            let v_can = if v_rev < v_fwd { v_rev } else { v_fwd };
            assert_ne!(can, v_can, "seed {seed:#x} collapsed both windows");
            if mult >= 3 {
                present.push(can);
                present.push(v_can);
            } else {
                absent.push(can);
                absent.push(v_can);
            }
            for _ in 0..mult {
                reads.push(read.clone());
            }
        }
        let contig = dna_seq(k + 12, 0xC0FF);
        let bank = fill_bank(&reads, 1);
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
            assert!(flat.contains(&key), "multiplicity >= 3 must survive");
        }
        for key in &absent {
            assert!(
                !flat.contains(key),
                "multiplicity < 3 must be absent from both paths"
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
}
