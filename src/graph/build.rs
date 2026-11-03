//! Compacted De Bruijn Graph construction with solid k-mer filtering and unitig compaction.

use crate::common::bitseq::{reverse_complement_ascii, ReadBank, ASCII_TO_2BIT};
use crate::common::kmer::KmerInt;
use crate::common::sketch::CountMinSketch;
use crate::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge, UnitigNode};
use hashbrown::HashMap;
use rayon::prelude::*;
use rustc_hash::FxHasher;
use std::hash::BuildHasherDefault;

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
fn least_rotation_index(seq: &[u8]) -> usize {
    let n = seq.len();
    if n == 0 {
        return 0;
    }
    let mut i = 0usize;
    let mut j = 1usize;
    let mut k = 0usize;
    while i < n && j < n && k < n {
        let a = seq[(i + k) % n];
        let b = seq[(j + k) % n];
        if a == b {
            k += 1;
        } else if a > b {
            i += k + 1;
            if i <= j {
                i = j + 1;
            }
            k = 0;
        } else {
            j += k + 1;
            if j <= i {
                j = i + 1;
            }
            k = 0;
        }
    }
    i.min(j)
}

fn min_cyclic_rotation(seq: &[u8]) -> Vec<u8> {
    let n = seq.len();
    if n == 0 {
        return Vec::new();
    }
    let start = least_rotation_index(seq);
    debug_assert!(start < n);
    let mut out = Vec::with_capacity(n);
    out.extend_from_slice(&seq[start..]);
    out.extend_from_slice(&seq[..start]);
    out
}

fn canonicalize_linear_seq(seq: Vec<u8>) -> Vec<u8> {
    let rc = reverse_complement_ascii(&seq);
    if rc < seq {
        rc
    } else {
        seq
    }
}

/// Canonical cyclic cut: `min(min_rot(seq), min_rot(rc(seq)))`.
fn canonicalize_circular_seq(seq: &[u8]) -> Vec<u8> {
    let rc = reverse_complement_ascii(seq);
    let fwd = min_cyclic_rotation(seq);
    let rev = min_cyclic_rotation(&rc);
    if rev < fwd {
        rev
    } else {
        fwd
    }
}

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
            },
        );
    }

    // Also populate with prior contigs (with guaranteed solid weight)
    for c in contigs {
        if c.len() >= k {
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
    }

    // Adaptive solid threshold
    let t_solid = target_solid_cov.unwrap_or(2);

    const NUM_SHARDS: usize = 64;

    #[derive(Clone, Copy, Default)]
    struct KmerAcc {
        cov: u16,
        edge_counts: [u16; 8],
    }

    #[inline(always)]
    fn shard_idx<K: KmerInt>(kmer: K) -> usize {
        crate::common::sketch::splitmix64(kmer.to_u64()) as usize & (NUM_SHARDS - 1)
    }

    struct ThreadBuffer<K: KmerInt> {
        shards: Vec<Vec<(K, u8)>>,
    }

    impl<K: KmerInt> ThreadBuffer<K> {
        fn new() -> Self {
            let mut shards = Vec::with_capacity(NUM_SHARDS);
            for _ in 0..NUM_SHARDS {
                shards.push(Vec::with_capacity(2048));
            }
            Self { shards }
        }

        #[inline(always)]
        fn push(
            &mut self,
            s_idx: usize,
            kmer: K,
            edge: u8,
            mutexes: &[std::sync::Mutex<FxHashMap<K, KmerAcc>>],
        ) {
            self.shards[s_idx].push((kmer, edge));
            if self.shards[s_idx].len() >= 2048 {
                self.flush_shard(s_idx, mutexes);
            }
        }

        fn flush_shard(
            &mut self,
            s_idx: usize,
            mutexes: &[std::sync::Mutex<FxHashMap<K, KmerAcc>>],
        ) {
            let buf = &mut self.shards[s_idx];
            if buf.is_empty() {
                return;
            }
            let mut lock = mutexes[s_idx].lock().unwrap();
            for &(kmer, edge) in buf.iter() {
                let acc = lock.entry(kmer).or_default();
                acc.cov = acc.cov.saturating_add(1);
                acc.edge_counts[edge as usize] = acc.edge_counts[edge as usize].saturating_add(1);
            }
            buf.clear();
        }

        fn flush_all(&mut self, mutexes: &[std::sync::Mutex<FxHashMap<K, KmerAcc>>]) {
            for s in 0..NUM_SHARDS {
                self.flush_shard(s, mutexes);
            }
        }
    }

    let shard_mutexes: Vec<std::sync::Mutex<FxHashMap<K, KmerAcc>>> = (0..NUM_SHARDS)
        .map(|_| std::sync::Mutex::new(FxHashMap::default()))
        .collect();

    // 1. Prior contigs get heavy backbone support (guaranteed solid transitions)
    for c in contigs {
        if c.len() >= k + 1 {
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
                let s_u = shard_idx(u_can);
                {
                    let mut lock = shard_mutexes[s_u].lock().unwrap();
                    let e = lock.entry(u_can).or_default();
                    e.cov = e.cov.saturating_add(100);
                    e.edge_counts[edge_u as usize] =
                        e.edge_counts[edge_u as usize].saturating_add(1000);
                }

                let p = ASCII_TO_2BIT[c[i] as usize];
                let rc_p = 3 - p;
                let edge_v = if !v_rc { rc_p + 4 } else { rc_p };
                let s_v = shard_idx(v_can);
                {
                    let mut lock = shard_mutexes[s_v].lock().unwrap();
                    let e = lock.entry(v_can).or_default();
                    e.cov = e.cov.saturating_add(100);
                    e.edge_counts[edge_v as usize] =
                        e.edge_counts[edge_v as usize].saturating_add(1000);
                }

                u_fwd = v_fwd;
                u_rev = v_rev;
                u_can = v_can;
                u_rc = v_rc;
            }
        }
    }

    // 2. Read transitions: chunked parallel extraction using thread buffers and 64 shards
    for arena in arenas {
        let chunk_size = 4096;
        let total_reads = arena.len() as u32;
        (0..total_reads)
            .into_par_iter()
            .chunks(chunk_size)
            .for_each(|chunk| {
                let mut buf = Vec::with_capacity(300);
                let mut tbuf = ThreadBuffer::new();
                for id in chunk {
                    if arena.get_len(id) as usize >= k + 1 {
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
                                let s_u = shard_idx(u_can);
                                tbuf.push(s_u, u_can, edge_u, &shard_mutexes);

                                let p = ASCII_TO_2BIT[seq[i] as usize];
                                let rc_p = 3 - p;
                                let edge_v = if !v_rc { rc_p + 4 } else { rc_p };
                                let s_v = shard_idx(v_can);
                                tbuf.push(s_v, v_can, edge_v, &shard_mutexes);
                            }

                            u_fwd = v_fwd;
                            u_rev = v_rev;
                            u_can = v_can;
                            u_rc = v_rc;
                            u_cnt = v_cnt;
                        }
                    }
                }
                tbuf.flush_all(&shard_mutexes);
            });
    }

    // Drop CMS immediately to release 32-256 MB RAM before graph construction
    drop(cms);

    // 3. Convert KmerAcc into compact sorted SolidKmerNode shards in parallel.
    // Ingestion stays on the sharded hash map; only the frozen walk table is compacted.
    let min_trans_cov = if let Some(t) = target_solid_cov {
        t as u16
    } else {
        3
    };
    let mut shards: Vec<SortedSolidKmerShard<K>> = shard_mutexes
        .into_par_iter()
        .map(|mutex| {
            let map = mutex.into_inner().unwrap();
            let mut entries: Vec<(K, SolidKmerNode)> = Vec::with_capacity(map.len());
            for (kmer, acc) in map {
                let mut mask = 0u8;
                for e in 0..8 {
                    if acc.edge_counts[e] >= min_trans_cov {
                        mask |= 1 << e;
                    }
                }
                if mask != 0 {
                    entries.push((
                        kmer,
                        SolidKmerNode {
                            cov: (acc.cov / 2).max(1),
                            mask,
                            visited: 0,
                        },
                    ));
                }
            }
            entries.sort_unstable_by_key(|&(kmer, _)| kmer);
            let (kmers, nodes): (Vec<K>, Vec<SolidKmerNode>) = entries.into_iter().unzip();
            SortedSolidKmerShard::from_sorted(kmers, nodes, k)
        })
        .collect();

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

    // Canonical sequence order is the node-ID order. Circular self-loops are
    // attached here, before the overlap pass, using those final IDs.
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

    graph
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::bitseq::{reverse_complement_ascii, ReadBank, ASCII_TO_2BIT};
    use crate::common::kmer::KmerInt;
    use crate::common::sketch::splitmix64;
    use crate::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge};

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
}
