use super::*;

// Exact bridge / unrelated seed matching for Lock 4.4
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct BridgeMatch {
    pub seed_id: u32,
    pub seed_start: usize,
    pub bridge_start: usize,
    pub length: usize,
    pub reverse_strand: bool,
    pub circular: bool,
}

fn exact_31_hash_map(seq: &[u8]) -> FxHashMap<u64, Vec<usize>> {
    let mut map: FxHashMap<u64, Vec<usize>> = FxHashMap::default();
    if seq.len() < 31 {
        return map;
    }
    let mask = (1u64 << 62) - 1;
    let mut fwd = 0u64;
    let mut run = 0usize;
    for (pos, &b) in seq.iter().enumerate() {
        if !is_acgt_ascii(b) {
            fwd = 0;
            run = 0;
            continue;
        }
        fwd = ((fwd << 2) | ASCII_TO_2BIT[b as usize] as u64) & mask;
        run += 1;
        if run >= 31 {
            let start = pos + 1 - 31;
            map.entry(fwd).or_default().push(start);
        }
    }
    map
}

fn maximal_exact_matches(
    j: &[u8],
    j_map: &FxHashMap<u64, Vec<usize>>,
    t: &[u8],
    only_start_before: Option<usize>,
) -> Vec<(usize, usize, usize)> {
    let mut out: HashSetLike = FxHashSet::default();
    let mut results = Vec::new();
    if j.len() < 31 || t.len() < 31 {
        return results;
    }
    let mask = (1u64 << 62) - 1;
    let mut fwd = 0u64;
    let mut run = 0usize;
    for (pos, &b) in t.iter().enumerate() {
        if !is_acgt_ascii(b) {
            fwd = 0;
            run = 0;
            continue;
        }
        fwd = ((fwd << 2) | ASCII_TO_2BIT[b as usize] as u64) & mask;
        run += 1;
        if run < 31 {
            continue;
        }
        let t_start_seed = pos + 1 - 31;
        if let Some(limit) = only_start_before {
            if t_start_seed >= limit {
                break;
            }
        }
        if let Some(j_starts) = j_map.get(&fwd) {
            for &j_seed_start in j_starts {
                if j[j_seed_start..j_seed_start + 31] != t[t_start_seed..t_start_seed + 31] {
                    continue;
                }
                let mut js = j_seed_start;
                let mut ts = t_start_seed;
                while js > 0 && ts > 0 && j[js - 1] == t[ts - 1] {
                    js -= 1;
                    ts -= 1;
                }
                let mut je = j_seed_start + 31;
                let mut te = t_start_seed + 31;
                while je < j.len() && te < t.len() && j[je] == t[te] {
                    je += 1;
                    te += 1;
                }
                let len = je - js;
                if len >= 31 && out.insert((js, ts, len)) {
                    results.push((js, ts, len));
                }
            }
        }
    }
    results
}

type HashSetLike = FxHashSet<(usize, usize, usize)>;

fn find_bridge_matches_to_unrelated(
    bridge: &[u8],
    a_id: u32,
    b_id: u32,
    seeds: &[SeedSeq],
    seed_rcs: &[Vec<u8>],
) -> Vec<BridgeMatch> {
    if bridge.len() < 31 {
        return Vec::new();
    }
    let j_map = exact_31_hash_map(bridge);
    let mut matches: Vec<BridgeMatch> = Vec::new();
    for (seed_idx, seed) in seeds.iter().enumerate() {
        if seed.id == a_id || seed.id == b_id || seed.seq.len() < 31 {
            continue;
        }
        let len = seed.seq.len();
        let oriented_slices: [&[u8]; 2] = [
            seed.seq.as_slice(),
            seed_rcs.get(seed_idx).map(|v| v.as_slice()).unwrap_or(&[]),
        ];
        for (orient_idx, oriented) in oriented_slices.iter().enumerate() {
            let reverse_strand = orient_idx == 1;
            if oriented.is_empty() {
                continue;
            }
            if seed.is_circular {
                let repeats = ((len + bridge.len() + 31) / len).max(2);
                let mut text = Vec::with_capacity(len * repeats);
                for _ in 0..repeats {
                    text.extend_from_slice(oriented);
                }
                let found = maximal_exact_matches(bridge, &j_map, &text, Some(len));
                for (js, ts, mlen) in found {
                    let t_mod = ts % len;
                    let seed_start = if reverse_strand {
                        (len as i64 - t_mod as i64 - mlen as i64).rem_euclid(len as i64) as usize
                    } else {
                        t_mod
                    };
                    matches.push(BridgeMatch {
                        seed_id: seed.id,
                        seed_start,
                        bridge_start: js,
                        length: mlen,
                        reverse_strand,
                        circular: true,
                    });
                }
            } else {
                let found = maximal_exact_matches(bridge, &j_map, oriented, None);
                for (js, ts, mlen) in found {
                    if ts + mlen > len {
                        continue;
                    }
                    let seed_start = if reverse_strand { len - ts - mlen } else { ts };
                    matches.push(BridgeMatch {
                        seed_id: seed.id,
                        seed_start,
                        bridge_start: js,
                        length: mlen,
                        reverse_strand,
                        circular: false,
                    });
                }
            }
        }
    }
    matches.sort();
    matches.dedup();
    matches
}

pub(super) fn canonical_31_key_at(seq: &[u8], start: usize, circular: bool) -> Option<u64> {
    let len = seq.len();
    if len < 31 {
        return None;
    }
    let mut buf = [0u8; 31];
    for (i, slot) in buf.iter_mut().enumerate() {
        let idx = if circular {
            (start + i) % len
        } else {
            if start + i >= len {
                return None;
            }
            start + i
        };
        *slot = seq[idx];
    }
    let kmer = Kmer9::from_ascii(&buf, 31)?;
    let (canon, _) = kmer.canonicalize(31);
    Some(canon.w[0])
}

pub(super) struct DepthProfile<'a> {
    pub(super) index: Option<&'a ValidationIndex>,
    pub(super) cache: FxHashMap<u64, u32>,
}

impl<'a> DepthProfile<'a> {
    pub(super) fn new(index: &'a ValidationIndex) -> Self {
        Self {
            index: Some(index),
            cache: FxHashMap::default(),
        }
    }

    fn from_cache(cache: FxHashMap<u64, u32>) -> Self {
        Self { index: None, cache }
    }

    fn depth_of_index_key(index: &ValidationIndex, key: u64) -> u32 {
        let mut last_pair: Option<u32> = None;
        let mut count: u32 = 0;
        for &posting in index.query(key) {
            if is_sr_posting(posting) {
                // Postings are sorted ascending; all SR-tagged ordinals follow
                // every PE ordinal, so remaining entries are SR-only.
                break;
            }
            let pair_id = pe_ord_pair_id(posting);
            if last_pair != Some(pair_id) {
                count = count.saturating_add(1);
                last_pair = Some(pair_id);
            }
        }
        count
    }

    /// Exact distinct-source-pair k=31 depth from corrected PE mates only
    /// (SR postings are excluded from the physical copy-number measurement).
    fn depth_of_key(&mut self, key: u64) -> u32 {
        if let Some(&d) = self.cache.get(&key) {
            return d;
        }
        let count = match self.index {
            Some(index) => Self::depth_of_index_key(index, key),
            None => 0,
        };
        self.cache.insert(key, count);
        count
    }

    fn seed_interval_depths(&mut self, seed: &SeedSeq, start: usize, match_len: usize) -> Vec<u32> {
        let mut out = Vec::new();
        if match_len < 31 {
            return out;
        }
        let n_vertices = match_len - 30;
        for i in 0..n_vertices {
            let p = if seed.is_circular {
                (start + i) % seed.seq.len()
            } else {
                start + i
            };
            if let Some(key) = canonical_31_key_at(&seed.seq, p, seed.is_circular) {
                out.push(self.depth_of_key(key));
            }
        }
        out
    }

    pub(super) fn seed_flank_baseline(&mut self, seed: &SeedSeq) -> Option<u32> {
        let len = seed.seq.len();
        if len < 31 {
            return None;
        }
        let flank = len.min(100);
        let mut depths = Vec::new();
        if seed.is_circular {
            let max_off = flank.saturating_sub(31);
            for p in 0..=max_off {
                if let Some(key) = canonical_31_key_at(&seed.seq, p, true) {
                    depths.push(self.depth_of_key(key));
                }
            }
            for p in (len - flank)..len {
                if let Some(key) = canonical_31_key_at(&seed.seq, p, true) {
                    depths.push(self.depth_of_key(key));
                }
            }
        } else {
            let max_start_first = flank.saturating_sub(31);
            for p in 0..=max_start_first {
                if let Some(key) = canonical_31_key_at(&seed.seq, p, false) {
                    depths.push(self.depth_of_key(key));
                }
            }
            let last_start_min = len - flank;
            for p in last_start_min..=(len - 31) {
                if let Some(key) = canonical_31_key_at(&seed.seq, p, false) {
                    depths.push(self.depth_of_key(key));
                }
            }
        }
        lower_median_u32(&mut depths)
    }
}

fn count_exact_physical_loci(seeds: &[SeedSeq], pattern: &[u8]) -> usize {
    if pattern.len() < 31 {
        return 0;
    }
    let rc = reverse_complement_ascii(pattern);
    let mut loci: FxHashSet<(u32, usize)> = FxHashSet::default();
    for seed in seeds {
        if seed.seq.len() < pattern.len() && !seed.is_circular {
            continue;
        }
        if seed.is_circular {
            let len = seed.seq.len();
            let repeats = (pattern.len() / len.max(1)).max(1) + 2;
            let mut text = Vec::with_capacity(len * repeats);
            for _ in 0..repeats {
                text.extend_from_slice(&seed.seq);
            }
            for pat in [pattern, &rc[..]] {
                if text.len() < pat.len() {
                    continue;
                }
                for start in 0..len {
                    if start + pat.len() <= text.len() && &text[start..start + pat.len()] == pat {
                        loci.insert((seed.id, start));
                    }
                }
            }
        } else {
            for pat in [pattern, &rc[..]] {
                if pat.len() > seed.seq.len() {
                    continue;
                }
                for start in 0..=(seed.seq.len() - pat.len()) {
                    if &seed.seq[start..start + pat.len()] == pat {
                        loci.insert((seed.id, start));
                    }
                }
            }
        }
    }
    loci.len()
}

// ---------------------------------------------------------------------------
// Lock 3 competition helper
// ---------------------------------------------------------------------------

fn endpoint_distance_to_boundary(
    seed_len: usize,
    read_len: usize,
    placement: &crate::engine_v2::local_index::Placement,
) -> Option<(SeedEnd, usize)> {
    if placement.start + read_len > seed_len {
        return None;
    }
    if placement.is_rc {
        let end = SeedEnd::new(placement.seed_id, TerminusSide::Left);
        // 3' end at start, outer 5' at start+read_len; distance from endpoint.
        Some((end, placement.start + read_len))
    } else {
        let end = SeedEnd::new(placement.seed_id, TerminusSide::Right);
        Some((end, seed_len - placement.start))
    }
}

#[derive(Clone, Copy, Debug)]
struct CompetitionEntry {
    pub(super) other: SeedEnd,
    d_self: u32,
    d_other: u32,
}

/// Per-round cached Lock 3 endpoint competition evidence.
///
/// Built by scanning the PE pool exactly once per round (in deterministic
/// contiguous chunks) instead of rescanning every pair for every candidate
/// endpoint.  Only pairs touching a requested endpoint are retained.
#[derive(Clone, Debug, Default)]
pub(super) struct RoundCompetitionIndex {
    by_endpoint: FxHashMap<SeedEnd, Vec<CompetitionEntry>>,
}

fn pair_competition_endpoints(
    pid: u32,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    uniq: &SeedUniqIndex,
    r1: &mut Vec<u8>,
    r2: &mut Vec<u8>,
) -> Option<(SeedEnd, u32, SeedEnd, u32)> {
    let ord0 = pid.saturating_mul(2);
    let ord1 = ord0.saturating_add(1);
    if (ord1 as usize) >= pe.mate_count() {
        return None;
    }
    pe.decode_mate_into(ord0, r1);
    pe.decode_mate_into(ord1, r2);
    let p1 = uniq.unique_placement(seeds, r1)?;
    let p2 = uniq.unique_placement(seeds, r2)?;
    let s1 = find_seed_ref(seeds, p1.seed_id)?;
    let s2 = find_seed_ref(seeds, p2.seed_id)?;
    if s1.is_circular || s2.is_circular {
        return None;
    }
    if s1.seq.len() < MIN_TRUSTED_SEED_LEN || s2.seq.len() < MIN_TRUSTED_SEED_LEN {
        return None;
    }
    let (e1, d1) = endpoint_distance_to_boundary(s1.seq.len(), r1.len(), &p1)?;
    let (e2, d2) = endpoint_distance_to_boundary(s2.seq.len(), r2.len(), &p2)?;
    if e1 == e2 {
        return None;
    }
    Some((
        e1,
        d1.min(u32::MAX as usize) as u32,
        e2,
        d2.min(u32::MAX as usize) as u32,
    ))
}

impl RoundCompetitionIndex {
    const CHUNK_PAIRS: usize = 16_384;

    fn scan_chunk(
        chunk_idx: usize,
        pair_count: usize,
        seeds: &[SeedSeq],
        pe: &PackedPePool,
        uniq: &SeedUniqIndex,
        needed: &FxHashSet<SeedEnd>,
    ) -> FxHashMap<SeedEnd, Vec<CompetitionEntry>> {
        let start = chunk_idx.saturating_mul(Self::CHUNK_PAIRS);
        let end = start.saturating_add(Self::CHUNK_PAIRS).min(pair_count);
        let mut out: FxHashMap<SeedEnd, Vec<CompetitionEntry>> = FxHashMap::default();
        if start >= end {
            return out;
        }
        let mut r1 = Vec::new();
        let mut r2 = Vec::new();
        for pid_idx in start..end {
            let pid = pid_idx as u32;
            let Some((e1, d1, e2, d2)) =
                pair_competition_endpoints(pid, seeds, pe, uniq, &mut r1, &mut r2)
            else {
                continue;
            };
            if needed.contains(&e1) {
                out.entry(e1).or_default().push(CompetitionEntry {
                    other: e2,
                    d_self: d1,
                    d_other: d2,
                });
            }
            if needed.contains(&e2) {
                out.entry(e2).or_default().push(CompetitionEntry {
                    other: e1,
                    d_self: d2,
                    d_other: d1,
                });
            }
        }
        out
    }

    pub(super) fn build(
        pool: Option<&rayon::ThreadPool>,
        seeds: &[SeedSeq],
        pe: &PackedPePool,
        uniq: &SeedUniqIndex,
        needed: &FxHashSet<SeedEnd>,
    ) -> Self {
        let pair_count = pe.pair_count().min(pe.mate_count() / 2);
        let n_chunks = pair_count.div_ceil(Self::CHUNK_PAIRS).max(1);
        let per_chunk: Vec<FxHashMap<SeedEnd, Vec<CompetitionEntry>>> = match pool {
            Some(p) => p.install(|| {
                (0..n_chunks)
                    .into_par_iter()
                    .map(|ci| Self::scan_chunk(ci, pair_count, seeds, pe, uniq, needed))
                    .collect()
            }),
            None => (0..n_chunks)
                .map(|ci| Self::scan_chunk(ci, pair_count, seeds, pe, uniq, needed))
                .collect(),
        };
        let mut by_endpoint: FxHashMap<SeedEnd, Vec<CompetitionEntry>> = FxHashMap::default();
        for mut chunk_map in per_chunk {
            let mut keys: Vec<SeedEnd> = chunk_map.keys().copied().collect();
            keys.sort_unstable();
            for ep in keys {
                if let Some(mut entries) = chunk_map.remove(&ep) {
                    by_endpoint.entry(ep).or_default().append(&mut entries);
                }
            }
        }
        Self { by_endpoint }
    }

    fn endpoint_support(
        &self,
        endpoint: SeedEnd,
        partner: SeedEnd,
        gap: i64,
        calib: &InsertCalibration,
    ) -> (u64, u64) {
        let Some(entries) = self.by_endpoint.get(&endpoint) else {
            return (0, 0);
        };
        let sigma = calib.sigma.max(1.0);
        let max_support_len = calib.mu + 6.0 * sigma;
        let min_support_len = (calib.mu - 6.0 * sigma).max(0.0);
        let alt_bound = calib.mu + 4.0 * sigma;
        let mut proposed: u64 = 0;
        let mut alternatives: FxHashMap<SeedEnd, u64> = FxHashMap::default();
        for entry in entries {
            if entry.other == partner {
                let l = entry.d_self as i64 + gap + entry.d_other as i64;
                let lf = l as f64;
                if lf > 0.0 && lf >= min_support_len && lf <= max_support_len {
                    proposed = proposed.saturating_add(1);
                }
            } else if (entry.d_self as u64 + entry.d_other as u64) as f64 <= alt_bound {
                let slot = alternatives.entry(entry.other).or_insert(0);
                *slot = slot.saturating_add(1);
            }
        }
        let r = alternatives.values().copied().max().unwrap_or(0);
        (proposed, r)
    }
}

fn competition_for_endpoint(
    endpoint: SeedEnd,
    partner: SeedEnd,
    gap: i64,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
) -> (u64, u64) {
    let mut needed: FxHashSet<SeedEnd> = FxHashSet::default();
    needed.insert(endpoint);
    let index = RoundCompetitionIndex::build(None, seeds, pe, uniq, &needed);
    index.endpoint_support(endpoint, partner, gap, calib)
}

/// Public Lock-3 helper used by adversarial boundary tests.
pub fn competition_support_for_endpoint(
    endpoint: SeedEnd,
    partner: SeedEnd,
    gap: i64,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
) -> (u64, u64) {
    competition_for_endpoint(endpoint, partner, gap, seeds, pe, uniq, calib)
}

pub(super) fn max_record_len_in_pools(pe: &PackedPePool, sr: &PackedSuperReadPool) -> usize {
    let mut max_len = 0usize;
    for w in pe.offsets.windows(2) {
        let l = w[1].saturating_sub(w[0]) as usize;
        if l > max_len {
            max_len = l;
        }
    }
    for w in sr.offsets.windows(2) {
        let l = w[1].saturating_sub(w[0]) as usize;
        if l > max_len {
            max_len = l;
        }
    }
    max_len
}

#[allow(clippy::too_many_arguments)]
fn alignment_flank_has_two_unique_anchors(
    x_seq: &[u8],
    aligned_forward: &[u8],
    placement_start: usize,
    is_rc_placement: bool,
    portion_start: usize,
    portion_end: usize,
    uniq: &SeedUniqIndex,
    seed: &SeedSeq,
    seed_seq_is_rc: bool,
    x_region_offset: usize,
) -> bool {
    let place_end = placement_start.saturating_add(aligned_forward.len());
    let start = portion_start.max(placement_start);
    let end = portion_end.min(place_end).min(x_seq.len());
    if start + 31 > end {
        return false;
    }
    let _ = is_rc_placement;
    let seed_len = seed.seq.len();
    let mut positions: Vec<usize> = Vec::new();
    for p in start..=(end - 31) {
        let off = p - placement_start;
        if off + 31 > aligned_forward.len() {
            continue;
        }
        let x_win = &x_seq[p..p + 31];
        let a_win = &aligned_forward[off..off + 31];
        if x_win != a_win || !x_win.iter().all(|&b| is_acgt_ascii(b)) {
            continue;
        }
        let Some(kmer) = Kmer9::from_ascii(a_win, 31) else {
            continue;
        };
        let (canon, raw_is_rc) = kmer.canonicalize(31);
        let Some((uid, upos, urc)) = uniq.unique_kmer(canon.w[0]) else {
            continue;
        };
        if uid != seed.id || p < x_region_offset {
            continue;
        }
        let q = p - x_region_offset;
        if q + 31 > seed_len {
            continue;
        }
        let expected_pos = if seed_seq_is_rc { seed_len - 31 - q } else { q };
        let expected_rc = if seed_seq_is_rc {
            !raw_is_rc
        } else {
            raw_is_rc
        };
        if upos == expected_pos && urc == expected_rc {
            positions.push(p);
        }
    }
    if positions.len() < 2 {
        return false;
    }
    positions.sort_unstable();
    for i in 0..positions.len() {
        for j in (i + 1)..positions.len() {
            if positions[j] >= positions[i] + 31 {
                return true;
            }
        }
    }
    false
}

fn collect_candidate_pairs_all(
    index: &ValidationIndex,
    keys: &[u64],
    sr_pool: &PackedSuperReadPool,
    posting_cap: usize,
) -> (Vec<u32>, usize) {
    let mut pairs: Vec<u32> = Vec::new();
    let mut filtered_repeat_keys = 0usize;
    for &key in keys {
        let postings = index.query(key);
        if postings.len() > posting_cap {
            filtered_repeat_keys += 1;
            continue;
        }
        for &posting in postings {
            if is_sr_posting(posting) {
                if let Some(pid) = sr_pool.pair_id(untag_sr_ord(posting)) {
                    pairs.push(pid);
                }
            } else {
                pairs.push(pe_ord_pair_id(posting));
            }
        }
    }
    pairs.sort_unstable();
    pairs.dedup();
    (pairs, filtered_repeat_keys)
}

pub(super) fn build_validation_index_counted(
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    keys: &[u64],
    max_index_build_keys: &AtomicUsize,
) -> Result<ValidationIndex> {
    max_index_build_keys.fetch_max(keys.len(), AtomicOrdering::Relaxed);
    ValidationIndex::build_for_keys(pe, sr, keys)
}

fn collect_candidate_pairs_chunked(
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    keys: &[u64],
    posting_cap: usize,
    max_keys: usize,
    max_index_build_keys: &AtomicUsize,
) -> Result<(Vec<u32>, usize)> {
    let chunk_limit = max_keys.max(1);
    let mut pairs: Vec<u32> = Vec::new();
    let mut filtered_repeat_keys = 0usize;
    for chunk in keys.chunks(chunk_limit) {
        let index = build_validation_index_counted(pe, sr, chunk, max_index_build_keys)?;
        let (chunk_pairs, chunk_filtered) =
            collect_candidate_pairs_all(&index, chunk, sr, posting_cap);
        pairs.extend(chunk_pairs);
        filtered_repeat_keys = filtered_repeat_keys.saturating_add(chunk_filtered);
        drop(index);
    }
    pairs.sort_unstable();
    pairs.dedup();
    Ok((pairs, filtered_repeat_keys))
}

fn collect_depth_profile_keys(seeds: &[SeedSeq], matches: &[BridgeMatch]) -> Vec<u64> {
    let mut keys: Vec<u64> = Vec::new();
    let mut matched_seed_ids: BTreeSet<u32> = BTreeSet::new();
    for m in matches {
        matched_seed_ids.insert(m.seed_id);
        let Some(cseed) = find_seed_ref(seeds, m.seed_id) else {
            continue;
        };
        if cseed.is_circular {
            let len = cseed.seq.len();
            if len > 0 {
                for i in 0..m.length.saturating_sub(30) {
                    let p = (m.seed_start + i) % len;
                    if let Some(key) = canonical_31_key_at(&cseed.seq, p, true) {
                        keys.push(key);
                    }
                }
            }
        } else if m.seed_start + m.length <= cseed.seq.len() {
            collect_31_keys_interval(&cseed.seq, m.seed_start, m.seed_start + m.length, &mut keys);
        }
    }
    for cid in matched_seed_ids {
        if let Some(cseed) = find_seed_ref(seeds, cid) {
            collect_seed_flank_keys(cseed, &mut keys);
        }
    }
    keys.sort_unstable();
    keys.dedup();
    keys
}

fn prebuild_depth_profile_cache(
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    seeds: &[SeedSeq],
    matches: &[BridgeMatch],
    max_keys: usize,
    max_index_build_keys: &AtomicUsize,
) -> Result<FxHashMap<u64, u32>> {
    let keys = collect_depth_profile_keys(seeds, matches);
    let chunk_limit = max_keys.max(1);
    let mut cache: FxHashMap<u64, u32> = FxHashMap::default();
    cache.reserve(keys.len());
    for chunk in keys.chunks(chunk_limit) {
        let index = build_validation_index_counted(pe, sr, chunk, max_index_build_keys)?;
        for &key in chunk {
            let depth = DepthProfile::depth_of_index_key(&index, key);
            cache.insert(key, depth);
        }
        drop(index);
    }
    Ok(cache)
}

pub(super) fn validation_posting_cap(
    seeds: &[SeedSeq],
    calib: &InsertCalibration,
    c1_override: Option<u32>,
) -> usize {
    let c1_approx = match c1_override.filter(|&c| c > 0) {
        Some(c1) => c1 as f64,
        None => {
            let mut c1_positive: Vec<u32> = seeds
                .iter()
                .map(|s| s.c1_origin)
                .filter(|&c| c > 0)
                .collect();
            if !c1_positive.is_empty() {
                c1_positive.sort_unstable();
                c1_positive[c1_positive.len() / 2] as f64
            } else {
                let denom = calib.domain_bases.max(1) as f64;
                let est = calib.eligible_pairs as f64 * calib.mu / denom;
                if est.is_finite() && est > 0.0 {
                    est
                } else {
                    0.0
                }
            }
        }
    };
    if c1_approx <= 0.0 {
        VALIDATION_POSTING_CAP_FLOOR
    } else {
        ((VALIDATION_POSTING_CAP_MULTIPLIER * c1_approx).ceil() as usize)
            .max(VALIDATION_POSTING_CAP_FLOOR)
    }
}

fn subsample_candidate_pairs(pairs: Vec<u32>, cap: usize) -> (Vec<u32>, usize, bool) {
    let total = pairs.len();
    if total <= cap {
        return (pairs, total, false);
    }
    let mut ranked: Vec<(u64, u32)> = pairs
        .into_iter()
        .map(|pid| (mix64(pid as u64), pid))
        .collect();
    ranked.sort_unstable();
    ranked.truncate(cap);
    let mut out: Vec<u32> = ranked.into_iter().map(|(_, pid)| pid).collect();
    out.sort_unstable();
    (out, total, true)
}

fn pair_union_window_ranges(
    win_start: usize,
    win_len: usize,
    intervals: &[(usize, usize)],
) -> Vec<(usize, usize)> {
    if win_len < 100 || intervals.is_empty() {
        return Vec::new();
    }
    let max_k = win_len - 100;
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    for &(s, e) in intervals {
        if e <= win_start || s >= win_start + win_len || s >= e {
            continue;
        }
        let k_min_i = s as i64 - win_start as i64 - 99;
        let k_max_i = e as i64 - win_start as i64 - 1;
        let k_min = k_min_i.max(0) as usize;
        let k_max = k_max_i.min(max_k as i64);
        if k_max < 0 {
            continue;
        }
        let k_max_u = k_max as usize;
        if k_min <= k_max_u {
            ranges.push((k_min, k_max_u));
        }
    }
    if ranges.is_empty() {
        return ranges;
    }
    ranges.sort_unstable();
    let mut merged: Vec<(usize, usize)> = Vec::new();
    for (a, b) in ranges {
        if let Some(last) = merged.last_mut() {
            if a <= last.1.saturating_add(1) {
                if b > last.1 {
                    last.1 = b;
                }
                continue;
            }
        }
        merged.push((a, b));
    }
    merged
}

/// Applies the preserved Lock 4 discordance veto over window-start arrays
/// (`d >= 3 && 4*d >= t` for every `LOCK4_DISCORDANCE_WINDOW`-wide start) and
/// reports the worst `discordant[k] / informative[k]` ratio across all
/// `k` with `informative[k] > 0` (u128 cross-multiplication, first
/// informative window initializes explicitly, ties prefer larger discordant).
pub fn lock4_discordance_veto(
    discordant: &[u32],
    informative: &[u32],
    window: usize,
) -> (bool, u64, u64) {
    let len = discordant.len().min(informative.len());
    let mut rejected = false;
    if window > 0 && len >= window {
        for k in 0..=(len - window) {
            let d = discordant[k] as u64;
            let t = informative[k] as u64;
            if d >= 3 && d.saturating_mul(4) >= t {
                rejected = true;
            }
        }
    }
    let mut max_num = 0u64;
    let mut max_den = 0u64;
    let mut initialized = false;
    for k in 0..len {
        let t = informative[k] as u64;
        if t == 0 {
            continue;
        }
        let d = discordant[k] as u64;
        if !initialized {
            max_num = d;
            max_den = t;
            initialized = true;
            continue;
        }
        let lhs = (d as u128) * (max_den as u128);
        let rhs = (max_num as u128) * (t as u128);
        if lhs > rhs || (lhs == rhs && d > max_num) {
            max_num = d;
            max_den = t;
        }
    }
    (rejected, max_num, max_den)
}

/// Collects the exact validation query key union (`x_keys`) and the full
/// candidate validation key set (`all_keys`, including matched-seed support
/// and flank keys) for an already-validated join geometry.
#[allow(clippy::too_many_arguments)]
fn collect_join_validation_keys(
    seeds: &[SeedSeq],
    x_seq: &[u8],
    x_a: usize,
    x_b: usize,
    win_start: usize,
    win_end: usize,
    matches: &[BridgeMatch],
    calib: &InsertCalibration,
    max_record_len: usize,
) -> (Vec<u64>, Vec<u64>) {
    let x_len = x_seq.len();
    let pad = max_record_len.clamp(256, 4096);
    let mut x_keys: Vec<u64> = Vec::new();
    collect_31_keys_around_x(
        x_seq,
        win_start.saturating_sub(pad),
        win_end.saturating_add(pad).min(x_len),
        &mut x_keys,
    );
    let lock2_pad = pad.saturating_add(calib.m).max(512);
    collect_31_keys_around_x(
        x_seq,
        x_a.saturating_sub(lock2_pad),
        (x_a + lock2_pad).min(x_len),
        &mut x_keys,
    );
    collect_31_keys_around_x(
        x_seq,
        x_b.saturating_sub(lock2_pad),
        (x_b + lock2_pad).min(x_len),
        &mut x_keys,
    );
    x_keys.sort_unstable();
    x_keys.dedup();
    let mut all_keys = x_keys.clone();
    let mut matched_seed_ids: BTreeSet<u32> = BTreeSet::new();
    for m in matches {
        matched_seed_ids.insert(m.seed_id);
        if let Some(cseed) = find_seed_ref(seeds, m.seed_id) {
            if cseed.is_circular {
                let len = cseed.seq.len();
                if len > 0 {
                    for i in 0..m.length.saturating_sub(30) {
                        let p = (m.seed_start + i) % len;
                        if let Some(key) = canonical_31_key_at(&cseed.seq, p, true) {
                            all_keys.push(key);
                        }
                    }
                }
            } else if m.seed_start + m.length <= cseed.seq.len() {
                collect_31_keys_interval(
                    &cseed.seq,
                    m.seed_start,
                    m.seed_start + m.length,
                    &mut all_keys,
                );
            }
        }
    }
    for cid in matched_seed_ids {
        if let Some(cseed) = find_seed_ref(seeds, cid) {
            collect_seed_flank_keys(cseed, &mut all_keys);
        }
    }
    all_keys.sort_unstable();
    all_keys.dedup();
    (x_keys, all_keys)
}

/// Collects a candidate's `all_keys` for the shared per-round
/// `ValidationIndex` union.  Returns `None` when the candidate is rejected by
/// an early structural/geometry gate (such candidates never reach Lock 2+).
pub(super) fn candidate_validation_keys(
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    seed_index: &GlobalSeedAnchorIndex,
    max_record_len: usize,
    candidate_in: &JoinCandidate,
) -> Option<Vec<u64>> {
    let cand = candidate_in.canonicalized();
    let source_seed = find_seed_ref(seeds, cand.source_end.seed_id)?;
    let target_seed = find_seed_ref(seeds, cand.target_end.seed_id)?;
    if source_seed.is_circular || target_seed.is_circular {
        return None;
    }
    if source_seed.seq.len() < MIN_TRUSTED_SEED_LEN || target_seed.seq.len() < MIN_TRUSTED_SEED_LEN
    {
        return None;
    }
    if cand.source_end == cand.target_end {
        return None;
    }
    if cand.source_end.seed_id == cand.target_end.seed_id
        && cand.source_end.side == cand.target_end.side
    {
        return None;
    }
    let a_seq = oriented_seed_sequence(source_seed, cand.source_end);
    let b_seq = inward_seed_sequence(target_seed, cand.target_end);
    let a_is_rc = cand.source_end.is_rc_orientation();
    let b_is_rc = !cand.target_end.is_rc_orientation();
    let a0 = a_seq.len();
    let b_len = b_seq.len();
    let (x_seq, b0): (Vec<u8>, usize) = if cand.gap > 0 {
        if cand.bridge.len() != cand.gap as usize {
            return None;
        }
        let b0 = a0.checked_add(cand.gap as usize)?;
        let mut x = Vec::with_capacity(a0 + cand.bridge.len() + b_len);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&cand.bridge);
        x.extend_from_slice(&b_seq);
        (x, b0)
    } else if cand.gap == 0 {
        if !cand.bridge.is_empty() {
            return None;
        }
        let mut x = Vec::with_capacity(a0 + b_len);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&b_seq);
        (x, a0)
    } else {
        if !cand.bridge.is_empty() {
            return None;
        }
        let overlap_i = cand.gap.checked_neg()?;
        if overlap_i <= 0 {
            return None;
        }
        let overlap_i = overlap_i as usize;
        if overlap_i >= a0 || overlap_i >= b_len {
            return None;
        }
        let b0 = a0 - overlap_i;
        if a_seq[b0..] != b_seq[..overlap_i] {
            return None;
        }
        let mut x = Vec::with_capacity(a0 + b_len - overlap_i);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&b_seq[overlap_i..]);
        (x, b0)
    };
    let x_len = x_seq.len();
    if b0 + b_len != x_len {
        return None;
    }
    let fa_end = a0.min(b0);
    let fb_start = a0.max(b0);
    let max_read_span = if calib.median_read_len > 0 {
        calib.median_read_len
    } else {
        median_pe_read_len(pe)
    };
    let x_a = rightmost_anchorable_boundary(
        &x_seq,
        0,
        fa_end,
        uniq,
        source_seed,
        a_is_rc,
        0,
        max_read_span,
    )?;
    let x_b = leftmost_anchorable_boundary(
        &x_seq,
        fb_start,
        x_len,
        uniq,
        target_seed,
        b_is_rc,
        b0,
        max_read_span,
    )?;
    let g_eff = ((x_b as i64 - x_a as i64).max(0)) as f64;
    crossing_moments_for_candidate(calib, source_seed.id, target_seed.id, g_eff).ok()?;
    let (win_start, win_end) = if cand.gap > 0 {
        if a0 < LOCK4_FLANK_BASES || b0.saturating_add(LOCK4_FLANK_BASES) > x_len {
            return None;
        }
        (a0 - LOCK4_FLANK_BASES, b0 + LOCK4_FLANK_BASES)
    } else {
        let left_boundary = a0.min(b0);
        let right_boundary = a0.max(b0);
        if left_boundary < LOCK4_FLANK_BASES
            || right_boundary.saturating_add(LOCK4_FLANK_BASES) > x_len
        {
            return None;
        }
        (
            left_boundary - LOCK4_FLANK_BASES,
            right_boundary + LOCK4_FLANK_BASES,
        )
    };
    let matches: Vec<BridgeMatch> = if cand.gap > 0 {
        find_bridge_matches_to_unrelated(
            &x_seq[a0..b0],
            source_seed.id,
            target_seed.id,
            seeds,
            &seed_index.seed_rcs,
        )
    } else {
        Vec::new()
    };
    let (_, all_keys) = collect_join_validation_keys(
        seeds,
        &x_seq,
        x_a,
        x_b,
        win_start,
        win_end,
        &matches,
        calib,
        max_record_len,
    );
    Some(all_keys)
}

/// Runs Locks 2, 3 and 4 (full indexed physical validation + `RT-S0-10`
/// copy-number provenance) against an immutable round snapshot.  Lock 1 is
/// performed by the caller via [`check_reciprocal`].
pub fn verify_join(
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidate_in: &JoinCandidate,
) -> Result<JoinVerification> {
    verify_join_with_index(seeds, pe, sr, uniq, calib, candidate_in, None)
}

#[derive(Clone, Copy)]
pub(super) enum ValidationSource<'a> {
    Shared(&'a ValidationIndex),
    Chunked { max_keys: usize },
}

pub(super) struct VerifySharedContext<'a> {
    pub(super) validation: ValidationSource<'a>,
    pub(super) seed_index: &'a GlobalSeedAnchorIndex,
    pub(super) competition_index: &'a RoundCompetitionIndex,
    pub(super) posting_cap: usize,
    pub(super) max_record_len: usize,
    pub(super) max_index_build_keys: &'a AtomicUsize,
}

pub(super) fn verify_join_with_index(
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidate_in: &JoinCandidate,
    shared: Option<&VerifySharedContext<'_>>,
) -> Result<JoinVerification> {
    let cand = candidate_in.canonicalized();
    let base_ver = JoinVerification {
        accepted: false,
        rejection: None,
        lock2_reason: None,
        candidate: cand.clone(),
        g_eff: 0.0,
        x_a: None,
        x_b: None,
        moments: None,
        n_obs: 0,
        n_obs_gate: 0,
        median_l_obs: None,
        junction_supports: Vec::new(),
        competition_support: (0, 0, 0),
        duplication_candidates: 0,
        repeat_exemptions: 0,
        window_len: 0,
        candidate_pairs: 0,
        candidate_pairs_total: 0,
        filtered_repeat_keys: 0,
        subsampled_pairs: false,
        max_disc_num: 0,
        max_disc_den: 0,
    };
    let Some(source_seed) = find_seed_ref(seeds, cand.source_end.seed_id) else {
        return Ok(base_ver.reject("MissingSourceSeed"));
    };
    let Some(target_seed) = find_seed_ref(seeds, cand.target_end.seed_id) else {
        return Ok(base_ver.reject("MissingTargetSeed"));
    };
    if source_seed.is_circular || target_seed.is_circular {
        return Ok(base_ver.reject("CircleEndpoint"));
    }
    if source_seed.seq.len() < MIN_TRUSTED_SEED_LEN || target_seed.seq.len() < MIN_TRUSTED_SEED_LEN
    {
        return Ok(base_ver.reject("ShortSeedEndpoint"));
    }
    if cand.source_end == cand.target_end {
        return Ok(base_ver.reject("Lock1SameEnd"));
    }
    if cand.source_end.seed_id == cand.target_end.seed_id
        && cand.source_end.side == cand.target_end.side
    {
        return Ok(base_ver.reject("Lock1Inversion"));
    }

    let a_seq = oriented_seed_sequence(source_seed, cand.source_end);
    let b_seq = inward_seed_sequence(target_seed, cand.target_end);
    let a_is_rc = cand.source_end.is_rc_orientation();
    // inward_seed_sequence is seed forward for Left and RC for Right.
    let b_is_rc = !cand.target_end.is_rc_orientation();
    let a0 = a_seq.len();
    let b_len = b_seq.len();

    let (x_seq, b0): (Vec<u8>, usize) = if cand.gap > 0 {
        if cand.bridge.len() != cand.gap as usize {
            return Ok(base_ver.reject("GapBridgeMismatch"));
        }
        let b0 = match a0.checked_add(cand.gap as usize) {
            Some(v) => v,
            None => return Ok(base_ver.reject("CoordinateOverflow")),
        };
        let mut x = Vec::with_capacity(a0 + cand.bridge.len() + b_len);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&cand.bridge);
        x.extend_from_slice(&b_seq);
        (x, b0)
    } else if cand.gap == 0 {
        if !cand.bridge.is_empty() {
            return Ok(base_ver.reject("GapBridgeMismatch"));
        }
        let mut x = Vec::with_capacity(a0 + b_len);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&b_seq);
        (x, a0)
    } else {
        if !cand.bridge.is_empty() {
            return Ok(base_ver.reject("GapBridgeMismatch"));
        }
        let overlap_i = match cand.gap.checked_neg() {
            Some(v) if v > 0 => v as usize,
            _ => return Ok(base_ver.reject("NegativeGapOverflow")),
        };
        if overlap_i >= a0 || overlap_i >= b_len {
            return Ok(base_ver.reject("ContainedOverlap"));
        }
        let b0 = a0 - overlap_i;
        if a_seq[b0..] != b_seq[..overlap_i] {
            return Ok(base_ver.reject("OverlapMismatch"));
        }
        let mut x = Vec::with_capacity(a0 + b_len - overlap_i);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&b_seq[overlap_i..]);
        (x, b0)
    };
    let x_len = x_seq.len();
    if b0 + b_len != x_len {
        return Ok(base_ver.reject("CollapsedCoordinateMismatch"));
    }

    let fa_end = a0.min(b0);
    let fb_start = a0.max(b0);
    let max_read_span = if calib.median_read_len > 0 {
        calib.median_read_len
    } else {
        median_pe_read_len(pe)
    };
    let x_a = rightmost_anchorable_boundary(
        &x_seq,
        0,
        fa_end,
        uniq,
        source_seed,
        a_is_rc,
        0,
        max_read_span,
    );
    let x_b = leftmost_anchorable_boundary(
        &x_seq,
        fb_start,
        x_len,
        uniq,
        target_seed,
        b_is_rc,
        b0,
        max_read_span,
    );
    let (Some(x_a), Some(x_b)) = (x_a, x_b) else {
        return Ok(base_ver.reject_lock2(Lock2RejectReason::NoAnchorableBoundary));
    };
    let g_eff = ((x_b as i64 - x_a as i64).max(0)) as f64;
    let mut s = base_ver;
    s.g_eff = g_eff;
    s.x_a = Some(x_a);
    s.x_b = Some(x_b);
    let moments = match crossing_moments_for_candidate(calib, source_seed.id, target_seed.id, g_eff)
    {
        Ok(m) => m,
        Err(_) => return Ok(s.reject_lock2(Lock2RejectReason::MomentsRejected)),
    };
    s.moments = Some(moments.clone());

    // Lock 4 validation window.
    let (win_start, win_end) = if cand.gap > 0 {
        if a0 < LOCK4_FLANK_BASES || b0.saturating_add(LOCK4_FLANK_BASES) > x_len {
            return Ok(s.reject("InsufficientFlankContext"));
        }
        (a0 - LOCK4_FLANK_BASES, b0 + LOCK4_FLANK_BASES)
    } else {
        let left_boundary = a0.min(b0);
        let right_boundary = a0.max(b0);
        if left_boundary < LOCK4_FLANK_BASES
            || right_boundary.saturating_add(LOCK4_FLANK_BASES) > x_len
        {
            return Ok(s.reject("InsufficientFlankContext"));
        }
        (
            left_boundary - LOCK4_FLANK_BASES,
            right_boundary + LOCK4_FLANK_BASES,
        )
    };
    let win_len = win_end - win_start;
    s.window_len = win_len;

    let owned_seed_index;
    let seed_index: &GlobalSeedAnchorIndex = match shared {
        Some(ctx) => ctx.seed_index,
        None => {
            owned_seed_index = GlobalSeedAnchorIndex::build(seeds);
            &owned_seed_index
        }
    };
    let max_record_len = match shared {
        Some(ctx) => ctx.max_record_len,
        None => max_record_len_in_pools(pe, sr),
    };

    // Precompute exact bridge/unrelated-seed matches for Lock 4.4.
    let matches: Vec<BridgeMatch> = if cand.gap > 0 {
        find_bridge_matches_to_unrelated(
            &x_seq[a0..b0],
            source_seed.id,
            target_seed.id,
            seeds,
            &seed_index.seed_rcs,
        )
    } else {
        Vec::new()
    };

    // Build the exact validation-query key union.
    let (x_keys, all_keys) = collect_join_validation_keys(
        seeds,
        &x_seq,
        x_a,
        x_b,
        win_start,
        win_end,
        &matches,
        calib,
        max_record_len,
    );
    let standalone_max_index_build_keys = AtomicUsize::new(0);
    let max_index_build_keys: &AtomicUsize = match shared {
        Some(ctx) => ctx.max_index_build_keys,
        None => &standalone_max_index_build_keys,
    };
    let owned_validation_index;
    let validation_source = match shared {
        Some(ctx) => ctx.validation,
        None => {
            if all_keys.len() > VALIDATION_BATCH_MAX_UNION_KEYS {
                ValidationSource::Chunked {
                    max_keys: VALIDATION_BATCH_MAX_UNION_KEYS.max(1),
                }
            } else {
                owned_validation_index =
                    build_validation_index_counted(pe, sr, &all_keys, max_index_build_keys)?;
                ValidationSource::Shared(&owned_validation_index)
            }
        }
    };
    let posting_cap = match shared {
        Some(ctx) => ctx.posting_cap,
        None => validation_posting_cap(seeds, calib, None),
    };
    let (raw_pairs, filtered_repeat_keys) = match validation_source {
        ValidationSource::Shared(index) => {
            collect_candidate_pairs_all(index, &x_keys, sr, posting_cap)
        }
        ValidationSource::Chunked { max_keys } => collect_candidate_pairs_chunked(
            pe,
            sr,
            &x_keys,
            posting_cap,
            max_keys,
            max_index_build_keys,
        )?,
    };
    let (candidate_pairs, candidate_pairs_total, subsampled_pairs) =
        subsample_candidate_pairs(raw_pairs, MAX_VERIFY_CANDIDATE_PAIRS);
    s.candidate_pairs = candidate_pairs.len();
    s.candidate_pairs_total = candidate_pairs_total;
    s.filtered_repeat_keys = filtered_repeat_keys;
    s.subsampled_pairs = subsampled_pairs;

    // Lock 2: left-truncated conditional insert test.
    let mut engine =
        PlacementEngine::new(&x_seq, seeds, seed_index, source_seed.id, target_seed.id);
    if cand.source_end.seed_id == cand.target_end.seed_id {
        engine.configure_self_closure(a0, b0, source_seed.seq.len(), win_start, win_end);
    }
    let mut observed_lengths: Vec<f64> = Vec::new();
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    // Cache each pair's single `resolve_pair` result so Lock 4 never
    // re-runs placement enumeration for the same pair_id.
    let mut pair_cache: Vec<Option<PairResolution>> = Vec::with_capacity(candidate_pairs.len());
    for &pid in &candidate_pairs {
        let ord0 = pid.saturating_mul(2);
        let ord1 = ord0.saturating_add(1);
        if (ord1 as usize) >= pe.mate_count() {
            pair_cache.push(None);
            continue;
        }
        pe.decode_mate_into(ord0, &mut r1);
        pe.decode_mate_into(ord1, &mut r2);
        let res = resolve_pair(&mut engine, &r1, &r2, Some(calib));
        'lock2_pair: {
            let (Some(p1), Some(p2)) = (res.r1_unique.as_ref(), res.r2_unique.as_ref()) else {
                break 'lock2_pair;
            };
            if p1.locus != PlacementLocus::Collapsed || p2.locus != PlacementLocus::Collapsed {
                break 'lock2_pair;
            }
            if p1.is_rc == p2.is_rc {
                break 'lock2_pair;
            }
            let fwd_is_r1 = !p1.is_rc;
            let (fwd, rev) = if fwd_is_r1 { (p1, p2) } else { (p2, p1) };
            if fwd.start > rev.start {
                break 'lock2_pair;
            }
            let fwd_end = fwd.start + fwd.verified_len;
            let rev_end = rev.start + rev.verified_len;
            let left_intersection = fwd_end.min(x_a).saturating_sub(fwd.start.min(x_a));
            if left_intersection < LOCK2_MIN_ANCHOR_DEPTH {
                break 'lock2_pair;
            }
            let right_start = rev.start.max(x_b);
            let right_intersection = rev_end.min(x_len).saturating_sub(right_start);
            if right_intersection < LOCK2_MIN_ANCHOR_DEPTH {
                break 'lock2_pair;
            }
            let left_aligned = if fwd.is_rc {
                reverse_complement_ascii(if fwd_is_r1 {
                    r1.as_slice()
                } else {
                    r2.as_slice()
                })
            } else if fwd_is_r1 {
                r1.clone()
            } else {
                r2.clone()
            };
            let right_aligned = if rev.is_rc {
                reverse_complement_ascii(if fwd_is_r1 {
                    r2.as_slice()
                } else {
                    r1.as_slice()
                })
            } else if fwd_is_r1 {
                r2.clone()
            } else {
                r1.clone()
            };
            let left_portion_end = fwd_end.min(x_a);
            if !alignment_flank_has_two_unique_anchors(
                &x_seq,
                &left_aligned,
                fwd.start,
                fwd.is_rc,
                fwd.start,
                left_portion_end,
                uniq,
                source_seed,
                a_is_rc,
                0,
            ) {
                break 'lock2_pair;
            }
            let right_portion_start = rev.start.max(x_b);
            if !alignment_flank_has_two_unique_anchors(
                &x_seq,
                &right_aligned,
                rev.start,
                rev.is_rc,
                right_portion_start,
                rev_end.min(x_len),
                uniq,
                target_seed,
                b_is_rc,
                b0,
            ) {
                break 'lock2_pair;
            }
            let outer_start = fwd.start.min(rev.start);
            let outer_end = fwd_end.max(rev_end);
            observed_lengths.push((outer_end.saturating_sub(outer_start)) as f64);
        }
        pair_cache.push(Some(res));
    }
    let n_obs_sample = observed_lengths.len() as u64;
    let median_l_obs = median_f64(&mut observed_lengths.clone());
    s.n_obs = n_obs_sample;
    s.median_l_obs = median_l_obs;
    let sample_pairs = candidate_pairs.len() as u128;
    let total_pairs = candidate_pairs_total as u128;
    let n_obs_gate = if total_pairs > sample_pairs && sample_pairs > 0 {
        ((n_obs_sample as u128).saturating_mul(total_pairs) / sample_pairs).min(u64::MAX as u128)
            as u64
    } else {
        n_obs_sample
    };
    s.n_obs_gate = n_obs_gate;
    // Require at least 3 raw observed crossing pairs before Horvitz-Thompson
    // upscaling (5 for one-sided promotion); prevents a single pair at high
    // depth from being inflated past the Lock 2 `n_min` gate.
    let min_raw: u64 = if cand.one_sided { 5 } else { 3 };
    if n_obs_sample < min_raw {
        return Ok(s.reject_lock2(Lock2RejectReason::NObsSampleLt3));
    }
    if n_obs_gate < moments.n_min {
        return Ok(s.reject_lock2(Lock2RejectReason::HtCountBelowMin));
    }
    let Some(med) = median_l_obs else {
        return Ok(s.reject_lock2(Lock2RejectReason::HtCountBelowMin));
    };
    if (med - moments.e_cross).abs() > moments.median_tolerance() {
        return Ok(s.reject_lock2(Lock2RejectReason::MedianMismatch));
    }

    // Lock 3: two-sided 25% competition independently at both endpoints.
    let owned_comp_index;
    let comp_index: &RoundCompetitionIndex = match shared {
        Some(ctx) => ctx.competition_index,
        None => {
            let mut needed: FxHashSet<SeedEnd> = FxHashSet::default();
            needed.insert(cand.source_end);
            needed.insert(cand.target_end);
            owned_comp_index = RoundCompetitionIndex::build(None, seeds, pe, uniq, &needed);
            &owned_comp_index
        }
    };
    let (s_a, r_a) = comp_index.endpoint_support(cand.source_end, cand.target_end, cand.gap, calib);
    let (s_b, r_b) = comp_index.endpoint_support(cand.target_end, cand.source_end, cand.gap, calib);
    s.competition_support = (s_a.min(s_b), r_a.max(r_b), s_a.max(s_b));
    let min_comp: u64 = if cand.one_sided { 5 } else { 3 };
    if s_a < min_comp || (r_a as u128) * 4 >= s_a as u128 {
        return Ok(s.reject("Lock3CompetitionSource"));
    }
    if s_b < min_comp || (r_b as u128) * 4 >= s_b as u128 {
        return Ok(s.reject("Lock3CompetitionTarget"));
    }

    // Lock 4: full indexed physical bridge validation.
    let mut d_all: Vec<u32> = vec![0; win_len];
    let mut d_linked: Vec<u32> = vec![0; win_len];
    let junction_coords: Vec<usize> = if cand.gap > 0 { vec![a0, b0] } else { vec![a0] };
    let mut junction_supports: Vec<u32> = vec![0; junction_coords.len()];
    let mut informative: Vec<u32> = vec![0; win_len];
    let mut discordant: Vec<u32> = vec![0; win_len];
    let exclusive_left_end = a0.min(b0);
    let exclusive_right_start = a0.max(b0);
    let mut sr_buf = Vec::new();
    for (pair_idx, &pid) in candidate_pairs.iter().enumerate() {
        let Some(res) = pair_cache[pair_idx].as_ref() else {
            continue;
        };
        let sr_ord = sr.sr_ord_for_pair(pid);
        let sr_top: Vec<Placement> = if let Some(ord) = sr_ord {
            sr.decode_sr_into(ord, &mut sr_buf);
            engine.top_placements(&sr_buf)
        } else {
            Vec::new()
        };
        let sr_unique = if sr_top.len() == 1 {
            Some(sr_top[0].clone())
        } else {
            None
        };

        // D_all: all admissible top placements, one vote per pair per base.
        let mut covered_all: FxHashSet<usize> = FxHashSet::default();
        let mut flank_linked = false;
        for top in [&res.r1_top, &res.r2_top, &sr_top] {
            for p in top {
                if p.locus != PlacementLocus::Collapsed {
                    continue;
                }
                let ps = p.start;
                let pe_end = p.start + p.verified_len;
                let s0 = ps.max(win_start);
                let e0 = pe_end.min(win_end);
                if s0 < e0 {
                    for x in s0..e0 {
                        covered_all.insert(x - win_start);
                    }
                }
            }
        }
        // Unique placements for linked depth / junction / discordance.
        let mut unique_list: Vec<&Placement> = Vec::new();
        if let Some(p) = res.r1_unique.as_ref() {
            unique_list.push(p);
        }
        if let Some(p) = res.r2_unique.as_ref() {
            unique_list.push(p);
        }
        if let Some(p) = sr_unique.as_ref() {
            unique_list.push(p);
        }
        for p in &unique_list {
            if p.locus != PlacementLocus::Collapsed {
                continue;
            }
            let ps = p.start;
            let pe_end = p.start + p.verified_len;
            if ps < exclusive_left_end && pe_end > 0 {
                flank_linked = true;
            }
            if pe_end > exclusive_right_start && ps < x_len {
                flank_linked = true;
            }
        }
        for off in covered_all {
            d_all[off] = d_all[off].saturating_add(1);
        }
        if flank_linked {
            let mut covered_linked: FxHashSet<usize> = FxHashSet::default();
            for p in &unique_list {
                if p.locus != PlacementLocus::Collapsed {
                    continue;
                }
                let s0 = p.start.max(win_start);
                let e0 = (p.start + p.verified_len).min(win_end);
                if s0 < e0 {
                    for x in s0..e0 {
                        covered_linked.insert(x - win_start);
                    }
                }
            }
            for off in covered_linked {
                d_linked[off] = d_linked[off].saturating_add(1);
            }
        }

        // Junction support: distinct pairs with exact >=20 bp each side.
        for (jidx, &j) in junction_coords.iter().enumerate() {
            if j < LOCK4_JUNCTION_SIDE_BASES || j + LOCK4_JUNCTION_SIDE_BASES > x_len {
                continue;
            }
            let need_start = j - LOCK4_JUNCTION_SIDE_BASES;
            let need_end = j + LOCK4_JUNCTION_SIDE_BASES;
            let mut spans = false;
            for p in &unique_list {
                if p.locus != PlacementLocus::Collapsed {
                    continue;
                }
                let ps = p.start;
                let pe_end = p.start + p.verified_len;
                if ps > need_start || pe_end < need_end {
                    continue;
                }
                let mut exact = true;
                for &moff in &p.mismatch_offsets {
                    let xpos = ps + moff;
                    if xpos >= need_start && xpos < need_end {
                        exact = false;
                        break;
                    }
                }
                if exact {
                    spans = true;
                    break;
                }
            }
            if spans {
                junction_supports[jidx] = junction_supports[jidx].saturating_add(1);
            }
        }

        // Lock 4.3 discordance and informative pair accounting.
        let Some(p1) = res.r1_unique.as_ref() else {
            continue;
        };
        let Some(p2) = res.r2_unique.as_ref() else {
            continue;
        };
        let mut intervals: Vec<(usize, usize)> = Vec::new();
        for p in [p1, p2] {
            if p.locus == PlacementLocus::Collapsed {
                intervals.push((p.start, p.start + p.verified_len));
            }
        }
        if intervals.is_empty() {
            continue;
        }
        let disc = match (p1.locus, p2.locus) {
            (PlacementLocus::Seed(_), _) | (_, PlacementLocus::Seed(_)) => true,
            (PlacementLocus::Collapsed, PlacementLocus::Collapsed) => {
                if p1.is_rc == p2.is_rc {
                    true
                } else {
                    let sf = if !p1.is_rc { p1.start } else { p2.start };
                    let sr = if p1.is_rc { p1.start } else { p2.start };
                    sf > sr
                }
            }
        };
        let ranges = pair_union_window_ranges(win_start, win_len, &intervals);
        for (ka, kb) in ranges {
            for k in ka..=kb {
                if k < win_len {
                    informative[k] = informative[k].saturating_add(1);
                    if disc {
                        discordant[k] = discordant[k].saturating_add(1);
                    }
                }
            }
        }
    }
    s.junction_supports = junction_supports.clone();
    let (lock4_discordance_rejected, max_disc_num, max_disc_den) =
        lock4_discordance_veto(&discordant, &informative, LOCK4_DISCORDANCE_WINDOW);
    s.max_disc_num = max_disc_num;
    s.max_disc_den = max_disc_den;

    // Baselines over combined 100 outermost bases of each flank.
    let mut outer_all = Vec::new();
    let mut outer_linked = Vec::new();
    if win_len < 2 * LOCK4_CORE_BASELINE_BASES {
        return Ok(s.reject("ValidationWindowTooSmall"));
    }
    for i in 0..LOCK4_CORE_BASELINE_BASES {
        outer_all.push(d_all[i]);
        outer_all.push(d_all[win_len - 1 - i]);
        outer_linked.push(d_linked[i]);
        outer_linked.push(d_linked[win_len - 1 - i]);
    }
    let Some(b_all) = lower_median_u32(&mut outer_all) else {
        return Ok(s.reject("BaselineZero"));
    };
    let Some(b_linked) = lower_median_u32(&mut outer_linked) else {
        return Ok(s.reject("BaselineZero"));
    };
    if b_all == 0 || b_linked == 0 {
        return Ok(s.reject("BaselineZero"));
    }
    if d_all.contains(&0) {
        return Ok(s.reject("Lock4CoverageHole"));
    }
    for (jidx, &cnt) in junction_supports.iter().enumerate() {
        if cnt < LOCK4_MIN_JUNCTION_PAIRS as u32 {
            let _ = jidx;
            return Ok(s.reject("Lock4JunctionSupport"));
        }
    }
    for start in 0..=(win_len - LOCK4_DEPTH_WINDOW) {
        let mut block_all: Vec<u32> = d_all[start..start + LOCK4_DEPTH_WINDOW].to_vec();
        let mut block_linked: Vec<u32> = d_linked[start..start + LOCK4_DEPTH_WINDOW].to_vec();
        let med_all = lower_median_u32(&mut block_all).unwrap_or(0);
        let med_linked = lower_median_u32(&mut block_linked).unwrap_or(0);
        if (med_all as u64) * 4 < b_all as u64 {
            return Ok(s.reject("Lock4LowerDepth"));
        }
        if (med_linked as u64) > (b_linked as u64).saturating_mul(4) {
            return Ok(s.reject("Lock4UpperLinkedDepth"));
        }
    }
    if lock4_discordance_rejected {
        return Ok(s.reject("Lock4Discordance"));
    }

    // Lock 4.4 duplication and verified multi-copy exemption (RT-S0-10).
    if cand.gap > 0 && !matches.is_empty() {
        let mut profile = match validation_source {
            ValidationSource::Shared(index) => DepthProfile::new(index),
            ValidationSource::Chunked { max_keys } => {
                let cache = prebuild_depth_profile_cache(
                    pe,
                    sr,
                    seeds,
                    &matches,
                    max_keys,
                    max_index_build_keys,
                )?;
                DepthProfile::from_cache(cache)
            }
        };
        let bridge_len = cand.bridge.len();
        let bridge_slice = &x_seq[a0..b0];
        for m in &matches {
            if m.length < 31 || m.bridge_start + m.length > bridge_len {
                continue;
            }
            let mut predicate1 = false;
            {
                let match_start = m.bridge_start;
                let match_end = match_start + m.length;
                let mut unique_positions: Vec<usize> = Vec::new();
                let Some(cseed) = find_seed_ref(seeds, m.seed_id) else {
                    continue;
                };
                let c_len = cseed.seq.len();
                for p in match_start..=(match_end.saturating_sub(31)) {
                    let Some(kmer) = Kmer9::from_ascii(&bridge_slice[p..p + 31], 31) else {
                        continue;
                    };
                    let (canon, raw_is_rc) = kmer.canonicalize(31);
                    let Some((uid, upos, urc)) = uniq.unique_kmer(canon.w[0]) else {
                        continue;
                    };
                    if uid != m.seed_id {
                        continue;
                    }
                    let rel = p - match_start;
                    let expected_pos = if m.reverse_strand {
                        if m.circular {
                            (m.seed_start as i64 + m.length as i64 - rel as i64 - 31)
                                .rem_euclid(c_len.max(1) as i64)
                                as usize
                        } else {
                            let v = m.seed_start as i64 + m.length as i64 - rel as i64 - 31;
                            if v < 0 || v as usize + 31 > c_len {
                                continue;
                            }
                            v as usize
                        }
                    } else if m.circular {
                        (m.seed_start + rel) % c_len.max(1)
                    } else {
                        m.seed_start + rel
                    };
                    let expected_rc = if m.reverse_strand {
                        !raw_is_rc
                    } else {
                        raw_is_rc
                    };
                    if upos == expected_pos && urc == expected_rc {
                        unique_positions.push(p);
                    }
                }
                unique_positions.sort_unstable();
                unique_positions.dedup();
                for i in 0..unique_positions.len() {
                    for j in (i + 1)..unique_positions.len() {
                        if unique_positions[j] >= unique_positions[i] + 31 {
                            predicate1 = true;
                            break;
                        }
                    }
                    if predicate1 {
                        break;
                    }
                }
            }
            let raw_predicate2 = m.length >= LOCK4_DUP_LONG_MATCH_LEN;
            if !predicate1 && !raw_predicate2 {
                continue;
            }
            let pattern = &bridge_slice[m.bridge_start..m.bridge_start + m.length];
            let loci = count_exact_physical_loci(seeds, pattern);
            let exempt_bullet1 = loci >= 2;
            let mut exempt_bullet2 = false;
            let mut single_copy_depth = true;
            if let Some(cseed) = find_seed_ref(seeds, m.seed_id) {
                let depths = profile.seed_interval_depths(cseed, m.seed_start, m.length);
                if !depths.is_empty() {
                    if let Some(baseline) = profile.seed_flank_baseline(cseed) {
                        if baseline > 0 {
                            let mut sorted = depths.clone();
                            let med = lower_median_u32(&mut sorted).unwrap_or(0);
                            let above = depths
                                .iter()
                                .filter(|&&d| (d as u64) * 2 > (baseline as u64) * 3)
                                .count();
                            let med_gt = (med as u64) * 2 > (baseline as u64) * 3;
                            let frac_ok = (above as u64) * 5 >= (depths.len() as u64) * 4;
                            exempt_bullet2 = med_gt && frac_ok;
                            // Predicate 2 is the `<= 1.5x` single-copy test;
                            // a median above 1.5x without the 80% verified
                            // repeat fraction is neither a single-copy call
                            // nor a verified multi-copy exemption.
                            single_copy_depth = !med_gt;
                        } else {
                            // Missing baseline measurement cannot authorize a
                            // join; conservatively retain the single-copy test.
                            single_copy_depth = true;
                        }
                    } else {
                        single_copy_depth = true;
                    }
                }
            }
            let predicate2 = raw_predicate2 && single_copy_depth;
            if !predicate1 && !predicate2 {
                continue;
            }
            if exempt_bullet1 || exempt_bullet2 {
                s.repeat_exemptions += 1;
            } else {
                s.duplication_candidates += 1;
                return Ok(s.reject("Lock4Duplication"));
            }
        }
    }

    s.accepted = true;
    Ok(s)
}

// ---------------------------------------------------------------------------
