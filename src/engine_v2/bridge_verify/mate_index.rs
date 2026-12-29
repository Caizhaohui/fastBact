use super::*;

// Scoring placement engine
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum PlacementLocus {
    Collapsed,
    Seed(u32),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Placement {
    pub locus: PlacementLocus,
    pub start: usize,
    pub is_rc: bool,
    pub subs: u32,
    pub anchors: u32,
    pub verified_len: usize,
    /// Mismatch offsets `i` relative to aligned forward interval start.
    pub mismatch_offsets: Vec<usize>,
}

impl Placement {
    fn score(&self) -> (usize, u32, u32) {
        (self.verified_len, self.subs, self.anchors)
    }
    fn better_than(&self, other: &Placement) -> bool {
        let a = self.score();
        let b = other.score();
        a.0 > b.0 || (a.0 == b.0 && (a.1 < b.1 || (a.1 == b.1 && a.2 > b.2)))
    }
    fn same_score(&self, other: &Placement) -> bool {
        self.score() == other.score()
    }
}

struct SeqAnchorMap {
    pub(super) len: usize,
    pub(super) circular: bool,
    pub(super) map: FxHashMap<u64, Vec<(usize, bool)>>,
}

pub(super) fn scan_canonical_31<F>(seq: &[u8], mut emit: F)
where
    F: FnMut(usize, u64, bool),
{
    if seq.len() < 31 {
        return;
    }
    let mask = (1u64 << 62) - 1;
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
        rev = (rev >> 2) | ((c ^ 3) << 60);
        run += 1;
        if run >= 31 {
            let start = pos + 1 - 31;
            let is_rc = rev < fwd;
            let key = if is_rc { rev } else { fwd };
            emit(start, key, is_rc);
        }
    }
}

impl SeqAnchorMap {
    pub(super) fn build(seq: &[u8], circular: bool) -> Self {
        let len = seq.len();
        let mut map: FxHashMap<u64, Vec<(usize, bool)>> = FxHashMap::default();
        if len < 31 {
            return Self { len, circular, map };
        }
        if circular {
            let ext_len = len + 30;
            let ext: Vec<u8> = (0..ext_len).map(|i| seq[i % len]).collect();
            scan_canonical_31(&ext, |start, key, is_rc| {
                if start < len {
                    map.entry(key).or_default().push((start, is_rc));
                }
            });
        } else {
            scan_canonical_31(seq, |start, key, is_rc| {
                map.entry(key).or_default().push((start, is_rc));
            });
        }
        Self { len, circular, map }
    }
}

/// Shared, immutable per-round index of canonical k=31 anchors across all
/// seeds.  Maps each canonical anchor k-mer to deterministically sorted
/// `(seed_idx, seed_pos, is_rc)` postings, where `seed_idx` indexes the
/// `seeds` slice.  Built once per round and shared read-only across all
/// candidate verification threads.
pub(super) struct GlobalSeedAnchorIndex {
    pub(super) postings: FxHashMap<u64, Vec<(u32, u32, bool)>>,
    /// Reverse-complement sequence per seed slice index (avoids per-candidate
    /// full-seed cloning in Lock 4.4 bridge matching).
    pub(super) seed_rcs: Vec<Vec<u8>>,
    pub(super) filtered_repeat_keys: usize,
}

impl GlobalSeedAnchorIndex {
    pub(super) fn build(seeds: &[SeedSeq]) -> Self {
        let mut postings: FxHashMap<u64, Vec<(u32, u32, bool)>> = FxHashMap::default();
        let mut seed_rcs: Vec<Vec<u8>> = Vec::with_capacity(seeds.len());
        for (seed_idx, seed) in seeds.iter().enumerate() {
            seed_rcs.push(reverse_complement_ascii(&seed.seq));
            if seed.seq.len() < 31 {
                continue;
            }
            let seed_idx = seed_idx as u32;
            if seed.is_circular {
                let len = seed.seq.len();
                let ext_len = len + 30;
                let ext: Vec<u8> = (0..ext_len).map(|i| seed.seq[i % len]).collect();
                scan_canonical_31(&ext, |start, key, is_rc| {
                    if start < len {
                        postings
                            .entry(key)
                            .or_default()
                            .push((seed_idx, start as u32, is_rc));
                    }
                });
            } else {
                scan_canonical_31(&seed.seq, |start, key, is_rc| {
                    postings
                        .entry(key)
                        .or_default()
                        .push((seed_idx, start as u32, is_rc));
                });
            }
        }
        let mut filtered_repeat_keys = 0usize;
        // Prune/sort in place: avoids holding a second duplicate posting map
        // (`retained`) concurrently with the freshly built `postings` map.
        postings.retain(|_, occs| {
            if occs.len() > GLOBAL_SEED_MAX_POSTINGS {
                filtered_repeat_keys += 1;
                false
            } else {
                occs.sort_unstable();
                true
            }
        });
        Self {
            postings,
            seed_rcs,
            filtered_repeat_keys,
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn evaluate_placement_at(
    seq: &[u8],
    len: usize,
    circular: bool,
    oriented: &[u8],
    st: usize,
    orient_rc: bool,
    locus: PlacementLocus,
    max_mismatch_pct: u32,
) -> Option<Placement> {
    let read_len = oriented.len();
    if !circular && st + read_len > len {
        return None;
    }
    let mut subs = 0u32;
    let max_subs = (max_mismatch_pct as u64 * read_len as u64) / 100;
    let mut mismatch_offsets: Vec<usize> = Vec::new();
    for (i, &rb) in oriented.iter().enumerate() {
        let seq_i = if circular { (st + i) % len } else { st + i };
        let sb = seq[seq_i];
        let mismatch = !is_acgt_ascii(rb) || !is_acgt_ascii(sb) || rb != sb;
        if mismatch {
            subs = subs.saturating_add(1);
            if subs as u64 > max_subs {
                return None;
            }
            mismatch_offsets.push(i);
        }
    }
    let mut anchors = 0u32;
    if read_len >= 31 {
        let max_start = read_len - 31;
        let mut mi = 0usize;
        for i in 0..=max_start {
            while mi < mismatch_offsets.len() && mismatch_offsets[mi] < i {
                mi += 1;
            }
            if mi >= mismatch_offsets.len() || mismatch_offsets[mi] > i + 30 {
                anchors = anchors.saturating_add(1);
            }
        }
    }
    if anchors == 0 {
        return None;
    }
    Some(Placement {
        locus,
        start: st,
        is_rc: orient_rc,
        subs,
        anchors,
        verified_len: read_len,
        mismatch_offsets,
    })
}

fn enumerate_placements_on_map_oriented(
    safe: &SeqAnchorMap,
    seq: &[u8],
    oriented: &[u8],
    orient_rc: bool,
    locus: PlacementLocus,
    max_mismatch_pct: u32,
) -> Option<Vec<Placement>> {
    if oriented.len() < 31 || safe.len < 31 {
        return Some(Vec::new());
    }
    let read_len = oriented.len();
    let mut out: Vec<Placement> = Vec::new();
    let mut starts: FxHashSet<usize> = FxHashSet::default();
    let mut overflow = false;
    scan_canonical_31(oriented, |rpos, key, rflag| {
        if overflow {
            return;
        }
        if let Some(occs) = safe.map.get(&key) {
            for &(spos, sflag) in occs {
                if rflag != sflag {
                    continue;
                }
                let start_i = spos as i64 - rpos as i64;
                if safe.circular {
                    let len_i = safe.len as i64;
                    let m = start_i.rem_euclid(len_i) as usize;
                    starts.insert(m);
                } else {
                    if start_i < 0 {
                        continue;
                    }
                    let st = start_i as usize;
                    if st + read_len <= safe.len {
                        starts.insert(st);
                    }
                }
                if starts.len() > MAX_PLACEMENT_STARTS_PER_READ {
                    overflow = true;
                    break;
                }
            }
        }
    });
    if overflow {
        return None;
    }
    let mut starts_sorted: Vec<usize> = starts.into_iter().collect();
    starts_sorted.sort_unstable();
    for st in starts_sorted {
        if let Some(p) = evaluate_placement_at(
            seq,
            safe.len,
            safe.circular,
            oriented,
            st,
            orient_rc,
            locus,
            max_mismatch_pct,
        ) {
            out.push(p);
        }
    }
    Some(out)
}

pub(super) struct PlacementEngine<'a> {
    pub(super) x_seq: &'a [u8],
    x_map: SeqAnchorMap,
    pub(super) seeds: &'a [SeedSeq],
    pub(super) seed_index: &'a GlobalSeedAnchorIndex,
    exclude_seed_a: u32,
    exclude_seed_b: u32,
    max_mismatch_pct: u32,
    preferred_window: Option<(usize, usize)>,
    /// For a self-closing proposal: `(a0, b0, seed_len)` so the two copies of
    /// the same linear seed in the unrolled collapsed sequence represent one
    /// physical base coordinate.
    self_copy: Option<(usize, usize, usize)>,
}

impl<'a> PlacementEngine<'a> {
    pub(super) fn new(
        x_seq: &'a [u8],
        seeds: &'a [SeedSeq],
        seed_index: &'a GlobalSeedAnchorIndex,
        a_id: u32,
        b_id: u32,
    ) -> Self {
        Self {
            x_seq,
            x_map: SeqAnchorMap::build(x_seq, false),
            seeds,
            seed_index,
            exclude_seed_a: a_id,
            exclude_seed_b: b_id,
            max_mismatch_pct: 2,
            preferred_window: None,
            self_copy: None,
        }
    }

    pub(super) fn configure_self_closure(
        &mut self,
        a0: usize,
        b0: usize,
        seed_len: usize,
        win_start: usize,
        win_end: usize,
    ) {
        self.preferred_window = Some((win_start, win_end));
        self.self_copy = Some((a0, b0, seed_len));
    }

    fn placement_intersects_window(&self, p: &Placement) -> bool {
        let Some((ws, we)) = self.preferred_window else {
            return true;
        };
        if p.locus != PlacementLocus::Collapsed {
            return true;
        }
        p.start < we && p.start + p.verified_len > ws
    }

    fn all_placements(&mut self, read: &[u8]) -> Vec<Placement> {
        let mut all: Vec<Placement> = Vec::new();
        if read.len() < 31 {
            return all;
        }
        let read_len = read.len();
        for orient_rc in [false, true] {
            let oriented_owned: Vec<u8>;
            let oriented: &[u8] = if orient_rc {
                oriented_owned = reverse_complement_ascii(read);
                &oriented_owned
            } else {
                read
            };
            let Some(x_placements) = enumerate_placements_on_map_oriented(
                &self.x_map,
                self.x_seq,
                oriented,
                orient_rc,
                PlacementLocus::Collapsed,
                self.max_mismatch_pct,
            ) else {
                continue;
            };
            let before_orientation = all.len();
            all.extend(x_placements);
            // Collect starts only for distinct seeds sharing at least one
            // anchor k-mer with this oriented read.  High-frequency repeat
            // keys and saturated start/seed counts conservatively yield no
            // seed placements for this orientation.
            let mut starts_by_seed: FxHashMap<u32, FxHashSet<usize>> = FxHashMap::default();
            let mut total_starts = 0usize;
            let mut overflow = false;
            scan_canonical_31(oriented, |rpos, key, rflag| {
                if overflow {
                    return;
                }
                if let Some(occs) = self.seed_index.postings.get(&key) {
                    for &(seed_idx, spos, sflag) in occs {
                        if rflag != sflag {
                            continue;
                        }
                        let seed = &self.seeds[seed_idx as usize];
                        if seed.id == self.exclude_seed_a || seed.id == self.exclude_seed_b {
                            continue;
                        }
                        let start_i = spos as i64 - rpos as i64;
                        let inserted = if seed.is_circular {
                            let len_i = seed.seq.len() as i64;
                            if len_i <= 0 {
                                false
                            } else {
                                let m = start_i.rem_euclid(len_i) as usize;
                                starts_by_seed.entry(seed_idx).or_default().insert(m)
                            }
                        } else if start_i < 0 {
                            false
                        } else {
                            let st = start_i as usize;
                            if st + read_len <= seed.seq.len() {
                                starts_by_seed.entry(seed_idx).or_default().insert(st)
                            } else {
                                false
                            }
                        };
                        if inserted {
                            total_starts += 1;
                            if total_starts > MAX_PLACEMENT_STARTS_PER_READ
                                || starts_by_seed.len() > MAX_PLACEMENT_SEEDS_PER_READ
                            {
                                overflow = true;
                                break;
                            }
                        }
                    }
                }
            });
            if overflow {
                // Conservative saturation: a repetitive read that exceeds the
                // seed/start cap yields no placements for this orientation.
                all.truncate(before_orientation);
                continue;
            }
            let mut candidates: Vec<(u32, FxHashSet<usize>)> = starts_by_seed.into_iter().collect();
            candidates.sort_unstable_by_key(|(seed_idx, _)| *seed_idx);
            for (seed_idx, starts) in candidates {
                let seed = &self.seeds[seed_idx as usize];
                let mut starts_sorted: Vec<usize> = starts.into_iter().collect();
                starts_sorted.sort_unstable();
                for st in starts_sorted {
                    if let Some(p) = evaluate_placement_at(
                        &seed.seq,
                        seed.seq.len(),
                        seed.is_circular,
                        oriented,
                        st,
                        orient_rc,
                        PlacementLocus::Seed(seed.id),
                        self.max_mismatch_pct,
                    ) {
                        all.push(p);
                    }
                }
            }
        }
        // Collapse same physical placement.
        all.sort_by(|a, b| {
            (
                a.locus,
                a.start,
                a.is_rc,
                std::cmp::Reverse(a.verified_len),
                a.subs,
                std::cmp::Reverse(a.anchors),
            )
                .cmp(&(
                    b.locus,
                    b.start,
                    b.is_rc,
                    std::cmp::Reverse(b.verified_len),
                    b.subs,
                    std::cmp::Reverse(b.anchors),
                ))
        });
        all.dedup_by(|a, b| a.locus == b.locus && a.start == b.start && a.is_rc == b.is_rc);
        all
    }

    pub(super) fn top_placements(&mut self, read: &[u8]) -> Vec<Placement> {
        let all = self.all_placements(read);
        if all.is_empty() {
            return Vec::new();
        }
        let mut best = all[0].clone();
        for p in all.iter().skip(1) {
            if p.better_than(&best) {
                best = p.clone();
            }
        }
        let top: Vec<Placement> = all.into_iter().filter(|p| p.same_score(&best)).collect();
        let mut collapsed: Vec<Placement> = Vec::new();
        for p in top {
            if !collapsed
                .iter()
                .any(|q| q.locus == p.locus && q.start == p.start && q.is_rc == p.is_rc)
            {
                collapsed.push(p);
            }
        }
        // Collapse same physical seed base when a self-closing unrolled X
        // contains two copies of the same linear seed.
        if let Some((a0, b0, period)) = self.self_copy {
            let physical = |p: &Placement| -> Option<(usize, bool)> {
                if p.locus != PlacementLocus::Collapsed {
                    return None;
                }
                let end = p.start + p.verified_len;
                if end <= a0 {
                    Some((p.start, p.is_rc))
                } else if p.start >= b0 && end <= b0 + period {
                    Some((p.start - b0, p.is_rc))
                } else {
                    None
                }
            };
            let mut deduped: Vec<Placement> = Vec::new();
            let mut seen_keys: Vec<(Option<(usize, bool)>, usize)> = Vec::new();
            for p in collapsed {
                if let Some(pk) = physical(&p) {
                    if let Some(pos) = seen_keys.iter().position(|(k, _)| *k == Some(pk)) {
                        let existing_idx = seen_keys[pos].1;
                        let existing_pref =
                            self.placement_intersects_window(&deduped[existing_idx]);
                        let new_pref = self.placement_intersects_window(&p);
                        if new_pref && !existing_pref {
                            deduped[existing_idx] = p;
                        }
                        continue;
                    }
                    let idx = deduped.len();
                    seen_keys.push((Some(pk), idx));
                    deduped.push(p);
                } else {
                    seen_keys.push((None, deduped.len()));
                    deduped.push(p);
                }
            }
            collapsed = deduped;
        }
        collapsed
    }
}

#[derive(Clone, Debug)]
pub(super) struct PairResolution {
    pub(super) r1_top: Vec<Placement>,
    pub(super) r2_top: Vec<Placement>,
    pub(super) r1_unique: Option<Placement>,
    pub(super) r2_unique: Option<Placement>,
}

fn placement_intervals_compatible_for_pair(
    a: &Placement,
    b: &Placement,
    calib: Option<&InsertCalibration>,
) -> bool {
    if a.locus != b.locus {
        return false;
    }
    if a.is_rc == b.is_rc {
        return false;
    }
    let (fwd, rev) = if !a.is_rc { (a, b) } else { (b, a) };
    if fwd.start > rev.start {
        return false;
    }
    let fwd_len = fwd.verified_len;
    let rev_len = rev.verified_len;
    let outer_start = fwd.start;
    let outer_end = rev.start + rev_len;
    if outer_end <= outer_start {
        return false;
    }
    if let Some(c) = calib {
        let len = (outer_end - outer_start) as f64;
        if len > c.mu + 8.0 * c.sigma.max(1.0) {
            return false;
        }
    }
    let _ = fwd_len;
    true
}

pub(super) fn resolve_pair(
    engine: &mut PlacementEngine<'_>,
    r1: &[u8],
    r2: &[u8],
    calib: Option<&InsertCalibration>,
) -> PairResolution {
    let r1_top = engine.top_placements(r1);
    let r2_top = engine.top_placements(r2);
    let mut r1_unique = if r1_top.len() == 1 {
        Some(r1_top[0].clone())
    } else {
        None
    };
    let mut r2_unique = if r2_top.len() == 1 {
        Some(r2_top[0].clone())
    } else {
        None
    };
    if r1_unique.is_none() || r2_unique.is_none() {
        let mut consistent: Option<(Placement, Placement)> = None;
        let mut count = 0usize;
        for p1 in &r1_top {
            for p2 in &r2_top {
                if placement_intervals_compatible_for_pair(p1, p2, calib) {
                    count += 1;
                    if count == 1 {
                        consistent = Some((p1.clone(), p2.clone()));
                    }
                }
            }
        }
        if count == 1 {
            if let Some((p1, p2)) = consistent {
                r1_unique = Some(p1);
                r2_unique = Some(p2);
            }
        }
    }
    PairResolution {
        r1_top,
        r2_top,
        r1_unique,
        r2_unique,
    }
}

// ---------------------------------------------------------------------------
// Anchor boundary, query-key and depth-profile helpers
// ---------------------------------------------------------------------------

fn unique_anchor_positions_in_x_interval(
    x_seq: &[u8],
    x_start: usize,
    x_end: usize,
    uniq: &SeedUniqIndex,
    seed: &SeedSeq,
    seq_is_rc: bool,
    x_region_offset: usize,
) -> Vec<usize> {
    let x_end = x_end.min(x_seq.len());
    if x_start >= x_end || x_end - x_start < 31 {
        return Vec::new();
    }
    let slice = &x_seq[x_start..x_end];
    let seed_len = seed.seq.len();
    let mut positions: Vec<usize> = Vec::new();
    scan_canonical_31(slice, |local_start, key, raw_is_rc| {
        let p = x_start + local_start;
        if p + 31 > x_end {
            return;
        }
        let Some((uid, upos, urc)) = uniq.unique_kmer(key) else {
            return;
        };
        if uid != seed.id {
            return;
        }
        if p < x_region_offset {
            return;
        }
        let q = p - x_region_offset;
        if q + 31 > seed_len {
            return;
        }
        let expected_pos = if seq_is_rc { seed_len - 31 - q } else { q };
        let expected_rc = if seq_is_rc { !raw_is_rc } else { raw_is_rc };
        if upos == expected_pos && urc == expected_rc {
            positions.push(p);
        }
    });
    positions.sort_unstable();
    positions.dedup();
    positions
}

#[allow(clippy::too_many_arguments)]
pub(super) fn rightmost_anchorable_boundary(
    x_seq: &[u8],
    interval_start: usize,
    interval_end: usize,
    uniq: &SeedUniqIndex,
    seed: &SeedSeq,
    seq_is_rc: bool,
    x_region_offset: usize,
    max_read_span: usize,
) -> Option<usize> {
    if max_read_span < LOCK2_MIN_ANCHOR_DEPTH {
        return None;
    }
    let positions = unique_anchor_positions_in_x_interval(
        x_seq,
        interval_start,
        interval_end,
        uniq,
        seed,
        seq_is_rc,
        x_region_offset,
    );
    if positions.len() < 2 {
        return None;
    }
    // O(N) two-pointer scan: positions[i] < positions[j] are non-overlapping
    // unique 31-mers that fit inside one read iff
    // `positions[j] >= positions[i] + 31`
    // and `positions[j] + 31 - positions[i] <= max_read_span`.
    let mut best: Option<usize> = None;
    let mut i = 0usize;
    for j in 1..positions.len() {
        while i + 1 < j && positions[i + 1] + 31 <= positions[j] {
            i += 1;
        }
        if positions[i] + 31 <= positions[j] && positions[j] + 31 - positions[i] <= max_read_span {
            best = Some(positions[j] + 31);
        }
    }
    best
}

#[allow(clippy::too_many_arguments)]
pub(super) fn leftmost_anchorable_boundary(
    x_seq: &[u8],
    interval_start: usize,
    interval_end: usize,
    uniq: &SeedUniqIndex,
    seed: &SeedSeq,
    seq_is_rc: bool,
    x_region_offset: usize,
    max_read_span: usize,
) -> Option<usize> {
    if max_read_span < LOCK2_MIN_ANCHOR_DEPTH {
        return None;
    }
    let positions = unique_anchor_positions_in_x_interval(
        x_seq,
        interval_start,
        interval_end,
        uniq,
        seed,
        seq_is_rc,
        x_region_offset,
    );
    if positions.len() < 2 {
        return None;
    }
    // O(N) two-pointer scan for the first i with a non-overlapping
    // j > i that fits inside one read of `max_read_span`.
    let mut j = 1usize;
    for i in 0..positions.len() - 1 {
        if j <= i {
            j = i + 1;
        }
        while j < positions.len() && positions[j] < positions[i] + 31 {
            j += 1;
        }
        if j >= positions.len() {
            break;
        }
        if positions[j] + 31 - positions[i] <= max_read_span {
            return Some(positions[i]);
        }
    }
    None
}

pub(super) fn collect_31_keys_interval(seq: &[u8], start: usize, end: usize, out: &mut Vec<u64>) {
    let end = end.min(seq.len());
    if start >= end || end - start < 31 {
        return;
    }
    scan_canonical_31(&seq[start..end], |_local, key, _| out.push(key));
}

pub(super) fn collect_31_keys_around_x(x_seq: &[u8], start: usize, end: usize, out: &mut Vec<u64>) {
    let end = end.min(x_seq.len());
    if start >= end || end - start < 31 {
        return;
    }
    scan_canonical_31(&x_seq[start..end], |local, key, _| {
        if start + local + 31 <= end {
            out.push(key);
        }
    });
}

pub(super) fn collect_seed_flank_keys(seed: &SeedSeq, out: &mut Vec<u64>) {
    let len = seed.seq.len();
    if len < 31 {
        return;
    }
    let flank = len.min(100);
    if seed.is_circular {
        // Mirror `DepthProfile::seed_flank_baseline` exactly, including the
        // 30 wraparound starts `[len - 30, len)`.
        let max_off = flank.saturating_sub(31);
        for p in 0..=max_off {
            if let Some(key) = canonical_31_key_at(&seed.seq, p, true) {
                out.push(key);
            }
        }
        for p in (len - flank)..len {
            if let Some(key) = canonical_31_key_at(&seed.seq, p, true) {
                out.push(key);
            }
        }
    } else {
        collect_31_keys_interval(&seed.seq, 0, flank, out);
        collect_31_keys_interval(&seed.seq, len - flank, len, out);
    }
}

// ---------------------------------------------------------------------------
