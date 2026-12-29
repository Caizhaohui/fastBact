use super::*;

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

pub(super) fn record_len(rec: RecordKey, pe: &PackedPePool, sr: &PackedSuperReadPool) -> usize {
    match rec {
        RecordKey::Pe(ord) => pe.mate_len(ord),
        RecordKey::Sr(ord) => sr.sr_len(ord),
    }
}

pub(super) fn decode_record(
    rec: RecordKey,
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
) -> Vec<u8> {
    let mut out = Vec::new();
    decode_record_into(rec, pe, sr, &mut out);
    out
}

pub(super) fn decode_record_into(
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

pub(super) fn posting_to_record(posting: u32) -> RecordKey {
    if (posting & SR_TAG) != 0 {
        RecordKey::Sr(posting & (SR_TAG - 1))
    } else {
        RecordKey::Pe(posting)
    }
}

pub(super) fn find_seed(seeds: &[SeedSeq], id: u32) -> Option<&SeedSeq> {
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
        Some((mu, sigma)) => crate::engine_v2::local_index::terminal_window_w(seed_len, mu, sigma),
        None => seed_len.min(crate::engine_v2::local_index::PRE_CALIBRATION_TERMINAL_WINDOW_BASES),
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
pub(super) struct QueryAdmissibilityIndex {
    min_overlap: usize,
    exact_short: Option<FxHashSet<u128>>,
    exact_long: Option<FxHashSet<Kmer9>>,
    min_fwd: FxHashMap<u64, OccList>,
    min_rc: FxHashMap<u64, OccList>,
}

impl QueryAdmissibilityIndex {
    pub(super) fn build(query_seqs: &[Vec<u8>], min_overlap: usize) -> Self {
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

    pub(super) fn admits(&self, candidate: &[u8]) -> bool {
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
pub(super) fn candidate_admissible(
    query_seqs: &[Vec<u8>],
    candidate_seq: &[u8],
    min_overlap: usize,
) -> bool {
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
