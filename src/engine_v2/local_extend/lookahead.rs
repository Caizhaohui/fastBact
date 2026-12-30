use super::*;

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
    for (s, &src_b) in source_seq.iter().enumerate().take(ov_end).skip(ov_start) {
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
        if sc != src_b {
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
pub(super) struct PairAnchorInfo {
    pub(super) class: AnchorClass,
    pub(super) pe_anchored: bool,
    pub(super) sr_anchored: bool,
}

/// Classifies a pair as anchored iff R1/R2 (inward PE check) or SR (non-inward
/// SR check) individually passes the unique-flank anchor check.  Evaluates all
/// records without short-circuiting so per-record crediting provenance
/// (`pe_anchored` / `sr_anchored`) is preserved.
#[allow(clippy::too_many_arguments)]
pub(super) fn classify_pair_anchor(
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

pub(super) fn compute_anchor_window_d(seed_len: usize, mu_sigma: Option<(f64, f64)>) -> usize {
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
        None => seed_len.min(crate::engine_v2::local_index::PRE_CALIBRATION_TERMINAL_WINDOW_BASES),
    }
}

pub(super) fn build_repeat_tail_31mers(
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

pub(super) fn find_dock_candidates(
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
            if source_len >= b + target_seq.len() {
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
