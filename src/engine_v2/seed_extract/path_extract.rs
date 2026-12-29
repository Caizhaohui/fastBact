use super::*;

// Public configuration / outcome types
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct SeedExtractConfig {
    pub bloom_bytes: usize,
    pub min_calib_vertices: usize,
    pub max_exact_slots_per_kind: usize,
    /// Test-only schedule override. `None` uses the frozen production schedule
    /// `[51, 81, 127]` (capped at k=127).
    pub k_schedule_override: Option<Vec<usize>>,
}

impl Default for SeedExtractConfig {
    fn default() -> Self {
        Self {
            bloom_bytes: DEFAULT_BLOOM_BYTES,
            min_calib_vertices: DEFAULT_MIN_CALIB_VERTICES,
            max_exact_slots_per_kind: DEFAULT_MAX_EXACT_SLOTS_PER_KIND,
            k_schedule_override: None,
        }
    }
}

impl SeedExtractConfig {
    pub fn for_tests() -> Self {
        Self {
            bloom_bytes: 4 * 1024 * 1024,
            min_calib_vertices: 50,
            max_exact_slots_per_kind: 1usize << 20,
            k_schedule_override: None,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SeedRecord {
    pub seq: Vec<u8>,
    pub is_circular: bool,
    pub source_k: usize,
    pub closure_support: u32,
}

#[derive(Clone, Debug, Default)]
pub struct SeedKTelemetry {
    pub k: usize,
    pub bloom_occ: f64,
    pub bloom_nonzero: usize,
    pub candidates: usize,
    pub exact_singletons_removed: usize,
    pub retained_v: usize,
    pub retained_e: usize,
    pub c_mode: u32,
    pub valley: u32,
    pub min_edge_sup: u32,
    pub noise_fallback: Option<&'static str>,
    pub removed_abs: usize,
    pub removed_sub: usize,
    pub removed_strand_bias: usize,
    pub removed_tips: usize,
    pub c1: Option<u32>,
    pub calib_vertices: usize,
    pub calib_ok: bool,
    pub seeds_ge1k: usize,
    pub circles: usize,
    pub islands_500_999: usize,
    pub collapsed_bubbles: usize,
    pub bubbles_rej_depth: usize,
    pub bubbles_rej_ratio: usize,
    pub bubbles_rej_edit: usize,
    /// Final merged transition-table capacity (`P0_HIGHK_FIX_SPEC` §1
    /// telemetry; after canonical `merged_cap` doubling).
    pub table_cap_final: usize,
    /// Total bounded `grow_double()` rehashes across all vertex + transition
    /// Pass 2 shards.
    pub rehash_count: u64,
}

#[derive(Clone, Debug)]
pub struct SeedExtractOutcome {
    pub schedule: Vec<usize>,
    pub median_mate_len: usize,
    pub seeds: Vec<SeedRecord>,
    pub isolated_islands: Vec<SeedRecord>,
    pub per_k: Vec<SeedKTelemetry>,
}

// ---------------------------------------------------------------------------
// Internal candidate representation and admission / extraction helpers
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub(super) struct Candidate {
    k: usize,
    seq: Vec<u8>,
    depth: Vec<u32>,
    c1: u32,
    is_circle: bool,
    closure_support: u32,
    start_branch: Option<PackedKey>,
    end_branch: Option<PackedKey>,
    source_path_id: u64,
    source_start: usize,
    source_end: usize,
}

#[derive(Clone, Debug)]
struct RawPath {
    seq: Vec<u8>,
    start_branch: Option<PackedKey>,
    end_branch: Option<PackedKey>,
    source_path_id: u64,
}

fn lower_median_copy(values: &[u32]) -> u32 {
    if values.is_empty() {
        return 0;
    }
    let mut tmp = values.to_vec();
    let idx = (tmp.len() - 1) / 2;
    let (_, med, _) = tmp.select_nth_unstable(idx);
    *med
}

fn linear_admission(seq_len: usize, depth: &[u32], k: usize, c1: u32, min_len: usize) -> bool {
    if seq_len < min_len || c1 == 0 || depth.len() != seq_len + 1 - k {
        return false;
    }
    if depth.is_empty() || depth.contains(&0) {
        return false;
    }
    let c1_128 = c1 as u128;

    let n = depth.len();
    let med = lower_median_copy(depth) as u128;
    // Overall median in [med_lo_100/100, 1.85] * C1. The lower bound keeps the
    // classic 0.45 * C1 floor but relaxes it to at most the larger of 15x and
    // 0.25 * C1, so low-GC contigs with globally depressed coverage still pass
    // while 2x collapsed repeats remain strictly rejected.
    let med_lo_100 = (45 * c1_128).min(1500u128.max(25 * c1_128));
    if med * 100 < med_lo_100 || med * 100 > 185 * c1_128 {
        return false;
    }

    // 100-vertex chunk lower bound: classic 0.35 * C1 relaxed to at most the
    // larger of 12x and 0.20 * C1 for low-GC depth skew.
    let blk_lo_100 = (35 * c1_128).min(1200u128.max(20 * c1_128));
    // Require >= 85% of nonoverlapping 100-vertex interior blocks to have
    // lower-median in [blk_lo_100/100, 1.95] * C1, so localized end-taper or short GC
    // dips never discard an entire branch-free chromosome seed.
    let margin = (k / 2).min(n / 4);
    let inner = if n > 2 * margin + 100 {
        &depth[margin..n - margin]
    } else {
        depth
    };
    if inner.len() >= 100 {
        let mut total_blocks = 0usize;
        let mut ok_blocks = 0usize;
        for chunk in inner.chunks(100) {
            if chunk.len() < 50 {
                continue;
            }
            total_blocks += 1;
            let bm = lower_median_copy(chunk) as u128;
            if bm * 100 >= blk_lo_100 && bm * 100 <= 195 * c1_128 {
                ok_blocks += 1;
            }
        }
        if total_blocks > 0 && (ok_blocks as u128) * 100 < 85u128 * (total_blocks as u128) {
            return false;
        }
    }

    // >= 80% of vertices in [vtx_lo_100/100, 2.25] * C1. The vertex lower bound
    // never exceeds the chunk bound, so low-GC 600x contigs sitting at
    // 0.22-0.24 * C1 do not fail the 80% vertex gate while the upper bound
    // stays strictly frozen.
    let vtx_lo_100 = blk_lo_100.min(25 * c1_128);
    let mut within = 0usize;
    for &d in depth {
        let d = d as u128;
        if d * 100 >= vtx_lo_100 && d * 100 <= 225 * c1_128 {
            within += 1;
        }
    }
    if (within as u128) * 100 < 80u128 * (n as u128) {
        return false;
    }
    true
}

// ---------------------------------------------------------------------------
// Minimal rotation (Booth) for circular sequences
// ---------------------------------------------------------------------------

pub fn minimal_rotation(s: &[u8]) -> Vec<u8> {
    let n = s.len();
    if n == 0 {
        return Vec::new();
    }
    let mut i = 0usize;
    let mut j = 1usize;
    let mut k = 0usize;
    while i < n && j < n && k < n {
        let a = s[(i + k) % n];
        let b = s[(j + k) % n];
        if a == b {
            k += 1;
            continue;
        }
        if a > b {
            i = i + k + 1;
            if i <= j {
                i = j + 1;
            }
        } else {
            j = j + k + 1;
            if j <= i {
                j = i + 1;
            }
        }
        k = 0;
    }
    let start = i.min(j) % n;
    (0..n).map(|x| s[(start + x) % n]).collect()
}

fn circle_blocks_ok(depths: &[u32], component_median: u32) -> bool {
    let n = depths.len();
    if n < 100 {
        return false;
    }
    let mut sorted: Vec<u32> = depths[..100].to_vec();
    sorted.sort_unstable();
    let check = |m: u32| -> bool {
        let m = m as u64;
        let cm = component_median as u64;
        m * 2 >= cm && m * 2 <= 3 * cm
    };
    if !check(sorted[49]) {
        return false;
    }
    for start in 1..n {
        let old = depths[start - 1];
        let Ok(pos) = sorted.binary_search(&old) else {
            return false;
        };
        sorted.remove(pos);
        let newv = depths[(start + 99) % n];
        let ins = sorted.binary_search(&newv).unwrap_or_else(|e| e);
        sorted.insert(ins, newv);
        if !check(sorted[49]) {
            return false;
        }
    }
    true
}

// Graph bit helpers
#[inline]
fn bit_get(words: &[u64], idx: usize) -> bool {
    (words[idx >> 6] >> (idx & 63)) & 1 != 0
}

#[inline]
fn bit_set(words: &mut [u64], idx: usize) {
    words[idx >> 6] |= 1u64 << (idx & 63);
}

#[inline]
fn flip_state(state: u32) -> u32 {
    state ^ 1
}

pub(super) struct TransitionPorts {
    state_p: u32,
    state_s: u32,
    palindromic: bool,
}

/// Typed classification of transition-port decode failures.
///
/// `MissingVertex` marks a port key absent from the exact vertex table
/// (skippable in the `min_bloom_count > 2` noise-filter passes); `Invariant`
/// marks a graph invariant breach (slot out of range / vertex depth < 2) and
/// must always propagate as a hard error.
#[derive(Debug, PartialEq, Eq)]
pub(super) enum TransitionPortError {
    MissingVertex(&'static str),
    Invariant(&'static str),
}

impl TransitionPortError {
    /// Exact legacy error string, preserved verbatim for the `anyhow`
    /// delegation path in [`decode_transition_ports`].
    pub(super) fn message(&self) -> &'static str {
        match self {
            TransitionPortError::MissingVertex(msg) => msg,
            TransitionPortError::Invariant(msg) => msg,
        }
    }
}

/// Typed variant of [`decode_transition_ports`]: distinguishes a missing
/// endpoint vertex (skippable noise) from an invariant breach (hard error).
pub(super) fn decode_transition_ports_typed(
    tkey: &PackedKey,
    k: usize,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
) -> std::result::Result<TransitionPorts, TransitionPortError> {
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
    let (canon_p, orient_p) = if rc_p < prefix {
        (rc_p, 1u32)
    } else {
        (prefix, 0u32)
    };
    let (canon_s, orient_s) = if rc_s < suffix {
        (rc_s, 1u32)
    } else {
        (suffix, 0u32)
    };
    let slot_p = vtable
        .find(&canon_p)
        .ok_or(TransitionPortError::MissingVertex(
            "internal graph inconsistency: missing prefix vertex",
        ))?;
    let vid_p = *slot_to_vid
        .get(slot_p)
        .ok_or(TransitionPortError::Invariant(
            "internal graph inconsistency: prefix slot out of range",
        ))?;
    if vid_p == u32::MAX {
        return Err(TransitionPortError::Invariant(
            "internal graph inconsistency: prefix vertex has depth < 2",
        ));
    }
    let slot_s = vtable
        .find(&canon_s)
        .ok_or(TransitionPortError::MissingVertex(
            "internal graph inconsistency: missing suffix vertex",
        ))?;
    let vid_s = *slot_to_vid
        .get(slot_s)
        .ok_or(TransitionPortError::Invariant(
            "internal graph inconsistency: suffix slot out of range",
        ))?;
    if vid_s == u32::MAX {
        return Err(TransitionPortError::Invariant(
            "internal graph inconsistency: suffix vertex has depth < 2",
        ));
    }
    let mut rc_t = rc_p;
    rc_t.set_base_at_bitpos(2 * k, comp_b);
    rc_t.mask_to_bits(k + 1);
    let palindromic = *tkey == rc_t;
    Ok(TransitionPorts {
        state_p: vid_p * 2 + orient_p,
        state_s: vid_s * 2 + orient_s,
        palindromic,
    })
}

fn decode_transition_ports(
    tkey: &PackedKey,
    k: usize,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
) -> Result<TransitionPorts> {
    decode_transition_ports_typed(tkey, k, vtable, slot_to_vid)
        .map_err(|e| anyhow::anyhow!("{}", e.message()))
}

struct OrientedEdge {
    slot: usize,
    next_state: u32,
    next_kmer: PackedKey,
    next_rc: PackedKey,
    /// True when the raw (k+1)-mer equals its own reverse complement
    /// (`t == rc_t`); palindromic transitions are their own twin port and are
    /// never eligible for strand-biased branch pruning.
    palindromic: bool,
}

#[allow(clippy::too_many_arguments)]
fn oriented_out_edge(
    current_kmer: &PackedKey,
    current_rc: &PackedKey,
    k: usize,
    base: u8,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    removed: &[u64],
) -> Result<Option<OrientedEdge>> {
    let mut t = *current_kmer;
    t.shift_left2_or(base);
    t.mask_to_bits(k + 1);
    let comp_b = 3 - base;
    let mut rc_t = *current_rc;
    rc_t.set_base_at_bitpos(2 * k, comp_b);
    rc_t.mask_to_bits(k + 1);
    let canon_t = if rc_t < t { rc_t } else { t };
    let palindromic = t == rc_t;
    let Some(slot) = ttable.find(&canon_t) else {
        return Ok(None);
    };
    if ttable.count_at(slot) < 2 || bit_get(removed, slot) {
        return Ok(None);
    }
    // Next suffix k-mer is the low k bases of t; its RC is derivable from rcK.
    let next_kmer = t.masked_copy(k);
    let mut next_rc = current_rc.shift_right2_copy();
    next_rc.set_base_at_bitpos(2 * (k - 1), comp_b);
    next_rc.mask_to_bits(k);
    let (canon_s, orient_s) = if next_rc < next_kmer {
        (next_rc, 1u32)
    } else {
        (next_kmer, 0u32)
    };
    let Some(vslot) = vtable.find(&canon_s) else {
        bail!("internal graph inconsistency: transition suffix vertex missing");
    };
    let vid = *slot_to_vid
        .get(vslot)
        .ok_or_else(|| anyhow::anyhow!("internal graph inconsistency: suffix slot out of range"))?;
    ensure!(
        vid != u32::MAX,
        "internal graph inconsistency: suffix vertex depth < 2"
    );
    Ok(Some(OrientedEdge {
        slot,
        next_state: vid * 2 + orient_s,
        next_kmer,
        next_rc,
        palindromic,
    }))
}

fn canonicalize_seq(
    seq: Vec<u8>,
    start_branch: Option<PackedKey>,
    end_branch: Option<PackedKey>,
) -> (Vec<u8>, Option<PackedKey>, Option<PackedKey>) {
    let rc = reverse_complement_ascii(&seq);
    if rc < seq {
        (rc, end_branch, start_branch)
    } else {
        (seq, start_branch, end_branch)
    }
}

fn for_each_canonical_kmer<F: FnMut(PackedKey)>(seq: &[u8], k: usize, mut f: F) {
    let mut roller = WindowRoller::new(k);
    for &b in seq.iter() {
        if !is_acgt_ascii(b) {
            roller.reset();
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        if let Some((key, _)) = roller.push(code) {
            f(key);
        }
    }
}

fn canonical_kmers_unique(seq: &[u8], k: usize) -> bool {
    let mut seen: FxHashSet<PackedKey> = FxHashSet::default();
    let mut roller = WindowRoller::new(k);
    let mut windows = 0usize;
    for &b in seq.iter() {
        if !is_acgt_ascii(b) {
            roller.reset();
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        if let Some((key, _)) = roller.push(code) {
            windows += 1;
            if !seen.insert(key) {
                return false;
            }
        }
    }
    seq.len() >= k && windows == seq.len() + 1 - k
}

/// Builds the ordered vertex-depth array for `seq` from `vtable` while
/// simultaneously rejecting any repeated canonical k-mer via dense stamps.
fn depth_and_unique_for_seq(
    seq: &[u8],
    k: usize,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    visit_marks: &mut [u32],
    visit_gen: &mut u32,
) -> Result<Option<Vec<u32>>> {
    if seq.len() < k {
        return Ok(None);
    }
    *visit_gen = visit_gen.wrapping_add(1);
    if *visit_gen == 0 {
        visit_marks.fill(0);
        *visit_gen = 1;
    }
    let gen = *visit_gen;
    let mut depth = Vec::with_capacity(seq.len() + 1 - k);
    let mut roller = WindowRoller::new(k);
    let mut failed = false;
    for &b in seq.iter() {
        if !is_acgt_ascii(b) {
            roller.reset();
            failed = true;
            continue;
        }
        let code = ASCII_TO_2BIT[b as usize];
        if let Some((key, _)) = roller.push(code) {
            if failed {
                return Ok(None);
            }
            let Some(slot) = vtable.find(&key) else {
                return Ok(None);
            };
            let vid = slot_to_vid[slot];
            if vid == u32::MAX {
                return Ok(None);
            }
            let idx = vid as usize;
            if idx >= visit_marks.len() || visit_marks[idx] == gen {
                return Ok(None);
            }
            visit_marks[idx] = gen;
            depth.push(vtable.count_at(slot));
        }
    }
    if failed || depth.len() != seq.len() + 1 - k {
        return Ok(None);
    }
    Ok(Some(depth))
}

// ---------------------------------------------------------------------------
// Per-k extraction
// ---------------------------------------------------------------------------

pub(super) struct PerKProcessed {
    pub(super) telemetry: SeedKTelemetry,
    pub(super) candidates: Vec<Candidate>,
    pub(super) islands: Vec<SeedRecord>,
}

#[allow(clippy::too_many_arguments)]
fn walk_linear_path(
    k: usize,
    start_vid: u32,
    initial_base: u8,
    kmer0: PackedKey,
    rc0: PackedKey,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    vid_slot: &[u32],
    removed: &[u64],
    consumed: &mut [u64],
    outdeg: &[u8],
    indeg: &[u8],
    visit_marks: &mut [u32],
    visit_generation: &mut u32,
) -> Result<RawPath> {
    *visit_generation = visit_generation.wrapping_add(1);
    if *visit_generation == 0 {
        visit_marks.fill(0);
        *visit_generation = 1;
    }
    let stamp = *visit_generation;
    let start_key = vtable.key_at(vid_slot[start_vid as usize] as usize);
    let mut seq = packed_to_ascii(&kmer0, k);
    visit_marks[start_vid as usize] = stamp;

    let mut state: u32;
    let mut cur_kmer = kmer0;
    let mut cur_rc = rc0;
    let mut next_base = Some(initial_base);
    let mut end_nonunit = false;
    let mut end_vid = start_vid;

    loop {
        let (base, edge) = if let Some(b) = next_base.take() {
            match oriented_out_edge(
                &cur_kmer,
                &cur_rc,
                k,
                b,
                ttable,
                vtable,
                slot_to_vid,
                removed,
            )? {
                Some(e) => (b, e),
                None => break,
            }
        } else {
            let mut found: Option<(u8, OrientedEdge)> = None;
            for b in 0..4u8 {
                if let Some(e) = oriented_out_edge(
                    &cur_kmer,
                    &cur_rc,
                    k,
                    b,
                    ttable,
                    vtable,
                    slot_to_vid,
                    removed,
                )? {
                    if found.is_some() {
                        bail!("internal graph inconsistency: unit-degree vertex has >1 surviving outgoing transition");
                    }
                    found = Some((b, e));
                }
            }
            match found {
                Some(x) => x,
                None => break,
            }
        };

        if bit_get(consumed, edge.slot) {
            break;
        }
        let next_vid = edge.next_state / 2;
        if visit_marks[next_vid as usize] == stamp {
            // Forbidden repeated internal vertex: stop without traversing.
            break;
        }
        bit_set(consumed, edge.slot);
        seq.push(TWO_BIT_TO_ASCII[base as usize]);
        visit_marks[next_vid as usize] = stamp;
        state = edge.next_state;
        end_vid = next_vid;
        cur_kmer = edge.next_kmer;
        cur_rc = edge.next_rc;
        if indeg[state as usize] != 1 || outdeg[state as usize] != 1 {
            end_nonunit = true;
            break;
        }
    }

    let end_branch = if end_nonunit {
        Some(vtable.key_at(vid_slot[end_vid as usize] as usize))
    } else {
        None
    };
    let _ = vid_slot;
    Ok(RawPath {
        seq,
        start_branch: Some(start_key),
        end_branch,
        source_path_id: 0,
    })
}

/// Strand-biased branch pruning (DUALSIGNAL_STRAND_SPEC §2 / GPT-6.3
/// REDTEAM_PRE amendments): at every canonically-ordered branch port with two
/// or more surviving outgoing transitions, a non-palindromic strongest branch
/// whose weaker strand still carries `min_m >= 3` and `min_m * 4 >= tot_m`
/// may excise strictly dominated, extremely single-strand-biased minority
/// branches. All decisions read the immutable current `removed` mask; accepted
/// slots are collected in `sb_removed` and applied atomically with canonical
/// dedup, so 4t == 8t bit-determinism is preserved.
///
/// GPT-6.3 RC-symmetry closure: a port whose strongest branch, or whose
/// candidate minority branch, carries a strand-ambiguous tag (same-priority
/// forward/RC mix, tracked in `ambig_slots`) is skipped entirely, so a
/// mixed-signal transition can neither anchor nor be excised by a strand
/// dominance decision under either input orientation.
#[allow(clippy::too_many_arguments)]
fn prune_strand_biased_branches(
    k: usize,
    noise: &NoiseCalibration,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    vid_slot: &[u32],
    ambig_slots: &FxHashSet<usize>,
    removed: &mut [u64],
    outdeg: &mut [u8],
    indeg: &mut [u8],
    used_vertex: &mut [bool],
    retained_e: &mut usize,
    retained_v: &mut usize,
) -> Result<usize> {
    let num_vertices = used_vertex.len();
    let bit_words = removed.len();
    let mut vid_order: Vec<u32> = (0..num_vertices as u32).collect();
    vid_order.sort_by_key(|&v| vtable.key_at(vid_slot[v as usize] as usize));
    let mut sb_removed: Vec<u64> = vec![0u64; bit_words];
    let mut removed_strand_bias = 0usize;

    // GPT-6.3 repeat-depth safeguard: only trust the C1/C_mode calibration
    // (and its 1.55x repeat ceiling) when the histogram calibration itself is
    // reliable; otherwise pure strand-bias geometry decides.
    let calib_reliable = noise.c_mode >= 10
        && !matches!(
            noise.fallback_reason,
            Some("EMPTY" | "OVERFLOW_DOMINATED" | "FLAT" | "INSUFFICIENT")
        );
    let c_cap: u64 = (noise.c_mode as u64 * 155) / 100;

    for vid in vid_order {
        for orient in 0..2u32 {
            let si = (vid * 2 + orient) as usize;
            if outdeg[si] < 2 {
                continue;
            }
            let canon_key = vtable.key_at(vid_slot[vid as usize] as usize);
            let rc_key = revcomp_key(&canon_key, k);
            let (kmer0, rc0) = if orient == 0 {
                (canon_key, rc_key)
            } else {
                (rc_key, canon_key)
            };
            // Surviving outgoing edges in base order (ties keep lowest base).
            let mut edges: Vec<OrientedEdge> = Vec::new();
            for b in 0..4u8 {
                if let Some(edge) =
                    oriented_out_edge(&kmer0, &rc0, k, b, ttable, vtable, slot_to_vid, removed)?
                {
                    edges.push(edge);
                }
            }
            if edges.len() < 2 {
                continue;
            }
            let mut main_idx = 0usize;
            for (i, edge) in edges.iter().enumerate() {
                if ttable.count_at(edge.slot) > ttable.count_at(edges[main_idx].slot) {
                    main_idx = i;
                }
            }
            if edges[main_idx].palindromic {
                continue;
            }
            if ambig_slots.contains(&edges[main_idx].slot) {
                continue;
            }
            let (f_m, r_m) = ttable.strand_counts_at(edges[main_idx].slot);
            let tot_m = f_m as u64 + r_m as u64;
            let min_m = f_m.min(r_m) as u64;
            if !(min_m >= 3 && min_m * 4 >= tot_m) {
                continue;
            }
            let d_u = vtable.count_at(vid_slot[vid as usize] as usize) as u64;
            if calib_reliable && d_u > c_cap {
                continue;
            }
            for (oi, e_other) in edges.iter().enumerate() {
                if oi == main_idx || e_other.slot == edges[main_idx].slot {
                    continue;
                }
                if e_other.palindromic {
                    continue;
                }
                if ambig_slots.contains(&e_other.slot) {
                    continue;
                }
                let (f_o, r_o) = ttable.strand_counts_at(e_other.slot);
                let tot_o = f_o as u64 + r_o as u64;
                let min_o = f_o.min(r_o) as u64;
                // GPT-6.3 strict dominance: a strict (not exact) 2:1 minority
                // is required, so exact 2:1 collapsed repeats survive.
                if tot_o * 2 >= tot_m {
                    continue;
                }
                if calib_reliable && tot_m + tot_o > c_cap {
                    continue;
                }
                let biased = (min_o == 0 && tot_o >= 6)
                    || (min_o == 0 && tot_o == 5 && tot_o * 4 <= tot_m)
                    || (min_o <= 1 && tot_o >= 12 && min_o * 20 < tot_o);
                if biased {
                    bit_set(&mut sb_removed, e_other.slot);
                }
            }
        }
    }

    // Atomic apply with canonical dedup: each newly removed transition slot
    // decrements `retained_e` exactly once (`recompute_degrees_and_vertices`
    // only refreshes `retained_v`).
    for slot in 0..ttable.capacity() {
        if bit_get(&sb_removed, slot) && !bit_get(removed, slot) {
            bit_set(removed, slot);
            *retained_e = (*retained_e).saturating_sub(1);
            removed_strand_bias += 1;
        }
    }
    if removed_strand_bias > 0 {
        recompute_degrees_and_vertices(
            k,
            ttable,
            vtable,
            slot_to_vid,
            removed,
            outdeg,
            indeg,
            used_vertex,
            retained_v,
        )?;
    }
    Ok(removed_strand_bias)
}

/// Four-lock dead-end short tip cleanup (§1.1 of BREAKTHROUGH_R1_SPEC):
/// Canonically ordered vertex scan with simultaneous immutable marking, dual
/// orientations, strict dominance (`5 * sup < s_main`), strict dead-end walk
/// bounded by `k - 1` steps without crossing merges/cycles/forks, and atomic
/// removal into `removed` followed by degree/vertex recomputation.
#[allow(clippy::too_many_arguments)]
fn prune_dead_end_short_tips(
    k: usize,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    vid_slot: &[u32],
    removed: &mut [u64],
    outdeg: &mut [u8],
    indeg: &mut [u8],
    used_vertex: &mut [bool],
    retained_e: &mut usize,
    retained_v: &mut usize,
) -> Result<usize> {
    let num_vertices = used_vertex.len();
    let bit_words = removed.len();
    let mut vid_order: Vec<u32> = (0..num_vertices as u32).collect();
    vid_order.sort_by_key(|&v| vtable.key_at(vid_slot[v as usize] as usize));
    let mut tip_removed: Vec<u64> = vec![0u64; bit_words];
    let mut removed_tips = 0usize;

    for vid in vid_order {
        for orient in 0..2u32 {
            let si = (vid * 2 + orient) as usize;
            if outdeg[si] < 2 {
                continue;
            }
            let canon_key = vtable.key_at(vid_slot[vid as usize] as usize);
            let rc_key = revcomp_key(&canon_key, k);
            let (kmer0, rc0) = if orient == 0 {
                (canon_key, rc_key)
            } else {
                (rc_key, canon_key)
            };
            let mut branches: Vec<OrientedEdge> = Vec::new();
            let mut s_main = 0u32;
            for b in 0..4u8 {
                if let Some(edge) =
                    oriented_out_edge(&kmer0, &rc0, k, b, ttable, vtable, slot_to_vid, removed)?
                {
                    let sup = ttable.count_at(edge.slot);
                    if sup > s_main {
                        s_main = sup;
                    }
                    branches.push(edge);
                }
            }
            for e0 in branches {
                let sup = ttable.count_at(e0.slot);
                // Lock 1: strict dominance in exact integer form
                // (`sup < 0.20 * s_main && s_main >= 5 * sup`).
                if 5u64 * (sup as u64) >= (s_main as u64) {
                    continue;
                }
                let mut branch_slots: Vec<usize> = vec![e0.slot];
                let mut cur_state = e0.next_state;
                let mut cur_kmer = e0.next_kmer;
                let mut cur_rc = e0.next_rc;
                let mut steps = 1usize;
                let mut seen_vids: FxHashSet<u32> = FxHashSet::default();
                seen_vids.insert(vid);
                // Lock 2 & 3: strict dead-end path within <= k - 1 steps,
                // never crossing a merge, cycle, fork, or >= k path.
                let accepted = loop {
                    let cs = cur_state as usize;
                    if indeg[cs] != 1 {
                        break false;
                    }
                    if !seen_vids.insert(cur_state / 2) {
                        break false;
                    }
                    let od = outdeg[cs];
                    if od == 0 {
                        break true;
                    }
                    if od >= 2 || steps == k - 1 {
                        break false;
                    }
                    let mut next_edge: Option<OrientedEdge> = None;
                    for b in 0..4u8 {
                        if let Some(edge) = oriented_out_edge(
                            &cur_kmer,
                            &cur_rc,
                            k,
                            b,
                            ttable,
                            vtable,
                            slot_to_vid,
                            removed,
                        )? {
                            if next_edge.is_some() {
                                next_edge = None;
                                break;
                            }
                            next_edge = Some(edge);
                        }
                    }
                    let Some(edge) = next_edge else {
                        break false;
                    };
                    branch_slots.push(edge.slot);
                    cur_state = edge.next_state;
                    cur_kmer = edge.next_kmer;
                    cur_rc = edge.next_rc;
                    steps += 1;
                };
                if accepted {
                    // Lock 4: atomic removal of the complete dead-end path.
                    for slot in branch_slots.into_iter() {
                        bit_set(&mut tip_removed, slot);
                    }
                    removed_tips += 1;
                }
            }
        }
    }

    // Atomically OR accepted tips into the global removal mask.
    for slot in 0..ttable.capacity() {
        if bit_get(&tip_removed, slot) && !bit_get(removed, slot) {
            bit_set(removed, slot);
            *retained_e = (*retained_e).saturating_sub(1);
        }
    }
    recompute_degrees_and_vertices(
        k,
        ttable,
        vtable,
        slot_to_vid,
        removed,
        outdeg,
        indeg,
        used_vertex,
        retained_v,
    )?;
    Ok(removed_tips)
}

/// Shared single-pass recomputation of oriented degrees, used-vertex flags and
/// the retained-vertex counter from the current `removed` transition mask.
/// Used by `process_k`, `prune_dead_end_short_tips` and
/// `collapse_simple_1x_bubbles` so every graph-mutation path applies identical
/// degree/vertex semantics (including the non-palindromic twin ports).
#[allow(clippy::too_many_arguments)]
fn recompute_degrees_and_vertices(
    k: usize,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    removed: &[u64],
    outdeg: &mut [u8],
    indeg: &mut [u8],
    used_vertex: &mut [bool],
    retained_v: &mut usize,
) -> Result<()> {
    outdeg.fill(0);
    indeg.fill(0);
    used_vertex.fill(false);
    for slot in 0..ttable.capacity() {
        let s = ttable.count_at(slot);
        if s < 2 || bit_get(removed, slot) {
            continue;
        }
        let tkey = ttable.key_at(slot);
        let ports = decode_transition_ports(&tkey, k, vtable, slot_to_vid)?;
        let sp = ports.state_p as usize;
        let ss = ports.state_s as usize;
        outdeg[sp] = outdeg[sp].saturating_add(1);
        indeg[ss] = indeg[ss].saturating_add(1);
        used_vertex[sp / 2] = true;
        used_vertex[ss / 2] = true;
        if !ports.palindromic {
            let twin_p = flip_state(ports.state_s) as usize;
            let twin_s = flip_state(ports.state_p) as usize;
            outdeg[twin_p] = outdeg[twin_p].saturating_add(1);
            indeg[twin_s] = indeg[twin_s].saturating_add(1);
        }
    }
    *retained_v = used_vertex.iter().filter(|&&b| b).count();
    Ok(())
}

// ---------------------------------------------------------------------------
// Conservative 1x simple bubble collapse (S1-BUBBLE, five-lock admission)
// ---------------------------------------------------------------------------

/// Aggregate per-call counters for `collapse_simple_1x_bubbles`.
struct BubbleStats {
    collapsed: usize,
    rej_depth: usize,
    rej_ratio: usize,
    rej_edit: usize,
}

/// One walked bubble arm: terminal oriented state plus the traversed
/// transition slots, raw 2-bit transition bases, and internal vertex ids.
struct BubbleArmWalk {
    end_state: u32,
    slots: Vec<usize>,
    seq: Vec<u8>,
    internal_vids: Vec<u32>,
}

/// Compact accepted-bubble candidate retained until the canonical apply phase.
struct BubbleCandidate {
    canon_key: (u32, u32),
    u_vid: u32,
    v_vid: u32,
    strong_slots: Vec<usize>,
    weak_slots: Vec<usize>,
    strong_internal_vids: Vec<u32>,
    weak_internal_vids: Vec<u32>,
}

/// Walks one bubble arm starting from the first oriented edge leaving the
/// branch vertex (`steps` counts the first edge as step 1). Returns `None`
/// when the arm fails to converge within `k + 32` strictly 1-in/1-out steps.
#[allow(clippy::too_many_arguments)]
fn walk_bubble_arm(
    k: usize,
    first_base: u8,
    first_edge: OrientedEdge,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    removed: &[u64],
    outdeg: &[u8],
    indeg: &[u8],
) -> Result<Option<BubbleArmWalk>> {
    let mut slots = vec![first_edge.slot];
    let mut seq = vec![first_base];
    let mut internal_vids: Vec<u32> = Vec::new();
    let mut cur_state = first_edge.next_state;
    let mut cur_kmer = first_edge.next_kmer;
    let mut cur_rc = first_edge.next_rc;
    let mut steps = 1usize;
    loop {
        let cs = cur_state as usize;
        if indeg[cs] != 1 || outdeg[cs] != 1 {
            return Ok(Some(BubbleArmWalk {
                end_state: cur_state,
                slots,
                seq,
                internal_vids,
            }));
        }
        if steps == k + 32 {
            return Ok(None);
        }
        internal_vids.push(cur_state / 2);
        let mut next: Option<OrientedEdge> = None;
        let mut next_base = 0u8;
        for b in 0..4u8 {
            if let Some(edge) = oriented_out_edge(
                &cur_kmer,
                &cur_rc,
                k,
                b,
                ttable,
                vtable,
                slot_to_vid,
                removed,
            )? {
                if next.is_some() {
                    next = None;
                    break;
                }
                next = Some(edge);
                next_base = b;
            }
        }
        let Some(edge) = next else {
            return Ok(None);
        };
        slots.push(edge.slot);
        seq.push(next_base);
        cur_state = edge.next_state;
        cur_kmer = edge.next_kmer;
        cur_rc = edge.next_rc;
        steps += 1;
    }
}

/// Collapses conservative 1x simple bubbles: two near-identical sequence arms
/// between one shared branch vertex and one shared merge vertex, with the
/// minority arm far below the consensus arm support. Five-lock admission per
/// `S1_BUBBLE_SPEC.md`:
///
/// 1. Simple topology: `outdeg(u) == 2`, both arms run over strictly
///    1-in/1-out internal vertices and converge on the same merge state with
///    `indeg(v) == 2` within `k + 32` steps, all canonical vertices/slots
///    pairwise distinct; RC-dual dedup right after this lock.
/// 2. Global 1x depth guard: endpoint depths and the sum of arm medians must
///    stay within `1.55 * C_mode`.
/// 3. Strict >2:1 consensus advantage of lower-median arm support with an
///    absolute +5 margin and strong-arm minimum >= `min_edge_sup`.
/// 4. Small edit distance on raw 2-bit transition bases: equal lengths need
///    <= 3 mismatches; indels of 1..=6 bases need <= 2 divergent core bases
///    after common prefix/suffix stripping (suffix capped at `min_len - pref`).
/// 5. Canonical sort and conflict-free atomic weak-arm excision, followed by
///    a single degree/vertex recomputation when anything collapsed.
#[allow(clippy::too_many_arguments)]
fn collapse_simple_1x_bubbles(
    k: usize,
    noise: &NoiseCalibration,
    ttable: &ExactCountTable,
    vtable: &ExactCountTable,
    slot_to_vid: &[u32],
    vid_slot: &[u32],
    removed: &mut [u64],
    outdeg: &mut [u8],
    indeg: &mut [u8],
    used_vertex: &mut [bool],
    retained_e: &mut usize,
    retained_v: &mut usize,
) -> Result<BubbleStats> {
    let mut stats = BubbleStats {
        collapsed: 0,
        rej_depth: 0,
        rej_ratio: 0,
        rej_edit: 0,
    };
    let num_vertices = used_vertex.len();
    let mut vid_order: Vec<u32> = (0..num_vertices as u32).collect();
    vid_order.sort_by_key(|&v| vtable.key_at(vid_slot[v as usize] as usize));

    let mut accepted: Vec<BubbleCandidate> = Vec::new();
    let mut seen_bubbles: FxHashSet<(u32, u32)> = FxHashSet::default();

    for &vid in vid_order.iter() {
        for orient in 0..2u32 {
            let u_state = vid * 2 + orient;
            if outdeg[u_state as usize] != 2 {
                continue;
            }
            let canon_key = vtable.key_at(vid_slot[vid as usize] as usize);
            let rc_key = revcomp_key(&canon_key, k);
            let (kmer0, rc0) = if orient == 0 {
                (canon_key, rc_key)
            } else {
                (rc_key, canon_key)
            };
            // Exactly two alive out-edges from the oriented branch state.
            let mut edges: Vec<(u8, OrientedEdge)> = Vec::with_capacity(2);
            for b in 0..4u8 {
                if let Some(edge) =
                    oriented_out_edge(&kmer0, &rc0, k, b, ttable, vtable, slot_to_vid, removed)?
                {
                    edges.push((b, edge));
                }
            }
            if edges.len() != 2 {
                continue;
            }
            let (b0, e0) = edges.swap_remove(0);
            let (b1, e1) = edges.swap_remove(0);
            let Some(arm0) = walk_bubble_arm(
                k,
                b0,
                e0,
                ttable,
                vtable,
                slot_to_vid,
                removed,
                outdeg,
                indeg,
            )?
            else {
                continue;
            };
            let Some(arm1) = walk_bubble_arm(
                k,
                b1,
                e1,
                ttable,
                vtable,
                slot_to_vid,
                removed,
                outdeg,
                indeg,
            )?
            else {
                continue;
            };

            // ---- Lock 1: shared merge state, distinct endpoints, and
            //      pairwise-distinct canonical vertices and slots.
            let v_state = arm0.end_state;
            if arm1.end_state != v_state {
                continue;
            }
            if indeg[v_state as usize] != 2 {
                continue;
            }
            let u_vid = vid;
            let v_vid = v_state / 2;
            if u_vid == v_vid {
                continue;
            }
            let mut vid_set: FxHashSet<u32> = FxHashSet::default();
            vid_set.insert(u_vid);
            vid_set.insert(v_vid);
            let mut distinct = true;
            for internal in arm0.internal_vids.iter().chain(arm1.internal_vids.iter()) {
                if !vid_set.insert(*internal) {
                    distinct = false;
                    break;
                }
            }
            if !distinct {
                continue;
            }
            let mut slot_set: FxHashSet<usize> = FxHashSet::default();
            for slot in arm0.slots.iter().chain(arm1.slots.iter()) {
                if !slot_set.insert(*slot) {
                    distinct = false;
                    break;
                }
            }
            if !distinct {
                continue;
            }
            // RC-dual dedup: the reverse-complement scan of the same bubble is
            // suppressed immediately after Lock 1, so every Lock 2-5 decision
            // and counter stays unique per canonical bubble per iteration.
            let canon_pair = (
                u_state.min(flip_state(v_state)),
                u_state.max(flip_state(v_state)),
            );
            if !seen_bubbles.insert(canon_pair) {
                continue;
            }

            // ---- Lock 2: global 1x depth guard.
            let c_cap: u64 = (noise.c_mode as u64 * 155) / 100;
            let d_u = vtable.count_at(vid_slot[u_vid as usize] as usize) as u64;
            let d_v = vtable.count_at(vid_slot[v_vid as usize] as usize) as u64;
            let sups0: Vec<u32> = arm0.slots.iter().map(|&s| ttable.count_at(s)).collect();
            let sups1: Vec<u32> = arm1.slots.iter().map(|&s| ttable.count_at(s)).collect();
            let med0 = lower_median_copy(&sups0) as u64;
            let med1 = lower_median_copy(&sups1) as u64;
            if d_u > c_cap || d_v > c_cap || med0 + med1 > c_cap {
                stats.rej_depth += 1;
                continue;
            }

            // ---- Lock 3: strict >2:1 consensus advantage. Arm medians use ALL
            //      traversed transition supports; the strong-arm minimum too.
            let min0 = *sups0.iter().min().unwrap_or(&0) as u64;
            let min1 = *sups1.iter().min().unwrap_or(&0) as u64;
            let (strong, weak, med_strong, med_weak, min_strong) = if med0 > med1 {
                (&arm0, &arm1, med0, med1, min0)
            } else if med1 > med0 {
                (&arm1, &arm0, med1, med0, min1)
            } else if arm0.seq <= arm1.seq {
                (&arm0, &arm1, med0, med1, min0)
            } else {
                (&arm1, &arm0, med1, med0, min1)
            };
            if !(med_strong > 2 * med_weak
                && med_strong >= med_weak + 5
                && min_strong >= noise.min_edge_sup as u64)
            {
                stats.rej_ratio += 1;
                continue;
            }

            // ---- Lock 4: small edit distance on raw 2-bit transition bases
            //      (no len-k slicing; arms may differ in length by 1..=6).
            let seq1 = &strong.seq;
            let seq2 = &weak.seq;
            let l1 = seq1.len();
            let l2 = seq2.len();
            let edit_ok = if l1 == l2 {
                seq1.iter().zip(seq2.iter()).filter(|(a, b)| a != b).count() <= 3
            } else {
                let diff = l1.abs_diff(l2);
                if (1..=6).contains(&diff) {
                    let min_len = l1.min(l2);
                    let mut pref = 0usize;
                    while pref < min_len && seq1[pref] == seq2[pref] {
                        pref += 1;
                    }
                    let mut suff = 0usize;
                    while suff < min_len - pref && seq1[l1 - 1 - suff] == seq2[l2 - 1 - suff] {
                        suff += 1;
                    }
                    min_len - pref - suff <= 2
                } else {
                    false
                }
            };
            if !edit_ok {
                stats.rej_edit += 1;
                continue;
            }

            // ---- Lock 5 candidate (compact form; applied canonically below).
            accepted.push(BubbleCandidate {
                canon_key: canon_pair,
                u_vid,
                v_vid,
                strong_slots: strong.slots.clone(),
                weak_slots: weak.slots.clone(),
                strong_internal_vids: strong.internal_vids.clone(),
                weak_internal_vids: weak.internal_vids.clone(),
            });
        }
    }

    if !accepted.is_empty() {
        // Canonical apply order for bit-determinism: sort by the canonical
        // vertex keys and orientations of the dedup pair.
        accepted.sort_by(|a, b| {
            (
                vtable.key_at(vid_slot[(a.canon_key.0 / 2) as usize] as usize),
                a.canon_key.0 & 1,
                vtable.key_at(vid_slot[(a.canon_key.1 / 2) as usize] as usize),
                a.canon_key.1 & 1,
            )
                .cmp(&(
                    vtable.key_at(vid_slot[(b.canon_key.0 / 2) as usize] as usize),
                    b.canon_key.0 & 1,
                    vtable.key_at(vid_slot[(b.canon_key.1 / 2) as usize] as usize),
                    b.canon_key.1 & 1,
                ))
        });
        let mut dead_vids: FxHashSet<u32> = FxHashSet::default();
        for cand in accepted.iter() {
            let mut conflict = false;
            for slot in cand.strong_slots.iter().chain(cand.weak_slots.iter()) {
                if bit_get(removed, *slot) {
                    conflict = true;
                    break;
                }
            }
            if !conflict {
                let endpoints = std::iter::once(cand.u_vid).chain(std::iter::once(cand.v_vid));
                for v in endpoints
                    .chain(cand.strong_internal_vids.iter().copied())
                    .chain(cand.weak_internal_vids.iter().copied())
                {
                    if dead_vids.contains(&v) {
                        conflict = true;
                        break;
                    }
                }
            }
            if conflict {
                continue;
            }
            // Atomic weak-arm excision: only minority-arm transitions leave
            // the graph; the consensus arm and both endpoints stay intact.
            for slot in cand.weak_slots.iter() {
                if !bit_get(removed, *slot) {
                    bit_set(removed, *slot);
                    *retained_e = (*retained_e).saturating_sub(1);
                }
            }
            for v in cand.weak_internal_vids.iter() {
                dead_vids.insert(*v);
            }
            stats.collapsed += 1;
        }
        drop(dead_vids);
    }
    // Release scan bookkeeping before recomputing graph degrees.
    drop(accepted);
    drop(seen_bubbles);

    if stats.collapsed > 0 {
        recompute_degrees_and_vertices(
            k,
            ttable,
            vtable,
            slot_to_vid,
            removed,
            outdeg,
            indeg,
            used_vertex,
            retained_v,
        )?;
    }
    Ok(stats)
}

pub(super) fn process_k(
    pe_file: &mut File,
    sr_file: &mut File,
    k: usize,
    cfg: &SeedExtractConfig,
) -> Result<PerKProcessed> {
    ensure!(
        k >= 3 && k % 2 == 1 && k < PACKED_KEY_MAX_BASES,
        "invalid seed extraction k={} (must be odd >=3 and k+1 <= {})",
        k,
        PACKED_KEY_MAX_BASES
    );

    let t_total = Instant::now();

    // ---------------- Pass 1: fresh two-bit counting Bloom prefilter ----------------
    let t_pass1 = Instant::now();
    let bloom = AtomicCountingBloom2Bit::try_with_bytes(cfg.bloom_bytes)?;
    stream_pair_key_batches_bloom(pe_file, sr_file, k, &bloom)?;
    let bloom_nonzero = bloom.nonzero_count_parallel();
    let bloom_occ = bloom.occupancy(bloom_nonzero);
    let pass1_ms = t_pass1.elapsed().as_millis() as u64;

    // ---------------- Pass 2: exact counting against frozen Bloom ----------------
    let t_pass2 = Instant::now();
    // `T2_SPEC` §1.3: dynamic high-occupancy Bloom admission gate — the
    // floor rises to 3 when the Pass-1 occupancy is strictly above
    // [`HIGH_BLOOM_OCC_THRESHOLD`], shrinking the candidate set (and RSS).
    let min_bloom_count = choose_min_bloom_count(bloom_occ);
    let vcap = deterministic_exact_capacity(cfg.max_exact_slots_per_kind)?;
    let tcap = vcap;
    let shard_bits = choose_shard_bits();
    let shard_count = 1usize << shard_bits;
    let local_cap = vcap / shard_count;
    ensure!(
        local_cap >= 1024 && local_cap.is_power_of_two(),
        "ResourceLimit: exact shard capacity {} invalid for {} shards",
        local_cap,
        shard_count
    );
    // Per-round exact-table budget (`T2_SPEC` §1.1): the Pass 2 shard tables
    // and the canonical merge share one RAII-accounted budget, guaranteeing
    // `used() == 0` once every table and reservation of this `k` round is
    // dropped.
    let exact_budget = Arc::new(ExactTableBudget::new(PASS2_EXACT_BUDGET_BYTES));
    // Per-shard tables use bounded growth (`T2_SPEC` §1.1): each shard may
    // double its capacity once (`local_cap -> local_cap * 2`) under the
    // per-round budget instead of failing the whole run at the 85% admission
    // ceiling.
    let mut vtables: Vec<ExactCountTable> = (0..shard_count)
        .map(|_| {
            ExactCountTable::try_new_bounded_with_budget(
                local_cap,
                local_cap * 2,
                0x1111_2222_3333_4444,
                false,
                &exact_budget,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let mut ttables: Vec<ExactCountTable> = (0..shard_count)
        .map(|_| {
            ExactCountTable::try_new_bounded_with_budget(
                local_cap,
                local_cap * 2,
                0x5555_6666_7777_8888,
                true,
                &exact_budget,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    let (_, ambig_counts) = stream_pair_key_batches_exact(
        pe_file,
        sr_file,
        k,
        &bloom,
        shard_bits,
        &mut vtables,
        &mut ttables,
        min_bloom_count,
    )?;
    // Capture the bounded-growth rehash telemetry before the shards are
    // drained and dropped by `build_exact_from_shards` (vertex + transition
    // shards, both key kinds).
    let rehash_count_total: u64 = vtables
        .iter()
        .chain(ttables.iter())
        .map(|t| t.rehash_count as u64)
        .sum();
    // Drop the Bloom filter before merging sharded exact entries; with the
    // `1.0 GiB` filter gone, widen the shared budget to the merge-phase
    // allowance (`T2_SPEC` §1.1).
    drop(bloom);
    exact_budget.set_cap(MERGE_EXACT_BUDGET_BYTES);
    let vtable =
        build_exact_from_shards(vtables, vcap, 0x1111_2222_3333_4444, None, &exact_budget)?;
    // `[RT-ON-1]` (`T2_SPEC` §1.2): the deferred strand-ambiguous votes are
    // unified into the transition merge itself — in-place settlement for
    // keys with non-ambiguous observations, canonical sorted insertion for
    // pure-ambiguous keys — so the merged table is order-independent,
    // RC-symmetric (`count_at == min(sat16(F) + sat16(R) + A, 131_070)`) and
    // bit-identical to the sorted baseline.
    let ttable = build_exact_from_shards(
        ttables,
        tcap,
        0x5555_6666_7777_8888,
        Some(&ambig_counts),
        &exact_budget,
    )?;
    let table_cap_final = ttable.capacity();
    // GPT-6.3 RC-symmetry closure item 1: map the merged strand-ambiguous
    // transition keys to their canonical slots. Keeping the ambiguity KEY
    // set out of the Pass-2 shard tables (only settled counts enter the
    // merged table) leaves every slot at 0 extra bytes while still letting
    // strand dominance decisions skip RC-symmetric mixed-signal ports.
    let ambig_keys: Vec<PackedKey> = ambig_counts.keys().copied().collect();
    let ambig_slots: FxHashSet<usize> = ambig_keys
        .iter()
        .filter_map(|key| ttable.find(key))
        .collect();
    let pass2_ms = t_pass2.elapsed().as_millis() as u64;

    let t_graph = Instant::now();
    let exact_candidates_count = vtable.len() + ttable.len();
    let mut exact_singletons_removed = 0usize;
    for slot in 0..vtable.capacity() {
        if vtable.count_at(slot) == 1 {
            exact_singletons_removed += 1;
        }
    }
    for slot in 0..ttable.capacity() {
        if ttable.count_at(slot) == 1 {
            exact_singletons_removed += 1;
        }
    }

    // ---------------- Histogram and immutable-count noise calibration ----------------
    let edge_floor = min_bloom_count as u32;
    let mut hist = [0u64; 4096];
    for slot in 0..ttable.capacity() {
        let c = ttable.count_at(slot);
        if c >= edge_floor {
            let bin = (c as usize).min(4095);
            hist[bin] = hist[bin].saturating_add(1);
        }
    }
    let noise = calibrate_noise_histogram(&hist);

    // Dense vertex ids for entries with exact d(v) >= 2.
    let mut slot_to_vid: Vec<u32> = vec![u32::MAX; vtable.capacity()];
    let mut vid_slot: Vec<u32> = Vec::new();
    for (slot, slot_vid) in slot_to_vid.iter_mut().enumerate() {
        if vtable.count_at(slot) >= 2 {
            let vid = u32::try_from(vid_slot.len())
                .context("ResourceLimit: high-k vertex count overflows u32")?;
            *slot_vid = vid;
            vid_slot.push(slot as u32);
        }
    }
    let num_vertices = vid_slot.len();
    let num_states = num_vertices
        .checked_mul(2)
        .context("ResourceLimit: oriented vertex-state count overflow")?;

    // First pass: departure-port maximum support (covers arrival ports via twin).
    let mut top1: Vec<u32> = vec![0u32; num_states];
    for slot in 0..ttable.capacity() {
        let s = ttable.count_at(slot);
        if s < edge_floor {
            continue;
        }
        let tkey = ttable.key_at(slot);
        let ports = if min_bloom_count > 2 {
            match decode_transition_ports_typed(&tkey, k, &vtable, &slot_to_vid) {
                Ok(p) => p,
                Err(TransitionPortError::MissingVertex(_)) => continue,
                Err(TransitionPortError::Invariant(msg)) => return Err(anyhow::anyhow!("{}", msg)),
            }
        } else {
            decode_transition_ports(&tkey, k, &vtable, &slot_to_vid)?
        };
        let sp = ports.state_p as usize;
        if s > top1[sp] {
            top1[sp] = s;
        }
        let twin_dep = flip_state(ports.state_s) as usize;
        if s > top1[twin_dep] {
            top1[twin_dep] = s;
        }
    }

    // Second pass: simultaneous immutable-count removal mask.
    let bit_words = ttable.capacity().div_ceil(64);
    let mut removed: Vec<u64> = vec![0u64; bit_words];
    let mut consumed: Vec<u64> = vec![0u64; bit_words];
    let mut removed_abs = 0usize;
    let mut removed_sub = 0usize;
    let mut retained_e = 0usize;
    for slot in 0..ttable.capacity() {
        let s = ttable.count_at(slot);
        if s < 2 {
            continue;
        }
        if s < edge_floor {
            removed_abs += 1;
            bit_set(&mut removed, slot);
            continue;
        }
        let tkey = ttable.key_at(slot);
        let ports = if min_bloom_count > 2 {
            match decode_transition_ports_typed(&tkey, k, &vtable, &slot_to_vid) {
                Ok(p) => p,
                Err(TransitionPortError::MissingVertex(_)) => {
                    removed_abs += 1;
                    bit_set(&mut removed, slot);
                    continue;
                }
                Err(TransitionPortError::Invariant(msg)) => return Err(anyhow::anyhow!("{}", msg)),
            }
        } else {
            decode_transition_ports(&tkey, k, &vtable, &slot_to_vid)?
        };
        let s_alt = top1[ports.state_p as usize].max(top1[flip_state(ports.state_s) as usize]);
        let abs_pred = s < noise.min_edge_sup;
        let sub_pred = is_subordinate_edge(s, s_alt);
        if abs_pred {
            removed_abs += 1;
        }
        if sub_pred {
            removed_sub += 1;
        }
        if abs_pred || sub_pred {
            bit_set(&mut removed, slot);
        } else {
            retained_e += 1;
        }
    }
    drop(top1);

    // Degrees once after applying the complete removal mask.
    let mut outdeg: Vec<u8> = vec![0u8; num_states];
    let mut indeg: Vec<u8> = vec![0u8; num_states];
    let mut used_vertex: Vec<bool> = vec![false; num_vertices];
    let mut retained_v = 0usize;
    recompute_degrees_and_vertices(
        k,
        &ttable,
        &vtable,
        &slot_to_vid,
        &removed,
        &mut outdeg,
        &mut indeg,
        &mut used_vertex,
        &mut retained_v,
    )?;

    // ---------------- Strand-biased branch pruning ----------------
    // Runs on the immutable-count graph right after the abs/sub removal mask
    // and its initial degree recomputation, before dead-end tip cleanup, so
    // strand-skewed erroneous branches are excised while balanced (or exact
    // 2:1 / calibration-overflowing) branches stay untouched.
    let removed_strand_bias = prune_strand_biased_branches(
        k,
        &noise,
        &ttable,
        &vtable,
        &slot_to_vid,
        &vid_slot,
        &ambig_slots,
        &mut removed,
        &mut outdeg,
        &mut indeg,
        &mut used_vertex,
        &mut retained_e,
        &mut retained_v,
    )?;

    // ---------------- Four-lock dead-end short tip cleanup ----------------
    // Simultaneous immutable-count marking: all branches see the original
    // `removed` mask, and accepted tips are collected in `tip_removed` before
    // being OR-ed into `removed` atomically. Canonical key order guarantees
    // 4t == 8t determinism.
    let mut removed_tips = prune_dead_end_short_tips(
        k,
        &ttable,
        &vtable,
        &slot_to_vid,
        &vid_slot,
        &mut removed,
        &mut outdeg,
        &mut indeg,
        &mut used_vertex,
        &mut retained_e,
        &mut retained_v,
    )?;

    // ---------------- Conservative 1x simple bubble collapse ----------------
    // Five-lock admission (topology + RC-dual dedup, global 1x depth guard,
    // strict >2:1 consensus advantage, small edit distance, canonical
    // conflict-free apply). At most two collapse/prune rounds; collapsed
    // bubbles are summed across executed iterations, while the
    // bubbles_rej_depth / bubbles_rej_ratio / bubbles_rej_edit counters hold
    // the LAST iteration's unique per-canonical-bubble rejection counts
    // (overwritten, not summed): each iteration re-derives the same canonical
    // rejections from the current post-prune graph, so accumulating them
    // across rounds would double-count identical rejections.
    let mut collapsed_bubbles = 0usize;
    let mut bubbles_rej_depth = 0usize;
    let mut bubbles_rej_ratio = 0usize;
    let mut bubbles_rej_edit = 0usize;
    if noise.c_mode >= 10
        && !matches!(
            noise.fallback_reason,
            Some("EMPTY" | "OVERFLOW_DOMINATED" | "FLAT" | "INSUFFICIENT")
        )
    {
        for _iter in 0..2 {
            let stats = collapse_simple_1x_bubbles(
                k,
                &noise,
                &ttable,
                &vtable,
                &slot_to_vid,
                &vid_slot,
                &mut removed,
                &mut outdeg,
                &mut indeg,
                &mut used_vertex,
                &mut retained_e,
                &mut retained_v,
            )?;
            collapsed_bubbles += stats.collapsed;
            // Last-iteration unique rejection counts (assignment, not +=):
            // each round re-derives the canonical rejections, so summing
            // across rounds would double-count them.
            bubbles_rej_depth = stats.rej_depth;
            bubbles_rej_ratio = stats.rej_ratio;
            bubbles_rej_edit = stats.rej_edit;
            if stats.collapsed == 0 {
                break;
            }
            removed_tips += prune_dead_end_short_tips(
                k,
                &ttable,
                &vtable,
                &slot_to_vid,
                &vid_slot,
                &mut removed,
                &mut outdeg,
                &mut indeg,
                &mut used_vertex,
                &mut retained_e,
                &mut retained_v,
            )?;
        }
    }

    // ---------------- Linear path extraction (shared k-base branch vertices) ----------------
    let mut raw_paths: Vec<RawPath> = Vec::new();
    let mut visit_marks: Vec<u32> = vec![0u32; num_vertices];
    let mut visit_gen: u32 = 0;
    let mut path_id_counter: u64 = 0;

    for vid in 0..num_vertices {
        for orient in 0..2u32 {
            let si = ((vid as u32) * 2 + orient) as usize;
            if indeg[si] == 1 && outdeg[si] == 1 {
                continue;
            }
            if outdeg[si] == 0 {
                continue;
            }
            let canon_key = vtable.key_at(vid_slot[vid] as usize);
            let rc_key = revcomp_key(&canon_key, k);
            let (kmer0, rc0) = if orient == 0 {
                (canon_key, rc_key)
            } else {
                (rc_key, canon_key)
            };
            for b in 0..4u8 {
                let Some(edge) = oriented_out_edge(
                    &kmer0,
                    &rc0,
                    k,
                    b,
                    &ttable,
                    &vtable,
                    &slot_to_vid,
                    &removed,
                )?
                else {
                    continue;
                };
                if bit_get(&consumed, edge.slot) {
                    continue;
                }
                let mut raw = walk_linear_path(
                    k,
                    vid as u32,
                    b,
                    kmer0,
                    rc0,
                    &ttable,
                    &vtable,
                    &slot_to_vid,
                    &vid_slot,
                    &removed,
                    &mut consumed,
                    &outdeg,
                    &indeg,
                    &mut visit_marks,
                    &mut visit_gen,
                )?;
                if raw.seq.len() < MIN_ISLAND_LEN {
                    continue;
                }
                let (seq, sb, eb) = canonicalize_seq(raw.seq, raw.start_branch, raw.end_branch);
                raw.seq = seq;
                raw.start_branch = sb;
                raw.end_branch = eb;
                raw.source_path_id = path_id_counter;
                path_id_counter += 1;
                raw_paths.push(raw);
            }
        }
    }

    // ---------------- Isolated circle extraction ----------------
    let mut circles: Vec<(Vec<u8>, u32)> = Vec::new();
    for slot in 0..ttable.capacity() {
        let s0 = ttable.count_at(slot);
        if s0 < 2 || bit_get(&removed, slot) || bit_get(&consumed, slot) {
            continue;
        }
        let tkey = ttable.key_at(slot);
        let ports = decode_transition_ports(&tkey, k, &vtable, &slot_to_vid)?;
        let state0 = ports.state_p;
        let canon_key = vtable.key_at(vid_slot[(state0 / 2) as usize] as usize);
        let rc_key = revcomp_key(&canon_key, k);
        let (start_k, start_rc) = if state0 % 2 == 0 {
            (canon_key, rc_key)
        } else {
            (rc_key, canon_key)
        };
        let mut cur_kmer = start_k;
        let mut cur_rc = start_rc;
        let mut state = state0;
        let mut seq = packed_to_ascii(&start_k, k);
        let mut depths: Vec<u32> = Vec::new();
        let mut collected: Vec<usize> = Vec::new();
        let mut seen_states: FxHashMap<u32, usize> = FxHashMap::default();
        let mut min_sup = u32::MAX;
        let mut valid = true;
        let mut closed = false;

        loop {
            if seen_states.contains_key(&state) {
                valid = false;
                break;
            }
            seen_states.insert(state, depths.len());
            let vid = (state / 2) as usize;
            depths.push(vtable.count_at(vid_slot[vid] as usize));
            if indeg[state as usize] != 1 || outdeg[state as usize] != 1 {
                valid = false;
                break;
            }
            let mut found: Option<(u8, OrientedEdge)> = None;
            for b in 0..4u8 {
                if let Some(e) = oriented_out_edge(
                    &cur_kmer,
                    &cur_rc,
                    k,
                    b,
                    &ttable,
                    &vtable,
                    &slot_to_vid,
                    &removed,
                )? {
                    if found.is_some() {
                        valid = false;
                        break;
                    }
                    found = Some((b, e));
                }
            }
            if !valid {
                break;
            }
            let Some((b, edge)) = found else {
                valid = false;
                break;
            };
            if bit_get(&consumed, edge.slot) {
                valid = false;
                break;
            }
            collected.push(edge.slot);
            min_sup = min_sup.min(ttable.count_at(edge.slot));
            seq.push(TWO_BIT_TO_ASCII[b as usize]);
            if edge.next_state == state0 {
                closed = true;
                break;
            }
            state = edge.next_state;
            cur_kmer = edge.next_kmer;
            cur_rc = edge.next_rc;
        }

        // Mark all physical transitions of this closed component consumed.
        for &cslot in &collected {
            bit_set(&mut consumed, cslot);
        }
        if !closed || !valid {
            continue;
        }
        let period_len = collected.len();
        if depths.len() != period_len || period_len < MIN_SEED_LEN {
            continue;
        }
        if min_sup < 3 {
            continue;
        }
        let comp_med = lower_median_copy(&depths);
        if comp_med == 0 || !circle_blocks_ok(&depths, comp_med) {
            continue;
        }
        let bare = seq[..period_len].to_vec();
        let rc_bare = reverse_complement_ascii(&bare);
        let rot_a = minimal_rotation(&bare);
        let rot_b = minimal_rotation(&rc_bare);
        let canonical_bare = if rot_a <= rot_b { rot_a } else { rot_b };
        circles.push((canonical_bare, min_sup));
    }

    // Release transition-table structures before calibration/admission; only
    // the exact vertex-depth table is retained as the resident graph.
    drop(ttable);
    drop(removed);
    drop(consumed);
    drop(outdeg);
    drop(indeg);
    drop(used_vertex);

    // ---------------- C1 calibration from linear paths >= 1000 bp ----------------
    let mut eligible: Vec<bool> = vec![false; num_vertices];
    for p in raw_paths.iter() {
        if p.seq.len() >= MIN_SEED_LEN {
            for_each_canonical_kmer(&p.seq, k, |key| {
                if let Some(slot) = vtable.find(&key) {
                    let vid = slot_to_vid[slot];
                    if vid != u32::MAX {
                        eligible[vid as usize] = true;
                    }
                }
            });
        }
    }
    let mut depth_weights: BTreeMap<u32, u128> = BTreeMap::new();
    let mut total_weight = 0u128;
    let mut calib_vertices = 0usize;
    for (vid, &is_elig) in eligible.iter().enumerate() {
        if !is_elig {
            continue;
        }
        let depth = vtable.count_at(vid_slot[vid] as usize);
        if depth == 0 {
            continue;
        }
        calib_vertices += 1;
        total_weight = total_weight.saturating_add(depth as u128);
        *depth_weights.entry(depth).or_insert(0) += depth as u128;
    }
    let mut c1: Option<u32> = None;
    let mut calib_ok = false;
    if calib_vertices >= cfg.min_calib_vertices && total_weight > 0 {
        let target = total_weight.div_ceil(2);
        let mut cumulative = 0u128;
        let mut weighted_median = 0u32;
        for (&depth, &weight) in depth_weights.iter() {
            cumulative = cumulative.saturating_add(weight);
            if cumulative >= target {
                weighted_median = depth;
                break;
            }
        }
        if weighted_median >= 5 {
            c1 = Some(weighted_median);
            calib_ok = true;
        }
    }
    drop(eligible);
    drop(depth_weights);
    drop(vid_slot);

    // ---------------- Admission and island quarantine ----------------
    let mut candidates: Vec<Candidate> = Vec::new();
    let mut islands: Vec<SeedRecord> = Vec::new();
    let mut seen_marks: Vec<u32> = vec![0u32; num_vertices];
    let mut seen_gen: u32 = visit_gen;
    let mut seeds_ge1k = 0usize;
    let mut islands_count = 0usize;

    if let Some(c1_val) = c1 {
        if calib_ok {
            for p in raw_paths.into_iter() {
                let len = p.seq.len();
                if len >= MIN_ISLAND_LEN {
                    let Some(depth) = depth_and_unique_for_seq(
                        &p.seq,
                        k,
                        &vtable,
                        &slot_to_vid,
                        &mut seen_marks,
                        &mut seen_gen,
                    )?
                    else {
                        continue;
                    };
                    if len >= MIN_SEED_LEN {
                        if linear_admission(len, &depth, k, c1_val, MIN_SEED_LEN) {
                            seeds_ge1k += 1;
                            candidates.push(Candidate {
                                k,
                                seq: p.seq,
                                depth,
                                c1: c1_val,
                                is_circle: false,
                                closure_support: 0,
                                start_branch: p.start_branch,
                                end_branch: p.end_branch,
                                source_path_id: p.source_path_id,
                                source_start: 0,
                                source_end: len,
                            });
                        }
                    } else if linear_admission(len, &depth, k, c1_val, MIN_ISLAND_LEN) {
                        islands_count += 1;
                        islands.push(SeedRecord {
                            seq: p.seq,
                            is_circular: false,
                            source_k: k,
                            closure_support: 0,
                        });
                    }
                }
            }
        }
    }

    let mut circle_count = 0usize;
    for (circle_seq, closure_support) in circles.into_iter() {
        circle_count += 1;
        candidates.push(Candidate {
            k,
            seq: circle_seq,
            depth: Vec::new(),
            c1: 0,
            is_circle: true,
            closure_support,
            start_branch: None,
            end_branch: None,
            source_path_id: path_id_counter,
            source_start: 0,
            source_end: 0,
        });
        path_id_counter += 1;
    }

    let c1_telemetry = c1.unwrap_or(0);
    let telemetry = SeedKTelemetry {
        k,
        bloom_occ,
        bloom_nonzero,
        candidates: exact_candidates_count,
        exact_singletons_removed,
        retained_v,
        retained_e,
        c_mode: noise.c_mode,
        valley: noise.valley,
        min_edge_sup: noise.min_edge_sup,
        noise_fallback: noise.fallback_reason,
        removed_abs,
        removed_sub,
        removed_strand_bias,
        removed_tips,
        c1,
        calib_vertices,
        calib_ok,
        seeds_ge1k,
        circles: circle_count,
        islands_500_999: islands_count,
        collapsed_bubbles,
        bubbles_rej_depth,
        bubbles_rej_ratio,
        bubbles_rej_edit,
        table_cap_final,
        rehash_count: rehash_count_total,
    };
    let vmhwm = vmhwm_mib();
    let graph_ms = t_graph.elapsed().as_millis() as u64;
    let total_ms = t_total.elapsed().as_millis() as u64;
    info!(
        "[FASTBACT_V2_SEED_K] k={} bloom_occ={:.6} min_bloom_count={} candidates={} retained_v={} retained_e={} c_mode={} valley={} min_edge_sup={} removed_abs={} removed_sub={} removed_strand_bias={} removed_tips={} c1={} seeds_ge1k={} circles={} islands_500_999={} vmhwm_mib={:.1} bloom_nonzero={} exact_singletons_removed={} fallback={} calib_ok={} calib_vertices={} pass1_ms={} pass2_ms={} graph_ms={} total_ms={} collapsed_bubbles={} bubbles_rej_depth={} bubbles_rej_ratio={} bubbles_rej_edit={} table_cap_final={} rehash_count={}",
        k,
        telemetry.bloom_occ,
        min_bloom_count,
        telemetry.candidates,
        telemetry.retained_v,
        telemetry.retained_e,
        telemetry.c_mode,
        telemetry.valley,
        telemetry.min_edge_sup,
        telemetry.removed_abs,
        telemetry.removed_sub,
        telemetry.removed_strand_bias,
        telemetry.removed_tips,
        c1_telemetry,
        telemetry.seeds_ge1k,
        telemetry.circles,
        telemetry.islands_500_999,
        vmhwm,
        telemetry.bloom_nonzero,
        telemetry.exact_singletons_removed,
        telemetry.noise_fallback.unwrap_or("NONE"),
        telemetry.calib_ok,
        telemetry.calib_vertices,
        pass1_ms,
        pass2_ms,
        graph_ms,
        total_ms,
        telemetry.collapsed_bubbles,
        telemetry.bubbles_rej_depth,
        telemetry.bubbles_rej_ratio,
        telemetry.bubbles_rej_edit,
        telemetry.table_cap_final,
        telemetry.rehash_count,
    );

    // Explicitly release per-k graph structures before returning.
    drop(slot_to_vid);
    drop(visit_marks);
    drop(seen_marks);
    drop(vtable);

    Ok(PerKProcessed {
        telemetry,
        candidates,
        islands,
    })
}

// ---------------------------------------------------------------------------
// Cross-k reconciliation (§2.8)
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct Accepted {
    k: usize,
    seq: Vec<u8>,
    is_circle: bool,
    closure_support: u32,
    start_branch: Option<PackedKey>,
    end_branch: Option<PackedKey>,
}

#[derive(Clone, Copy, Debug)]
struct Occurrence {
    acc_id: u32,
    pos: u32,
    orient: u8,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct DiagKey {
    acc_id: u32,
    dir: u8,
    delta: i64,
}

struct Pending {
    cand: Candidate,
    uid: u64,
}

impl PartialEq for Pending {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Pending {}
impl PartialOrd for Pending {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Pending {
    fn cmp(&self, other: &Self) -> Ordering {
        // BinaryHeap max-heap pops the highest-priority candidate first.
        self.cand
            .k
            .cmp(&other.cand.k)
            .then_with(|| self.cand.seq.len().cmp(&other.cand.seq.len()))
            .then_with(|| other.cand.seq.cmp(&self.cand.seq))
            .then_with(|| other.cand.source_path_id.cmp(&self.cand.source_path_id))
            .then_with(|| other.cand.source_start.cmp(&self.cand.source_start))
            .then_with(|| other.cand.source_end.cmp(&self.cand.source_end))
            .then_with(|| other.uid.cmp(&self.uid))
    }
}

#[inline]
fn comp_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

fn add_accepted(
    accepted: &mut Vec<Accepted>,
    index: &mut FxHashMap<PackedKey, Vec<Occurrence>>,
    cand: Candidate,
) -> Result<()> {
    let acc_id = u32::try_from(accepted.len())
        .context("ResourceLimit: accepted seed count overflows u32")?;
    let seq_len = cand.seq.len();
    ensure!(seq_len >= 127, "seed candidate shorter than 127 bp");
    if cand.is_circle {
        let mut roller = WindowRoller::new(127);
        let mut i = 0usize;
        let count = seq_len + 126;
        while i < count {
            let b = cand.seq[i % seq_len];
            if !is_acgt_ascii(b) {
                roller.reset();
            } else {
                let code = ASCII_TO_2BIT[b as usize];
                if let Some((key, raw_is_rc)) = roller.push(code) {
                    let start = i + 1 - 127;
                    if start < seq_len {
                        let pos = u32::try_from(start)
                            .context("SR/circle occurrence position overflows u32")?;
                        index.entry(key).or_default().push(Occurrence {
                            acc_id,
                            pos,
                            orient: if raw_is_rc { 1 } else { 0 },
                        });
                    }
                }
            }
            i += 1;
        }
    } else {
        let mut roller = WindowRoller::new(127);
        for (i, &b) in cand.seq.iter().enumerate() {
            if !is_acgt_ascii(b) {
                roller.reset();
            } else {
                let code = ASCII_TO_2BIT[b as usize];
                if let Some((key, raw_is_rc)) = roller.push(code) {
                    let start = i + 1 - 127;
                    let pos =
                        u32::try_from(start).context("linear occurrence position overflows u32")?;
                    index.entry(key).or_default().push(Occurrence {
                        acc_id,
                        pos,
                        orient: if raw_is_rc { 1 } else { 0 },
                    });
                }
            }
        }
    }
    accepted.push(Accepted {
        k: cand.k,
        seq: cand.seq,
        is_circle: cand.is_circle,
        closure_support: cand.closure_support,
        start_branch: cand.start_branch,
        end_branch: cand.end_branch,
    });
    Ok(())
}

#[inline]
fn accepted_base(acc: &Accepted, dir: u8, delta: i64, x: usize) -> Option<u8> {
    let l = acc.seq.len();
    if !acc.is_circle {
        let s = x as i64 + delta;
        if s < 0 || s >= l as i64 {
            return None;
        }
        let su = s as usize;
        if dir == 0 {
            Some(acc.seq[su])
        } else {
            Some(comp_base(acc.seq[l - 1 - su]))
        }
    } else {
        let lm = l as i64;
        let s = (x as i64 + delta).rem_euclid(lm) as usize;
        if dir == 0 {
            Some(acc.seq[s])
        } else {
            let idx = (lm - 1 - s as i64).rem_euclid(lm) as usize;
            Some(comp_base(acc.seq[idx]))
        }
    }
}

fn extend_match(
    new_seq: &[u8],
    acc: &Accepted,
    dir: u8,
    delta: i64,
    mut a: usize,
    mut b: usize,
) -> (usize, usize) {
    let n = new_seq.len();
    while a > 0 {
        match accepted_base(acc, dir, delta, a - 1) {
            Some(ch) if ch == new_seq[a - 1] => a -= 1,
            _ => break,
        }
    }
    while b < n {
        match accepted_base(acc, dir, delta, b) {
            Some(ch) if ch == new_seq[b] => b += 1,
            _ => break,
        }
    }
    (a, b)
}

fn subtract_legal_overlap(
    new_cand: &Candidate,
    acc: &Accepted,
    dir: u8,
    delta: i64,
    n0: usize,
    n1: usize,
    forbidden: &mut Vec<(usize, usize)>,
) {
    let mut exempt: Vec<(usize, usize)> = Vec::new();
    if !new_cand.is_circle && !acc.is_circle && new_cand.k == acc.k {
        let k = new_cand.k;
        let ln = new_cand.seq.len();
        let la = acc.seq.len();
        let mut new_fp: Vec<(usize, usize, PackedKey)> = Vec::with_capacity(2);
        if k <= ln {
            if let Some(key) = new_cand.start_branch {
                new_fp.push((0, k, key));
            }
            if let Some(key) = new_cand.end_branch {
                new_fp.push((ln - k, ln, key));
            }
        }
        let mut s_fp: Vec<(usize, usize, PackedKey)> = Vec::with_capacity(2);
        if k <= la {
            if dir == 0 {
                if let Some(key) = acc.start_branch {
                    s_fp.push((0, k, key));
                }
                if let Some(key) = acc.end_branch {
                    s_fp.push((la - k, la, key));
                }
            } else {
                if let Some(key) = acc.end_branch {
                    s_fp.push((0, k, key));
                }
                if let Some(key) = acc.start_branch {
                    s_fp.push((la - k, la, key));
                }
            }
        }
        for &(nf0, nf1, nkey) in new_fp.iter() {
            for &(sf0, sf1, skey) in s_fp.iter() {
                if nkey != skey {
                    continue;
                }
                let map0 = sf0 as i64 - delta;
                let map1 = sf1 as i64 - delta;
                let l_i = (nf0 as i64).max(map0).max(n0 as i64);
                let r_i = (nf1 as i64).min(map1).min(n1 as i64);
                if l_i < r_i {
                    let l = l_i as usize;
                    let r = r_i as usize;
                    if r - l <= k {
                        exempt.push((l, r));
                    }
                }
            }
        }
    }
    if exempt.is_empty() {
        forbidden.push((n0, n1));
        return;
    }
    exempt.sort_unstable();
    let mut merged: Vec<(usize, usize)> = Vec::new();
    for (l, r) in exempt {
        if l >= r {
            continue;
        }
        if let Some(last) = merged.last_mut() {
            if l <= last.1 {
                if r > last.1 {
                    last.1 = r;
                }
                continue;
            }
        }
        merged.push((l, r));
    }
    let mut cur = n0;
    for (el, er) in merged {
        if er <= cur || el >= n1 {
            continue;
        }
        let cut_end = er.min(n1);
        if el > cur {
            forbidden.push((cur, el.min(n1)));
        }
        if cut_end > cur {
            cur = cut_end;
        }
        if cur >= n1 {
            break;
        }
    }
    if cur < n1 {
        forbidden.push((cur, n1));
    }
}

fn make_residual(parent: &Candidate, l: usize, r: usize) -> Candidate {
    let orig_len = parent.seq.len();
    let mut seq = parent.seq[l..r].to_vec();
    let depth_start = l;
    let depth_end = r - parent.k + 1;
    let mut depth = parent.depth[depth_start..depth_end].to_vec();
    let mut sb = if l == 0 { parent.start_branch } else { None };
    let mut eb = if r == orig_len {
        parent.end_branch
    } else {
        None
    };
    let mut source_start = parent.source_start + l;
    let mut source_end = parent.source_start + r;
    let rc = reverse_complement_ascii(&seq);
    if rc < seq {
        seq = rc;
        depth.reverse();
        std::mem::swap(&mut sb, &mut eb);
        let new_start = parent.source_start + (orig_len - r);
        let new_end = parent.source_start + (orig_len - l);
        source_start = new_start;
        source_end = new_end;
    }
    Candidate {
        k: parent.k,
        seq,
        depth,
        c1: parent.c1,
        is_circle: false,
        closure_support: 0,
        start_branch: sb,
        end_branch: eb,
        source_path_id: parent.source_path_id,
        source_start,
        source_end,
    }
}

pub(super) fn reconcile_candidates(
    initial: Vec<Candidate>,
    islands: &mut Vec<SeedRecord>,
) -> Result<Vec<SeedRecord>> {
    let mut heap: BinaryHeap<Pending> = BinaryHeap::with_capacity(initial.len());
    let mut uid_counter: u64 = 0;
    for cand in initial {
        heap.push(Pending {
            cand,
            uid: uid_counter,
        });
        uid_counter += 1;
    }
    let mut accepted: Vec<Accepted> = Vec::new();
    let mut occ_index: FxHashMap<PackedKey, Vec<Occurrence>> = FxHashMap::default();
    let mut groups: FxHashMap<DiagKey, Vec<(usize, usize)>> = FxHashMap::default();
    let mut forbidden: Vec<(usize, usize)> = Vec::new();

    while let Some(pending) = heap.pop() {
        let cand = pending.cand;
        if cand.is_circle {
            let seq_len = cand.seq.len();
            let mut roller = WindowRoller::new(127);
            let mut conflict = false;
            for i in 0..(seq_len + 126) {
                let b = cand.seq[i % seq_len];
                if !is_acgt_ascii(b) {
                    roller.reset();
                } else {
                    let code = ASCII_TO_2BIT[b as usize];
                    if let Some((key, _)) = roller.push(code) {
                        let start = i + 1 - 127;
                        if start < seq_len && occ_index.contains_key(&key) {
                            conflict = true;
                            break;
                        }
                    }
                }
            }
            if conflict {
                continue;
            }
            add_accepted(&mut accepted, &mut occ_index, cand)?;
            continue;
        }

        // Linear candidate: collect all exact 127-mer anchor diagonal runs.
        groups.clear();
        forbidden.clear();
        let seq_len = cand.seq.len();
        let mut roller = WindowRoller::new(127);
        for i in 0..seq_len {
            let b = cand.seq[i];
            if !is_acgt_ascii(b) {
                roller.reset();
                continue;
            }
            let code = ASCII_TO_2BIT[b as usize];
            let Some((key, raw_is_rc)) = roller.push(code) else {
                continue;
            };
            let Some(occs) = occ_index.get(&key) else {
                continue;
            };
            let start = i + 1 - 127;
            let new_orient = if raw_is_rc { 1u8 } else { 0u8 };
            for occ in occs.iter() {
                let acc = &accepted[occ.acc_id as usize];
                let dir = new_orient ^ occ.orient;
                let acc_len = acc.seq.len();
                let delta: i64 = if !acc.is_circle {
                    let p_s = if dir == 0 {
                        occ.pos as i64
                    } else {
                        acc_len as i64 - 127 - occ.pos as i64
                    };
                    p_s - start as i64
                } else {
                    let lm = acc_len as i64;
                    let p_s = if dir == 0 {
                        occ.pos as i64
                    } else {
                        (lm - 127 - occ.pos as i64).rem_euclid(lm)
                    };
                    (p_s - start as i64).rem_euclid(lm)
                };
                let dkey = DiagKey {
                    acc_id: occ.acc_id,
                    dir,
                    delta,
                };
                let entry = groups.entry(dkey).or_default();
                if let Some(last) = entry.last_mut() {
                    if start <= last.1 {
                        if start + 127 > last.1 {
                            last.1 = start + 127;
                        }
                        continue;
                    }
                }
                entry.push((start, start + 127));
            }
        }

        for (dkey, runs) in groups.iter() {
            let acc = &accepted[dkey.acc_id as usize];
            for &(a, b) in runs.iter() {
                let (n0, n1) = extend_match(&cand.seq, acc, dkey.dir, dkey.delta, a, b);
                subtract_legal_overlap(&cand, acc, dkey.dir, dkey.delta, n0, n1, &mut forbidden);
            }
        }

        if forbidden.is_empty() {
            add_accepted(&mut accepted, &mut occ_index, cand)?;
            continue;
        }

        forbidden.sort_unstable_by_key(|&(a, b)| (a, b));
        let mut merged: Vec<(usize, usize)> = Vec::new();
        for (a, b) in forbidden.drain(..) {
            if a >= b {
                continue;
            }
            if let Some(last) = merged.last_mut() {
                if a <= last.1 {
                    if b > last.1 {
                        last.1 = b;
                    }
                    continue;
                }
            }
            merged.push((a, b));
        }

        // Residual components of [0, L) \ union(forbidden).
        let mut residuals: Vec<(usize, usize)> = Vec::new();
        let mut cursor = 0usize;
        for (a, b) in merged.into_iter() {
            let a = a.min(seq_len);
            let b = b.min(seq_len);
            if a > cursor {
                residuals.push((cursor, a));
            }
            if b > cursor {
                cursor = b;
            }
            if cursor >= seq_len {
                break;
            }
        }
        if cursor < seq_len {
            residuals.push((cursor, seq_len));
        }

        for (l, r) in residuals {
            let rlen = r.saturating_sub(l);
            if rlen < MIN_ISLAND_LEN || rlen < cand.k {
                continue;
            }
            let rcand = make_residual(&cand, l, r);
            let clen = rcand.seq.len();
            if !canonical_kmers_unique(&rcand.seq, rcand.k) {
                continue;
            }
            if clen >= MIN_SEED_LEN {
                if linear_admission(clen, &rcand.depth, rcand.k, rcand.c1, MIN_SEED_LEN) {
                    heap.push(Pending {
                        cand: rcand,
                        uid: uid_counter,
                    });
                    uid_counter += 1;
                }
            } else if clen >= MIN_ISLAND_LEN
                && linear_admission(clen, &rcand.depth, rcand.k, rcand.c1, MIN_ISLAND_LEN)
            {
                islands.push(SeedRecord {
                    seq: rcand.seq,
                    is_circular: false,
                    source_k: rcand.k,
                    closure_support: 0,
                });
            }
        }
    }

    let mut out = Vec::with_capacity(accepted.len());
    for acc in accepted {
        out.push(SeedRecord {
            seq: acc.seq,
            is_circular: acc.is_circle,
            source_k: acc.k,
            closure_support: acc.closure_support,
        });
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
