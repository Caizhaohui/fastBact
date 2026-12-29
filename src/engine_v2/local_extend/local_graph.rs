use super::*;

// Local micro-graph
// ---------------------------------------------------------------------------

const MAP_ENTRY_BYTES: usize = (std::mem::size_of::<(Kmer9, u32)>() + 16) * 2;
const SET_ENTRY_BYTES: usize = (std::mem::size_of::<Kmer9>() + 16) * 2;

/// P1-04 explicit hash-table growth projection.  When inserting a new key
/// crosses the 7/8 growth threshold (or the table is still unallocated), the
/// projected capacity is the rehash target `(capacity * 2).max(next_len)`;
/// otherwise it is the existing `max(next_len, capacity)`.
#[inline]
fn projected_hash_capacity(len: usize, capacity: usize, is_new: bool) -> usize {
    let next_len = len.saturating_add(usize::from(is_new));
    if capacity == 0 || next_len > capacity.saturating_mul(7) / 8 {
        capacity.saturating_mul(2).max(next_len)
    } else {
        next_len.max(capacity)
    }
}

pub(super) struct LocalGraph {
    pub(super) k: usize,
    pub(super) transitions: FxHashMap<Kmer9, u32>,
    anchored_transitions: FxHashMap<Kmer9, u32>,
    pub(super) vertices: FxHashSet<Kmer9>,
    pub(super) saw_transition_window: bool,
}

impl LocalGraph {
    pub(super) fn accounted_bytes(&self) -> usize {
        self.transitions
            .len()
            .saturating_mul(MAP_ENTRY_BYTES)
            .saturating_add(
                self.anchored_transitions
                    .len()
                    .saturating_mul(MAP_ENTRY_BYTES),
            )
            .saturating_add(self.vertices.len().saturating_mul(SET_ENTRY_BYTES))
    }
}

pub(super) fn build_local_graph(
    k: usize,
    task: &TaskRuntime,
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    cfg: &LocalExtensionConfig,
    remaining_arena_budget: usize,
) -> Result<LocalGraph, StopReason> {
    let mut transitions: FxHashMap<Kmer9, u32> = FxHashMap::default();
    let mut anchored_transitions: FxHashMap<Kmer9, u32> = FxHashMap::default();
    let mut vertices: FxHashSet<Kmer9> = FxHashSet::default();
    let mut saw_transition_window = false;
    let mut seq_bufs: [Vec<u8>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut pair_trans: FxHashSet<Kmer9> = FxHashSet::default();
    let mut pair_anchored_trans: FxHashSet<Kmer9> = FxHashSet::default();
    let mut pair_verts: FxHashSet<Kmer9> = FxHashSet::default();
    // P1-04: explicit rehash-capacity arena accounting across all six
    // containers.  `projected` receives projected capacities (entries) after
    // the prospective insert, so crossing the 7/8 growth threshold charges
    // `(capacity * 2).max(next_len)` BEFORE `insert` can trigger reallocation.
    let projected = |transitions_cap: usize,
                     anchored_cap: usize,
                     vertices_cap: usize,
                     p_t_cap: usize,
                     p_a_cap: usize,
                     p_v_cap: usize|
     -> usize {
        transitions_cap
            .saturating_mul(MAP_ENTRY_BYTES)
            .saturating_add(anchored_cap.saturating_mul(MAP_ENTRY_BYTES))
            .saturating_add(vertices_cap.saturating_mul(SET_ENTRY_BYTES))
            .saturating_add(
                p_t_cap
                    .saturating_add(p_a_cap)
                    .saturating_add(p_v_cap)
                    .saturating_mul(SET_ENTRY_BYTES),
            )
    };
    for &pair_id in task.recruited_pairs.iter() {
        pair_trans.clear();
        pair_anchored_trans.clear();
        pair_verts.clear();
        let mut records: [Option<RecordKey>; 3] = [None, None, None];
        let ord0 = pair_id.saturating_mul(2);
        if (ord0 as usize) < pe.mate_count() {
            records[0] = Some(RecordKey::Pe(ord0));
        }
        if ((ord0 + 1) as usize) < pe.mate_count() {
            records[1] = Some(RecordKey::Pe(ord0 + 1));
        }
        if let Some(sr_ord) = sr.sr_ord_for_pair(pair_id) {
            records[2] = Some(RecordKey::Sr(sr_ord));
        }
        for i in 0..3 {
            if let Some(rec) = records[i] {
                decode_record_into(rec, pe, sr, &mut seq_bufs[i]);
            } else {
                seq_bufs[i].clear();
            }
        }
        // P1-01: crediting provenance is per record and was classified once at
        // pair admission: PE partner mates are credited together iff at least
        // one PE mate individually passed the inward unique-flank check; the
        // SR record is credited only when the SR itself individually passed
        // the non-inward check.
        let (pe_anchor_present, sr_anchor_present) = task
            .anchored_pairs
            .get(&pair_id)
            .copied()
            .unwrap_or((false, false));
        for i in 0..3 {
            let Some(rec) = records[i] else {
                continue;
            };
            let credit_anchor = match rec {
                RecordKey::Pe(_) => pe_anchor_present,
                RecordKey::Sr(_) => sr_anchor_present,
            };
            let seq = &seq_bufs[i];
            let mut scan_over_budget = false;
            scan_canonical_kmer9(seq, k + 1, |_, key, _| {
                if scan_over_budget {
                    return;
                }
                saw_transition_window = true;
                let is_new = !pair_trans.contains(&key);
                let proj = projected(
                    projected_hash_capacity(transitions.len(), transitions.capacity(), false),
                    projected_hash_capacity(
                        anchored_transitions.len(),
                        anchored_transitions.capacity(),
                        false,
                    ),
                    projected_hash_capacity(vertices.len(), vertices.capacity(), false),
                    projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), is_new),
                    projected_hash_capacity(
                        pair_anchored_trans.len(),
                        pair_anchored_trans.capacity(),
                        false,
                    ),
                    projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), false),
                );
                if proj > remaining_arena_budget {
                    scan_over_budget = true;
                    return;
                }
                pair_trans.insert(key);
                if credit_anchor {
                    let is_new = !pair_anchored_trans.contains(&key);
                    let proj = projected(
                        projected_hash_capacity(transitions.len(), transitions.capacity(), false),
                        projected_hash_capacity(
                            anchored_transitions.len(),
                            anchored_transitions.capacity(),
                            false,
                        ),
                        projected_hash_capacity(vertices.len(), vertices.capacity(), false),
                        projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), false),
                        projected_hash_capacity(
                            pair_anchored_trans.len(),
                            pair_anchored_trans.capacity(),
                            is_new,
                        ),
                        projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), false),
                    );
                    if proj > remaining_arena_budget {
                        scan_over_budget = true;
                        return;
                    }
                    pair_anchored_trans.insert(key);
                }
            });
            if scan_over_budget {
                return Err(StopReason::ScratchLimit);
            }
            let mut verts_over_budget = false;
            scan_canonical_kmer9(seq, k, |_, key, _| {
                if verts_over_budget {
                    return;
                }
                let is_new = !pair_verts.contains(&key);
                let proj = projected(
                    projected_hash_capacity(transitions.len(), transitions.capacity(), false),
                    projected_hash_capacity(
                        anchored_transitions.len(),
                        anchored_transitions.capacity(),
                        false,
                    ),
                    projected_hash_capacity(vertices.len(), vertices.capacity(), false),
                    projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), false),
                    projected_hash_capacity(
                        pair_anchored_trans.len(),
                        pair_anchored_trans.capacity(),
                        false,
                    ),
                    projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), is_new),
                );
                if proj > remaining_arena_budget {
                    verts_over_budget = true;
                    return;
                }
                pair_verts.insert(key);
            });
            if verts_over_budget {
                return Err(StopReason::ScratchLimit);
            }
        }
        for &key in pair_trans.iter() {
            let is_new = !transitions.contains_key(&key);
            let proj = projected(
                projected_hash_capacity(transitions.len(), transitions.capacity(), is_new),
                projected_hash_capacity(
                    anchored_transitions.len(),
                    anchored_transitions.capacity(),
                    false,
                ),
                projected_hash_capacity(vertices.len(), vertices.capacity(), false),
                projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), false),
                projected_hash_capacity(
                    pair_anchored_trans.len(),
                    pair_anchored_trans.capacity(),
                    false,
                ),
                projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), false),
            );
            if proj > remaining_arena_budget {
                return Err(StopReason::ScratchLimit);
            }
            let entry = transitions.entry(key).or_insert(0u32);
            *entry = entry.saturating_add(1);
            if transitions.len() > cfg.max_transitions {
                return Err(StopReason::GraphLimit);
            }
        }
        for &key in pair_anchored_trans.iter() {
            let is_new = !anchored_transitions.contains_key(&key);
            let proj = projected(
                projected_hash_capacity(transitions.len(), transitions.capacity(), false),
                projected_hash_capacity(
                    anchored_transitions.len(),
                    anchored_transitions.capacity(),
                    is_new,
                ),
                projected_hash_capacity(vertices.len(), vertices.capacity(), false),
                projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), false),
                projected_hash_capacity(
                    pair_anchored_trans.len(),
                    pair_anchored_trans.capacity(),
                    false,
                ),
                projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), false),
            );
            if proj > remaining_arena_budget {
                return Err(StopReason::ScratchLimit);
            }
            let entry = anchored_transitions.entry(key).or_insert(0u32);
            *entry = entry.saturating_add(1);
        }
        for &key in pair_verts.iter() {
            let is_new = !vertices.contains(&key);
            let proj = projected(
                projected_hash_capacity(transitions.len(), transitions.capacity(), false),
                projected_hash_capacity(
                    anchored_transitions.len(),
                    anchored_transitions.capacity(),
                    false,
                ),
                projected_hash_capacity(vertices.len(), vertices.capacity(), is_new),
                projected_hash_capacity(pair_trans.len(), pair_trans.capacity(), false),
                projected_hash_capacity(
                    pair_anchored_trans.len(),
                    pair_anchored_trans.capacity(),
                    false,
                ),
                projected_hash_capacity(pair_verts.len(), pair_verts.capacity(), false),
            );
            if proj > remaining_arena_budget {
                return Err(StopReason::ScratchLimit);
            }
            vertices.insert(key);
            if vertices.len() > cfg.max_vertices {
                return Err(StopReason::GraphLimit);
            }
        }
    }
    Ok(LocalGraph {
        k,
        transitions,
        anchored_transitions,
        vertices,
        saw_transition_window,
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum EvalState {
    Empty,
    One(u8),
    Multiple(usize),
}

/// Relative branch-noise suppression predicate (§4.3):
/// `s_main >= 20 && s_err <= max(1, floor(0.03 * s_main))`.
#[inline]
pub fn suppressed_by_relative_noise(support: u32, s_main: u32) -> bool {
    if s_main < 20 {
        return false;
    }
    let floor = ((s_main as u64 * 3) / 100).max(1) as u32;
    support <= floor
}

pub(super) fn surviving_transitions(graph: &LocalGraph, suffix: &Kmer9) -> ([(u8, u32); 4], usize) {
    let k = graph.k;
    let mut supported: [(u8, u32); 4] = [(0, 0); 4];
    let mut count = 0usize;
    let mut s_main = 0u32;
    for base in 0..4u8 {
        let mut full = *suffix;
        full.push_base(base, k + 1);
        let (canon, _) = full.canonicalize(k + 1);
        let sup = graph.transitions.get(&canon).copied().unwrap_or(0);
        if sup >= 2 {
            supported[count] = (base, sup);
            count += 1;
            if sup > s_main {
                s_main = sup;
            }
        }
    }
    let mut surviving: [(u8, u32); 4] = [(0, 0); 4];
    let mut ns = 0usize;
    for i in 0..count {
        let (base, sup) = supported[i];
        if suppressed_by_relative_noise(sup, s_main) {
            continue;
        }
        surviving[ns] = (base, sup);
        ns += 1;
    }
    (surviving, ns)
}

pub(super) fn evaluate_transitions(graph: &LocalGraph, suffix: &Kmer9) -> EvalState {
    let (surviving, ns) = surviving_transitions(graph, suffix);
    if ns == 0 {
        EvalState::Empty
    } else if ns == 1 {
        EvalState::One(surviving[0].0)
    } else {
        EvalState::Multiple(ns)
    }
}

pub(super) fn anchored_transition_support(graph: &LocalGraph, suffix: &Kmer9, base: u8) -> u32 {
    let mut full = *suffix;
    full.push_base(base, graph.k + 1);
    let (canon, _) = full.canonicalize(graph.k + 1);
    graph.anchored_transitions.get(&canon).copied().unwrap_or(0)
}

pub(super) fn suffix_kmer(seq: &[u8], k: usize) -> Option<Kmer9> {
    if seq.len() < k {
        return None;
    }
    Kmer9::from_ascii(&seq[seq.len() - k..], k)
}

pub(super) fn vertex_observed(graph: &LocalGraph, seq: &[u8]) -> bool {
    let Some(raw) = suffix_kmer(seq, graph.k) else {
        return false;
    };
    let (canon, _) = raw.canonicalize(graph.k);
    graph.vertices.contains(&canon)
}

// ---------------------------------------------------------------------------
