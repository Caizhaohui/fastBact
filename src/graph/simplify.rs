//! Graph simplification: tip clipping, careful bulge popping, erroneous-connection
//! removal, isolated-edge removal, relative dead-end filtering, and recompaction.

use crate::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge, ResolverLifecycleState};
use std::collections::{BTreeMap, BTreeSet};

/// Computes Levenshtein edit distance using Myers bit-parallel algorithm for small strings,
/// or standard dynamic programming.
pub fn edit_distance(s1: &[u8], s2: &[u8]) -> usize {
    let m = s1.len();
    let n = s2.len();
    if m == 0 {
        return n;
    }
    if n == 0 {
        return m;
    }

    if m <= 64 {
        // Fast Myers bit-parallel algorithm
        let mut peq = [0u64; 256];
        for (i, &b) in s1.iter().enumerate() {
            peq[b as usize] |= 1u64 << i;
        }

        let mut pv = !0u64;
        let mut mv = 0u64;
        let mut score = m;

        for &b in s2 {
            let eq = peq[b as usize];
            let xv = eq | mv;
            let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;

            let mut ph = mv | !(xh | pv);
            let mut mh = pv & xh;

            if (ph >> (m - 1)) & 1 == 1 {
                score += 1;
            }
            if (mh >> (m - 1)) & 1 == 1 {
                score -= 1;
            }

            ph = (ph << 1) | 1;
            mh <<= 1;

            pv = mh | !(xv | ph);
            mv = ph & xv;
        }
        score
    } else {
        // Space-efficient 2-row DP for strings
        let (short, long) = if m <= n { (s1, s2) } else { (s2, s1) };
        let mut prev: Vec<usize> = (0..=short.len()).collect();
        let mut curr = vec![0; short.len() + 1];

        for (i, &b_long) in long.iter().enumerate() {
            curr[0] = i + 1;
            for (j, &b_short) in short.iter().enumerate() {
                let cost = if b_long == b_short { 0 } else { 1 };
                curr[j + 1] = (prev[j + 1] + 1).min(curr[j] + 1).min(prev[j] + cost);
            }
            std::mem::swap(&mut prev, &mut curr);
        }
        prev[short.len()]
    }
}

/// Simplifies the cDBG graph using iterative passes of:
/// 1. Tip clipping: dead-end paths shorter than 2*k with significantly higher alternative coverage.
/// 2. Bubble popping: alternative paths between branching points with >= 90% sequence similarity.
/// Parameters for one simplification entry.
///
/// `SimplifyParams::legacy` reproduces the pre-isolate cycle. `SimplifyParams::isolate`
/// enables the careful bulge guard, sibling tip test, erroneous connections, isolated
/// edges, and the relative dead-end filter.
#[derive(Clone, Debug)]
pub struct SimplifyParams {
    pub read_length: u32,
    pub solid_floor: f32,
    pub tip_relative_coverage: f32,
    pub tip_short_coefficient: f32,
    pub bulge_coverage_ratio: f32,
    pub bulge_min_similarity: f64,
    pub ec_flank_ratio: f32,
    pub ier_max_coverage: f32,
    pub ier_min_length_floor: u32,
    pub relative_depth_fraction: f32,
    pub max_iterations: usize,
    pub enable_tip_clip: bool,
    pub enable_bubble_pop: bool,
    pub enable_erroneous_connections: bool,
    pub enable_isolated_edges: bool,
    pub enable_relative_dead_ends: bool,
    pub use_sibling_tip_test: bool,
    /// Coverage guard and both-strand search. Legacy popping leaves this off.
    pub enable_careful_bulge: bool,
    /// Hard cap on erroneous-connection length. Isolate clamps the k=31 tip
    /// expression at 309 bp so later k cannot widen the bound.
    pub max_ec_length: u32,
    /// Hard cap on relative dead-end length. `3 * read_length` clamped to
    /// `[500, 1000]`, so read length 150 admits at most a 500 bp victim.
    /// Longer unitigs are never pruned by this pass.
    pub max_relative_dead_end_len: u32,
}

impl Default for SimplifyParams {
    fn default() -> Self {
        Self::isolate(150, 2.0)
    }
}

impl SimplifyParams {
    /// Isolate / careful defaults. `solid_floor` is 2.0 at k1 and 4.0 at later k.
    pub fn isolate(read_length: u32, solid_floor: f32) -> Self {
        Self {
            read_length,
            solid_floor,
            tip_relative_coverage: 2.0,
            tip_short_coefficient: 3.5,
            bulge_coverage_ratio: 0.5,
            bulge_min_similarity: 0.90,
            ec_flank_ratio: 2.0,
            ier_max_coverage: 2.0,
            ier_min_length_floor: 150,
            relative_depth_fraction: 0.25,
            max_iterations: 10,
            enable_tip_clip: true,
            enable_bubble_pop: true,
            enable_erroneous_connections: true,
            enable_isolated_edges: true,
            enable_relative_dead_ends: true,
            use_sibling_tip_test: true,
            enable_careful_bulge: true,
            max_ec_length: capped_max_ec_length(read_length),
            max_relative_dead_end_len: capped_max_relative_dead_end_len(read_length),
        }
    }

    /// Today's tip length, 3× predecessor test, forward-only unguarded bubble pop.
    /// EC, IER, and the relative filter stay off.
    pub fn legacy(enable_tip_clip: bool, enable_bubble_pop: bool) -> Self {
        Self {
            read_length: 150,
            solid_floor: 2.0,
            tip_relative_coverage: 3.0,
            tip_short_coefficient: 3.5,
            bulge_coverage_ratio: f32::MAX,
            bulge_min_similarity: 0.90,
            ec_flank_ratio: 2.0,
            ier_max_coverage: 2.0,
            ier_min_length_floor: 150,
            relative_depth_fraction: 0.25,
            max_iterations: 10,
            enable_tip_clip,
            enable_bubble_pop,
            enable_erroneous_connections: false,
            enable_isolated_edges: false,
            enable_relative_dead_ends: false,
            use_sibling_tip_test: false,
            enable_careful_bulge: false,
            max_ec_length: capped_max_ec_length(150),
            max_relative_dead_end_len: capped_max_relative_dead_end_len(150),
        }
    }
}

/// Statistics collected during graph simplification.
#[derive(Default, Debug, Clone, PartialEq)]
pub struct SimplifyStats {
    pub deleted_tips_count: usize,
    pub deleted_tips_bp: usize,
    pub popped_bubbles_count: usize,
    pub popped_bubbles_bp: usize,
    pub removed_ec_count: usize,
    pub removed_ec_bp: usize,
    pub removed_isolated_count: usize,
    pub removed_isolated_bp: usize,
    pub removed_relative_dead_ends: usize,
    pub removed_relative_dead_end_bp: usize,
    pub refused_equal_coverage_bubbles: usize,
}

/// Simplifies the cDBG graph using iterative passes of:
/// 1. Tip clipping: dead-end paths shorter than 2*k with significantly higher alternative coverage.
/// 2. Bubble popping: alternative paths between branching points with >= 90% sequence similarity.
/// 3. Re-compacting unbranched 1-in, 1-out paths.
pub fn simplify_graph(graph: &mut CdbgGraph) {
    simplify_graph_custom(graph, true, true);
}

/// Configurable graph simplification with optional tip clipping and bubble popping.
///
/// This wrapper keeps the historical cycle: legacy tip test, unguarded forward-only
/// bubble pop, and recompact. EC, IER, and the relative filter are not enabled.
pub fn simplify_graph_custom(
    graph: &mut CdbgGraph,
    enable_tip_clip: bool,
    enable_bubble_pop: bool,
) -> SimplifyStats {
    let params = SimplifyParams::legacy(enable_tip_clip, enable_bubble_pop);
    simplify_graph_with(graph, &params)
}

/// SPAdes `tip_length(c) = max(ceil(c * min(k, RL/2)), RL)`.
fn tip_length_bound(k: u32, read_length: u32, coefficient: f32) -> u32 {
    let half_read = read_length / 2;
    let base = k.min(half_read);
    let scaled = (coefficient * base as f32).ceil() as u32;
    scaled.max(read_length)
}

/// Isolate EC length: `2 * tip_length(5) - 1`. At k = 31 and RL = 150 this is 309 bp.
fn max_ec_length(k: u32, read_length: u32) -> u32 {
    tip_length_bound(k, read_length, 5.0)
        .saturating_mul(2)
        .saturating_sub(1)
}

/// `(2 * tip_length(5) - 1).min(309)` at k = 31. Later k must not exceed 309 bp.
fn capped_max_ec_length(read_length: u32) -> u32 {
    let max_tip_len = tip_length_bound(31, read_length, 5.0);
    max_tip_len.saturating_mul(2).saturating_sub(1).min(309)
}

/// `(3 * read_length).clamp(500, 1000)`. The `min` keeps the multiply in `u32`.
fn capped_max_relative_dead_end_len(read_length: u32) -> u32 {
    (3 * read_length.min(u32::MAX / 3)).clamp(500, 1000)
}

/// Full simplification cycle.
///
/// `Running` returns immediately. `NeverRun` runs the aggressive cycle selected by
/// `params`. `Completed` and `Failed` keep tip clip, careful-or-legacy bubble popping,
/// and recompact, and skip EC, IER, and the relative dead-end filter. Post-resolve
/// tip clipping stays on the historical predecessor test.
pub fn simplify_graph_with(graph: &mut CdbgGraph, params: &SimplifyParams) -> SimplifyStats {
    let aggressive = match graph.resolver_state() {
        ResolverLifecycleState::Running => return SimplifyStats::default(),
        ResolverLifecycleState::NeverRun => true,
        ResolverLifecycleState::Completed | ResolverLifecycleState::Failed => false,
    };

    let mut stats = SimplifyStats::default();
    let mut changed = true;
    let mut iterations = 0;
    let limit = params.max_iterations;

    while changed && iterations < limit {
        changed = false;
        iterations += 1;

        if params.enable_tip_clip {
            let (tips, bp) = if aggressive && params.use_sibling_tip_test {
                clip_tips_sibling(graph, params)
            } else {
                clip_tips_tracked(graph)
            };
            if tips > 0 {
                stats.deleted_tips_count += tips;
                stats.deleted_tips_bp += bp;
                changed = true;
            }
        }

        if aggressive && params.enable_relative_dead_ends {
            let (n, bp) = filter_relative_dead_ends(graph, params);
            if n > 0 {
                stats.removed_relative_dead_ends += n;
                stats.removed_relative_dead_end_bp += bp;
                changed = true;
            }
        }

        if params.enable_bubble_pop {
            if params.enable_careful_bulge {
                let (bubbles, bp, refused) = pop_bubbles_careful(graph, params);
                stats.refused_equal_coverage_bubbles += refused;
                if bubbles > 0 {
                    stats.popped_bubbles_count += bubbles;
                    stats.popped_bubbles_bp += bp;
                    changed = true;
                }
            } else {
                let (bubbles, bp) = pop_bubbles_tracked(graph);
                if bubbles > 0 {
                    stats.popped_bubbles_count += bubbles;
                    stats.popped_bubbles_bp += bp;
                    changed = true;
                }
            }
        }

        if aggressive && params.enable_erroneous_connections {
            let (n, bp) = remove_erroneous_connections(graph, params);
            if n > 0 {
                stats.removed_ec_count += n;
                stats.removed_ec_bp += bp;
                changed = true;
            }
        }

        if recompact_graph(graph) {
            changed = true;
        }
    }

    if aggressive && params.enable_isolated_edges {
        let (n, bp) = remove_isolated_edges(graph, params);
        stats.removed_isolated_count += n;
        stats.removed_isolated_bp += bp;
    }

    stats
}

/// Tip clip using the same predicate `simplify_graph_with` selects from `params`.
/// Does not consult the resolver lifecycle; the cycle applies that gate itself.
pub fn clip_tips_with_params(graph: &mut CdbgGraph, params: &SimplifyParams) -> (usize, usize) {
    if params.use_sibling_tip_test {
        clip_tips_sibling(graph, params)
    } else {
        clip_tips_tracked(graph)
    }
}

/// Removes dead-end tips (length < 2*k, out-degree 0) if alternative paths exist with coverage >= 4*cov(tip).
pub fn clip_tips(graph: &mut CdbgGraph) -> bool {
    clip_tips_tracked(graph).0 > 0
}

/// Tracked version of clip_tips returning (removed_count, removed_bp).
pub fn clip_tips_tracked(graph: &mut CdbgGraph) -> (usize, usize) {
    let k = graph.k;
    let n = graph.nodes.len();
    let mut tips_to_remove = Vec::new();

    for id in 0..n as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted || node.is_circular {
            continue;
        }

        if node.seq_len < (2 * k) as u32 {
            let fwd_out = node.edges_fwd.len();
            let rev_out = node.edges_rev.len();

            if fwd_out == 0 && rev_out > 0 {
                tips_to_remove.push(id);
            } else if rev_out == 0 && fwd_out > 0 {
                tips_to_remove.push(id);
            }
        }
    }

    if tips_to_remove.is_empty() {
        return (0, 0);
    }

    // Build incoming predecessor lookup map to avoid O(N^2) search
    let mut predecessors: Vec<smallvec::SmallVec<[u32; 4]>> = vec![smallvec::SmallVec::new(); n];
    for u in 0..n as u32 {
        let node = &graph.nodes[u as usize];
        if !node.is_deleted {
            for e in node.edges_fwd.iter().chain(node.edges_rev.iter()) {
                let target_id = e.target.id() as usize;
                if target_id < n && !predecessors[target_id].contains(&u) {
                    predecessors[target_id].push(u);
                }
            }
        }
    }

    let mut removed_count = 0usize;
    let mut removed_bp = 0usize;
    for tip_id in tips_to_remove {
        let tip_cov = graph.nodes[tip_id as usize].kmer_cov;

        let mut has_strong_alternative = false;
        for &pred_id in &predecessors[tip_id as usize] {
            if pred_id != tip_id && !graph.nodes[pred_id as usize].is_deleted {
                let alt_cov = graph.nodes[pred_id as usize].kmer_cov;
                if alt_cov >= 3.0 * tip_cov || tip_cov <= 2.0 {
                    has_strong_alternative = true;
                    break;
                }
            }
        }

        if has_strong_alternative {
            let seq_len = graph.nodes[tip_id as usize].seq_len as usize;
            graph.nodes[tip_id as usize].is_deleted = true;
            for &pred_id in &predecessors[tip_id as usize] {
                let other = &mut graph.nodes[pred_id as usize];
                if !other.is_deleted {
                    other.edges_fwd.retain(|e| e.target.id() != tip_id);
                    other.edges_rev.retain(|e| e.target.id() != tip_id);
                }
            }
            removed_count += 1;
            removed_bp += seq_len;
        }
    }

    (removed_count, removed_bp)
}

/// Identifies and pops bubbles (alternative paths with >= 90% identity).
///
/// Bounded to maximum bubble path length <= 1,000 bp to prevent catastrophic O(M*N)
/// DP on large genomic unitigs.
pub fn pop_bubbles(graph: &mut CdbgGraph) -> bool {
    pop_bubbles_tracked(graph).0 > 0
}

/// Tracked version of pop_bubbles returning (popped_count, popped_bp).
pub fn pop_bubbles_tracked(graph: &mut CdbgGraph) -> (usize, usize) {
    let mut bubbles_to_pop = Vec::new();
    let n = graph.nodes.len() as u32;
    let max_bubble_len = (3 * graph.k).clamp(500, 1000);

    for u in 0..n {
        if graph.nodes[u as usize].is_deleted {
            continue;
        }

        let edges = graph.nodes[u as usize].edges_fwd.clone();
        if edges.len() >= 2 {
            for i in 0..edges.len() {
                for j in i + 1..edges.len() {
                    let target_i = edges[i].target;
                    let target_j = edges[j].target;

                    if target_i.id() == target_j.id()
                        || graph.nodes[target_i.id() as usize].is_deleted
                        || graph.nodes[target_j.id() as usize].is_deleted
                    {
                        continue;
                    }

                    // Strict length boundary: bubbles are small sequencing errors (< 1 kb)
                    let len_i = graph.nodes[target_i.id() as usize].seq_len as usize;
                    let len_j = graph.nodes[target_j.id() as usize].seq_len as usize;
                    if len_i > max_bubble_len || len_j > max_bubble_len {
                        continue;
                    }

                    let max_len = len_i.max(len_j);
                    if max_len == 0 {
                        continue;
                    }
                    let len_diff = (len_i as isize - len_j as isize).unsigned_abs();
                    if len_diff > (max_len / 10).max(2) {
                        continue;
                    }

                    let succs_i = graph.nodes[target_i.id() as usize]
                        .edges(target_i.is_rc())
                        .clone();
                    let succs_j = graph.nodes[target_j.id() as usize]
                        .edges(target_j.is_rc())
                        .clone();

                    for si in &succs_i {
                        for sj in &succs_j {
                            if si.target == sj.target {
                                let seq_i = graph.get_stranded_seq(target_i);
                                let seq_j = graph.get_stranded_seq(target_j);

                                let dist = edit_distance(&seq_i, &seq_j);
                                let similarity = 1.0 - (dist as f64) / (max_len as f64);

                                if similarity >= 0.90 {
                                    let cov_i = graph.nodes[target_i.id() as usize].kmer_cov;
                                    let cov_j = graph.nodes[target_j.id() as usize].kmer_cov;

                                    let (keep, del) = if cov_i >= cov_j {
                                        (target_i, target_j)
                                    } else {
                                        (target_j, target_i)
                                    };
                                    bubbles_to_pop.push((keep, del));
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if bubbles_to_pop.is_empty() {
        return (0, 0);
    }

    let mut popped_count = 0usize;
    let mut popped_bp = 0usize;
    for (keep_target, del_target) in bubbles_to_pop {
        if graph.nodes[del_target.id() as usize].is_deleted {
            continue;
        }

        let seq_len = graph.nodes[del_target.id() as usize].seq_len as usize;
        graph.nodes[del_target.id() as usize].is_deleted = true;
        let added_cov = graph.nodes[del_target.id() as usize].kmer_cov;
        graph.nodes[keep_target.id() as usize].kmer_cov += added_cov;

        for other in graph.nodes.iter_mut() {
            other.edges_fwd.retain(|e| e.target.id() != del_target.id());
            other.edges_rev.retain(|e| e.target.id() != del_target.id());
        }
        popped_count += 1;
        popped_bp += seq_len;
    }

    (popped_count, popped_bp)
}

fn delete_node(graph: &mut CdbgGraph, id: u32) -> usize {
    let node = &mut graph.nodes[id as usize];
    if node.is_deleted {
        return 0;
    }
    let bp = node.seq_len as usize;
    node.is_deleted = true;
    node.edges_fwd.clear();
    node.edges_rev.clear();
    strip_edges_to(graph, id);
    bp
}

fn strip_edges_to(graph: &mut CdbgGraph, id: u32) {
    for node in graph.nodes.iter_mut() {
        node.edges_fwd.retain(|e| e.target.id() != id);
        node.edges_rev.retain(|e| e.target.id() != id);
    }
}

fn drop_edges_into_deleted(graph: &mut CdbgGraph) {
    let deleted: Vec<bool> = graph.nodes.iter().map(|n| n.is_deleted).collect();
    for node in graph.nodes.iter_mut() {
        node.edges_fwd.retain(|e| {
            let idx = e.target.id() as usize;
            idx >= deleted.len() || !deleted[idx]
        });
        node.edges_rev.retain(|e| {
            let idx = e.target.id() as usize;
            idx >= deleted.len() || !deleted[idx]
        });
    }
}

/// Sibling tip test. A tip is deleted only when another continuation out of the
/// same predecessor side is at least `tip_relative_coverage` times deeper.
fn clip_tips_sibling(graph: &mut CdbgGraph, params: &SimplifyParams) -> (usize, usize) {
    let n = graph.nodes.len();
    let cap = tip_length_bound(
        graph.k as u32,
        params.read_length,
        params.tip_short_coefficient,
    );
    let mut predecessors: Vec<Vec<u32>> = vec![Vec::new(); n];
    for u in 0..n as u32 {
        let node = &graph.nodes[u as usize];
        if node.is_deleted {
            continue;
        }
        for e in node.edges_fwd.iter().chain(node.edges_rev.iter()) {
            let target_id = e.target.id() as usize;
            if target_id < n && !predecessors[target_id].contains(&u) {
                predecessors[target_id].push(u);
            }
        }
    }

    let mut tips = Vec::new();
    for id in 0..n as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted || node.is_circular || node.seq_len > cap {
            continue;
        }
        let fwd_empty = node.edges_fwd.is_empty();
        let rev_empty = node.edges_rev.is_empty();
        if fwd_empty == rev_empty {
            continue;
        }
        let tip_cov = node.kmer_cov;
        let mut remove = false;
        for &pred_id in &predecessors[id as usize] {
            if pred_id == id || graph.nodes[pred_id as usize].is_deleted {
                continue;
            }
            if let Some(alt) = max_sibling_cov(graph, pred_id, id) {
                if tip_cov * params.tip_relative_coverage < alt {
                    remove = true;
                    break;
                }
            }
        }
        if remove {
            tips.push(id);
        }
    }
    tips.sort_unstable();
    tips.dedup();

    let mut removed = 0usize;
    let mut removed_bp = 0usize;
    for tip_id in tips {
        let bp = delete_node(graph, tip_id);
        if bp > 0 || graph.nodes[tip_id as usize].is_deleted {
            // delete_node returns 0 only when the node was already deleted.
            if bp > 0 {
                removed += 1;
                removed_bp += bp;
            }
        }
    }
    (removed, removed_bp)
}

fn max_sibling_cov(graph: &CdbgGraph, pred_id: u32, tip_id: u32) -> Option<f32> {
    let pred = &graph.nodes[pred_id as usize];
    let mut best: Option<f32> = None;
    for side in [&pred.edges_fwd, &pred.edges_rev] {
        if !side.iter().any(|e| e.target.id() == tip_id) {
            continue;
        }
        for edge in side {
            let sid = edge.target.id();
            if sid == tip_id || sid as usize >= graph.nodes.len() {
                continue;
            }
            if graph.nodes[sid as usize].is_deleted {
                continue;
            }
            let cov = graph.nodes[sid as usize].kmer_cov;
            best = Some(best.map_or(cov, |prev| prev.max(cov)));
        }
    }
    best
}

/// Careful bulge popper. The lower arm is deleted only when its coverage is
/// strictly below `bulge_coverage_ratio` times the survivor and both arms are
/// exclusive. Forks on `edges_fwd` and `edges_rev` are both searched.
/// Near-equal arms that pass the similarity test increment the refusal count.
fn pop_bubbles_careful(graph: &mut CdbgGraph, params: &SimplifyParams) -> (usize, usize, usize) {
    let n = graph.nodes.len() as u32;
    let max_bubble_len = (3 * graph.k).clamp(500, 1000);
    let mut planned: BTreeMap<u32, u32> = BTreeMap::new();
    let mut refused_pairs: BTreeSet<(u32, u32)> = BTreeSet::new();

    for u in 0..n {
        if graph.nodes[u as usize].is_deleted {
            continue;
        }
        for side_is_rc in [false, true] {
            let edges = graph.nodes[u as usize].edges(side_is_rc).clone();
            if edges.len() < 2 {
                continue;
            }
            for i in 0..edges.len() {
                for j in (i + 1)..edges.len() {
                    let target_i = edges[i].target;
                    let target_j = edges[j].target;
                    if target_i.id() == target_j.id()
                        || target_i.id() as usize >= graph.nodes.len()
                        || target_j.id() as usize >= graph.nodes.len()
                        || graph.nodes[target_i.id() as usize].is_deleted
                        || graph.nodes[target_j.id() as usize].is_deleted
                    {
                        continue;
                    }

                    let len_i = graph.nodes[target_i.id() as usize].seq_len as usize;
                    let len_j = graph.nodes[target_j.id() as usize].seq_len as usize;
                    if len_i > max_bubble_len || len_j > max_bubble_len {
                        continue;
                    }
                    let max_len = len_i.max(len_j);
                    if max_len == 0 {
                        continue;
                    }
                    let len_diff = (len_i as isize - len_j as isize).unsigned_abs();
                    if len_diff > (max_len / 10).max(2) {
                        continue;
                    }

                    let succs_i = graph.nodes[target_i.id() as usize]
                        .edges(target_i.is_rc())
                        .clone();
                    let succs_j = graph.nodes[target_j.id() as usize]
                        .edges(target_j.is_rc())
                        .clone();
                    let mut similar_enough = false;
                    let mut shares_successor = false;
                    for si in &succs_i {
                        for sj in &succs_j {
                            if si.target != sj.target {
                                continue;
                            }
                            shares_successor = true;
                            let seq_i = graph.get_stranded_seq(target_i);
                            let seq_j = graph.get_stranded_seq(target_j);
                            let dist = edit_distance(&seq_i, &seq_j);
                            let similarity = 1.0 - (dist as f64) / (max_len as f64);
                            if similarity >= params.bulge_min_similarity {
                                similar_enough = true;
                            }
                        }
                    }
                    if !shares_successor || !similar_enough {
                        continue;
                    }

                    let cov_i = graph.nodes[target_i.id() as usize].kmer_cov;
                    let cov_j = graph.nodes[target_j.id() as usize].kmer_cov;
                    let (keep, del, low, high) = if cov_i >= cov_j {
                        (target_i, target_j, cov_j, cov_i)
                    } else {
                        (target_j, target_i, cov_i, cov_j)
                    };
                    if low >= params.bulge_coverage_ratio * high {
                        let lo = del.id().min(keep.id());
                        let hi = del.id().max(keep.id());
                        refused_pairs.insert((lo, hi));
                        continue;
                    }
                    let successor = shared_successor(graph, target_i, target_j);
                    let Some(successor) = successor else {
                        continue;
                    };
                    if !arm_is_exclusive(graph, u, target_i, successor)
                        || !arm_is_exclusive(graph, u, target_j, successor)
                    {
                        continue;
                    }
                    planned.entry(del.id()).or_insert(keep.id());
                }
            }
        }
    }

    let mut popped_count = 0usize;
    let mut popped_bp = 0usize;
    for (del_id, keep_id) in planned {
        if graph.nodes[del_id as usize].is_deleted || graph.nodes[keep_id as usize].is_deleted {
            continue;
        }
        let added = graph.nodes[del_id as usize].kmer_cov;
        graph.nodes[keep_id as usize].kmer_cov += added;
        let bp = delete_node(graph, del_id);
        if bp > 0 {
            popped_count += 1;
            popped_bp += bp;
        }
    }
    (popped_count, popped_bp, refused_pairs.len())
}

fn shared_successor(
    graph: &CdbgGraph,
    left: DirUnitigId,
    right: DirUnitigId,
) -> Option<DirUnitigId> {
    let left_edges = graph.nodes[left.id() as usize].edges(left.is_rc());
    let right_edges = graph.nodes[right.id() as usize].edges(right.is_rc());
    for le in left_edges {
        for re in right_edges {
            if le.target == re.target {
                return Some(le.target);
            }
        }
    }
    None
}

/// An arm is exclusive when the traversed side is only the shared successor and
/// the only other node that points at the arm is the fork.
///
/// The successor's bidirected twin also targets the arm, so a raw in-degree count
/// is 2 on every real bubble. That twin is the outgoing edge, not a second entry.
fn arm_is_exclusive(
    graph: &CdbgGraph,
    fork_id: u32,
    arm: DirUnitigId,
    successor: DirUnitigId,
) -> bool {
    let node = &graph.nodes[arm.id() as usize];
    if node.is_deleted || node.is_circular {
        return false;
    }
    let traversed = node.edges(arm.is_rc());
    if traversed.len() != 1 || traversed[0].target != successor {
        return false;
    }
    let opposite = node.edges(!arm.is_rc());
    if opposite.len() != 1 || opposite[0].target.id() != fork_id {
        return false;
    }

    let mut external = BTreeSet::new();
    for (src, other) in graph.nodes.iter().enumerate() {
        if other.is_deleted {
            continue;
        }
        let src = src as u32;
        if src == arm.id() || src == successor.id() {
            continue;
        }
        let points = other
            .edges_fwd
            .iter()
            .chain(other.edges_rev.iter())
            .any(|e| e.target.id() == arm.id());
        if points {
            external.insert(src);
        }
    }
    external.len() == 1 && external.contains(&fork_id)
}

/// Delete a short, solid-floor bridge between two flanks that are each at least
/// `ec_flank_ratio` times deeper. Does not write an edge between the flanks.
pub fn remove_erroneous_connections(
    graph: &mut CdbgGraph,
    params: &SimplifyParams,
) -> (usize, usize) {
    let n = graph.nodes.len();
    let dynamic_limit = max_ec_length(graph.k as u32, params.read_length);
    let mut victims = Vec::new();

    for id in 0..n as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted || node.is_circular {
            continue;
        }
        if node.kmer_cov > params.solid_floor
            || node.seq_len > params.max_ec_length
            || node.seq_len > dynamic_limit
        {
            continue;
        }
        if node.edges_fwd.len() != 1 || node.edges_rev.len() != 1 {
            continue;
        }
        let succ = node.edges_fwd[0].target.id();
        let pred = node.edges_rev[0].target.id();
        if pred == succ || pred == id || succ == id {
            continue;
        }
        if pred as usize >= n || succ as usize >= n {
            continue;
        }
        let pred_node = &graph.nodes[pred as usize];
        let succ_node = &graph.nodes[succ as usize];
        if pred_node.is_deleted || succ_node.is_deleted {
            continue;
        }
        let floor = params.ec_flank_ratio * node.kmer_cov;
        if pred_node.kmer_cov < floor || succ_node.kmer_cov < floor {
            continue;
        }
        victims.push(id);
    }

    victims.sort_unstable();
    victims.dedup();
    let mut removed = 0usize;
    let mut removed_bp = 0usize;
    for id in victims {
        let bp = delete_node(graph, id);
        if bp > 0 {
            removed += 1;
            removed_bp += bp;
        }
    }
    (removed, removed_bp)
}

/// Post-cycle junk filter. Drops edges into already deleted nodes, then deletes
/// a non-circular node with no remaining edge, coverage at most `ier_max_coverage`,
/// and length at most `max(ier_min_length_floor, read_length)`.
pub fn remove_isolated_edges(graph: &mut CdbgGraph, params: &SimplifyParams) -> (usize, usize) {
    drop_edges_into_deleted(graph);
    let cap = params.ier_min_length_floor.max(params.read_length);
    let mut victims = Vec::new();
    for (id, node) in graph.nodes.iter().enumerate() {
        if node.is_deleted || node.is_circular {
            continue;
        }
        if !node.edges_fwd.is_empty() || !node.edges_rev.is_empty() {
            continue;
        }
        if node.kmer_cov > params.ier_max_coverage || node.seq_len > cap {
            continue;
        }
        victims.push(id as u32);
    }
    victims.sort_unstable();
    let mut removed = 0usize;
    let mut removed_bp = 0usize;
    for id in victims {
        let bp = delete_node(graph, id);
        if bp > 0 {
            removed += 1;
            removed_bp += bp;
        }
    }
    (removed, removed_bp)
}

/// Delete non-circular unitigs below `relative_depth_fraction` times the
/// base-weighted median depth of the ten longest unitigs, when the unitig is
/// already a dead end or deleting it does not increase the dead-end count.
/// Fewer than ten non-circular unitigs disables the pass.
pub fn filter_relative_dead_ends(graph: &mut CdbgGraph, params: &SimplifyParams) -> (usize, usize) {
    let Some(depth) = chromosomal_depth(graph) else {
        return (0, 0);
    };
    let cutoff = params.relative_depth_fraction * depth;
    let emptying = sides_emptied_by_deletion(graph);

    let mut victims = Vec::new();
    for id in 0..graph.nodes.len() as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted
            || node.is_circular
            || node.kmer_cov >= cutoff
            || node.seq_len > params.max_relative_dead_end_len
        {
            continue;
        }
        let fwd_empty = live_side_empty(graph, &node.edges_fwd);
        let rev_empty = live_side_empty(graph, &node.edges_rev);
        let empty_sides = i32::from(fwd_empty) + i32::from(rev_empty);
        let change = -empty_sides + emptying.get(id as usize).copied().unwrap_or(0);
        if empty_sides > 0 || change <= 0 {
            victims.push(id);
        }
    }
    victims.sort_unstable();
    victims.dedup();

    let mut removed = 0usize;
    let mut removed_bp = 0usize;
    for id in victims {
        if graph.nodes[id as usize].is_deleted {
            continue;
        }
        let already_dead_end = {
            let node = &graph.nodes[id as usize];
            live_side_empty(graph, &node.edges_fwd) || live_side_empty(graph, &node.edges_rev)
        };
        // Connectivity is judged on the live graph. A parallel arm that was safe
        // before an earlier deletion can become the sole remaining bridge.
        let change = dead_end_change_if_deleted(graph, id);
        if !(already_dead_end || change <= 0) {
            continue;
        }
        let bp = delete_node(graph, id);
        if bp > 0 {
            removed += 1;
            removed_bp += bp;
        }
    }
    (removed, removed_bp)
}

fn chromosomal_depth(graph: &CdbgGraph) -> Option<f32> {
    let mut ids: Vec<u32> = (0..graph.nodes.len() as u32)
        .filter(|&id| {
            let node = &graph.nodes[id as usize];
            !node.is_deleted && !node.is_circular
        })
        .collect();
    if ids.len() < 10 {
        return None;
    }
    ids.sort_by(|&a, &b| {
        let la = graph.nodes[a as usize].seq_len;
        let lb = graph.nodes[b as usize].seq_len;
        lb.cmp(&la).then(a.cmp(&b))
    });
    ids.truncate(10);

    let mut samples: Vec<(f32, u32, u32)> = ids
        .into_iter()
        .map(|id| {
            let node = &graph.nodes[id as usize];
            (node.kmer_cov, node.seq_len, id)
        })
        .collect();
    let total: u64 = samples.iter().map(|sample| sample.1 as u64).sum();
    if total == 0 {
        return None;
    }
    samples.sort_by(|a, b| {
        a.0.partial_cmp(&b.0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.2.cmp(&b.2))
    });
    let half = (total + 1) / 2;
    let mut acc = 0u64;
    for sample in &samples {
        acc += sample.1 as u64;
        if acc >= half {
            return Some(sample.0);
        }
    }
    samples.last().map(|sample| sample.0)
}

/// Sole live target on `side`, if every live edge names that same node.
fn exclusive_live_target(graph: &CdbgGraph, side: &[GraphEdge]) -> Option<u32> {
    let mut live_target: Option<u32> = None;
    for edge in side {
        let tid = edge.target.id();
        if tid as usize >= graph.nodes.len() || graph.nodes[tid as usize].is_deleted {
            continue;
        }
        match live_target {
            None => live_target = Some(tid),
            Some(prev) if prev == tid => {}
            Some(_) => return None,
        }
    }
    live_target
}

/// Change in the number of empty sides if `id` is deleted.
///
/// Negative when the node already contributes more dead ends than its removal
/// would create. A unique bridge between two otherwise-connected flanks is `+2`.
fn dead_end_change_if_deleted(graph: &CdbgGraph, id: u32) -> i32 {
    let node = &graph.nodes[id as usize];
    let empty_sides = i32::from(live_side_empty(graph, &node.edges_fwd))
        + i32::from(live_side_empty(graph, &node.edges_rev));
    let mut created = 0i32;
    for (src, other) in graph.nodes.iter().enumerate() {
        if other.is_deleted || src as u32 == id {
            continue;
        }
        for side in [&other.edges_fwd, &other.edges_rev] {
            if exclusive_live_target(graph, side) == Some(id) {
                created += 1;
            }
        }
    }
    created - empty_sides
}

/// For each node id, how many neighbor sides contain only that node and would
/// become empty if it were deleted.
fn sides_emptied_by_deletion(graph: &CdbgGraph) -> Vec<i32> {
    let mut counts = vec![0i32; graph.nodes.len()];
    for (src, node) in graph.nodes.iter().enumerate() {
        if node.is_deleted {
            continue;
        }
        for side in [&node.edges_fwd, &node.edges_rev] {
            if let Some(tid) = exclusive_live_target(graph, side) {
                if tid as usize != src {
                    counts[tid as usize] += 1;
                }
            }
        }
    }
    counts
}

fn live_side_empty(graph: &CdbgGraph, side: &smallvec::SmallVec<[GraphEdge; 4]>) -> bool {
    !side.iter().any(|edge| {
        let idx = edge.target.id() as usize;
        idx < graph.nodes.len() && !graph.nodes[idx].is_deleted
    })
}

/// Re-compacts unbranched 1-in, 1-out paths in the graph.
pub fn recompact_graph(graph: &mut CdbgGraph) -> bool {
    let mut recompacted = false;
    let n = graph.nodes.len() as u32;

    // Precompute incoming counts in O(E) to avoid O(N^2) scans
    let mut in_counts = vec![0u32; n as usize];
    for u in 0..n {
        let node = &graph.nodes[u as usize];
        if !node.is_deleted {
            for e in node.edges_fwd.iter().chain(node.edges_rev.iter()) {
                let tid = e.target.id() as usize;
                if tid < in_counts.len() {
                    in_counts[tid] += 1;
                }
            }
        }
    }

    for u in 0..n {
        if graph.nodes[u as usize].is_deleted || graph.nodes[u as usize].is_circular {
            continue;
        }

        if graph.nodes[u as usize].edges_fwd.len() == 1 {
            let edge = graph.nodes[u as usize].edges_fwd[0];
            let v = edge.target;

            if v.id() == u
                || graph.nodes[v.id() as usize].is_deleted
                || graph.nodes[v.id() as usize].is_circular
            {
                continue;
            }

            if in_counts[v.id() as usize] == 1 {
                let seq_u = graph.get_unitig_seq(u);
                let seq_v = graph.get_stranded_seq(v);

                let overlap = edge.overlap_k as usize;
                if seq_v.len() > overlap {
                    let mut merged_seq = seq_u;
                    merged_seq.extend_from_slice(&seq_v[overlap..]);

                    let new_id = graph.arena.push_seq(&merged_seq);
                    graph.nodes[u as usize].seq_len = merged_seq.len() as u32;
                    graph.nodes[u as usize].seq_id = new_id;

                    let v_edges = graph.nodes[v.id() as usize].edges(v.is_rc()).clone();
                    graph.nodes[u as usize].edges_fwd = v_edges;

                    // Rewire any edges in other nodes pointing to v so they point to u
                    for other in graph.nodes.iter_mut() {
                        if !other.is_deleted {
                            for e in other.edges_fwd.iter_mut().chain(other.edges_rev.iter_mut()) {
                                if e.target.id() == v.id() {
                                    let is_rc = e.target.is_rc() ^ v.is_rc();
                                    *e = GraphEdge::new(
                                        DirUnitigId::new(u, is_rc),
                                        e.overlap_k,
                                        e.support,
                                    );
                                }
                            }
                        }
                    }

                    graph.nodes[v.id() as usize].is_deleted = true;
                    recompacted = true;
                }
            }
        }
    }

    recompacted
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::bitseq::ReadBank;
    use crate::common::sketch::splitmix64;
    use crate::graph::build::build_cdbg;
    use crate::graph::cdbg::{DirUnitigId, GraphEdge, ResolverLifecycleState, UnitigNode};

    fn params() -> SimplifyParams {
        SimplifyParams::isolate(150, 2.0)
    }

    fn add_node(graph: &mut CdbgGraph, cov: f32, seq: &[u8]) -> u32 {
        let id = graph.nodes.len() as u32;
        let seq_id = graph.arena.push_seq(seq);
        graph
            .nodes
            .push(UnitigNode::new(id, seq_id, seq.len() as u32, cov));
        id
    }

    fn add_len(graph: &mut CdbgGraph, len: u32, cov: f32) -> u32 {
        let stored = len.min(64) as usize;
        let seq = vec![b'A'; stored.max(1)];
        let id = add_node(graph, cov, &seq);
        graph.nodes[id as usize].seq_len = len;
        id
    }

    fn overlap(graph: &CdbgGraph) -> u8 {
        graph.k.saturating_sub(1).min(255) as u8
    }

    fn link(graph: &mut CdbgGraph, from: u32, to: u32) {
        let ov = overlap(graph);
        let from_fwd = DirUnitigId::new(from, false);
        let to_fwd = DirUnitigId::new(to, false);
        graph.nodes[from as usize].add_edge(false, GraphEdge::new(to_fwd, ov, 10));
        graph.nodes[to as usize].add_edge(true, GraphEdge::new(from_fwd.twin(), ov, 10));
    }

    /// Fork edge stored on `from.edges_rev`. The arm's forward side stays free.
    fn link_on_rev(graph: &mut CdbgGraph, from: u32, to: u32) {
        let ov = overlap(graph);
        let from_rc = DirUnitigId::new(from, true);
        let to_fwd = DirUnitigId::new(to, false);
        graph.nodes[from as usize].add_edge(true, GraphEdge::new(to_fwd, ov, 10));
        graph.nodes[to as usize].add_edge(true, GraphEdge::new(from_rc.twin(), ov, 10));
    }

    fn link_one_way(graph: &mut CdbgGraph, from: u32, to: u32) {
        let ov = overlap(graph);
        graph.nodes[from as usize]
            .add_edge(false, GraphEdge::new(DirUnitigId::new(to, false), ov, 10));
    }

    fn self_loop(graph: &mut CdbgGraph, id: u32) {
        let ov = overlap(graph);
        graph.nodes[id as usize]
            .add_edge(false, GraphEdge::new(DirUnitigId::new(id, false), ov, 10));
        graph.nodes[id as usize].add_edge(true, GraphEdge::new(DirUnitigId::new(id, true), ov, 10));
    }

    fn points_at(graph: &CdbgGraph, from: u32, to: u32) -> bool {
        let node = &graph.nodes[from as usize];
        node.edges_fwd
            .iter()
            .chain(node.edges_rev.iter())
            .any(|e| e.target.id() == to)
    }

    fn assert_survivors_lack(graph: &CdbgGraph, deleted: u32) {
        for (i, node) in graph.nodes.iter().enumerate() {
            if node.is_deleted || i as u32 == deleted {
                continue;
            }
            assert!(
                !points_at(graph, i as u32, deleted),
                "survivor {i} still points at {deleted}"
            );
        }
    }

    fn snp_pair(len: usize) -> (Vec<u8>, Vec<u8>) {
        let mut major = Vec::with_capacity(len);
        for i in 0..len {
            major.push(b"ACGT"[i % 4]);
        }
        let mut minor = major.clone();
        let pos = len / 2;
        minor[pos] = if minor[pos] == b'A' { b'C' } else { b'A' };
        (major, minor)
    }

    fn add_fillers(graph: &mut CdbgGraph, n: usize) {
        for _ in 0..n {
            add_len(graph, 2000, 40.0);
        }
    }

    fn bridge(len: u32, cov: f32, left_cov: f32, right_cov: f32) -> (CdbgGraph, u32, u32, u32) {
        let mut graph = CdbgGraph::new(31);
        let left = add_len(&mut graph, 2000, left_cov);
        let mid = add_len(&mut graph, len, cov);
        let right = add_len(&mut graph, 2000, right_cov);
        link(&mut graph, left, mid);
        link(&mut graph, mid, right);
        (graph, left, mid, right)
    }

    /// Extra flank edges so 1-in-1-out recompact cannot absorb the bridge.
    fn protect_flanks(graph: &mut CdbgGraph, left: u32, right: u32) {
        let side_l = add_len(graph, 2000, 40.0);
        let side_r = add_len(graph, 2000, 40.0);
        link(graph, left, side_l);
        link(graph, side_r, right);
    }

    fn bubble(left_cov: f32, right_cov: f32) -> (CdbgGraph, u32, u32, u32, u32) {
        let mut graph = CdbgGraph::new(31);
        let (seq_a, seq_b) = snp_pair(60);
        let fork = add_len(&mut graph, 200, 40.0);
        let major = add_node(&mut graph, left_cov, &seq_a);
        let minor = add_node(&mut graph, right_cov, &seq_b);
        let sink = add_len(&mut graph, 200, 40.0);
        link(&mut graph, fork, major);
        link(&mut graph, fork, minor);
        link(&mut graph, major, sink);
        link(&mut graph, minor, sink);
        (graph, fork, major, minor, sink)
    }

    #[test]
    fn test_careful_bulge_refuses_equal_coverage() {
        assert_eq!(max_ec_length(31, 150), 309);
        assert_eq!(params().max_ec_length, 309);

        let (mut kept, _fork, major, minor, _sink) = bubble(40.0, 30.0);
        let stats = simplify_graph_with(&mut kept, &params());
        assert!(!kept.nodes[major as usize].is_deleted);
        assert!(!kept.nodes[minor as usize].is_deleted);
        assert!(stats.refused_equal_coverage_bubbles >= 1);
        assert_eq!(stats.popped_bubbles_count, 0);

        let (mut legacy, _fork, major, minor, _sink) = bubble(40.0, 30.0);
        let (popped, _) = pop_bubbles_tracked(&mut legacy);
        assert!(popped >= 1);
        assert!(legacy.nodes[minor as usize].is_deleted);
        assert!(!legacy.nodes[major as usize].is_deleted);

        let (mut popped_graph, _fork, major, minor, _sink) = bubble(40.0, 4.0);
        let before = popped_graph.nodes[major as usize].kmer_cov;
        let (pops, bp, refused) = pop_bubbles_careful(&mut popped_graph, &params());
        assert_eq!(pops, 1);
        assert_eq!(bp, 60);
        assert_eq!(refused, 0);
        assert!(popped_graph.nodes[minor as usize].is_deleted);
        assert!(!popped_graph.nodes[major as usize].is_deleted);
        assert!((popped_graph.nodes[major as usize].kmer_cov - (before + 4.0)).abs() < 1e-4);
        assert_survivors_lack(&popped_graph, minor);

        let (mut half, _fork, major, minor, _sink) = bubble(40.0, 20.0);
        let stats = simplify_graph_with(&mut half, &params());
        assert!(!half.nodes[minor as usize].is_deleted);
        assert!(!half.nodes[major as usize].is_deleted);
        assert!(stats.refused_equal_coverage_bubbles >= 1);

        let (mut branched, fork, major, minor, sink) = bubble(40.0, 4.0);
        let extra = add_len(&mut branched, 400, 40.0);
        link(&mut branched, minor, extra);
        let stats = simplify_graph_with(&mut branched, &params());
        assert!(
            !branched.nodes[minor as usize].is_deleted,
            "extra edge must keep the arm"
        );
        assert!(!branched.nodes[major as usize].is_deleted);
        assert_eq!(stats.popped_bubbles_count, 0);
        assert!(points_at(&branched, fork, minor));
        assert!(points_at(&branched, minor, sink));

        let mut forward = CdbgGraph::new(31);
        let (seq_a, seq_b) = snp_pair(60);
        let fork = add_len(&mut forward, 200, 40.0);
        let major = add_node(&mut forward, 40.0, &seq_a);
        let minor = add_node(&mut forward, 4.0, &seq_b);
        let sink = add_len(&mut forward, 200, 40.0);
        link_on_rev(&mut forward, fork, major);
        link_on_rev(&mut forward, fork, minor);
        link(&mut forward, major, sink);
        link(&mut forward, minor, sink);
        let mut legacy_rev = forward.clone();
        let (legacy_pops, _) = pop_bubbles_tracked(&mut legacy_rev);
        assert_eq!(legacy_pops, 0);
        assert!(!legacy_rev.nodes[minor as usize].is_deleted);

        let before = forward.nodes[major as usize].kmer_cov;
        let (pops, _, _) = pop_bubbles_careful(&mut forward, &params());
        assert!(pops >= 1);
        assert!(forward.nodes[minor as usize].is_deleted);
        assert!(!forward.nodes[major as usize].is_deleted);
        assert!((forward.nodes[major as usize].kmer_cov - (before + 4.0)).abs() < 1e-4);
        assert_survivors_lack(&forward, minor);
    }

    #[test]
    fn test_ec_removes_shallow_bridge_between_deep_flanks() {
        let (mut graph, left, mid, right) = bridge(80, 1.5, 40.0, 40.0);
        let (n, bp) = remove_erroneous_connections(&mut graph, &params());
        assert_eq!(n, 1);
        assert_eq!(bp, 80);
        assert!(graph.nodes[mid as usize].is_deleted);
        assert!(!graph.nodes[left as usize].is_deleted);
        assert!(!graph.nodes[right as usize].is_deleted);
        assert!(!points_at(&graph, left, right));
        assert!(!points_at(&graph, right, left));
        assert_survivors_lack(&graph, mid);

        let (mut graph, _left, mid, _right) = bridge(80, 40.0, 40.0, 40.0);
        remove_erroneous_connections(&mut graph, &params());
        assert!(!graph.nodes[mid as usize].is_deleted);

        let (mut graph, _left, mid, _right) = bridge(80, 80.0, 40.0, 40.0);
        remove_erroneous_connections(&mut graph, &params());
        assert!(!graph.nodes[mid as usize].is_deleted);

        let (mut graph, _left, mid, _right) = bridge(400, 1.5, 40.0, 40.0);
        remove_erroneous_connections(&mut graph, &params());
        assert!(!graph.nodes[mid as usize].is_deleted);

        let (mut at_cap, _left, mid, _right) = bridge(309, 1.5, 40.0, 40.0);
        remove_erroneous_connections(&mut at_cap, &params());
        assert!(at_cap.nodes[mid as usize].is_deleted);
        let (mut over, _left, mid, _right) = bridge(310, 1.5, 40.0, 40.0);
        remove_erroneous_connections(&mut over, &params());
        assert!(!over.nodes[mid as usize].is_deleted);

        let (mut graph, _left, mid, _right) = bridge(80, 1.5, 40.0, 2.0);
        remove_erroneous_connections(&mut graph, &params());
        assert!(!graph.nodes[mid as usize].is_deleted);

        let (mut graph, left, mid, right) = bridge(80, 1.5, 40.0, 40.0);
        let branch = add_len(&mut graph, 200, 40.0);
        link(&mut graph, mid, branch);
        remove_erroneous_connections(&mut graph, &params());
        assert!(!graph.nodes[mid as usize].is_deleted);
        assert!(points_at(&graph, left, mid));
        assert!(points_at(&graph, mid, right));

        let mut graph = CdbgGraph::new(31);
        let loop_node = add_len(&mut graph, 80, 1.5);
        self_loop(&mut graph, loop_node);
        remove_erroneous_connections(&mut graph, &params());
        assert!(!graph.nodes[loop_node as usize].is_deleted);

        let mut graph = CdbgGraph::new(31);
        let l1 = add_len(&mut graph, 2000, 40.0);
        let b1 = add_len(&mut graph, 80, 1.5);
        let r1 = add_len(&mut graph, 2000, 40.0);
        let l2 = add_len(&mut graph, 2000, 40.0);
        let b2 = add_len(&mut graph, 70, 1.0);
        let r2 = add_len(&mut graph, 2000, 40.0);
        link(&mut graph, l1, b1);
        link(&mut graph, b1, r1);
        link(&mut graph, l2, b2);
        link(&mut graph, b2, r2);
        let mut again = graph.clone();
        let first = remove_erroneous_connections(&mut graph, &params());
        let second = remove_erroneous_connections(&mut again, &params());
        assert_eq!(first, second);
        assert_eq!(first.0, 2);
        assert!(graph.nodes[b1 as usize].is_deleted);
        assert!(graph.nodes[b2 as usize].is_deleted);
        for (a, b) in graph.nodes.iter().zip(again.nodes.iter()) {
            assert_eq!(a.is_deleted, b.is_deleted);
            let targets = |edges: &smallvec::SmallVec<[GraphEdge; 4]>| {
                edges.iter().map(|e| e.target.0).collect::<Vec<_>>()
            };
            assert_eq!(targets(&a.edges_fwd), targets(&b.edges_fwd));
            assert_eq!(targets(&a.edges_rev), targets(&b.edges_rev));
        }

        let (mut graph, left, mid, right) = bridge(80, 1.5, 40.0, 40.0);
        let stats = simplify_graph_with(&mut graph, &params());
        assert!(graph.nodes[mid as usize].is_deleted);
        assert!(!graph.nodes[left as usize].is_deleted);
        assert!(!graph.nodes[right as usize].is_deleted);
        assert!(!points_at(&graph, left, right));
        assert!(stats.removed_ec_count >= 1);
        assert_survivors_lack(&graph, mid);
    }

    #[test]
    fn test_ier_removes_short_shallow_isolated_preserves_circular() {
        let mut graph = CdbgGraph::new(31);
        let short = add_len(&mut graph, 120, 1.5);
        let circle = add_len(&mut graph, 120, 1.5);
        graph.nodes[circle as usize].is_circular = true;
        self_loop(&mut graph, circle);
        let long = add_len(&mut graph, 400, 1.5);
        let deep = add_len(&mut graph, 120, 3.0);
        let bare_circle = add_len(&mut graph, 80, 1.0);
        graph.nodes[bare_circle as usize].is_circular = true;
        let (n, bp) = remove_isolated_edges(&mut graph, &params());
        assert_eq!(n, 1);
        assert_eq!(bp, 120);
        assert!(graph.nodes[short as usize].is_deleted);
        assert!(!graph.nodes[circle as usize].is_deleted);
        assert!(!graph.nodes[long as usize].is_deleted);
        assert!(!graph.nodes[deep as usize].is_deleted);
        assert!(!graph.nodes[bare_circle as usize].is_deleted);

        let (mut graph, left, bridge_id, right) = bridge(80, 1.5, 40.0, 40.0);
        let dangling = add_len(&mut graph, 100, 1.5);
        link_one_way(&mut graph, dangling, bridge_id);
        let stats = simplify_graph_with(&mut graph, &params());
        assert!(graph.nodes[bridge_id as usize].is_deleted);
        assert!(graph.nodes[dangling as usize].is_deleted);
        assert!(!graph.nodes[left as usize].is_deleted);
        assert!(!graph.nodes[right as usize].is_deleted);
        assert!(stats.removed_ec_count >= 1);
        assert!(stats.removed_isolated_count >= 1);
        assert_survivors_lack(&graph, bridge_id);
        assert_survivors_lack(&graph, dangling);
    }

    #[test]
    fn test_relative_dead_end_filtering() {
        let mut graph = CdbgGraph::new(31);
        let chrom = add_len(&mut graph, 5000, 40.0);
        let spur = add_len(&mut graph, 400, 2.0);
        link(&mut graph, chrom, spur);
        add_fillers(&mut graph, 10);
        let mut legacy = graph.clone();
        let (legacy_tips, _) = clip_tips_tracked(&mut legacy);
        assert_eq!(legacy_tips, 0);
        assert!(!legacy.nodes[spur as usize].is_deleted);

        let stats = simplify_graph_with(&mut graph, &params());
        assert!(graph.nodes[spur as usize].is_deleted);
        assert!(!graph.nodes[chrom as usize].is_deleted);
        assert!(stats.removed_relative_dead_ends >= 1);
        assert_survivors_lack(&graph, spur);

        let mut unique = CdbgGraph::new(31);
        let left = add_len(&mut unique, 2000, 40.0);
        let mid = add_len(&mut unique, 400, 2.0);
        let right = add_len(&mut unique, 2000, 40.0);
        link(&mut unique, left, mid);
        link(&mut unique, mid, right);
        add_fillers(&mut unique, 10);
        let (n, _) = filter_relative_dead_ends(&mut unique, &params());
        assert_eq!(n, 0);
        assert!(!unique.nodes[mid as usize].is_deleted);
        assert!(points_at(&unique, left, mid));
        assert!(points_at(&unique, mid, right));

        let mut parallel = CdbgGraph::new(31);
        let left = add_len(&mut parallel, 2000, 40.0);
        let shallow = add_node(&mut parallel, 2.0, &vec![b'A'; 400]);
        let deep = add_node(&mut parallel, 40.0, &vec![b'T'; 400]);
        let right = add_len(&mut parallel, 2000, 40.0);
        let side = add_len(&mut parallel, 2000, 40.0);
        link(&mut parallel, left, shallow);
        link(&mut parallel, left, deep);
        link(&mut parallel, shallow, right);
        link(&mut parallel, deep, right);
        link(&mut parallel, deep, side);
        add_fillers(&mut parallel, 10);
        let mut bubble_only = parallel.clone();
        let (pops, _, refused) = pop_bubbles_careful(&mut bubble_only, &params());
        assert_eq!(pops, 0);
        assert_eq!(refused, 0);
        assert!(!bubble_only.nodes[shallow as usize].is_deleted);

        let stats = simplify_graph_with(&mut parallel, &params());
        assert!(parallel.nodes[shallow as usize].is_deleted);
        assert!(!parallel.nodes[deep as usize].is_deleted);
        assert!(!parallel.nodes[left as usize].is_deleted);
        assert!(!parallel.nodes[right as usize].is_deleted);
        assert!(stats.removed_relative_dead_ends >= 1);
        assert_eq!(stats.popped_bubbles_count, 0);
        assert_survivors_lack(&parallel, shallow);

        let mut chrom_tip = CdbgGraph::new(31);
        let chrom = add_len(&mut chrom_tip, 5000, 40.0);
        let tip = add_len(&mut chrom_tip, 400, 40.0);
        link(&mut chrom_tip, chrom, tip);
        add_fillers(&mut chrom_tip, 10);
        filter_relative_dead_ends(&mut chrom_tip, &params());
        assert!(!chrom_tip.nodes[tip as usize].is_deleted);
        assert!(points_at(&chrom_tip, chrom, tip));

        let mut silent = CdbgGraph::new(31);
        let chrom = add_len(&mut silent, 5000, 40.0);
        let spur = add_len(&mut silent, 400, 2.0);
        link(&mut silent, chrom, spur);
        let (n, _) = filter_relative_dead_ends(&mut silent, &params());
        assert_eq!(n, 0);
        assert!(!silent.nodes[spur as usize].is_deleted);

        let mut circle_graph = CdbgGraph::new(31);
        let circle = add_len(&mut circle_graph, 2000, 2.0);
        circle_graph.nodes[circle as usize].is_circular = true;
        self_loop(&mut circle_graph, circle);
        add_fillers(&mut circle_graph, 10);
        let stats = simplify_graph_with(&mut circle_graph, &params());
        assert!(!circle_graph.nodes[circle as usize].is_deleted);
        assert_eq!(stats.removed_relative_dead_ends, 0);
        assert_eq!(stats.removed_isolated_count, 0);
    }

    fn empty_side_count(graph: &CdbgGraph) -> i32 {
        graph
            .nodes
            .iter()
            .filter(|node| !node.is_deleted)
            .map(|node| {
                i32::from(live_side_empty(graph, &node.edges_fwd))
                    + i32::from(live_side_empty(graph, &node.edges_rev))
            })
            .sum()
    }

    /// Two shallow parallel arms between deep flanks. Deleting both would open
    /// new dead ends; the live re-check must keep one connecting path.
    #[test]
    fn test_relative_filter_keeps_one_parallel_shallow_arm() {
        let mut graph = CdbgGraph::new(31);
        let left = add_len(&mut graph, 2000, 40.0);
        let arm_a = add_len(&mut graph, 400, 3.0);
        let arm_b = add_len(&mut graph, 400, 3.0);
        let right = add_len(&mut graph, 2000, 40.0);
        link(&mut graph, left, arm_a);
        link(&mut graph, left, arm_b);
        link(&mut graph, arm_a, right);
        link(&mut graph, arm_b, right);
        add_fillers(&mut graph, 10);

        let before = empty_side_count(&graph);
        let (removed, bp) = filter_relative_dead_ends(&mut graph, &params());
        let after = empty_side_count(&graph);

        assert_eq!(removed, 1);
        assert_eq!(bp, 400);
        assert!(graph.nodes[arm_a as usize].is_deleted);
        assert!(!graph.nodes[arm_b as usize].is_deleted);
        assert!(!graph.nodes[left as usize].is_deleted);
        assert!(!graph.nodes[right as usize].is_deleted);
        assert!(points_at(&graph, left, arm_b));
        assert!(points_at(&graph, arm_b, right));
        assert_survivors_lack(&graph, arm_a);
        assert!(
            after <= before,
            "relative filter created dead ends: {before} -> {after}"
        );
        assert!(
            dead_end_change_if_deleted(&graph, arm_b) > 0,
            "surviving arm must be the sole bridge"
        );
    }

    /// Branch keeps recompact from absorbing the spur, so node identity survives.
    fn shallow_dead_end(len: u32, cov: f32) -> (CdbgGraph, u32) {
        let mut graph = CdbgGraph::new(31);
        let chrom = add_len(&mut graph, 5000, 40.0);
        let spur = add_len(&mut graph, len, cov);
        let side = add_len(&mut graph, 2000, 40.0);
        link(&mut graph, chrom, spur);
        link(&mut graph, chrom, side);
        add_fillers(&mut graph, 10);
        (graph, spur)
    }

    #[test]
    fn test_relative_dead_end_keeps_unitig_longer_than_cap() {
        let p = params();
        assert_eq!(p.max_relative_dead_end_len, 500);

        let (mut filtered, spur) = shallow_dead_end(30_000, 2.0);
        let (n, bp) = filter_relative_dead_ends(&mut filtered, &p);
        assert_eq!((n, bp), (0, 0));
        assert!(!filtered.nodes[spur as usize].is_deleted);
        assert_eq!(filtered.nodes[spur as usize].seq_len, 30_000);

        let (mut graph, spur) = shallow_dead_end(30_000, 2.0);
        let stats = simplify_graph_with(&mut graph, &p);
        assert!(!graph.nodes[spur as usize].is_deleted);
        assert_eq!(graph.nodes[spur as usize].seq_len, 30_000);
        assert_eq!(stats.removed_relative_dead_ends, 0);
        assert_eq!(stats.removed_relative_dead_end_bp, 0);
    }

    #[test]
    fn test_relative_dead_end_cap_boundary_at_read_length_150() {
        let p = SimplifyParams::isolate(150, 2.0);
        assert_eq!(p.max_relative_dead_end_len, 500);
        assert_eq!(
            SimplifyParams::isolate(250, 4.0).max_relative_dead_end_len,
            750
        );
        assert_eq!(
            SimplifyParams::isolate(10_000, 2.0).max_relative_dead_end_len,
            1000
        );
        assert_eq!(
            SimplifyParams::isolate(u32::MAX, 2.0).max_relative_dead_end_len,
            1000
        );
        assert_eq!(
            SimplifyParams::legacy(true, true).max_relative_dead_end_len,
            500
        );

        let (mut at_cap, spur) = shallow_dead_end(500, 2.0);
        let (n, bp) = filter_relative_dead_ends(&mut at_cap, &p);
        assert_eq!((n, bp), (1, 500));
        assert!(at_cap.nodes[spur as usize].is_deleted);

        let (mut over, spur) = shallow_dead_end(501, 2.0);
        let (n, bp) = filter_relative_dead_ends(&mut over, &p);
        assert_eq!((n, bp), (0, 0));
        assert!(!over.nodes[spur as usize].is_deleted);
        assert_eq!(over.nodes[spur as usize].seq_len, 501);
    }

    #[test]
    fn test_ec_length_respects_configured_cap_at_later_k() {
        let p = params();
        assert_eq!(p.max_ec_length, 309);
        assert!(max_ec_length(55, 150) > 309);
        assert!(max_ec_length(79, 150) > 309);

        let mut long = CdbgGraph::new(55);
        let left = add_len(&mut long, 2000, 40.0);
        let mid = add_len(&mut long, 400, 1.5);
        let right = add_len(&mut long, 2000, 40.0);
        link(&mut long, left, mid);
        link(&mut long, mid, right);
        let (n, bp) = remove_erroneous_connections(&mut long, &p);
        assert_eq!((n, bp), (0, 0));
        assert!(!long.nodes[mid as usize].is_deleted);
        assert!(points_at(&long, left, mid));
        assert!(points_at(&long, mid, right));

        let mut at_cap = CdbgGraph::new(55);
        let left = add_len(&mut at_cap, 2000, 40.0);
        let mid = add_len(&mut at_cap, 309, 1.5);
        let right = add_len(&mut at_cap, 2000, 40.0);
        link(&mut at_cap, left, mid);
        link(&mut at_cap, mid, right);
        let (n, bp) = remove_erroneous_connections(&mut at_cap, &p);
        assert_eq!((n, bp), (1, 309));
        assert!(at_cap.nodes[mid as usize].is_deleted);
        assert!(!points_at(&at_cap, left, right));
    }

    #[test]
    fn test_lifecycle_state_guards() {
        let (mut running, left, mid, right) = bridge(80, 1.5, 40.0, 40.0);
        let before = running.clone();
        running.set_resolver_state(ResolverLifecycleState::Running);
        let stats = simplify_graph_with(&mut running, &params());
        assert_eq!(stats, SimplifyStats::default());
        assert!(!running.nodes[mid as usize].is_deleted);
        assert!(points_at(&running, left, mid));
        assert!(points_at(&running, mid, right));
        assert_eq!(running.nodes.len(), before.nodes.len());

        let (mut done, left, mid, right) = bridge(80, 1.5, 40.0, 40.0);
        protect_flanks(&mut done, left, right);
        done.set_resolver_state(ResolverLifecycleState::Completed);
        let stats = simplify_graph_with(&mut done, &params());
        assert_eq!(stats.removed_ec_count, 0);
        assert_eq!(stats.removed_isolated_count, 0);
        assert_eq!(stats.removed_relative_dead_ends, 0);
        assert!(!done.nodes[mid as usize].is_deleted);
        assert!(points_at(&done, left, mid));
        assert!(points_at(&done, mid, right));

        let (mut failed, left, mid, right) = bridge(80, 1.5, 40.0, 40.0);
        protect_flanks(&mut failed, left, right);
        failed.set_resolver_state(ResolverLifecycleState::Failed);
        let stats = simplify_graph_with(&mut failed, &params());
        assert_eq!(stats.removed_ec_count, 0);
        assert!(!failed.nodes[mid as usize].is_deleted);
        assert!(points_at(&failed, left, mid));
        assert!(points_at(&failed, mid, right));

        let (mut fresh, _left, mid, _right) = bridge(80, 1.5, 40.0, 40.0);
        fresh.set_resolver_state(ResolverLifecycleState::NeverRun);
        let stats = simplify_graph_with(&mut fresh, &params());
        assert!(fresh.nodes[mid as usize].is_deleted);
        assert!(stats.removed_ec_count >= 1);
    }

    #[test]
    fn test_sibling_tip_keeps_true_end_and_clips_spur() {
        assert_eq!(tip_length_bound(31, 150, 3.5), 150);

        let mut graph = CdbgGraph::new(31);
        let chrom = add_len(&mut graph, 2000, 40.0);
        let end = add_len(&mut graph, 100, 40.0);
        let other = add_len(&mut graph, 2000, 40.0);
        link(&mut graph, chrom, end);
        link(&mut graph, other, end);
        simplify_graph_with(&mut graph, &params());
        assert!(!graph.nodes[end as usize].is_deleted);
        assert!(points_at(&graph, chrom, end));

        let mut graph = CdbgGraph::new(31);
        let branch = add_len(&mut graph, 500, 40.0);
        let spur = add_len(&mut graph, 40, 2.0);
        let cont = add_len(&mut graph, 500, 40.0);
        let anchor = add_len(&mut graph, 500, 40.0);
        link(&mut graph, branch, spur);
        link(&mut graph, branch, cont);
        link(&mut graph, anchor, cont);
        let stats = simplify_graph_with(&mut graph, &params());
        assert!(graph.nodes[spur as usize].is_deleted);
        assert!(!graph.nodes[cont as usize].is_deleted);
        assert!(!graph.nodes[branch as usize].is_deleted);
        assert!(stats.deleted_tips_count >= 1);
        assert_survivors_lack(&graph, spur);

        let mut graph = CdbgGraph::new(31);
        let shallow = add_len(&mut graph, 40, 2.0);
        let deep = add_len(&mut graph, 40, 40.0);
        link(&mut graph, shallow, deep);
        let mut legacy = graph.clone();
        let (legacy_n, _) = clip_tips_tracked(&mut legacy);
        assert_eq!(legacy_n, 1);
        assert!(legacy.nodes[shallow as usize].is_deleted);
        let (kept, _) = clip_tips_with_params(&mut graph, &params());
        assert_eq!(kept, 0);
        assert!(!graph.nodes[shallow as usize].is_deleted);
        assert!(!graph.nodes[deep as usize].is_deleted);
        assert!(points_at(&graph, shallow, deep));
    }

    #[test]
    fn test_isolate_simplify_preserves_circular_repeat_unitigs() {
        let k = 31usize;
        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen_seq = |seed: u64, len: usize| -> Vec<u8> {
            let mut buf = Vec::with_capacity(len);
            for i in 0..len {
                let r = splitmix64(seed + i as u64);
                buf.push(alphabet[(r % 4) as usize]);
            }
            buf
        };
        let repeat = gen_seq(0x1111_2222_3333_4444, 200);
        let flank1 = gen_seq(0x5555_6666_7777_8888, 4800);
        let flank2 = gen_seq(0x9999_AAAA_BBBB_CCCC, 4800);
        let mut genome = Vec::new();
        genome.extend_from_slice(&repeat);
        genome.extend_from_slice(&flank1);
        genome.extend_from_slice(&repeat);
        genome.extend_from_slice(&flank2);

        let mut bank = ReadBank::new();
        let num_reads = (genome.len() * 40) / 150;
        let mut read_rng = 0xFEEDBEEFu64;
        for i in 0..num_reads {
            read_rng = splitmix64(read_rng + i as u64);
            let start = (read_rng as usize) % genome.len();
            let mut read = Vec::with_capacity(150);
            for j in 0..150 {
                let base = genome[(start + j) % genome.len()];
                let err_roll = splitmix64(read_rng ^ (j as u64)) % 100;
                if err_roll == 0 {
                    let base_idx = match base {
                        b'A' => 0,
                        b'C' => 1,
                        b'G' => 2,
                        _ => 3,
                    };
                    let alt_offset = 1 + (splitmix64(read_rng + (j as u64) * 31) % 3) as usize;
                    read.push(alphabet[(base_idx + alt_offset) % 4]);
                } else {
                    read.push(base);
                }
            }
            bank.merged_reads.push_seq(&read);
        }

        let mut graph = build_cdbg::<u64>(&bank, k, Some(5));
        assert_eq!(graph.num_active_nodes(), 3);
        let stats = simplify_graph_with(&mut graph, &SimplifyParams::isolate(150, 2.0));
        assert_eq!(
            graph.num_active_nodes(),
            3,
            "isolate simplification changed the 3-unitig repeat junction: {:?}",
            stats
        );
    }
}
