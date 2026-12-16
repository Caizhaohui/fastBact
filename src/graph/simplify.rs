//! Graph simplification: tip clipping, careful bulge popping, erroneous-connection
//! removal, isolated-edge removal, relative dead-end filtering, and recompaction.

use crate::common::bitseq::reverse_complement_ascii;
use crate::graph::cdbg::{CdbgGraph, DirUnitigId, GraphEdge, ResolverLifecycleState};
use hashbrown::HashMap;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, VecDeque};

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
/// and recompact, and skip EC, IER, and the relative dead-end filter. When tip
/// clipping is enabled, `NeverRun` and `Completed` use `clip_tips_sibling` when
/// `params.use_sibling_tip_test` is true and `clip_tips_tracked` otherwise; `Failed`
/// keeps the legacy predecessor test.
pub fn simplify_graph_with(graph: &mut CdbgGraph, params: &SimplifyParams) -> SimplifyStats {
    let state = graph.resolver_state();
    let aggressive = match state {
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
            let (tips, bp) = if matches!(
                state,
                ResolverLifecycleState::NeverRun | ResolverLifecycleState::Completed
            ) && params.use_sibling_tip_test
            {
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

/// Deletes `id` and strips every edge into it through the prebuilt in-neighbour
/// index `in_nbrs` (see `build_in_neighbors`) instead of one full
/// `graph.nodes` scan per deletion (M6B-1 Class A speedup).
///
/// The graph state after the call is identical to the former full-scan
/// deletion (`delete_node_fullscan`), residual edges on deleted nodes
/// included:
/// - `in_nbrs[id]` lists every node, deleted ones included, that held an edge
///   to `id` when the index was built. The victim's own lists are cleared
///   first, which also covers its self-loops, the one thing the index omits.
/// - Callers keep the index only inside a deletion-only window: no edge is
///   added between the build and the last use, so the list stays a superset
///   of the current holders. Rebuild it after any add-edge or rewire.
/// - `retain` is order-stable and a no-op on a list without a match, so
///   untouched lists keep their exact order and holders lose exactly the
///   edges naming `id`.
#[inline]
fn delete_node_indexed(graph: &mut CdbgGraph, id: u32, in_nbrs: &[Vec<u32>]) -> usize {
    // Test-build-only differential hook: run the retained full-scan reference
    // so old-vs-new equivalence is asserted on the production decision logic.
    #[cfg(test)]
    {
        if FORCE_FULLSCAN_DELETE.with(|flag| flag.get()) {
            return delete_node_fullscan(graph, id);
        }
    }
    let in_nbrs = &in_nbrs[id as usize];
    #[cfg(debug_assertions)]
    assert_in_nbrs_cover_holders(graph, id, in_nbrs);
    delete_node_with_in_neighbors(graph, id, in_nbrs)
}

/// Debug-only guard of the `delete_node_indexed` contract: every node still
/// holding an edge into `id` must be listed in `in_nbrs`.
#[cfg(debug_assertions)]
fn assert_in_nbrs_cover_holders(graph: &CdbgGraph, id: u32, in_nbrs: &[u32]) {
    for (src, node) in graph.nodes.iter().enumerate() {
        if src as u32 != id
            && !in_nbrs.contains(&(src as u32))
            && node
                .edges_fwd
                .iter()
                .chain(node.edges_rev.iter())
                .any(|e| e.target.id() == id)
        {
            panic!(
                "in-neighbour index for node {id} misses holder {src}: the index \
                 predates an added edge; rebuild it after add-edge or rewire"
            );
        }
    }
}

// Test-build-only switch that routes `delete_node_indexed` through the
// full-scan reference for old-vs-new differential tests.
#[cfg(test)]
thread_local! {
    static FORCE_FULLSCAN_DELETE: std::cell::Cell<bool> = std::cell::Cell::new(false);
}

/// Pre-M6B-1 deletion primitive: one full `graph.nodes` scan per deletion.
/// Retained verbatim as the differential-test oracle for `delete_node_indexed`.
#[cfg(test)]
fn delete_node_fullscan(graph: &mut CdbgGraph, id: u32) -> usize {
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

/// Full-scan strip: drops every edge into `id` from all nodes (oracle only).
#[cfg(test)]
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
    if tips.is_empty() {
        return (removed, removed_bp);
    }
    // M6B-1 Class A: strip through an in-neighbour index instead of one full
    // `graph.nodes` scan per deleted tip (was O(tips x N)). The index is built
    // after the last read of the tip scan and this loop only removes edges.
    let in_nbrs = build_in_neighbors(graph);
    for tip_id in tips {
        let bp = delete_node_indexed(graph, tip_id, &in_nbrs);
        if bp > 0 || graph.nodes[tip_id as usize].is_deleted {
            // Deletion returns 0 only when the node was already deleted.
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

    if planned.is_empty() {
        return (0, 0, refused_pairs.len());
    }
    // M6B-1 Class A: in-neighbour index for the deletions below instead of one
    // full `graph.nodes` scan per popped arm. The planning loop above only
    // reads, and the apply loop below changes no edge except by deletion.
    let in_nbrs = build_in_neighbors(graph);
    let mut popped_count = 0usize;
    let mut popped_bp = 0usize;
    for (del_id, keep_id) in planned {
        if graph.nodes[del_id as usize].is_deleted || graph.nodes[keep_id as usize].is_deleted {
            continue;
        }
        let added = graph.nodes[del_id as usize].kmer_cov;
        graph.nodes[keep_id as usize].kmer_cov += added;
        let bp = delete_node_indexed(graph, del_id, &in_nbrs);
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

const EC_HARD_LENGTH_CEILING: u32 = 309;
const EC_MAX_DISTINCT_HANDLES: usize = 256;
const EC_MAX_EXAMINED_ARCS: usize = 1_024;

/// Verifies an ordinary byte-valid oriented overlap `o ∈ {k - 1, k}` between
/// `src_seq` and `dst_seq`, requiring stored arena lengths to match `seq_len`.
#[inline]
fn is_valid_ordinary_overlap(
    graph: &CdbgGraph,
    src: DirUnitigId,
    src_seq: &[u8],
    dst: DirUnitigId,
    dst_seq: &[u8],
    overlap_k: u8,
) -> bool {
    let k = graph.k;
    let o = overlap_k as usize;
    if o == 0 || (o != k.saturating_sub(1) && o != k) {
        return false;
    }
    let src_node = &graph.nodes[src.id() as usize];
    let dst_node = &graph.nodes[dst.id() as usize];
    if src_seq.len() != src_node.seq_len as usize || dst_seq.len() != dst_node.seq_len as usize {
        return false;
    }
    if o > src_seq.len() || o > dst_seq.len() {
        return false;
    }
    src_seq[src_seq.len() - o..] == dst_seq[..o]
}

/// Searches for a live oriented bypass from `u_handle` to `v_handle` excluding
/// both orientations of `bridge_id`, circular nodes, internal revisits to
/// either physical flank, and arrival at `~v_handle`.
///
/// Path distance charges `len(next) - o` when entering an internal node and
/// `k - o` when entering terminal `v_handle` (RC-invariant extension to the
/// first `k` bases of `v_handle`). Bounded by `span_limit`, 256 distinct
/// oriented handles, and 1,024 examined arcs.
fn has_live_oriented_bypass(
    graph: &CdbgGraph,
    bridge_id: u32,
    u_handle: DirUnitigId,
    v_handle: DirUnitigId,
    span_limit: usize,
) -> bool {
    let n = graph.nodes.len();
    let k = graph.k;
    let u_phys = u_handle.id();
    let v_twin = v_handle.twin();

    let mut best_dist: HashMap<DirUnitigId, usize> = HashMap::new();
    let mut heap: BinaryHeap<Reverse<(usize, u32)>> = BinaryHeap::new();
    best_dist.insert(u_handle, 0);
    heap.push(Reverse((0, u_handle.0)));

    let mut examined_arcs = 0usize;

    while let Some(Reverse((dist, raw_h))) = heap.pop() {
        let h = DirUnitigId(raw_h);
        if best_dist.get(&h).copied() != Some(dist) {
            continue;
        }
        if h == v_handle {
            return true;
        }

        let h_node = &graph.nodes[h.id() as usize];
        if h_node.is_deleted || h_node.is_circular {
            continue;
        }
        let h_seq = graph.get_stranded_seq(h);
        if h_seq.len() != h_node.seq_len as usize {
            continue;
        }

        let mut outgoing: Vec<GraphEdge> = h_node.edges(h.is_rc()).iter().copied().collect();
        outgoing.sort_by_key(|e| (e.target, e.overlap_k));

        for edge in outgoing {
            examined_arcs += 1;
            if examined_arcs > EC_MAX_EXAMINED_ARCS {
                return false;
            }
            let next = edge.target;
            let next_id = next.id();
            if next_id as usize >= n || next_id == bridge_id || next_id == u_phys || next == v_twin
            {
                continue;
            }
            let next_node = &graph.nodes[next_id as usize];
            if next_node.is_deleted || next_node.is_circular {
                continue;
            }

            let next_seq = graph.get_stranded_seq(next);
            if !is_valid_ordinary_overlap(graph, h, &h_seq, next, &next_seq, edge.overlap_k) {
                continue;
            }

            let o = edge.overlap_k as usize;
            let step_cost = if next == v_handle {
                k.saturating_sub(o)
            } else {
                next_seq.len().saturating_sub(o)
            };
            let cand = dist.saturating_add(step_cost);
            if cand > span_limit {
                continue;
            }

            if next == v_handle {
                if best_dist.contains_key(&v_handle) || best_dist.len() < EC_MAX_DISTINCT_HANDLES {
                    return true;
                }
                continue;
            }

            match best_dist.get(&next).copied() {
                Some(prev) if cand >= prev => {}
                Some(_) => {
                    best_dist.insert(next, cand);
                    heap.push(Reverse((cand, next.0)));
                }
                None => {
                    if best_dist.len() >= EC_MAX_DISTINCT_HANDLES {
                        continue;
                    }
                    best_dist.insert(next, cand);
                    heap.push(Reverse((cand, next.0)));
                }
            }
        }
    }

    false
}

/// Delete a short, solid-floor bridge between two flanks that are each at least
/// `ec_flank_ratio` times deeper, ONLY when a live oriented alternative bypass
/// between the oriented flanks is proved within bounded span, handle, and arc
/// budgets (M1C-04 / `FB-AUD-010.1`). Does not write an edge between the flanks.
pub fn remove_erroneous_connections(
    graph: &mut CdbgGraph,
    params: &SimplifyParams,
) -> (usize, usize) {
    let n = graph.nodes.len();
    let dynamic_limit = max_ec_length(graph.k as u32, params.read_length);
    let ec_len_cap = EC_HARD_LENGTH_CEILING
        .min(params.max_ec_length)
        .min(dynamic_limit);
    let span_limit = 2usize.saturating_mul(ec_len_cap as usize);

    let mut removed = 0usize;
    let mut removed_bp = 0usize;
    // M6B-1 Class A: in-neighbour index for the deletions below, built at the
    // first one. Before that point this loop only reads; after it, it only
    // reads and deletes, so the index stays a superset of every later holder.
    let mut in_nbrs: Option<Vec<Vec<u32>>> = None;

    for id in 0..n as u32 {
        let (u_handle, v_handle) = {
            let node = &graph.nodes[id as usize];
            if node.is_deleted || node.is_circular {
                continue;
            }
            if node.kmer_cov > params.solid_floor || node.seq_len > ec_len_cap {
                continue;
            }
            if node.edges_fwd.len() != 1 || node.edges_rev.len() != 1 {
                continue;
            }
            let fwd_edge = node.edges_fwd[0];
            let rev_edge = node.edges_rev[0];
            let u_handle = rev_edge.target.twin();
            let v_handle = fwd_edge.target;
            let pred = u_handle.id();
            let succ = v_handle.id();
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
            // Verify reciprocal flank edges: `U -> B+` and `~V -> B-`.
            let b_fwd = DirUnitigId::new(id, false);
            let b_rev = DirUnitigId::new(id, true);
            let u_to_b = pred_node.find_edge(u_handle.is_rc(), b_fwd, rev_edge.overlap_k);
            let v_twin_to_b =
                succ_node.find_edge(v_handle.twin().is_rc(), b_rev, fwd_edge.overlap_k);
            if u_to_b.map(|e| e.support) != Some(rev_edge.support)
                || v_twin_to_b.map(|e| e.support) != Some(fwd_edge.support)
            {
                continue;
            }
            (u_handle, v_handle)
        };

        if !has_live_oriented_bypass(graph, id, u_handle, v_handle, span_limit) {
            continue;
        }

        let in_nbrs = in_nbrs.get_or_insert_with(|| build_in_neighbors(graph));
        let bp = delete_node_indexed(graph, id, in_nbrs.as_slice());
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
    if victims.is_empty() {
        return (removed, removed_bp);
    }
    // M6B-1 Class A: in-neighbour index for the deletions below instead of one
    // full `graph.nodes` scan per isolated node. The victim scan above only
    // reads and this loop only removes edges.
    let in_nbrs = build_in_neighbors(graph);
    for id in victims {
        let bp = delete_node_indexed(graph, id, &in_nbrs);
        if bp > 0 {
            removed += 1;
            removed_bp += bp;
        }
    }
    (removed, removed_bp)
}

struct RdeComponent {
    members: Vec<u32>,
    non_circular_count: usize,
    /// `(top10_ids, base_weighted_median_depth)` when `non_circular_count >= 10`.
    reference: Option<([u32; 10], f32)>,
}

fn compute_component_reference(
    graph: &CdbgGraph,
    members: &[u32],
) -> (usize, Option<([u32; 10], f32)>) {
    let mut eligible: Vec<u32> = members
        .iter()
        .copied()
        .filter(|&id| {
            let node = &graph.nodes[id as usize];
            !node.is_deleted && !node.is_circular
        })
        .collect();
    let non_circular_count = eligible.len();
    if non_circular_count < 10 {
        return (non_circular_count, None);
    }
    eligible.sort_by(|&a, &b| {
        let la = graph.nodes[a as usize].seq_len;
        let lb = graph.nodes[b as usize].seq_len;
        lb.cmp(&la).then(a.cmp(&b))
    });
    let mut top10_ids = [0u32; 10];
    top10_ids.copy_from_slice(&eligible[..10]);

    let mut samples: Vec<(f32, u32, u32)> = top10_ids
        .iter()
        .map(|&id| {
            let node = &graph.nodes[id as usize];
            (node.kmer_cov, node.seq_len, id)
        })
        .collect();
    let total_bp: u64 = samples.iter().map(|s| s.1 as u64).sum();
    if total_bp == 0 {
        return (non_circular_count, None);
    }
    samples.sort_by(|a, b| {
        a.0.partial_cmp(&b.0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(a.2.cmp(&b.2))
    });
    let half = (total_bp + 1) / 2;
    let mut acc = 0u64;
    let mut depth = samples.last().unwrap().0;
    for sample in &samples {
        acc += sample.1 as u64;
        if acc >= half {
            depth = sample.0;
            break;
        }
    }
    (non_circular_count, Some((top10_ids, depth)))
}

/// Computes weak connected components over the specified live physical nodes
/// using both oriented adjacency lists symmetrically.
fn weak_connected_components_subset(graph: &CdbgGraph, subset: &[u32]) -> Vec<Vec<u32>> {
    let n = graph.nodes.len();
    let mut in_subset = vec![false; n];
    for &id in subset {
        if (id as usize) < n && !graph.nodes[id as usize].is_deleted {
            in_subset[id as usize] = true;
        }
    }

    // Build symmetric undirected adjacency restricted to `subset`.
    let mut adj: HashMap<u32, Vec<u32>> = HashMap::with_capacity(subset.len());
    for &u in subset {
        if !in_subset[u as usize] {
            continue;
        }
        adj.entry(u).or_default();
        let node = &graph.nodes[u as usize];
        for e in node.edges_fwd.iter().chain(node.edges_rev.iter()) {
            let v = e.target.id();
            if (v as usize) < n && in_subset[v as usize] && v != u {
                adj.entry(u).or_default().push(v);
                adj.entry(v).or_default().push(u);
            }
        }
    }

    let mut visited = vec![false; n];
    let mut components = Vec::new();
    let mut queue = VecDeque::new();

    for &start in subset {
        if !in_subset[start as usize] || visited[start as usize] {
            continue;
        }
        visited[start as usize] = true;
        queue.push_back(start);
        let mut members = Vec::new();
        while let Some(u) = queue.pop_front() {
            members.push(u);
            if let Some(nbrs) = adj.get(&u) {
                for &v in nbrs {
                    if !visited[v as usize] {
                        visited[v as usize] = true;
                        queue.push_back(v);
                    }
                }
            }
        }
        members.sort_unstable();
        components.push(members);
    }

    components
}

struct RdeBfsScratch {
    visit_stamp: Vec<u32>,
    stamp: u32,
    queue: VecDeque<u32>,
}

impl RdeBfsScratch {
    fn new(n: usize) -> Self {
        Self {
            visit_stamp: vec![0; n],
            stamp: 0,
            queue: VecDeque::new(),
        }
    }

    fn next_stamp(&mut self) {
        if self.stamp == u32::MAX {
            self.visit_stamp.fill(0);
            self.stamp = 0;
        }
        self.stamp += 1;
    }

    fn is_visited(&self, id: u32) -> bool {
        self.visit_stamp[id as usize] == self.stamp
    }

    /// Runs BFS from `start` over live symmetric edges (outgoing + `in_neighbors`).
    ///
    /// When `targets` is non-empty (sorted, duplicate-free, containing `start`,
    /// `targets.len() >= 2`), returns `(true, _)` as soon as all nodes in `targets`
    /// are reached (proving the component stayed connected). Otherwise explores the
    /// full connected piece and returns `(false, piece)`.
    fn bfs_piece(
        &mut self,
        graph: &CdbgGraph,
        in_neighbors: &[Vec<u32>],
        start: u32,
        targets: &[u32],
    ) -> (bool, Vec<u32>) {
        let n = graph.nodes.len();
        self.queue.clear();
        self.visit_stamp[start as usize] = self.stamp;
        self.queue.push_back(start);
        let mut piece = Vec::new();
        let mut reached = 1usize;

        while let Some(u) = self.queue.pop_front() {
            piece.push(u);
            let node_u = &graph.nodes[u as usize];
            let out_iter = node_u
                .edges_fwd
                .iter()
                .chain(node_u.edges_rev.iter())
                .map(|e| e.target.id());
            let in_iter = in_neighbors[u as usize].iter().copied();
            for v in out_iter.chain(in_iter) {
                let vi = v as usize;
                if vi >= n || graph.nodes[vi].is_deleted || self.visit_stamp[vi] == self.stamp {
                    continue;
                }
                self.visit_stamp[vi] = self.stamp;
                if !targets.is_empty() && targets.binary_search(&v).is_ok() {
                    reached += 1;
                    if reached == targets.len() {
                        return (true, piece);
                    }
                }
                self.queue.push_back(v);
            }
        }
        (false, piece)
    }
}

/// Builds sorted, duplicate-free incoming physical neighbor lists (`src != dst`)
/// across all nodes in `graph`, deleted sources included.
///
/// Snapshot semantics (M6B-1): a list stays a superset of its target's holders
/// only while no edge is added or rewired. Removing edges needs no upkeep; an
/// index must be rebuilt after any add-edge or rewire (e.g. `recompact_graph`)
/// before it is used for deletion again.
fn build_in_neighbors(graph: &CdbgGraph) -> Vec<Vec<u32>> {
    let n = graph.nodes.len();
    let mut in_neighbors: Vec<Vec<u32>> = vec![Vec::new(); n];
    for (src, node) in graph.nodes.iter().enumerate() {
        let src_u32 = src as u32;
        for e in node.edges_fwd.iter().chain(node.edges_rev.iter()) {
            let tid = e.target.id() as usize;
            if tid < n && tid != src {
                let list = &mut in_neighbors[tid];
                if list.last().copied() != Some(src_u32) {
                    list.push(src_u32);
                }
            }
        }
    }
    in_neighbors
}

fn delete_node_with_in_neighbors(graph: &mut CdbgGraph, id: u32, in_nbrs: &[u32]) -> usize {
    let node = &mut graph.nodes[id as usize];
    if node.is_deleted {
        return 0;
    }
    let bp = node.seq_len as usize;
    node.is_deleted = true;
    node.edges_fwd.clear();
    node.edges_rev.clear();
    for &src in in_nbrs {
        let other = &mut graph.nodes[src as usize];
        other.edges_fwd.retain(|e| e.target.id() != id);
        other.edges_rev.retain(|e| e.target.id() != id);
    }
    bp
}

/// For each node id, how many live neighbor sides contain only that node and
/// would become empty if it were deleted.
fn sides_emptied_by_deletion(graph: &CdbgGraph) -> Vec<u32> {
    let mut counts = vec![0u32; graph.nodes.len()];
    for (src, node) in graph.nodes.iter().enumerate() {
        if node.is_deleted {
            continue;
        }
        for side in [&node.edges_fwd, &node.edges_rev] {
            let Some(tid) = exclusive_live_target(graph, side) else {
                continue;
            };
            if tid as usize != src {
                counts[tid as usize] += 1;
            }
        }
    }
    counts
}

/// Delete non-circular unitigs strictly below `relative_depth_fraction` times
/// their **own connected component's** base-weighted median depth of the ten
/// longest live non-circular unitigs, when the unitig is already a dead end or
/// deleting it does not increase the dead-end count (M1C-04 / `FB-AUD-010.2`).
///
/// Components with fewer than ten eligible unitigs are skipped. Whenever a
/// deletion splits its component, removes a top-ten reference node, or drops
/// the component's eligible count below ten, the affected component membership
/// and reference are invalidated and recomputed immediately before considering
/// the next candidate.
pub fn filter_relative_dead_ends(graph: &mut CdbgGraph, params: &SimplifyParams) -> (usize, usize) {
    let n = graph.nodes.len();
    let live_ids: Vec<u32> = (0..n as u32)
        .filter(|&id| !graph.nodes[id as usize].is_deleted)
        .collect();
    if live_ids.is_empty() {
        return (0, 0);
    }

    let in_neighbors = build_in_neighbors(graph);
    let mut emptying = sides_emptied_by_deletion(graph);
    let raw_comps = weak_connected_components_subset(graph, &live_ids);
    let mut node_to_comp = vec![usize::MAX; n];
    let mut components: Vec<RdeComponent> = Vec::with_capacity(raw_comps.len());
    for members in raw_comps {
        let comp_idx = components.len();
        for &id in &members {
            node_to_comp[id as usize] = comp_idx;
        }
        let (non_circular_count, reference) = compute_component_reference(graph, &members);
        components.push(RdeComponent {
            members,
            non_circular_count,
            reference,
        });
    }

    let mut bfs = RdeBfsScratch::new(n);
    let mut live_neighbors: Vec<u32> = Vec::new();
    let mut removed = 0usize;
    let mut removed_bp = 0usize;

    for id in 0..n as u32 {
        let comp_idx = node_to_comp[id as usize];
        if comp_idx == usize::MAX {
            continue;
        }
        let (top10_ids, depth) = match components[comp_idx].reference {
            Some(r) => r,
            None => continue,
        };
        {
            let node = &graph.nodes[id as usize];
            if node.is_deleted
                || node.is_circular
                || node.seq_len > params.max_relative_dead_end_len
                || node.kmer_cov >= params.relative_depth_fraction * depth
            {
                continue;
            }
            let already_dead_end =
                live_side_empty(graph, &node.edges_fwd) || live_side_empty(graph, &node.edges_rev);
            if !already_dead_end {
                // Fast snapshot/degree prefilter before live empty-side recheck:
                // `emptying[id]` is a sound lower bound on live neighbor sides
                // whose sole live target is `id`. With 0 empty sides on `id`,
                // `emptying[id] > 0` guarantees `dead_end_change > 0`.
                if emptying[id as usize] > 0 {
                    continue;
                }
                if dead_end_change_from_in_neighbors(graph, id, &in_neighbors[id as usize]) > 0 {
                    continue;
                }
            }
        }

        // Collect distinct live physical neighbors of `id` BEFORE deletion to
        // detect whether removing `id` could split `comp_idx`.
        live_neighbors.clear();
        {
            let node = &graph.nodes[id as usize];
            for e in node.edges_fwd.iter().chain(node.edges_rev.iter()) {
                let tid = e.target.id();
                if tid != id && (tid as usize) < n && !graph.nodes[tid as usize].is_deleted {
                    live_neighbors.push(tid);
                }
            }
            for &src in &in_neighbors[id as usize] {
                if src != id && !graph.nodes[src as usize].is_deleted {
                    live_neighbors.push(src);
                }
            }
            live_neighbors.sort_unstable();
            live_neighbors.dedup();
        }

        // Maintain `emptying` as a sound lower bound when `id` is deleted:
        // only `id`'s own sides can stop contributing to another node's count.
        {
            let node = &graph.nodes[id as usize];
            for side in [&node.edges_fwd, &node.edges_rev] {
                let Some(tid) = exclusive_live_target(graph, side) else {
                    continue;
                };
                if tid != id {
                    emptying[tid as usize] = emptying[tid as usize].saturating_sub(1);
                }
            }
        }

        let bp = delete_node_with_in_neighbors(graph, id, &in_neighbors[id as usize]);
        if bp == 0 {
            continue;
        }
        removed += 1;
        removed_bp += bp;
        node_to_comp[id as usize] = usize::MAX;

        // Invalidate affected component immediately before considering the next
        // deletion (`NOTE-04`). For non-splitting deletions outside top-10 while
        // the component remains at >= 10 eligible nodes, update size in O(1)
        // without scanning or copying `members`.
        let was_in_top10 = top10_ids.contains(&id);
        let stayed_connected = if live_neighbors.len() <= 1 {
            true
        } else {
            bfs.next_stamp();
            let (connected, mut first_piece) =
                bfs.bfs_piece(graph, &in_neighbors, live_neighbors[0], &live_neighbors);
            if !connected {
                first_piece.sort_unstable();
                let (cnt0, ref0) = compute_component_reference(graph, &first_piece);
                components[comp_idx] = RdeComponent {
                    members: first_piece,
                    non_circular_count: cnt0,
                    reference: ref0,
                };
                for &nb in &live_neighbors[1..] {
                    if bfs.is_visited(nb) {
                        continue;
                    }
                    let (_, mut piece) = bfs.bfs_piece(graph, &in_neighbors, nb, &[]);
                    piece.sort_unstable();
                    let new_idx = components.len();
                    for &m in &piece {
                        node_to_comp[m as usize] = new_idx;
                    }
                    let (cnt, reference) = compute_component_reference(graph, &piece);
                    components.push(RdeComponent {
                        members: piece,
                        non_circular_count: cnt,
                        reference,
                    });
                }
            }
            connected
        };

        if stayed_connected {
            let comp = &mut components[comp_idx];
            comp.non_circular_count = comp.non_circular_count.saturating_sub(1);
            if comp.non_circular_count < 10 {
                comp.reference = None;
            } else if was_in_top10 {
                comp.members
                    .retain(|&m| !graph.nodes[m as usize].is_deleted);
                let (cnt, reference) = compute_component_reference(graph, &comp.members);
                comp.non_circular_count = cnt;
                comp.reference = reference;
            }
        }
    }

    (removed, removed_bp)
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

/// Change in the number of empty sides if `id` is deleted, inspecting only
/// nodes in `in_nbrs` (a superset of all live nodes with edges targeting `id`).
fn dead_end_change_from_in_neighbors(graph: &CdbgGraph, id: u32, in_nbrs: &[u32]) -> i32 {
    let node = &graph.nodes[id as usize];
    let empty_sides = i32::from(live_side_empty(graph, &node.edges_fwd))
        + i32::from(live_side_empty(graph, &node.edges_rev));
    let mut created = 0i32;
    for &src in in_nbrs {
        if src == id {
            continue;
        }
        let other = &graph.nodes[src as usize];
        if other.is_deleted {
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

/// Change in the number of empty sides if `id` is deleted.
///
/// Negative when the node already contributes more dead ends than its removal
/// would create. A unique bridge between two otherwise-connected flanks is `+2`.
#[cfg(test)]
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

fn live_side_empty(graph: &CdbgGraph, side: &smallvec::SmallVec<[GraphEdge; 4]>) -> bool {
    !side.iter().any(|edge| {
        let idx = edge.target.id() as usize;
        idx < graph.nodes.len() && !graph.nodes[idx].is_deleted
    })
}

/// Bidirected recompaction of maximal unbranched 1-out / 1-in paths
/// (M1C-03 / `FB-AUD-004.1`).
///
/// Uses a deterministic oriented-handle work queue initialized in ascending
/// `(id, strand)` order, gating on live oriented degrees (`outdeg(x) == 1 &&
/// outdeg(~y) == 1`), verified reciprocal edge identity, and byte-valid
/// overlap `o ∈ {k - 1, k}`. Updates `kmer_cov` with the exact overlap-consistent
/// k-mer-weighted mean and rewires only touched neighbors locally.
pub fn recompact_graph(graph: &mut CdbgGraph) -> bool {
    let n = graph.nodes.len();
    if n == 0 {
        return false;
    }

    let mut queue: VecDeque<DirUnitigId> = VecDeque::with_capacity(2 * n);
    let mut in_queue: Vec<bool> = vec![false; 2 * n];
    let enqueue = |queue: &mut VecDeque<DirUnitigId>, in_queue: &mut [bool], h: DirUnitigId| {
        let idx = h.0 as usize;
        if idx < in_queue.len() && !in_queue[idx] {
            in_queue[idx] = true;
            queue.push_back(h);
        }
    };

    for id in 0..n as u32 {
        let node = &graph.nodes[id as usize];
        if !node.is_deleted && !node.is_circular {
            enqueue(&mut queue, &mut in_queue, DirUnitigId::new(id, false));
            enqueue(&mut queue, &mut in_queue, DirUnitigId::new(id, true));
        }
    }

    let k = graph.k;
    let mut recompacted = false;

    while let Some(x) = queue.pop_front() {
        in_queue[x.0 as usize] = false;
        let u = x.id();
        if (u as usize) >= n
            || graph.nodes[u as usize].is_deleted
            || graph.nodes[u as usize].is_circular
        {
            continue;
        }

        let x_edges = graph.nodes[u as usize].edges(x.is_rc());
        if x_edges.len() != 1 {
            continue;
        }
        let edge = x_edges[0];
        let y = edge.target;
        let v = y.id();
        if v == u
            || (v as usize) >= n
            || graph.nodes[v as usize].is_deleted
            || graph.nodes[v as usize].is_circular
        {
            continue;
        }

        let y_twin = y.twin();
        let x_twin = x.twin();
        let y_in_edges = graph.nodes[v as usize].edges(y_twin.is_rc());
        if y_in_edges.len() != 1 {
            continue;
        }
        let recip = y_in_edges[0];
        if recip.target != x_twin
            || recip.overlap_k != edge.overlap_k
            || recip.support != edge.support
        {
            continue;
        }

        let o = edge.overlap_k as usize;
        if o == 0 || (o != k.saturating_sub(1) && o != k) {
            continue;
        }

        let seq_x = graph.get_stranded_seq(x);
        let seq_y = graph.get_stranded_seq(y);
        if seq_x.len() != graph.nodes[u as usize].seq_len as usize
            || seq_y.len() != graph.nodes[v as usize].seq_len as usize
        {
            continue;
        }
        if seq_x.len() < k || seq_y.len() < k || o > seq_x.len() || o > seq_y.len() {
            continue;
        }
        if seq_x[seq_x.len() - o..] != seq_y[..o] {
            continue;
        }

        let n_u = (seq_x.len() as i64) - (k as i64) + 1;
        let n_v = (seq_y.len() as i64) - (k as i64) + 1;
        let n_s = ((o as i64) - (k as i64) + 1).max(0);
        let n_m = n_u + n_v - n_s;
        let merged_len = seq_x.len() + seq_y.len() - o;
        if n_u <= 0 || n_v <= 0 || n_m <= 0 || n_m != (merged_len as i64) - (k as i64) + 1 {
            continue;
        }

        // Snapshot incident arcs of `y` (outgoing frontier) and `~x` (incoming frontier)
        // and validate all reciprocals before mutating any graph state.
        let y_out_snapshot: Vec<GraphEdge> = graph.nodes[v as usize]
            .edges(y.is_rc())
            .iter()
            .copied()
            .collect();
        let x_twin_snapshot: Vec<GraphEdge> = graph.nodes[u as usize]
            .edges(x_twin.is_rc())
            .iter()
            .copied()
            .collect();

        let mut valid_rewrite = true;
        for &e in &y_out_snapshot {
            let z = e.target;
            let zid = z.id() as usize;
            if zid >= n || graph.nodes[zid].is_deleted {
                valid_rewrite = false;
                break;
            }
            let r = graph.nodes[zid].find_edge(z.twin().is_rc(), y_twin, e.overlap_k);
            if r.map(|re| re.support) != Some(e.support) {
                valid_rewrite = false;
                break;
            }
        }
        if !valid_rewrite {
            continue;
        }
        for &e in &x_twin_snapshot {
            let w = e.target;
            let wid = w.id() as usize;
            if wid >= n || graph.nodes[wid].is_deleted {
                valid_rewrite = false;
                break;
            }
            let r = graph.nodes[wid].find_edge(w.twin().is_rc(), x, e.overlap_k);
            if r.map(|re| re.support) != Some(e.support) {
                valid_rewrite = false;
                break;
            }
        }
        if !valid_rewrite {
            continue;
        }

        let map_handle = |h: DirUnitigId| -> DirUnitigId {
            if h == y {
                x
            } else if h == y_twin {
                x_twin
            } else {
                h
            }
        };

        let mut new_x_out: smallvec::SmallVec<[GraphEdge; 4]> = smallvec::SmallVec::new();
        for &e in &y_out_snapshot {
            let mapped = GraphEdge::with_support(map_handle(e.target), e.overlap_k, e.support);
            if let Some(existing) = new_x_out
                .iter()
                .find(|ex| ex.target == mapped.target && ex.overlap_k == mapped.overlap_k)
            {
                if existing.support != mapped.support {
                    valid_rewrite = false;
                    break;
                }
            } else {
                new_x_out.push(mapped);
            }
        }
        let mut new_x_twin_out: smallvec::SmallVec<[GraphEdge; 4]> = smallvec::SmallVec::new();
        for &e in &x_twin_snapshot {
            let mapped = GraphEdge::with_support(map_handle(e.target), e.overlap_k, e.support);
            if let Some(existing) = new_x_twin_out
                .iter()
                .find(|ex| ex.target == mapped.target && ex.overlap_k == mapped.overlap_k)
            {
                if existing.support != mapped.support {
                    valid_rewrite = false;
                    break;
                }
            } else {
                new_x_twin_out.push(mapped);
            }
        }
        if !valid_rewrite {
            continue;
        }
        new_x_out.sort_by_key(|e| (e.target, e.overlap_k));
        new_x_twin_out.sort_by_key(|e| (e.target, e.overlap_k));

        // Spell `M = S(x) || S(y)[o..]`, storing `M` for forward `x` or `RC(M)`
        // for reverse `x` so `get_stranded_seq(x) == M`.
        let mut merged_seq = seq_x;
        merged_seq.extend_from_slice(&seq_y[o..]);
        let stored_seq = if x.is_rc() {
            reverse_complement_ascii(&merged_seq)
        } else {
            merged_seq
        };

        let cov_u = graph.nodes[u as usize].kmer_cov as f64;
        let cov_v = graph.nodes[v as usize].kmer_cov as f64;
        let half_s = 0.5 * (n_s as f64);
        let merged_cov =
            (((n_u as f64 - half_s) * cov_u + (n_v as f64 - half_s) * cov_v) / (n_m as f64)) as f32;

        // Commit survivor sequence, length, depth, and adjacency lists, rewire
        // touched external neighbors locally, and delete absorbed node `v`.
        let new_seq_id = graph.arena.push_seq(&stored_seq);
        {
            let survivor = &mut graph.nodes[u as usize];
            survivor.seq_id = new_seq_id;
            survivor.seq_len = merged_len as u32;
            survivor.kmer_cov = merged_cov;
            *survivor.edges_mut(x.is_rc()) = new_x_out.clone();
            *survivor.edges_mut(x_twin.is_rc()) = new_x_twin_out.clone();
        }

        let mut touched_neighbors: Vec<u32> = Vec::new();
        for &e in &y_out_snapshot {
            let z = e.target;
            let zid = z.id();
            if zid != u && zid != v {
                let z_twin = z.twin();
                let list = graph.nodes[zid as usize].edges_mut(z_twin.is_rc());
                let mut replaced = false;
                for item in list.iter_mut() {
                    if item.target == y_twin
                        && item.overlap_k == e.overlap_k
                        && item.support == e.support
                    {
                        item.target = x_twin;
                        replaced = true;
                        break;
                    }
                }
                debug_assert!(
                    replaced,
                    "validated reciprocal edge {:?} -> {:?} (ov={}) missing during local rewire",
                    z_twin, y_twin, e.overlap_k
                );
                list.sort_by_key(|edge| (edge.target, edge.overlap_k));
                touched_neighbors.push(zid);
            }
        }
        for &e in &new_x_twin_out {
            let wid = e.target.id();
            if wid != u && wid != v {
                touched_neighbors.push(wid);
            }
        }

        {
            let absorbed = &mut graph.nodes[v as usize];
            absorbed.edges_fwd.clear();
            absorbed.edges_rev.clear();
            absorbed.is_deleted = true;
        }

        recompacted = true;

        // Requeue survivor orientations and touched neighbor orientations in
        // deterministic order.
        enqueue(&mut queue, &mut in_queue, DirUnitigId::new(u, false));
        enqueue(&mut queue, &mut in_queue, DirUnitigId::new(u, true));
        touched_neighbors.sort_unstable();
        touched_neighbors.dedup();
        for nid in touched_neighbors {
            if !graph.nodes[nid as usize].is_deleted && !graph.nodes[nid as usize].is_circular {
                enqueue(&mut queue, &mut in_queue, DirUnitigId::new(nid, false));
                enqueue(&mut queue, &mut in_queue, DirUnitigId::new(nid, true));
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

    /// Allocates a node storing the ACTUAL declared `len` bases (`NOTE-03`),
    /// never truncating to 64 dummy bases so production length and byte-overlap
    /// checks exercise real sequences.
    fn add_len(graph: &mut CdbgGraph, len: u32, cov: f32) -> u32 {
        let seq = vec![b'A'; len.max(1) as usize];
        add_node(graph, cov, &seq)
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

    fn link_dir(graph: &mut CdbgGraph, from: DirUnitigId, to: DirUnitigId, ov: u8, support: u32) {
        graph.nodes[from.id() as usize]
            .add_edge(from.is_rc(), GraphEdge::with_support(to, ov, support));
        if (from, to) != (to.twin(), from.twin()) {
            graph.nodes[to.id() as usize].add_edge(
                to.twin().is_rc(),
                GraphEdge::with_support(from.twin(), ov, support),
            );
        }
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

    fn bare_circle_loops(graph: &mut CdbgGraph, id: u32, support: u32) {
        graph.nodes[id as usize].is_circular = true;
        graph.nodes[id as usize]
            .edges_fwd
            .push(GraphEdge::with_support(
                DirUnitigId::new(id, false),
                0,
                support,
            ));
        graph.nodes[id as usize]
            .edges_rev
            .push(GraphEdge::with_support(
                DirUnitigId::new(id, true),
                0,
                support,
            ));
    }

    fn assert_valid_bidirected_graph(graph: &CdbgGraph) {
        let n = graph.nodes.len();
        for (idx, node) in graph.nodes.iter().enumerate() {
            let id = idx as u32;
            assert_eq!(node.id, id);
            if node.is_deleted {
                continue;
            }
            let seq_fwd = graph.get_unitig_seq(id);
            assert_eq!(
                seq_fwd.len(),
                node.seq_len as usize,
                "live node {id} arena length {} != seq_len {}",
                seq_fwd.len(),
                node.seq_len
            );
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
                let mut seen = BTreeSet::new();
                for e in edges {
                    assert!(
                        seen.insert((e.target, e.overlap_k)),
                        "duplicate edge identity {:?} -> {:?} (ov={})",
                        x,
                        e.target,
                        e.overlap_k
                    );
                    let tid = e.target.id() as usize;
                    assert!(tid < n, "out-of-range target {} from {:?}", tid, x);
                    assert!(
                        !graph.nodes[tid].is_deleted,
                        "dangling edge {:?} -> deleted node {}",
                        x, tid
                    );
                    let recip = graph.nodes[tid]
                        .find_edge(e.target.twin().is_rc(), x.twin(), e.overlap_k)
                        .unwrap_or_else(|| {
                            panic!(
                                "missing reciprocal edge for {:?} -> {:?} (ov={})",
                                x, e.target, e.overlap_k
                            )
                        });
                    assert_eq!(
                        recip.support, e.support,
                        "reciprocal support mismatch for {:?} -> {:?} (ov={})",
                        x, e.target, e.overlap_k
                    );
                    let sy = graph.get_stranded_seq(e.target);
                    let ov = e.overlap_k as usize;
                    assert!(ov > 0 && ov <= sx.len() && ov <= sy.len());
                    assert_eq!(
                        &sx[sx.len() - ov..],
                        &sy[..ov],
                        "overlap byte mismatch for {:?} -> {:?} (ov={})",
                        x,
                        e.target,
                        ov
                    );
                }
            }
        }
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

    /// Connects `n` 2,000 bp 40x reference nodes into `anchor`'s connected
    /// component as a star off `anchor`'s reverse side so component-local RDE
    /// has a defined reference depth and recompaction cannot collapse them.
    fn add_connected_fillers(graph: &mut CdbgGraph, anchor: u32, n: usize) {
        for _ in 0..n {
            let f = add_len(graph, 2000, 40.0);
            link(graph, f, anchor);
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

    /// Bridge fixture with a valid parallel high-coverage oriented bypass
    /// `left -> bypass -> right` whose length differs enough from `mid` that
    /// bubble popping does not consume `mid` before EC runs.
    fn bridge_with_bypass(
        len: u32,
        cov: f32,
        left_cov: f32,
        right_cov: f32,
    ) -> (CdbgGraph, u32, u32, u32, u32) {
        let (mut graph, left, mid, right) = bridge(len, cov, left_cov, right_cov);
        let bypass_len = if len <= 200 { len + 180 } else { 150 };
        let bypass = add_len(&mut graph, bypass_len, left_cov.max(right_cov));
        link(&mut graph, left, bypass);
        link(&mut graph, bypass, right);
        (graph, left, mid, right, bypass)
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
        // Without a parallel bypass, EC must NOT delete the sole bridge.
        let (mut no_bypass, left, mid, right) = bridge(80, 1.5, 40.0, 40.0);
        let (n0, bp0) = remove_erroneous_connections(&mut no_bypass, &params());
        assert_eq!((n0, bp0), (0, 0));
        assert!(!no_bypass.nodes[mid as usize].is_deleted);
        assert!(points_at(&no_bypass, left, mid));
        assert!(points_at(&no_bypass, mid, right));

        // With a valid parallel bypass, EC removes the shallow bridge.
        let (mut graph, left, mid, right, _bypass) = bridge_with_bypass(80, 1.5, 40.0, 40.0);
        let (n, bp) = remove_erroneous_connections(&mut graph, &params());
        assert_eq!(n, 1);
        assert_eq!(bp, 80);
        assert!(graph.nodes[mid as usize].is_deleted);
        assert!(!graph.nodes[left as usize].is_deleted);
        assert!(!graph.nodes[right as usize].is_deleted);
        assert!(!points_at(&graph, left, right));
        assert!(!points_at(&graph, right, left));
        assert_survivors_lack(&graph, mid);

        let (mut graph, _left, mid, _right, _) = bridge_with_bypass(80, 40.0, 40.0, 40.0);
        remove_erroneous_connections(&mut graph, &params());
        assert!(!graph.nodes[mid as usize].is_deleted);

        let (mut graph, _left, mid, _right, _) = bridge_with_bypass(80, 80.0, 40.0, 40.0);
        remove_erroneous_connections(&mut graph, &params());
        assert!(!graph.nodes[mid as usize].is_deleted);

        let (mut graph, _left, mid, _right, _) = bridge_with_bypass(400, 1.5, 40.0, 40.0);
        remove_erroneous_connections(&mut graph, &params());
        assert!(!graph.nodes[mid as usize].is_deleted);

        let (mut at_cap, _left, mid, _right, _) = bridge_with_bypass(309, 1.5, 40.0, 40.0);
        remove_erroneous_connections(&mut at_cap, &params());
        assert!(at_cap.nodes[mid as usize].is_deleted);
        let (mut over, _left, mid, _right, _) = bridge_with_bypass(310, 1.5, 40.0, 40.0);
        remove_erroneous_connections(&mut over, &params());
        assert!(!over.nodes[mid as usize].is_deleted);

        let (mut graph, _left, mid, _right, _) = bridge_with_bypass(80, 1.5, 40.0, 2.0);
        remove_erroneous_connections(&mut graph, &params());
        assert!(!graph.nodes[mid as usize].is_deleted);

        let (mut graph, left, mid, right, _) = bridge_with_bypass(80, 1.5, 40.0, 40.0);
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
        let p1 = add_len(&mut graph, 250, 40.0);
        let r1 = add_len(&mut graph, 2000, 40.0);
        let l2 = add_len(&mut graph, 2000, 40.0);
        let b2 = add_len(&mut graph, 70, 1.0);
        let p2 = add_len(&mut graph, 250, 40.0);
        let r2 = add_len(&mut graph, 2000, 40.0);
        link(&mut graph, l1, b1);
        link(&mut graph, b1, r1);
        link(&mut graph, l1, p1);
        link(&mut graph, p1, r1);
        link(&mut graph, l2, b2);
        link(&mut graph, b2, r2);
        link(&mut graph, l2, p2);
        link(&mut graph, p2, r2);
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

        let (mut graph, left, mid, right, _bypass) = bridge_with_bypass(80, 1.5, 40.0, 40.0);
        protect_flanks(&mut graph, left, right);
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
        bare_circle_loops(&mut graph, circle, 17);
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

        let (mut graph, left, bridge_id, right, _bypass) = bridge_with_bypass(80, 1.5, 40.0, 40.0);
        protect_flanks(&mut graph, left, right);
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
        add_connected_fillers(&mut graph, chrom, 10);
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
        add_connected_fillers(&mut unique, left, 10);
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
        add_connected_fillers(&mut parallel, left, 10);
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
        add_connected_fillers(&mut chrom_tip, chrom, 10);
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
        bare_circle_loops(&mut circle_graph, circle, 19);
        let anchor = add_len(&mut circle_graph, 2000, 40.0);
        add_connected_fillers(&mut circle_graph, anchor, 10);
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
        add_connected_fillers(&mut graph, left, 10);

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
        add_connected_fillers(&mut graph, chrom, 10);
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
        let bypass = add_len(&mut long, 150, 40.0);
        let right = add_len(&mut long, 2000, 40.0);
        link(&mut long, left, mid);
        link(&mut long, mid, right);
        link(&mut long, left, bypass);
        link(&mut long, bypass, right);
        let (n, bp) = remove_erroneous_connections(&mut long, &p);
        assert_eq!((n, bp), (0, 0));
        assert!(!long.nodes[mid as usize].is_deleted);
        assert!(points_at(&long, left, mid));
        assert!(points_at(&long, mid, right));

        let mut at_cap = CdbgGraph::new(55);
        let left = add_len(&mut at_cap, 2000, 40.0);
        let mid = add_len(&mut at_cap, 309, 1.5);
        let bypass = add_len(&mut at_cap, 150, 40.0);
        let right = add_len(&mut at_cap, 2000, 40.0);
        link(&mut at_cap, left, mid);
        link(&mut at_cap, mid, right);
        link(&mut at_cap, left, bypass);
        link(&mut at_cap, bypass, right);
        let (n, bp) = remove_erroneous_connections(&mut at_cap, &p);
        assert_eq!((n, bp), (1, 309));
        assert!(at_cap.nodes[mid as usize].is_deleted);
        assert!(!points_at(&at_cap, left, right));
    }

    #[test]
    fn test_lifecycle_state_guards() {
        let (mut running, left, mid, right, _) = bridge_with_bypass(80, 1.5, 40.0, 40.0);
        let before = running.clone();
        running.set_resolver_state(ResolverLifecycleState::Running);
        let stats = simplify_graph_with(&mut running, &params());
        assert_eq!(stats, SimplifyStats::default());
        assert!(!running.nodes[mid as usize].is_deleted);
        assert!(points_at(&running, left, mid));
        assert!(points_at(&running, mid, right));
        assert_eq!(running.nodes.len(), before.nodes.len());

        let (mut done, left, mid, right, _) = bridge_with_bypass(80, 1.5, 40.0, 40.0);
        protect_flanks(&mut done, left, right);
        done.set_resolver_state(ResolverLifecycleState::Completed);
        let stats = simplify_graph_with(&mut done, &params());
        assert_eq!(stats.removed_ec_count, 0);
        assert_eq!(stats.removed_isolated_count, 0);
        assert_eq!(stats.removed_relative_dead_ends, 0);
        assert!(!done.nodes[mid as usize].is_deleted);
        assert!(points_at(&done, left, mid));
        assert!(points_at(&done, mid, right));

        let (mut failed, left, mid, right, _) = bridge_with_bypass(80, 1.5, 40.0, 40.0);
        protect_flanks(&mut failed, left, right);
        failed.set_resolver_state(ResolverLifecycleState::Failed);
        let stats = simplify_graph_with(&mut failed, &params());
        assert_eq!(stats.removed_ec_count, 0);
        assert!(!failed.nodes[mid as usize].is_deleted);
        assert!(points_at(&failed, left, mid));
        assert!(points_at(&failed, mid, right));

        let (mut fresh, left, mid, right, _) = bridge_with_bypass(80, 1.5, 40.0, 40.0);
        protect_flanks(&mut fresh, left, right);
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

    // ------------------------------------------------------------------
    // Wave M1C tests: Fixture #1, Fixture #2, isolated bare circle
    // preservation, and M1C-04 controls (010.1, 010.2, 010.3, 010.4).
    // ------------------------------------------------------------------

    fn canonical_seq(seq: &[u8]) -> Vec<u8> {
        let rc = reverse_complement_ascii(seq);
        if rc < seq.to_vec() {
            rc
        } else {
            seq.to_vec()
        }
    }

    #[test]
    fn test_m1c03_fixture1_internal_connector_bidirected_recompaction() {
        // M1C-03 Fixture #1: at k=3,
        //   GGAA, TTAA -> AACT -> CTGA -> GATC -> TCGC -> GCAA, GCTT
        // with 2-base overlaps and distinct known external supports.
        let run_case = |flip_mask: u8, perm: [usize; 8]| {
            let mut graph = CdbgGraph::new(3);
            let logical_seqs: [&[u8]; 8] = [
                b"GGAA", // 0: L1
                b"TTAA", // 1: L2
                b"AACT", // 2: C1
                b"CTGA", // 3: C2
                b"GATC", // 4: C3
                b"TCGC", // 5: C4
                b"GCAA", // 6: R1
                b"GCTT", // 7: R2
            ];
            let mut handles = [DirUnitigId::new(0, false); 8];
            for &logical_idx in &perm {
                let flipped = ((flip_mask >> logical_idx) & 1) == 1;
                let seq = if flipped {
                    reverse_complement_ascii(logical_seqs[logical_idx])
                } else {
                    logical_seqs[logical_idx].to_vec()
                };
                let id = add_node(&mut graph, 20.0, &seq);
                handles[logical_idx] = DirUnitigId::new(id, flipped);
            }

            // External branches with distinct supports 11, 13, 17, 19.
            link_dir(&mut graph, handles[0], handles[2], 2, 11);
            link_dir(&mut graph, handles[1], handles[2], 2, 13);
            link_dir(&mut graph, handles[2], handles[3], 2, 21);
            link_dir(&mut graph, handles[3], handles[4], 2, 22);
            link_dir(&mut graph, handles[4], handles[5], 2, 23);
            link_dir(&mut graph, handles[5], handles[6], 2, 17);
            link_dir(&mut graph, handles[5], handles[7], 2, 19);

            assert_valid_bidirected_graph(&graph);
            assert!(recompact_graph(&mut graph));
            assert_valid_bidirected_graph(&graph);
            assert!(
                !recompact_graph(&mut graph),
                "second recompact_graph invocation must return false (fixed point)"
            );

            // 5 live nodes remain: L1, L2, contracted center, R1, R2.
            assert_eq!(graph.num_active_nodes(), 5);
            let center_id = (0..graph.nodes.len() as u32)
                .find(|&id| {
                    !graph.nodes[id as usize].is_deleted
                        && id != handles[0].id()
                        && id != handles[1].id()
                        && id != handles[6].id()
                        && id != handles[7].id()
                })
                .expect("contracted central connector must exist");
            let center_seq = graph.get_unitig_seq(center_id);
            assert_eq!(
                canonical_seq(&center_seq),
                canonical_seq(b"AACTGATCGC"),
                "central 4 nodes must contract to AACTGATCGC (up to RC)"
            );

            // Verify all 4 branch-to-branch spellings and exact external supports.
            let expected_spellings: BTreeSet<Vec<u8>> = [
                b"GGAACTGATCGCAA".as_slice(),
                b"GGAACTGATCGCTT".as_slice(),
                b"TTAACTGATCGCAA".as_slice(),
                b"TTAACTGATCGCTT".as_slice(),
            ]
            .into_iter()
            .map(canonical_seq)
            .collect();

            let mut observed_spellings: BTreeSet<Vec<u8>> = BTreeSet::new();
            for (l_idx, l_sup) in [(0usize, 11u32), (1, 13)] {
                let lh = handles[l_idx];
                let l_edges = graph.nodes[lh.id() as usize].edges(lh.is_rc());
                assert_eq!(l_edges.len(), 1);
                assert_eq!(l_edges[0].support, l_sup);
                assert_eq!(l_edges[0].overlap_k, 2);
                let ch = l_edges[0].target;
                assert_eq!(ch.id(), center_id);

                let c_edges = graph.nodes[ch.id() as usize].edges(ch.is_rc());
                assert_eq!(c_edges.len(), 2);
                for (r_idx, r_sup) in [(6usize, 17u32), (7, 19)] {
                    let rh = handles[r_idx];
                    let e = c_edges
                        .iter()
                        .find(|e| e.target == rh)
                        .expect("outgoing branch must survive");
                    assert_eq!(e.support, r_sup);
                    assert_eq!(e.overlap_k, 2);

                    let mut spelled = graph.get_stranded_seq(lh);
                    let cs = graph.get_stranded_seq(ch);
                    let rs = graph.get_stranded_seq(rh);
                    spelled.extend_from_slice(&cs[2..]);
                    spelled.extend_from_slice(&rs[2..]);
                    observed_spellings.insert(canonical_seq(&spelled));
                }
            }
            assert_eq!(observed_spellings, expected_spellings);
        };

        // Baseline forward orientation, natural ID order.
        run_case(0b0000_0000, [0, 1, 2, 3, 4, 5, 6, 7]);
        // RC-stored internal nodes forcing `- -> +` and `+ -> -` joins.
        run_case(0b0010_1100, [0, 1, 2, 3, 4, 5, 6, 7]);
        // Permuted IDs + flipped orientations across branches and center.
        run_case(0b1011_0101, [5, 7, 2, 0, 4, 6, 1, 3]);
    }

    #[test]
    fn test_m1c03_fixture2_coverage_rewiring_and_special_topologies() {
        // (a) o = k - 1 = 2: AAAC (2x) + ACGG (8x) -> AAACGG, len 6, cov 5.0.
        for (flip_u, flip_v) in [(false, false), (false, true), (true, false), (true, true)] {
            let mut g = CdbgGraph::new(3);
            let su = if flip_u {
                reverse_complement_ascii(b"AAAC")
            } else {
                b"AAAC".to_vec()
            };
            let sv = if flip_v {
                reverse_complement_ascii(b"ACGG")
            } else {
                b"ACGG".to_vec()
            };
            let u = add_node(&mut g, 2.0, &su);
            let v = add_node(&mut g, 8.0, &sv);
            let hu = DirUnitigId::new(u, flip_u);
            let hv = DirUnitigId::new(v, flip_v);
            link_dir(&mut g, hu, hv, 2, 15);
            assert!(recompact_graph(&mut g));
            assert_valid_bidirected_graph(&g);
            assert!(!recompact_graph(&mut g));
            assert_eq!(g.num_active_nodes(), 1);
            let surv = g.nodes.iter().find(|n| !n.is_deleted).unwrap();
            assert_eq!(surv.seq_len, 6);
            assert_eq!(
                canonical_seq(&g.get_unitig_seq(surv.id)),
                canonical_seq(b"AAACGG")
            );
            assert!(
                (surv.kmer_cov - 5.0).abs() < 1e-6,
                "expected exact 5.0, got {} (flip_u={flip_u}, flip_v={flip_v})",
                surv.kmer_cov
            );
        }

        // (b) o = k = 3: AAAC (2x) + AACGG (8x) -> AAACGG, len 6, cov 5.75.
        for (flip_u, flip_v) in [(false, false), (false, true), (true, false), (true, true)] {
            let mut g = CdbgGraph::new(3);
            let su = if flip_u {
                reverse_complement_ascii(b"AAAC")
            } else {
                b"AAAC".to_vec()
            };
            let sv = if flip_v {
                reverse_complement_ascii(b"AACGG")
            } else {
                b"AACGG".to_vec()
            };
            let u = add_node(&mut g, 2.0, &su);
            let v = add_node(&mut g, 8.0, &sv);
            let hu = DirUnitigId::new(u, flip_u);
            let hv = DirUnitigId::new(v, flip_v);
            link_dir(&mut g, hu, hv, 3, 19);
            assert!(recompact_graph(&mut g));
            assert_valid_bidirected_graph(&g);
            assert!(!recompact_graph(&mut g));
            assert_eq!(g.num_active_nodes(), 1);
            let surv = g.nodes.iter().find(|n| !n.is_deleted).unwrap();
            assert_eq!(surv.seq_len, 6);
            assert_eq!(
                canonical_seq(&g.get_unitig_seq(surv.id)),
                canonical_seq(b"AAACGG")
            );
            assert!(
                (surv.kmer_cov - 5.75).abs() < 1e-6,
                "expected exact 5.75, got {} (flip_u={flip_u}, flip_v={flip_v})",
                surv.kmer_cov
            );
        }

        // (c) 2-node cycle becomes an ordinary self-loop pair preserving original overlap & support.
        let mut cyc = CdbgGraph::new(3);
        let a = add_node(&mut cyc, 10.0, b"AACG");
        let b = add_node(&mut cyc, 14.0, b"CGAA");
        link_dir(
            &mut cyc,
            DirUnitigId::new(a, false),
            DirUnitigId::new(b, false),
            2,
            11,
        );
        link_dir(
            &mut cyc,
            DirUnitigId::new(b, false),
            DirUnitigId::new(a, false),
            2,
            23,
        );
        assert_valid_bidirected_graph(&cyc);
        assert!(recompact_graph(&mut cyc));
        assert_valid_bidirected_graph(&cyc);
        assert!(!recompact_graph(&mut cyc));
        assert_eq!(cyc.num_active_nodes(), 1);
        let surv = cyc.nodes.iter().find(|n| !n.is_deleted).unwrap();
        assert!(!surv.is_circular);
        assert_eq!(surv.edges_fwd.len(), 1);
        assert_eq!(surv.edges_rev.len(), 1);
        assert_eq!(
            surv.edges_fwd[0],
            GraphEdge::with_support(DirUnitigId::new(surv.id, false), 2, 23)
        );
        assert_eq!(
            surv.edges_rev[0],
            GraphEdge::with_support(DirUnitigId::new(surv.id, true), 2, 23)
        );

        // (d) Hairpin `y -> ~y` becomes a self-reciprocal arc `x -> ~x` on survivor.
        // For y = "AACG", suffix(y,2) = "CG" and ~y = "CGTT" has prefix "CG".
        let mut hp = CdbgGraph::new(3);
        let u = add_node(&mut hp, 10.0, b"TTAA");
        let v = add_node(&mut hp, 12.0, b"AACG");
        link_dir(
            &mut hp,
            DirUnitigId::new(u, false),
            DirUnitigId::new(v, false),
            2,
            17,
        );
        // Self-reciprocal hairpin v+ -> v- over `CG`.
        link_dir(
            &mut hp,
            DirUnitigId::new(v, false),
            DirUnitigId::new(v, true),
            2,
            29,
        );
        assert_valid_bidirected_graph(&hp);
        assert!(recompact_graph(&mut hp));
        assert_valid_bidirected_graph(&hp);
        assert!(!recompact_graph(&mut hp));
        assert_eq!(hp.num_active_nodes(), 1);
        let surv = hp.nodes.iter().find(|n| !n.is_deleted).unwrap();
        assert_eq!(
            surv.edges_fwd[0],
            GraphEdge::with_support(DirUnitigId::new(surv.id, true), 2, 29)
        );
    }

    #[test]
    fn test_m1c02_simplify_preserves_isolated_bare_circle() {
        let mut graph = CdbgGraph::new(31);
        let period: Vec<u8> = (0..120).map(|i| b"ACGT"[i % 4]).collect();
        let cid = add_node(&mut graph, 1.5, &period);
        bare_circle_loops(&mut graph, cid, 27);
        let anchor = add_len(&mut graph, 2000, 100.0);
        add_connected_fillers(&mut graph, anchor, 10);

        let stats = simplify_graph_with(&mut graph, &SimplifyParams::isolate(150, 4.0));
        assert!(!graph.nodes[cid as usize].is_deleted);
        assert!(graph.nodes[cid as usize].is_circular);
        assert_eq!(graph.get_unitig_seq(cid), period);
        assert_eq!(
            graph.nodes[cid as usize].edges_fwd.as_slice(),
            &[GraphEdge::with_support(DirUnitigId::new(cid, false), 0, 27)]
        );
        assert_eq!(
            graph.nodes[cid as usize].edges_rev.as_slice(),
            &[GraphEdge::with_support(DirUnitigId::new(cid, true), 0, 27)]
        );
        assert_eq!(stats.removed_isolated_count, 0);
        assert_eq!(stats.removed_relative_dead_ends, 0);
        assert_valid_bidirected_graph(&graph);
    }

    #[test]
    fn test_m1c04_ec_live_oriented_bypass_and_budget_controls() {
        let p = SimplifyParams::isolate(150, 4.0);

        // (1) Sole shallow bridge U(50x) -> B(250 bp, 3x) -> V(50x): EC deletes 0.
        let (mut sole, _u, b, _v) = bridge(250, 3.0, 50.0, 50.0);
        assert_eq!(remove_erroneous_connections(&mut sole, &p), (0, 0));
        assert!(!sole.nodes[b as usize].is_deleted);

        // (2) Add valid parallel path U -> P(250 bp, 50x) -> V: exactly B deleted.
        let mut with_p = sole.clone();
        let p_node = add_len(&mut with_p, 250, 50.0);
        link(&mut with_p, 0, p_node);
        link(&mut with_p, p_node, 2);
        assert_eq!(remove_erroneous_connections(&mut with_p, &p), (1, 250));
        assert!(with_p.nodes[b as usize].is_deleted);
        assert!(!with_p.nodes[p_node as usize].is_deleted);
        assert_valid_bidirected_graph(&with_p);

        // (3) Reversed storage orientations (RC-stored B and P): still proves bypass & deletes B.
        let mut rev_g = CdbgGraph::new(31);
        let u_seq = vec![b'A'; 500];
        let b_seq = vec![b'A'; 250];
        let p_seq = vec![b'A'; 250];
        let v_seq = vec![b'A'; 500];
        let u = add_node(&mut rev_g, 50.0, &u_seq);
        let b_rc = add_node(&mut rev_g, 3.0, &reverse_complement_ascii(&b_seq));
        let p_rc = add_node(&mut rev_g, 50.0, &reverse_complement_ascii(&p_seq));
        let v = add_node(&mut rev_g, 50.0, &v_seq);
        let ov = 30u8;
        link_dir(
            &mut rev_g,
            DirUnitigId::new(u, false),
            DirUnitigId::new(b_rc, true),
            ov,
            10,
        );
        link_dir(
            &mut rev_g,
            DirUnitigId::new(b_rc, true),
            DirUnitigId::new(v, false),
            ov,
            10,
        );
        link_dir(
            &mut rev_g,
            DirUnitigId::new(u, false),
            DirUnitigId::new(p_rc, true),
            ov,
            10,
        );
        link_dir(
            &mut rev_g,
            DirUnitigId::new(p_rc, true),
            DirUnitigId::new(v, false),
            ov,
            10,
        );
        assert_valid_bidirected_graph(&rev_g);
        assert_eq!(remove_erroneous_connections(&mut rev_g, &p), (1, 250));
        assert!(rev_g.nodes[b_rc as usize].is_deleted);

        // (4) Arrival at `~V` only does NOT qualify as a bypass from U to V.
        let mut wrong_v = CdbgGraph::new(31);
        let u_s: Vec<u8> = [vec![b'C'; 470], vec![b'A'; 30]].concat();
        let b_s: Vec<u8> = [vec![b'A'; 30], vec![b'G'; 190], vec![b'T'; 30]].concat();
        let v_s: Vec<u8> = [vec![b'T'; 30], vec![b'C'; 440], vec![b'G'; 30]].concat();
        // ~V starts with RC(G^30) = C^30.
        let p_to_vtwin: Vec<u8> = [vec![b'A'; 30], vec![b'G'; 190], vec![b'C'; 30]].concat();
        let u = add_node(&mut wrong_v, 50.0, &u_s);
        let b = add_node(&mut wrong_v, 3.0, &b_s);
        let v = add_node(&mut wrong_v, 50.0, &v_s);
        let pw = add_node(&mut wrong_v, 50.0, &p_to_vtwin);
        link_dir(
            &mut wrong_v,
            DirUnitigId::new(u, false),
            DirUnitigId::new(b, false),
            30,
            10,
        );
        link_dir(
            &mut wrong_v,
            DirUnitigId::new(b, false),
            DirUnitigId::new(v, false),
            30,
            10,
        );
        link_dir(
            &mut wrong_v,
            DirUnitigId::new(u, false),
            DirUnitigId::new(pw, false),
            30,
            10,
        );
        link_dir(
            &mut wrong_v,
            DirUnitigId::new(pw, false),
            DirUnitigId::new(v, true),
            30,
            10,
        );
        assert_valid_bidirected_graph(&wrong_v);
        assert_eq!(remove_erroneous_connections(&mut wrong_v, &p), (0, 0));
        assert!(!wrong_v.nodes[b as usize].is_deleted);

        // (5) Deleted intermediate on bypass -> B survives.
        let mut del_mid = sole.clone();
        let p_dead = add_len(&mut del_mid, 250, 50.0);
        link(&mut del_mid, 0, p_dead);
        link(&mut del_mid, p_dead, 2);
        del_mid.nodes[p_dead as usize].is_deleted = true;
        assert_eq!(remove_erroneous_connections(&mut del_mid, &p), (0, 0));

        // (6) Route through `~B` only -> both handles of B excluded -> B survives.
        let mut via_btwin = sole.clone();
        let d1 = add_len(&mut via_btwin, 60, 50.0);
        let d2 = add_len(&mut via_btwin, 60, 50.0);
        link_dir(
            &mut via_btwin,
            DirUnitigId::new(0, false),
            DirUnitigId::new(d1, false),
            30,
            10,
        );
        link_dir(
            &mut via_btwin,
            DirUnitigId::new(d1, false),
            DirUnitigId::new(b, true),
            30,
            10,
        );
        link_dir(
            &mut via_btwin,
            DirUnitigId::new(b, true),
            DirUnitigId::new(d2, false),
            30,
            10,
        );
        link_dir(
            &mut via_btwin,
            DirUnitigId::new(d2, false),
            DirUnitigId::new(2, false),
            30,
            10,
        );
        assert_eq!(remove_erroneous_connections(&mut via_btwin, &p), (0, 0));

        // (7) Cyclic detour without exit to V -> terminates & B survives.
        let mut cyc = sole.clone();
        let c1 = add_len(&mut cyc, 60, 50.0);
        let c2 = add_len(&mut cyc, 60, 50.0);
        link(&mut cyc, 0, c1);
        link(&mut cyc, c1, c2);
        link(&mut cyc, c2, c1);
        assert_eq!(remove_erroneous_connections(&mut cyc, &p), (0, 0));

        // (8) Span-limit boundary: span_limit = 2 * 309 = 618.
        // Cost through P(len L) with o=30: (L - 30) + (31 - 30) = L - 29.
        // At L = 647 -> cost = 618 (exact boundary: passes); at L = 648 -> cost = 619 (fails).
        let mut at_span = sole.clone();
        let p_ok = add_len(&mut at_span, 647, 50.0);
        link(&mut at_span, 0, p_ok);
        link(&mut at_span, p_ok, 2);
        assert_eq!(remove_erroneous_connections(&mut at_span, &p), (1, 250));

        let mut over_span = sole.clone();
        let p_far = add_len(&mut over_span, 648, 50.0);
        link(&mut over_span, 0, p_far);
        link(&mut over_span, p_far, 2);
        assert_eq!(remove_erroneous_connections(&mut over_span, &p), (0, 0));

        // (9) Handle-budget boundary (256 distinct oriented handles):
        // Chain U -> N_1 -> ... -> N_m -> V with o=k=31 and len=31 (step cost 0 per hop!).
        // Distinct handles: U + m internal + V = m + 2.
        // m = 254 -> 256 handles (passes); m = 255 -> 257 handles (fails).
        let build_chain = |m: usize| -> (CdbgGraph, u32) {
            let mut g = CdbgGraph::new(31);
            let u = add_len(&mut g, 500, 50.0);
            let b = add_len(&mut g, 250, 3.0);
            let v = add_len(&mut g, 500, 50.0);
            link(&mut g, u, b);
            link(&mut g, b, v);
            let mut prev = u;
            for _ in 0..m {
                let mid_n = add_len(&mut g, 31, 50.0);
                link_dir(
                    &mut g,
                    DirUnitigId::new(prev, false),
                    DirUnitigId::new(mid_n, false),
                    31,
                    10,
                );
                prev = mid_n;
            }
            link_dir(
                &mut g,
                DirUnitigId::new(prev, false),
                DirUnitigId::new(v, false),
                31,
                10,
            );
            (g, b)
        };
        let (mut h_ok, b_ok) = build_chain(254);
        assert_eq!(remove_erroneous_connections(&mut h_ok, &p), (1, 250));
        assert!(h_ok.nodes[b_ok as usize].is_deleted);

        let (mut h_over, b_over) = build_chain(255);
        assert_eq!(remove_erroneous_connections(&mut h_over, &p), (0, 0));
        assert!(!h_over.nodes[b_over as usize].is_deleted);

        // (10) Arc-budget boundary (1,024 examined arcs):
        // Build 32-node complete bipartite layer of cost 0 before reaching V (32*32 = 1024 arcs).
        let mut arc_over = CdbgGraph::new(31);
        let u = add_len(&mut arc_over, 500, 50.0);
        let b = add_len(&mut arc_over, 250, 3.0);
        let v = add_len(&mut arc_over, 500, 50.0);
        link(&mut arc_over, u, b);
        link(&mut arc_over, b, v);
        let mut layer1 = Vec::new();
        let mut layer2 = Vec::new();
        for _ in 0..34 {
            let n1 = add_len(&mut arc_over, 31, 50.0);
            link_dir(
                &mut arc_over,
                DirUnitigId::new(u, false),
                DirUnitigId::new(n1, false),
                31,
                10,
            );
            layer1.push(n1);
        }
        for _ in 0..34 {
            let n2 = add_len(&mut arc_over, 32, 50.0); // cost 1 > 0 so all layer1 nodes expand first
            layer2.push(n2);
        }
        for &n1 in &layer1 {
            for &n2 in &layer2 {
                link_dir(
                    &mut arc_over,
                    DirUnitigId::new(n1, false),
                    DirUnitigId::new(n2, false),
                    31,
                    10,
                );
            }
        }
        // Only the last layer2 node connects to V, well past 1,024 examined arcs (34*34 = 1,156).
        link_dir(
            &mut arc_over,
            DirUnitigId::new(*layer2.last().unwrap(), false),
            DirUnitigId::new(v, false),
            31,
            10,
        );
        assert_eq!(remove_erroneous_connections(&mut arc_over, &p), (0, 0));
        assert!(!arc_over.nodes[b as usize].is_deleted);

        // (11) Mutually alternative shallow bridges: at least one live connection survives.
        let mut mutual = sole.clone();
        let b2 = add_len(&mut mutual, 250, 3.0);
        link(&mut mutual, 0, b2);
        link(&mut mutual, b2, 2);
        let (removed, _) = remove_erroneous_connections(&mut mutual, &p);
        assert_eq!(
            removed, 1,
            "exactly one shallow bridge removed; the other must survive"
        );
        assert!(mutual.nodes[b as usize].is_deleted ^ mutual.nodes[b2 as usize].is_deleted);
    }

    #[test]
    fn test_m1c04_rde_component_local_and_invalidation_controls() {
        let p = SimplifyParams::isolate(150, 4.0);

        // (1) Chromosome component (10 x 1 kb 100x + 250 bp 15x dead-end tip)
        //     vs separate low-copy plasmid component (12 x 250 bp 15x with exposed end)
        //     vs closed circular plasmid (2000 bp 15x).
        //     ONLY the chromosomal tip is deleted!
        let mut g = CdbgGraph::new(31);
        let c0 = add_len(&mut g, 1000, 100.0);
        for _ in 1..10 {
            let ci = add_len(&mut g, 1000, 100.0);
            link(&mut g, ci, c0);
        }
        let chrom_tip = add_len(&mut g, 250, 15.0);
        link(&mut g, c0, chrom_tip);
        let chrom_eq = add_len(&mut g, 250, 25.0); // exact equality 0.25 * 100 = 25.0 survives!
        link(&mut g, c0, chrom_eq);

        // Separate 12-node low-copy plasmid component (all 15x, exposed end).
        let mut p_nodes = Vec::new();
        for _ in 0..12 {
            p_nodes.push(add_len(&mut g, 250, 15.0));
        }
        for w in p_nodes.windows(2) {
            link(&mut g, w[0], w[1]);
        }

        // Separate closed circular plasmid (15x).
        let circ = add_len(&mut g, 2000, 15.0);
        bare_circle_loops(&mut g, circ, 15);

        let (removed, bp) = filter_relative_dead_ends(&mut g, &p);
        assert_eq!((removed, bp), (1, 250));
        assert!(g.nodes[chrom_tip as usize].is_deleted);
        assert!(
            !g.nodes[chrom_eq as usize].is_deleted,
            "equality at 25x must survive"
        );
        assert!(p_nodes.iter().all(|&id| !g.nodes[id as usize].is_deleted));
        assert!(!g.nodes[circ as usize].is_deleted);

        // (2) Component split invalidation: deleting an internal low-cov bridge
        //     node splits one 14-node component into two 6- and 7-node pieces (<10 each),
        //     so a shallow dead end in the second piece is skipped!
        let mut split_g = CdbgGraph::new(31);
        let left_hub = add_len(&mut split_g, 1000, 100.0);
        for _ in 0..5 {
            let n = add_len(&mut split_g, 1000, 100.0);
            link(&mut split_g, n, left_hub);
        }
        // Create a dead-end-on-one-side node (or parallel-arm-like bridge? Wait: RDE
        // deletes a node if `already_dead_end || change <= 0`. A node with 2 neighbors
        // on `edges_fwd` and 0 on `edges_rev` IS `already_dead_end` AND splits the
        // component when deleted!).
        let splitter = add_len(&mut split_g, 200, 10.0); // id = 6
        let right_hub = add_len(&mut split_g, 1000, 100.0);
        for _ in 0..5 {
            let n = add_len(&mut split_g, 1000, 100.0);
            link(&mut split_g, n, right_hub);
        }
        let right_tip = add_len(&mut split_g, 200, 10.0); // higher ID than splitter!
        link(&mut split_g, right_hub, right_tip);
        // Connect splitter.edges_fwd to BOTH left_hub and right_hub (splitter.edges_rev is empty!).
        link(&mut split_g, splitter, left_hub);
        link(&mut split_g, splitter, right_hub);

        let (removed, bp) = filter_relative_dead_ends(&mut split_g, &p);
        assert_eq!((removed, bp), (1, 200));
        assert!(split_g.nodes[splitter as usize].is_deleted);
        assert!(
            !split_g.nodes[right_tip as usize].is_deleted,
            "split reduced surviving piece below 10 nodes; right_tip must be skipped"
        );

        // (3) Same-component eligible count dropping from 10 to 9:
        //     10 eligible nodes total (8 deep 1 kb 100x + 2 shallow 200 bp 10x tips).
        //     Deleting the first tip drops non-circular count 10 -> 9 -> second tip skipped!
        let mut drop10 = CdbgGraph::new(31);
        let hub = add_len(&mut drop10, 1000, 100.0);
        for _ in 1..8 {
            let n = add_len(&mut drop10, 1000, 100.0);
            link(&mut drop10, n, hub);
        }
        let tip1 = add_len(&mut drop10, 200, 10.0);
        let tip2 = add_len(&mut drop10, 200, 10.0);
        link(&mut drop10, hub, tip1);
        link(&mut drop10, hub, tip2);
        let (removed, bp) = filter_relative_dead_ends(&mut drop10, &p);
        assert_eq!((removed, bp), (1, 200));
        assert!(drop10.nodes[tip1 as usize].is_deleted);
        assert!(
            !drop10.nodes[tip2 as usize].is_deleted,
            "dropping component count 10 -> 9 must invalidate and skip tip2"
        );

        // (4) Same-component top-ten median shift (`NOTE-04`):
        //     Component has 11 connected nodes:
        //       - 6 nodes of len 500, cov 100.0 (total 3000 bp)
        //       - 4 nodes of len 450, cov 10.0 (total 1800 bp) -> initial top-10 has
        //         4x 450 bp (10x) + 6x 500 bp (100x) = 4800 bp -> median = 100.0!
        //       - 1 node of len 440, cov 20.0 (id > first 450 bp tip)
        //     Wait: let's construct a case where deleting a top-10 node LOWERS the
        //     median from 100.0 down to 20.0, so a later 10x tip survives!
        //     Initial 11 nodes:
        //       - 1 tip (id=0): len 480, cov 10.0 (in top-10, < 0.25*100 -> DELETED!)
        //         Wait: if id=0 is 10x and deleted, remaining top-10 has MORE 100x weight!
        //       Instead, make initial median = 100.0 (cutoff 25.0), and make id=0 a 480 bp
        //       20x dead-end tip (in top-10, 20 < 25 -> deleted!), and the 11th node that
        //       enters top-10 has len 470, cov 10.0? Wait: replacing 480@20x with 470@10x
        //       keeps low-cov weight almost identical.
        //       To make deleting a top-10 node RAISE the median from 40.0 (cutoff 10.0) to
        //       100.0 (cutoff 25.0):
        //       Initial 11 nodes (all connected):
        //         - tip_a (len 490, cov 5.0) — in top 10, 5.0 < 0.25 * 40.0 = 10.0 -> DELETED!
        //         - 5 nodes (len 1000, cov 40.0) -> 5000 bp
        //         - 4 nodes (len 1000, cov 100.0) -> 4000 bp
        //         - replacement node (len 480, cov 100.0) -> enters top-10 after tip_a deleted!
        //         Wait: 4*1000 + 480 = 4480 < 5000, still 40.0.
        //       Make 5 nodes len 1000 cov 100.0 (5000 bp), 4 nodes len 1000 cov 40.0 (4000 bp),
        //       tip_a len 490 cov 5.0 (490 bp, in top-10), replacement len 480 cov 100.0 (480 bp):
        //         Wait: total = 9490, half = 4745 -> 490 (5x) + 4000 (40x) = 4490 < 4745 -> median 100.
        //       Instead make 4 nodes len 1000 cov 40.0 (4000 bp) + 1 node len 600 cov 40.0 (600 bp)
        //       + tip_a len 490 cov 5.0 (490 bp) = 5090 bp <= 40x vs 4 nodes len 1000 cov 100.0 (4000 bp)!
        //         Initial top-10 (total 9090, half 4545): 490 + 4600 = 5090 >= 4545 -> median = 40.0 (cutoff = 10.0)!
        //         Add 2 nodes of len 480, cov 100.0? Wait: only 1 replacement enters top-10:
        //         Make 4 nodes len 1000 cov 100.0 (4000 bp) + 1 node len 490 cov 100.0 (not in top-10 yet? no, 485 bp!)
        //         Let's check weights with 5 nodes @ 100x? No:
        //         Initial top-10:
        //           - tip_a: 490 bp @ 5.0x (1 node)
        //           - 4 nodes: 1000 bp @ 40.0x (4000 bp)  -> cum(<=40x) = 4490
        //           - 1 node: 495 bp @ 40.0x -> cum(<=40x) = 4985
        //           - 4 nodes: 1000 bp @ 100.0x (4000 bp) -> total = 8985, half = 4493!
        //         Check initial median: 490 + 4495 = 4985 >= 4493 -> INITIAL MEDIAN = 40.0 (cutoff 10.0)!
        //         Now delete tip_a (5.0 < 10.0)!
        //         Replacement (11th node) is 480 bp @ 100.0x (not a dead end)!
        //         New top-10:
        //           - 4x1000 + 495 = 4495 bp @ 40.0x
        //           - 4x1000 + 480 = 4480 bp @ 100.0x -> total = 8975, half = 4488! Still 4495 >= 4488.
        //         Change the 495 bp @ 40x to 480 bp @ 40x, and tip_a to 490 bp @ 5x, replacement to 475 bp @ 100x:
        //           Wait: 4000 + 480 = 4480 bp @ 40x; 4000 + 475 = 4475 bp @ 100x.
        //           Make 4x1000 + 490 = 4490 @ 100x (5 nodes!), 4x1000 = 4000 @ 40x (4 nodes!),
        //           tip_a = 495 @ 5x (1 node) -> total = 8985, half = 4493:
        //           cum(<=40x) = 495 + 4000 = 4495 >= 4493 -> INITIAL MEDIAN = 40.0 (cutoff 10.0)!
        //           Replacement = 480 @ 100x!
        //           After deleting tip_a:
        //           cum(<=40x) = 4000; 100x weight = 4490 + 480 = 4970; total = 8970, half = 4485!
        //           4000 < 4485 -> REFRESHED MEDIAN = 100.0 (cutoff 25.0)!!
        //         Then tip_b (id > tip_a, len 200, cov 15.0) was >= 10.0 initially,
        //         but is < 25.0 under the refreshed median -> DELETED!
        let mut shift = CdbgGraph::new(31);
        let tip_a = add_len(&mut shift, 495, 5.0);
        let hub = add_len(&mut shift, 1000, 100.0);
        link(&mut shift, hub, tip_a);
        for _ in 1..4 {
            let n = add_len(&mut shift, 1000, 100.0);
            link(&mut shift, n, hub);
        }
        let n100_5 = add_len(&mut shift, 490, 100.0);
        link(&mut shift, n100_5, hub);
        for _ in 0..4 {
            let n = add_len(&mut shift, 1000, 40.0);
            link(&mut shift, n, hub);
        }
        let repl = add_len(&mut shift, 480, 100.0);
        link(&mut shift, repl, hub);
        let tip_b = add_len(&mut shift, 200, 15.0);
        link(&mut shift, hub, tip_b);

        let (removed, bp) = filter_relative_dead_ends(&mut shift, &p);
        assert_eq!(
            (removed, bp),
            (2, 495 + 200),
            "deleting top-10 tip_a must refresh median 40 -> 100 so tip_b (15x < 25x) is deleted in the same pass"
        );
        assert!(shift.nodes[tip_a as usize].is_deleted);
        assert!(shift.nodes[tip_b as usize].is_deleted);
    }

    #[test]
    fn test_m1c04_completed_sibling_tip_dispatch_controls() {
        // Equal-depth short siblings (5x, 5x; len 40 bp) off a high-depth
        // predecessor (40x, 500 bp): predecessor test (`40 >= 3 * 5`) clips both,
        // sibling test (`5 * 2 < 5` false) preserves both!
        let make_disagree = |flip_pred: bool| -> (CdbgGraph, u32, u32, u32) {
            let mut g = CdbgGraph::new(31);
            let pred = add_len(&mut g, 500, 40.0);
            let t1 = add_len(&mut g, 40, 5.0);
            let t2 = add_len(&mut g, 40, 5.0);
            let pred_h = DirUnitigId::new(pred, flip_pred);
            link_dir(&mut g, pred_h, DirUnitigId::new(t1, false), 30, 10);
            link_dir(&mut g, pred_h, DirUnitigId::new(t2, false), 30, 10);
            (g, pred, t1, t2)
        };

        let mut tip_only = SimplifyParams::isolate(150, 2.0);
        tip_only.enable_bubble_pop = false;
        tip_only.enable_erroneous_connections = false;
        tip_only.enable_isolated_edges = false;
        tip_only.enable_relative_dead_ends = false;

        for flip_pred in [false, true] {
            // Completed + use_sibling_tip_test=true: both survive, 0 stats.
            let (mut g, _, t1, t2) = make_disagree(flip_pred);
            g.set_resolver_state(ResolverLifecycleState::Completed);
            let stats = simplify_graph_with(&mut g, &tip_only);
            assert_eq!(stats.deleted_tips_count, 0);
            assert!(!g.nodes[t1 as usize].is_deleted);
            assert!(!g.nodes[t2 as usize].is_deleted);

            // Add a shallow 2x spur beside the 5x siblings (2*2=4 < 5): ONLY spur clipped.
            let spur = add_len(&mut g, 40, 2.0);
            link_dir(
                &mut g,
                DirUnitigId::new(0, flip_pred),
                DirUnitigId::new(spur, false),
                30,
                10,
            );
            let stats = simplify_graph_with(&mut g, &tip_only);
            assert_eq!(stats.deleted_tips_count, 1);
            assert_eq!(stats.deleted_tips_bp, 40);
            assert!(g.nodes[spur as usize].is_deleted);
            assert!(!g.nodes[t1 as usize].is_deleted);
            assert!(!g.nodes[t2 as usize].is_deleted);

            // Completed + use_sibling_tip_test=false: legacy predecessor test clips both.
            let (mut g_legacy, _, t1, t2) = make_disagree(flip_pred);
            g_legacy.set_resolver_state(ResolverLifecycleState::Completed);
            let mut legacy_p = tip_only.clone();
            legacy_p.use_sibling_tip_test = false;
            let stats = simplify_graph_with(&mut g_legacy, &legacy_p);
            assert_eq!(stats.deleted_tips_count, 2);
            assert!(g_legacy.nodes[t1 as usize].is_deleted);
            assert!(g_legacy.nodes[t2 as usize].is_deleted);

            // Completed + enable_tip_clip=false: 0 deleted even with shallow spur.
            let (mut g_off, _, t1, t2) = make_disagree(flip_pred);
            let spur = add_len(&mut g_off, 40, 1.0);
            link_dir(
                &mut g_off,
                DirUnitigId::new(0, flip_pred),
                DirUnitigId::new(spur, false),
                30,
                10,
            );
            g_off.set_resolver_state(ResolverLifecycleState::Completed);
            let mut off_p = tip_only.clone();
            off_p.enable_tip_clip = false;
            let stats = simplify_graph_with(&mut g_off, &off_p);
            assert_eq!(stats.deleted_tips_count, 0);
            assert!(!g_off.nodes[spur as usize].is_deleted);
            assert!(!g_off.nodes[t1 as usize].is_deleted);
            assert!(!g_off.nodes[t2 as usize].is_deleted);
        }

        // Running control: immediate no-op.
        let (mut g_run, _, t1, t2) = make_disagree(false);
        let spur = add_len(&mut g_run, 40, 1.0);
        link(&mut g_run, 0, spur);
        g_run.set_resolver_state(ResolverLifecycleState::Running);
        assert_eq!(
            simplify_graph_with(&mut g_run, &tip_only),
            SimplifyStats::default()
        );
        assert!(!g_run.nodes[spur as usize].is_deleted);
        assert!(!g_run.nodes[t1 as usize].is_deleted);
        assert!(!g_run.nodes[t2 as usize].is_deleted);

        // Failed control: keeps restricted legacy predecessor test.
        let (mut g_fail, _, t1, t2) = make_disagree(false);
        g_fail.set_resolver_state(ResolverLifecycleState::Failed);
        let stats = simplify_graph_with(&mut g_fail, &tip_only);
        assert_eq!(stats.deleted_tips_count, 2);
        assert!(g_fail.nodes[t1 as usize].is_deleted);
        assert!(g_fail.nodes[t2 as usize].is_deleted);
    }

    #[test]
    fn test_m1c04_bulge_guard_lock_in_external_branches() {
        // 010.4 Bulge Guard lock-in:
        // (1) Exclusive-arm positive control pops shallow arm.
        let (mut excl, _fork, major, minor, _sink) = bubble(40.0, 4.0);
        let (pops, bp, refused) = pop_bubbles_careful(&mut excl, &params());
        assert_eq!((pops, bp, refused), (1, 60, 0));
        assert!(excl.nodes[minor as usize].is_deleted);
        assert!(!excl.nodes[major as usize].is_deleted);

        // (2) External branch on traversed side of shallow arm -> both survive.
        let (mut trav, _fork, major, minor, _sink) = bubble(40.0, 4.0);
        let ext_out = add_len(&mut trav, 400, 40.0);
        link(&mut trav, minor, ext_out);
        let (pops, _, _) = pop_bubbles_careful(&mut trav, &params());
        assert_eq!(pops, 0);
        assert!(!trav.nodes[minor as usize].is_deleted);
        assert!(!trav.nodes[major as usize].is_deleted);
        assert!(!trav.nodes[ext_out as usize].is_deleted);

        // (3) Extra entry on opposite side of shallow arm -> both survive.
        let (mut opp, _fork, major, minor, _sink) = bubble(40.0, 4.0);
        let ext_in = add_len(&mut opp, 400, 40.0);
        link(&mut opp, ext_in, minor);
        let (pops, _, _) = pop_bubbles_careful(&mut opp, &params());
        assert_eq!(pops, 0);
        assert!(!opp.nodes[minor as usize].is_deleted);
        assert!(!opp.nodes[major as usize].is_deleted);
        assert!(!opp.nodes[ext_in as usize].is_deleted);
    }

    #[test]
    fn test_m1c04_rde_incremental_leaf_and_prefilter_semantics() {
        let p = params();

        // (1) Consecutive non-top-10 leaf deletions (fast path, no rescan) followed
        //     by top-10 invalidation and dropping below 10 (stopping later leaves).
        let mut g = CdbgGraph::new(31);
        let early: Vec<u32> = (0..4).map(|_| add_len(&mut g, 200, 10.0)).collect();
        let top_tip_1 = add_len(&mut g, 495, 5.0);
        let top_tip_2 = add_len(&mut g, 490, 5.0);
        let hub = add_len(&mut g, 1000, 100.0);
        for _ in 1..7 {
            let n = add_len(&mut g, 1000, 100.0);
            link(&mut g, n, hub);
        }
        let repl = add_len(&mut g, 480, 100.0);
        link(&mut g, repl, hub);
        for &leaf in &early {
            link(&mut g, hub, leaf);
        }
        link(&mut g, hub, top_tip_1);
        link(&mut g, hub, top_tip_2);
        let late_survivor = add_len(&mut g, 200, 10.0);
        link(&mut g, hub, late_survivor);

        let (removed, bp) = filter_relative_dead_ends(&mut g, &p);
        assert_eq!((removed, bp), (6, 4 * 200 + 495 + 490));
        assert!(early.iter().all(|&id| g.nodes[id as usize].is_deleted));
        assert!(g.nodes[top_tip_1 as usize].is_deleted);
        assert!(g.nodes[top_tip_2 as usize].is_deleted);
        assert!(!g.nodes[late_survivor as usize].is_deleted);

        // (2) Snapshot prefilter lower-bound update: deleting an earlier tip whose
        //     sole target is a shallow parallel arm decrements its prefilter count
        //     so the parallel arm is still removed in the same pass, while a unique
        //     shallow bridge (prefilter count 2) survives.
        let mut pf = CdbgGraph::new(31);
        let u_tip = add_len(&mut pf, 200, 10.0);
        let left = add_len(&mut pf, 2000, 100.0);
        let mid = add_len(&mut pf, 300, 10.0);
        let deep_arm = add_len(&mut pf, 2000, 100.0);
        let right = add_len(&mut pf, 2000, 100.0);
        let bridge = add_len(&mut pf, 300, 10.0);
        let tail = add_len(&mut pf, 2000, 100.0);
        for _ in 0..6 {
            let filler = add_len(&mut pf, 2000, 100.0);
            link(&mut pf, filler, left);
        }
        link(&mut pf, u_tip, mid);
        link(&mut pf, left, mid);
        link(&mut pf, left, deep_arm);
        link(&mut pf, mid, right);
        link(&mut pf, deep_arm, right);
        link(&mut pf, right, bridge);
        link(&mut pf, bridge, tail);

        let (removed, bp) = filter_relative_dead_ends(&mut pf, &p);
        assert_eq!((removed, bp), (2, 500));
        assert!(pf.nodes[u_tip as usize].is_deleted);
        assert!(pf.nodes[mid as usize].is_deleted);
        assert!(!pf.nodes[bridge as usize].is_deleted);
        assert_survivors_lack(&pf, u_tip);
        assert_survivors_lack(&pf, mid);
    }

    // ------------------------------------------------------------------
    // M6B-1 Class A: in-neighbour-indexed deletion. `delete_node_fullscan`
    // (the pre-change primitive, kept verbatim) is the oracle; every test in
    // this block asserts that the indexed path leaves the identical state.
    // ------------------------------------------------------------------

    /// RAII switch: while alive, every `delete_node_indexed` on this thread
    /// runs the full-scan reference instead (pre-M6B-1 semantics).
    struct FullscanDeleteGuard;

    impl FullscanDeleteGuard {
        fn arm() -> Self {
            FORCE_FULLSCAN_DELETE.with(|flag| flag.set(true));
            Self
        }
    }

    impl Drop for FullscanDeleteGuard {
        fn drop(&mut self) {
            FORCE_FULLSCAN_DELETE.with(|flag| flag.set(false));
        }
    }

    /// Deterministic `u64` stream: splitmix64 over a Weyl sequence.
    fn m6b1_rng(seed: u64) -> impl FnMut() -> u64 {
        let mut state = seed;
        move || {
            state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            splitmix64(state)
        }
    }

    fn m6b1_random_seq(rng: &mut dyn FnMut() -> u64, len: usize) -> Vec<u8> {
        const ALPHABET: [u8; 4] = [b'A', b'C', b'G', b'T'];
        (0..len).map(|_| ALPHABET[(rng() % 4) as usize]).collect()
    }

    fn m6b1_substitution(rng: &mut dyn FnMut() -> u64, base: u8) -> u8 {
        const ALPHABET: [u8; 4] = [b'A', b'C', b'G', b'T'];
        let idx = ALPHABET.iter().position(|&b| b == base).unwrap_or(0);
        ALPHABET[(idx + 1 + (rng() % 3) as usize) % 4]
    }

    /// Adds random reciprocal and one-way edges (multi-edges included), never
    /// touching circular nodes, whose single-loop contract must survive.
    fn m6b1_add_random_edges(graph: &mut CdbgGraph, seed: u64) {
        let mut rng = m6b1_rng(seed);
        let n = graph.nodes.len();
        if n < 2 {
            return;
        }
        for _ in 0..n {
            let src = (rng() % n as u64) as u32;
            let dst = (rng() % n as u64) as u32;
            if graph.nodes[src as usize].is_circular || graph.nodes[dst as usize].is_circular {
                continue;
            }
            let from = DirUnitigId::new(src, rng() % 2 == 1);
            let to = DirUnitigId::new(dst, rng() % 2 == 1);
            let ov = if rng() % 3 == 0 {
                graph.k.min(255) as u8
            } else {
                overlap(graph)
            };
            let support = 1 + (rng() % 30) as u32;
            if rng() % 3 == 0 {
                link_dir(graph, from, to, ov, support);
            } else {
                graph.nodes[src as usize]
                    .add_edge(from.is_rc(), GraphEdge::with_support(to, ov, support));
            }
        }
    }

    /// Leaves the state the legacy passes leave: nodes marked deleted whose own
    /// edge lists were never cleared, so they still point at other nodes.
    fn m6b1_legacy_residue(graph: &mut CdbgGraph, seed: u64) -> usize {
        let mut rng = m6b1_rng(seed);
        let n = graph.nodes.len();
        let mut marked = 0usize;
        if n == 0 {
            return 0;
        }
        for _ in 0..(n / 4).max(2) {
            let id = (rng() % n as u64) as u32;
            let node = &mut graph.nodes[id as usize];
            if !node.is_deleted && !node.is_circular {
                node.is_deleted = true;
                marked += 1;
            }
        }
        marked
    }

    /// Random partially bidirected graph: reciprocal and one-way edges,
    /// multi-edges differing in `overlap_k`, self-loops, bare circular nodes,
    /// and legacy residue (deleted nodes that still carry outgoing edges).
    fn m6b1_random_graph(seed: u64, n: usize) -> CdbgGraph {
        let mut rng = m6b1_rng(seed);
        let k = [21usize, 31, 63][(seed % 3) as usize];
        let mut graph = CdbgGraph::new(k);
        for _ in 0..n {
            let len = 20 + (rng() % 400) as u32;
            let cov = 0.5 + (rng() % 200) as f32 / 5.0;
            add_node(&mut graph, cov, &m6b1_random_seq(&mut rng, len as usize));
        }
        for id in 0..n as u32 {
            match rng() % 25 {
                0 => bare_circle_loops(&mut graph, id, 7 + (rng() % 20) as u32),
                1 => self_loop(&mut graph, id),
                _ => {}
            }
        }
        m6b1_add_random_edges(&mut graph, seed.wrapping_mul(7919));
        m6b1_legacy_residue(&mut graph, seed.wrapping_add(0xBEEF));
        graph
    }

    /// Realistic cDBG from simulated 150 bp reads over a genome with a long
    /// repeat: 30 % of reads come from a haplotype differing every ~50 bp, and
    /// every read carries ~1 % residual errors, so the real builder produces
    /// tips, bubbles and the repeat junction.
    fn m6b1_simulated_graph(seed: u64, k: usize) -> CdbgGraph {
        let mut rng = m6b1_rng(seed);
        let repeat = m6b1_random_seq(&mut rng, 200);
        let left_len = 800 + (rng() % 600) as usize;
        let left = m6b1_random_seq(&mut rng, left_len);
        let right_len = 800 + (rng() % 600) as usize;
        let right = m6b1_random_seq(&mut rng, right_len);
        let mut genome = Vec::new();
        genome.extend_from_slice(&repeat);
        genome.extend_from_slice(&left);
        genome.extend_from_slice(&repeat);
        genome.extend_from_slice(&right);

        let mut haplotype = genome.clone();
        for pos in (25..haplotype.len()).step_by(50) {
            haplotype[pos] = m6b1_substitution(&mut rng, haplotype[pos]);
        }

        let mut bank = ReadBank::new();
        let num_reads = (genome.len() * 20) / 150;
        for i in 0..num_reads {
            let template: &Vec<u8> = if i % 10 < 3 { &haplotype } else { &genome };
            let start = (rng() as usize) % template.len();
            let mut read = Vec::with_capacity(150);
            for j in 0..150 {
                let base = template[(start + j) % template.len()];
                if rng() % 100 == 0 {
                    read.push(m6b1_substitution(&mut rng, base));
                } else {
                    read.push(base);
                }
            }
            bank.merged_reads.push_seq(&read);
        }
        build_cdbg::<u64>(&bank, k, Some(3))
    }

    /// Complete observable state of node `id`: scalar fields, both edge lists
    /// in stored order, and the arena bytes it points at.
    fn m6b1_node_state(graph: &CdbgGraph, id: u32) -> Vec<u8> {
        let node = &graph.nodes[id as usize];
        let mut state = Vec::new();
        state.extend_from_slice(&node.id.to_le_bytes());
        state.extend_from_slice(&node.seq_id.to_le_bytes());
        state.extend_from_slice(&node.seq_len.to_le_bytes());
        state.extend_from_slice(&node.kmer_cov.to_bits().to_le_bytes());
        state.push(node.is_deleted as u8);
        state.push(node.is_circular as u8);
        state.push(node.is_prior_contig as u8);
        for list in [&node.edges_fwd, &node.edges_rev] {
            state.extend_from_slice(&(list.len() as u64).to_le_bytes());
            for e in list.iter() {
                state.extend_from_slice(&e.target.0.to_le_bytes());
                state.push(e.overlap_k);
                state.extend_from_slice(&e.support.to_le_bytes());
            }
        }
        state.extend_from_slice(&graph.get_unitig_seq(id));
        state
    }

    fn m6b1_assert_same_state(reference: &CdbgGraph, indexed: &CdbgGraph, label: &str) {
        assert_eq!(reference.k, indexed.k, "{label}: k");
        assert_eq!(
            reference.nodes.len(),
            indexed.nodes.len(),
            "{label}: node count"
        );
        assert_eq!(
            reference.resolver_state(),
            indexed.resolver_state(),
            "{label}: resolver state"
        );
        assert_eq!(
            reference.min_trans_cov(),
            indexed.min_trans_cov(),
            "{label}: min_trans_cov"
        );
        for id in 0..reference.nodes.len() as u32 {
            let expected = m6b1_node_state(reference, id);
            let actual = m6b1_node_state(indexed, id);
            if expected != actual {
                panic!(
                    "{label}: node {id} state differs\n reference: {expected:?}\n indexed:   {actual:?}"
                );
            }
        }
    }

    /// Runs `pass` on two clones of `graph`: once with every indexed deletion
    /// routed through the full-scan reference (pre-M6B-1), once through the
    /// production index. The results and the final states must be identical.
    fn m6b1_assert_differential<T: PartialEq + std::fmt::Debug>(
        graph: &CdbgGraph,
        label: &str,
        pass: impl Fn(&mut CdbgGraph) -> T,
    ) -> T {
        let mut reference = graph.clone();
        let expected = {
            let _guard = FullscanDeleteGuard::arm();
            pass(&mut reference)
        };
        let mut indexed = graph.clone();
        let actual = pass(&mut indexed);
        assert_eq!(actual, expected, "{label}: pass result differs");
        m6b1_assert_same_state(&reference, &indexed, label);
        actual
    }

    #[test]
    fn test_m6b1_build_in_neighbors_index_consistency() {
        assert!(
            build_in_neighbors(&CdbgGraph::new(31)).is_empty(),
            "empty graph"
        );

        let mut lone = CdbgGraph::new(31);
        let only = add_len(&mut lone, 100, 1.0);
        assert_eq!(build_in_neighbors(&lone), vec![Vec::<u32>::new()]);
        self_loop(&mut lone, only);
        assert_eq!(
            build_in_neighbors(&lone),
            vec![Vec::<u32>::new()],
            "self-loops are not in-neighbours"
        );

        let mut pair = CdbgGraph::new(31);
        let a = add_len(&mut pair, 100, 1.0);
        let b = add_len(&mut pair, 100, 1.0);
        let c = add_len(&mut pair, 100, 1.0);
        link_one_way(&mut pair, a, b);
        // A multi-edge differing only in `overlap_k` must not duplicate `a`.
        pair.nodes[a as usize].add_edge(
            true,
            GraphEdge::with_support(DirUnitigId::new(b, true), 7, 3),
        );
        let pair_overlap = overlap(&pair);
        link_dir(
            &mut pair,
            DirUnitigId::new(c, false),
            DirUnitigId::new(b, false),
            pair_overlap,
            9,
        );
        // `b` is pointed at by `a` (two multi-edges) and `c`; `c` is pointed at
        // by `b` through the reciprocal arc of `link_dir`.
        assert_eq!(build_in_neighbors(&pair), vec![vec![], vec![a, c], vec![b]]);
        // A holder that is already deleted stays indexed: its residual edge is
        // exactly what the full-scan deletion used to strip.
        pair.nodes[a as usize].is_deleted = true;
        assert_eq!(
            build_in_neighbors(&pair),
            vec![vec![], vec![a, c], vec![b]],
            "deleted holders stay indexed"
        );
        // Removing edges is reflected by the next build and needs no upkeep.
        pair.nodes[c as usize].edges_fwd.clear();
        pair.nodes[c as usize].edges_rev.clear();
        assert_eq!(build_in_neighbors(&pair), vec![vec![], vec![a], vec![b]]);

        for seed in 1..=60u64 {
            let n = 1 + (seed as usize * 13) % 150;
            let graph = m6b1_random_graph(seed, n);
            let in_nbrs = build_in_neighbors(&graph);
            assert_eq!(in_nbrs.len(), n, "seed={seed}: one list per node");
            for (dst, list) in in_nbrs.iter().enumerate() {
                assert!(
                    list.windows(2).all(|w| w[0] < w[1]),
                    "seed={seed} dst={dst}: strictly ascending, duplicate-free"
                );
                assert!(
                    !list.contains(&(dst as u32)),
                    "seed={seed} dst={dst}: no self entry"
                );
                let expected: Vec<u32> = (0..n as u32)
                    .filter(|&src| src as usize != dst && points_at(&graph, src, dst as u32))
                    .collect();
                assert_eq!(list, &expected, "seed={seed} dst={dst}: exact holder set");
            }
        }
    }

    #[test]
    fn test_m6b1_indexed_delete_matches_fullscan_for_every_node() {
        // Boundary graphs: a single self-looping node, then the same node
        // deleted a second time.
        let mut lone = CdbgGraph::new(31);
        let only = add_len(&mut lone, 60, 2.0);
        self_loop(&mut lone, only);
        let in_nbrs = build_in_neighbors(&lone);
        let mut reference = lone.clone();
        assert_eq!(delete_node_fullscan(&mut reference, only), 60);
        let mut indexed = lone.clone();
        assert_eq!(delete_node_indexed(&mut indexed, only, &in_nbrs), 60);
        m6b1_assert_same_state(&reference, &indexed, "single self-looping node");
        assert_eq!(delete_node_indexed(&mut indexed, only, &in_nbrs), 0);
        m6b1_assert_same_state(&reference, &indexed, "already-deleted victim");

        let mut live_victims = 0usize;
        for seed in 1..=40u64 {
            let n = 1 + (seed as usize * 7) % 120;
            let graph = m6b1_random_graph(seed, n);
            let in_nbrs = build_in_neighbors(&graph);
            for id in 0..n as u32 {
                let mut reference = graph.clone();
                let expected = delete_node_fullscan(&mut reference, id);
                let mut indexed = graph.clone();
                let actual = delete_node_indexed(&mut indexed, id, &in_nbrs);
                assert_eq!(actual, expected, "seed={seed} id={id}: returned bp");
                if expected > 0 {
                    live_victims += 1;
                }
                m6b1_assert_same_state(&reference, &indexed, &format!("seed={seed} id={id}"));
            }
        }
        assert!(live_victims > 0, "corpus must contain live victims");
    }

    #[test]
    fn test_m6b1_stale_index_survives_deletion_only_window() {
        for seed in 1..=40u64 {
            let graph = m6b1_random_graph(seed, 1 + (seed as usize * 13) % 200);
            let in_nbrs = build_in_neighbors(&graph);
            let n = graph.nodes.len() as u32;
            // Ascending victim order, as in every production deletion loop ...
            let ascending: Vec<u32> = (0..n)
                .filter(|&id| (id as u64 * 7 + seed) % 3 != 0)
                .collect();
            // ... and a shuffled order: identity holds per deletion, so the
            // order in which one stale index serves many deletions is moot.
            let mut shuffled = ascending.clone();
            let mut rng = m6b1_rng(seed ^ 0x5DEE_CE66);
            for i in (1..shuffled.len()).rev() {
                let j = (rng() % (i as u64 + 1)) as usize;
                shuffled.swap(i, j);
            }
            for (order, victims) in [("ascending", &ascending), ("shuffled", &shuffled)] {
                let mut reference = graph.clone();
                let expected: Vec<usize> = victims
                    .iter()
                    .map(|&v| delete_node_fullscan(&mut reference, v))
                    .collect();
                let mut indexed = graph.clone();
                let actual: Vec<usize> = victims
                    .iter()
                    .map(|&v| delete_node_indexed(&mut indexed, v, &in_nbrs))
                    .collect();
                assert_eq!(
                    actual, expected,
                    "seed={seed} order={order}: returned bp sequence"
                );
                m6b1_assert_same_state(&reference, &indexed, &format!("seed={seed} order={order}"));
            }
        }
    }

    /// Negative control for the add-edge path: an index older than an added
    /// edge is not a superset any more and must be rejected (debug builds).
    #[cfg(debug_assertions)]
    #[test]
    #[should_panic(expected = "in-neighbour index for node")]
    fn test_m6b1_debug_guard_rejects_index_older_than_an_added_edge() {
        let mut graph = CdbgGraph::new(31);
        let a = add_len(&mut graph, 200, 40.0);
        let b = add_len(&mut graph, 200, 40.0);
        let in_nbrs = build_in_neighbors(&graph);
        // `a` now holds an edge into `b` but is absent from `in_nbrs[b]`.
        link_one_way(&mut graph, a, b);
        delete_node_indexed(&mut graph, b, &in_nbrs);
    }

    #[test]
    fn test_m6b1_each_deletion_site_matches_fullscan() {
        let p = params();

        // S1 `clip_tips_sibling`: one spur beside a deep continuation.
        let mut tips = CdbgGraph::new(31);
        let branch = add_len(&mut tips, 500, 40.0);
        let spur = add_len(&mut tips, 40, 2.0);
        let cont = add_len(&mut tips, 500, 40.0);
        let anchor = add_len(&mut tips, 500, 40.0);
        link(&mut tips, branch, spur);
        link(&mut tips, branch, cont);
        link(&mut tips, anchor, cont);
        let (removed, bp) =
            m6b1_assert_differential(&tips, "clip_tips_sibling", |g| clip_tips_sibling(g, &p));
        assert_eq!((removed, bp), (1, 40));
        m6b1_assert_differential(&tips, "tip fixture / cycle", |g| simplify_graph_with(g, &p));
        let mut noisy_tips = tips.clone();
        m6b1_add_random_edges(&mut noisy_tips, 91);
        let residue = m6b1_legacy_residue(&mut noisy_tips, 92);
        assert!(residue > 0, "tip fixture residue must mark a node");
        m6b1_assert_differential(&noisy_tips, "noisy tip fixture / cycle", |g| {
            simplify_graph_with(g, &p)
        });

        // S2 `remove_isolated_edges`: a live holder pointing at the victim,
        // and a legacy-residue holder whose own edge list was never cleared.
        let mut isolated = CdbgGraph::new(31);
        let short = add_len(&mut isolated, 120, 1.5);
        let _long = add_len(&mut isolated, 400, 1.5);
        let _deep = add_len(&mut isolated, 120, 3.0);
        let live = add_len(&mut isolated, 2000, 40.0);
        let live2 = add_len(&mut isolated, 2000, 40.0);
        link(&mut isolated, live, live2);
        link_one_way(&mut isolated, live, short);
        let (n_iso, bp_iso) = m6b1_assert_differential(&isolated, "remove_isolated_edges", |g| {
            remove_isolated_edges(g, &p)
        });
        assert_eq!((n_iso, bp_iso), (1, 120));
        let mut ghost_graph = CdbgGraph::new(31);
        let victim = add_len(&mut ghost_graph, 120, 1.5);
        let holder = add_len(&mut ghost_graph, 500, 40.0);
        let other = add_len(&mut ghost_graph, 500, 40.0);
        link(&mut ghost_graph, holder, other);
        link_one_way(&mut ghost_graph, holder, victim);
        ghost_graph.nodes[holder as usize].is_deleted = true;
        m6b1_assert_differential(
            &ghost_graph,
            "remove_isolated_edges / deleted holder",
            |g| remove_isolated_edges(g, &p),
        );
        let mut indexed = ghost_graph.clone();
        remove_isolated_edges(&mut indexed, &p);
        assert!(
            !points_at(&indexed, holder, victim),
            "residual edge from a deleted holder must be stripped"
        );

        // S3 `pop_bubbles_careful`: shallow arm popped while a legacy-residue
        // node still points at it.
        let (mut bubbles, _fork, _major, minor, _sink) = bubble(40.0, 4.0);
        let ghost = add_len(&mut bubbles, 300, 40.0);
        link_one_way(&mut bubbles, ghost, minor);
        bubbles.nodes[ghost as usize].is_deleted = true;
        let (pops, bp, refused) = m6b1_assert_differential(&bubbles, "pop_bubbles_careful", |g| {
            pop_bubbles_careful(g, &p)
        });
        assert_eq!((pops, bp, refused), (1, 60, 0));
        let mut indexed = bubbles.clone();
        pop_bubbles_careful(&mut indexed, &p);
        assert!(!points_at(&indexed, ghost, minor));

        // S4 `remove_erroneous_connections`: the index is built lazily at the
        // first deletion and must also serve every later one.
        let (mut ec, left, mid, right, _bypass) = bridge_with_bypass(80, 1.5, 40.0, 40.0);
        protect_flanks(&mut ec, left, right);
        let ghost = add_len(&mut ec, 300, 40.0);
        link_one_way(&mut ec, ghost, mid);
        ec.nodes[ghost as usize].is_deleted = true;
        let (n_ec, bp_ec) = m6b1_assert_differential(&ec, "remove_erroneous_connections", |g| {
            remove_erroneous_connections(g, &p)
        });
        assert_eq!((n_ec, bp_ec), (1, 80));
        let mut indexed = ec.clone();
        remove_erroneous_connections(&mut indexed, &p);
        assert!(!points_at(&indexed, ghost, mid));

        let mut two = CdbgGraph::new(31);
        let l1 = add_len(&mut two, 2000, 40.0);
        let b1 = add_len(&mut two, 80, 1.5);
        let p1 = add_len(&mut two, 250, 40.0);
        let r1 = add_len(&mut two, 2000, 40.0);
        let l2 = add_len(&mut two, 2000, 40.0);
        let b2 = add_len(&mut two, 70, 1.0);
        let p2 = add_len(&mut two, 250, 40.0);
        let r2 = add_len(&mut two, 2000, 40.0);
        link(&mut two, l1, b1);
        link(&mut two, b1, r1);
        link(&mut two, l1, p1);
        link(&mut two, p1, r1);
        link(&mut two, l2, b2);
        link(&mut two, b2, r2);
        link(&mut two, l2, p2);
        link(&mut two, p2, r2);
        let (n_two, _) =
            m6b1_assert_differential(&two, "remove_erroneous_connections / two bridges", |g| {
                remove_erroneous_connections(g, &p)
            });
        assert_eq!(n_two, 2, "one lazily built index must serve both deletions");
    }

    struct M6b1Case {
        label: String,
        graph: CdbgGraph,
        /// Larger graph: run a reduced configuration matrix.
        heavy: bool,
    }

    fn m6b1_corpus() -> Vec<M6b1Case> {
        let mut cases: Vec<M6b1Case> = Vec::new();
        let mut push = |label: String, graph: CdbgGraph, heavy: bool| {
            cases.push(M6b1Case {
                label,
                graph,
                heavy,
            });
        };

        let mut tip_fixture = CdbgGraph::new(31);
        let branch = add_len(&mut tip_fixture, 500, 40.0);
        let spur = add_len(&mut tip_fixture, 40, 2.0);
        let cont = add_len(&mut tip_fixture, 500, 40.0);
        let anchor = add_len(&mut tip_fixture, 500, 40.0);
        link(&mut tip_fixture, branch, spur);
        link(&mut tip_fixture, branch, cont);
        link(&mut tip_fixture, anchor, cont);

        let (bubble_pop, ..) = bubble(40.0, 4.0);
        let (bubble_refused, ..) = bubble(40.0, 30.0);
        let (mut ec_fixture, left, _mid, right, _bypass) = bridge_with_bypass(80, 1.5, 40.0, 40.0);
        protect_flanks(&mut ec_fixture, left, right);

        let mut isolated_fixture = CdbgGraph::new(31);
        let _short = add_len(&mut isolated_fixture, 120, 1.5);
        let _long = add_len(&mut isolated_fixture, 400, 1.5);
        let circle = add_len(&mut isolated_fixture, 120, 1.5);
        bare_circle_loops(&mut isolated_fixture, circle, 17);

        let (rde_fixture, _spur) = shallow_dead_end(400, 2.0);

        let mut circle_fixture = CdbgGraph::new(31);
        let period: Vec<u8> = (0..120).map(|i| b"ACGT"[i % 4]).collect();
        let circle = add_node(&mut circle_fixture, 1.5, &period);
        bare_circle_loops(&mut circle_fixture, circle, 27);
        let anchor = add_len(&mut circle_fixture, 2000, 100.0);
        add_connected_fillers(&mut circle_fixture, anchor, 10);

        let mut tiny = CdbgGraph::new(3);
        let seqs: [&[u8]; 8] = [
            b"GGAA", b"TTAA", b"AACT", b"CTGA", b"GATC", b"TCGC", b"GCAA", b"GCTT",
        ];
        let handles: Vec<DirUnitigId> = seqs
            .iter()
            .map(|s| DirUnitigId::new(add_node(&mut tiny, 20.0, s), false))
            .collect();
        link_dir(&mut tiny, handles[0], handles[2], 2, 11);
        link_dir(&mut tiny, handles[1], handles[2], 2, 13);
        link_dir(&mut tiny, handles[2], handles[3], 2, 21);
        link_dir(&mut tiny, handles[3], handles[4], 2, 22);
        link_dir(&mut tiny, handles[4], handles[5], 2, 23);
        link_dir(&mut tiny, handles[5], handles[6], 2, 17);
        link_dir(&mut tiny, handles[5], handles[7], 2, 19);

        let fixtures: Vec<(&str, CdbgGraph)> = vec![
            ("tip", tip_fixture),
            ("bubble_pop", bubble_pop),
            ("bubble_refused", bubble_refused),
            ("ec", ec_fixture),
            ("isolated", isolated_fixture),
            ("rde", rde_fixture),
            ("circle", circle_fixture),
            ("m1c03", tiny),
        ];
        for (name, base) in fixtures {
            push(name.to_string(), base.clone(), false);
            // The legacy passes leave residual edges on deleted nodes.
            let mut legacy = base.clone();
            let tips = clip_tips_tracked(&mut legacy).0;
            let pops = pop_bubbles_tracked(&mut legacy).0;
            push(
                format!("{name}+legacy_prepass(tips={tips},pops={pops})"),
                legacy,
                false,
            );
            for seed in [11u64, 22, 33] {
                let mut noisy = base.clone();
                m6b1_add_random_edges(&mut noisy, seed);
                let marked = m6b1_legacy_residue(&mut noisy, seed ^ 0x5EED);
                push(
                    format!("{name}+noise(seed={seed},residue={marked})"),
                    noisy,
                    false,
                );
            }
        }

        for seed in [1u64, 2, 3, 4] {
            for k in [21usize, 31] {
                let graph = m6b1_simulated_graph(seed, k);
                push(
                    format!("simulated(seed={seed},k={k},nodes={})", graph.nodes.len()),
                    graph,
                    true,
                );
            }
        }
        for seed in [1u64, 2, 3, 4, 5, 6] {
            let graph = m6b1_random_graph(seed, 1 + (seed as usize * 29) % 150);
            push(format!("random(seed={seed})"), graph, false);
        }
        cases
    }

    #[test]
    fn test_m6b1_simplify_cycle_old_vs_new_differential() {
        use ResolverLifecycleState::{Completed, Failed, NeverRun, Running};

        let mut sibling_off = SimplifyParams::isolate(150, 2.0);
        sibling_off.use_sibling_tip_test = false;
        let variants = [
            SimplifyParams::isolate(150, 2.0),
            SimplifyParams::isolate(101, 2.0),
            sibling_off,
            SimplifyParams::legacy(true, true),
        ];
        let states = [NeverRun, Completed, Failed, Running];
        let mut configs = 0usize;
        let mut exercised = [0usize; 5];

        let corpus = m6b1_corpus();
        assert_eq!(
            corpus.len(),
            8 * 5 + 4 * 2 + 6,
            "corpus: 8 fixtures x 5 variants, 4 seeds x 2 k, 6 random graphs"
        );
        for case in corpus {
            for state in states {
                for (vi, p) in variants.iter().enumerate() {
                    if case.heavy && (matches!(state, Failed | Running) || vi == 3) {
                        continue;
                    }
                    let mut probe = case.graph.clone();
                    probe.set_resolver_state(state);
                    let label = format!("{} state={state:?} variant={vi}", case.label);
                    let stats =
                        m6b1_assert_differential(&probe, &label, |g| simplify_graph_with(g, p));
                    configs += 1;
                    if !case.heavy && state == NeverRun && vi == 0 {
                        // tips, careful bubbles, EC, isolated edges, RDE
                        exercised[0] += stats.deleted_tips_count;
                        exercised[1] += stats.popped_bubbles_count;
                        exercised[2] += stats.removed_ec_count;
                        exercised[3] += stats.removed_isolated_count;
                        exercised[4] += stats.removed_relative_dead_ends;
                    }
                }
            }
        }

        // 40 fixture cases x 16 + 8 simulated x 6 + 6 random x 16.
        assert_eq!(configs, 40 * 16 + 8 * 6 + 6 * 16, "configuration matrix");
        let names = [
            "tip clipping",
            "careful bubble popping",
            "erroneous-connection removal",
            "isolated-edge removal",
            "relative dead-end filtering",
        ];
        for (count, name) in exercised.iter().zip(names) {
            assert!(
                *count > 0,
                "corpus never exercised {name} (deletions = {count})"
            );
        }
    }
}
