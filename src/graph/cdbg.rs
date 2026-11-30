//! Compacted De Bruijn Graph data structures and unitig container.

use crate::common::bitseq::BitSeqArena;
use smallvec::SmallVec;

/// Directed stranded node pointer (Unitig ID + Orientation).
/// Lowest bit: strand (0 = forward, 1 = reverse complement).
/// Upper 31 bits: UnitigId.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct DirUnitigId(pub u32);

impl DirUnitigId {
    #[inline(always)]
    pub fn new(id: u32, is_rc: bool) -> Self {
        Self((id << 1) | (is_rc as u32))
    }

    #[inline(always)]
    pub fn id(self) -> u32 {
        self.0 >> 1
    }

    #[inline(always)]
    pub fn is_rc(self) -> bool {
        (self.0 & 1) == 1
    }

    #[inline(always)]
    pub fn twin(self) -> Self {
        Self(self.0 ^ 1)
    }

    #[inline(always)]
    pub fn forward(self) -> Self {
        Self(self.0 & !1)
    }

    #[inline(always)]
    pub fn reverse(self) -> Self {
        Self(self.0 | 1)
    }
}

/// A directed edge connecting two unitigs with an exact sequence overlap
/// (`k - 1` or `k` for ordinary transitions, or `0` for bare-period circular
/// self-loops).
///
/// Each distinct directed arc identity `(x, y, overlap_k)` occurs at most once
/// per outgoing list, paired with its reciprocal `(~y, ~x, overlap_k)` carrying
/// the same measured `support`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct GraphEdge {
    pub target: DirUnitigId,
    pub overlap_k: u8, // Overlap length (`k - 1`, `k`, or `0` for bare-period circles)
    pub support: u32,  // Exact measured read transition support count
}

impl GraphEdge {
    /// Source-compatible constructor for `u16` callers.
    pub fn new(target: DirUnitigId, overlap_k: u8, support: u16) -> Self {
        Self {
            target,
            overlap_k,
            support: u32::from(support),
        }
    }

    /// Constructs a directed edge carrying a full-width `u32` measured support count.
    pub fn with_support(target: DirUnitigId, overlap_k: u8, support: u32) -> Self {
        Self {
            target,
            overlap_k,
            support,
        }
    }

    /// Checked constructor from a `u64` measured support count.
    ///
    /// Returns `Err` if `support > u32::MAX` (disallowing silent truncation or clamping).
    pub fn try_from_measured(
        target: DirUnitigId,
        overlap_k: u8,
        support: u64,
    ) -> Result<Self, std::num::TryFromIntError> {
        let support = u32::try_from(support)?;
        Ok(Self {
            target,
            overlap_k,
            support,
        })
    }
}

/// A vertex representing a maximal non-branching sequence (unitig) in the cDBG.
#[derive(Clone, Debug)]
pub struct UnitigNode {
    pub id: u32,
    pub seq_id: u32,                         // Sequence ID inside graph's BitSeqArena
    pub seq_len: u32,                        // Length in bases (>= k)
    pub kmer_cov: f32,                       // Mean k-mer coverage depth
    pub edges_fwd: SmallVec<[GraphEdge; 4]>, // Outgoing from 3' end of forward strand
    pub edges_rev: SmallVec<[GraphEdge; 4]>, // Outgoing from 3' end of reverse strand
    pub is_deleted: bool,
    pub is_circular: bool,
    /// True when this unitig carries transitions protected from a prior multi-k
    /// stage (`M1D-02` / `FB-AUD-009.1`), replacing artificial `+100` coverage
    /// inflation.
    pub is_prior_contig: bool,
}

impl UnitigNode {
    pub fn new(id: u32, seq_id: u32, seq_len: u32, kmer_cov: f32) -> Self {
        Self {
            id,
            seq_id,
            seq_len,
            kmer_cov,
            edges_fwd: SmallVec::new(),
            edges_rev: SmallVec::new(),
            is_deleted: false,
            is_circular: false,
            is_prior_contig: false,
        }
    }

    #[inline(always)]
    pub fn edges(&self, is_rc: bool) -> &SmallVec<[GraphEdge; 4]> {
        if is_rc {
            &self.edges_rev
        } else {
            &self.edges_fwd
        }
    }

    #[inline(always)]
    pub fn edges_mut(&mut self, is_rc: bool) -> &mut SmallVec<[GraphEdge; 4]> {
        if is_rc {
            &mut self.edges_rev
        } else {
            &mut self.edges_fwd
        }
    }

    #[inline(always)]
    pub fn find_edge(&self, is_rc: bool, target: DirUnitigId, overlap_k: u8) -> Option<&GraphEdge> {
        self.edges(is_rc)
            .iter()
            .find(|e| e.target == target && e.overlap_k == overlap_k)
    }

    #[inline(always)]
    pub fn add_edge(&mut self, is_rc: bool, edge: GraphEdge) {
        let edge_list = self.edges_mut(is_rc);
        for existing in edge_list.iter_mut() {
            if existing.target == edge.target && existing.overlap_k == edge.overlap_k {
                existing.support = existing.support.saturating_add(edge.support);
                return;
            }
        }
        edge_list.push(edge);
    }
}

/// Single-use lifecycle of exSPAnder repeat resolution on one `CdbgGraph`.
///
/// The first successful run moves `NeverRun` → `Running` → `Completed`.
/// A failure or unwind moves the graph to `Failed`. Neither `Completed` nor
/// `Failed` can be restarted, and no public API resets the state to `NeverRun`.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum ResolverLifecycleState {
    /// Repeat resolution has not been started on this graph.
    NeverRun,
    /// Repeat resolution is currently executing on this graph.
    Running,
    /// Repeat resolution finished successfully and must not run again.
    Completed,
    /// Repeat resolution failed or unwound and must not run again.
    Failed,
}

/// Full Compacted De Bruijn Graph containing sequence arena and flat node array.
#[derive(Clone, Debug)]
pub struct CdbgGraph {
    pub k: usize,
    pub arena: BitSeqArena,
    pub nodes: Vec<UnitigNode>,
    resolver_state: ResolverLifecycleState,
    /// Solid transition coverage threshold (`min_trans_cov(k)`) used when this
    /// graph was built, propagated across multi-k upgrades so `k2 > k1` never
    /// exceeds `prev_graph`'s threshold (`M1D-02` / `FB-AUD-009.1`).
    min_trans_cov: Option<u16>,
}

impl CdbgGraph {
    pub fn new(k: usize) -> Self {
        Self {
            k,
            arena: BitSeqArena::new(),
            nodes: Vec::new(),
            resolver_state: ResolverLifecycleState::NeverRun,
            min_trans_cov: None,
        }
    }

    #[inline(always)]
    pub fn min_trans_cov(&self) -> Option<u16> {
        self.min_trans_cov
    }

    #[inline(always)]
    pub(crate) fn set_min_trans_cov(&mut self, min_trans_cov: Option<u16>) {
        self.min_trans_cov = min_trans_cov;
    }

    #[inline(always)]
    pub fn resolver_state(&self) -> ResolverLifecycleState {
        self.resolver_state
    }

    #[inline(always)]
    pub(crate) fn set_resolver_state(&mut self, state: ResolverLifecycleState) {
        self.resolver_state = state;
    }

    pub fn num_active_nodes(&self) -> usize {
        self.nodes.iter().filter(|n| !n.is_deleted).count()
    }

    pub fn total_active_bases(&self) -> usize {
        self.nodes
            .iter()
            .filter(|n| !n.is_deleted)
            .map(|n| n.seq_len as usize)
            .sum()
    }

    /// Retrieves unitig sequence as ASCII bytes in forward orientation.
    pub fn get_unitig_seq(&self, id: u32) -> Vec<u8> {
        let seq_id = self.nodes[id as usize].seq_id;
        self.arena.extract_ascii(seq_id)
    }

    /// Retrieves stranded unitig sequence (forward or reverse complement).
    pub fn get_stranded_seq(&self, target: DirUnitigId) -> Vec<u8> {
        let seq_id = self.nodes[target.id() as usize].seq_id;
        if target.is_rc() {
            self.arena.extract_rc_ascii(seq_id)
        } else {
            self.arena.extract_ascii(seq_id)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_dir_unitig_id() {
        let u_fwd = DirUnitigId::new(42, false);
        let u_rev = DirUnitigId::new(42, true);

        assert_eq!(u_fwd.id(), 42);
        assert!(!u_fwd.is_rc());
        assert_eq!(u_rev.id(), 42);
        assert!(u_rev.is_rc());

        assert_eq!(u_fwd.twin(), u_rev);
        assert_eq!(u_rev.twin(), u_fwd);
    }

    #[test]
    fn new_graph_starts_never_run_and_clone_copies_lifecycle() {
        let graph = CdbgGraph::new(31);
        assert_eq!(graph.resolver_state(), ResolverLifecycleState::NeverRun);

        let mut completed = graph.clone();
        completed.set_resolver_state(ResolverLifecycleState::Completed);
        assert_eq!(
            completed.clone().resolver_state(),
            ResolverLifecycleState::Completed
        );
        assert_eq!(graph.resolver_state(), ResolverLifecycleState::NeverRun);
    }
}
