//! Foundational data structures: 2-bit bitseq, polymorphic k-mers, and streaming sketches.

pub mod bitseq;
pub mod circular;
pub mod kmer;
pub mod sketch;

pub use bitseq::{Base, BitSeqArena, OverwriteSeqError, ReadBank};
pub use circular::canonicalize_circular_seq;
pub use kmer::{KmerInt, RollingKmer, RollingNtHash};
pub use sketch::{CountMinSketch, HyperLogLog};
