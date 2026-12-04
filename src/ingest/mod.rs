//! Streaming ingest pipeline: genome size estimation, subsampling, trimming, and overlap merging.

pub mod corrector;
pub mod estimator;
pub mod trim_merge;

pub use corrector::{
    build_exact_kmer_table, compute_post_ingest_median_len, compute_t_solid, evaluate_sample_gate,
    BlockedBloomShard, BypassReason, CorrectionConfig, CorrectionMode, CorrectionStats,
    ShardedKmerTable,
};
pub use estimator::{
    compute_dynamic_kmers, count_fastx_exact, estimate_genome, extract_read_id_prefix,
    EstimatorConfidence, ExactCountStats, GenomeEstimate,
};
pub use trim_merge::{
    ingest_reads, merge_read_pair, trim_adapter, trim_adapter_pe, trim_quality, MergeResult,
};
