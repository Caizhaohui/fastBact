//! Streaming ingest pipeline: genome size estimation, subsampling, trimming, and overlap merging.

pub mod corrector;
pub mod estimator;
pub mod trim_merge;

pub use corrector::{
    apply_pass3_correction, build_exact_kmer_table, compute_post_ingest_median_len,
    compute_t_solid, correct_read_bank, correct_read_bank_with_spectrum_floor, correct_read_seq,
    evaluate_sample_gate, maybe_correct_read_bank, post_ingest_median_len, BlockedBloomShard,
    BypassReason, CorrectionConfig, CorrectionMode, CorrectionStats, ReadEditStats,
    ShardedKmerTable,
};
pub use estimator::{
    compute_dynamic_kmers, count_fastx_exact, estimate_genome, extract_read_id_prefix,
    EstimatorConfidence, ExactCountStats, GenomeEstimate,
};
pub use trim_merge::{
    ingest_reads, merge_read_pair, trim_adapter, trim_adapter_pe, trim_quality, MergeResult,
};
