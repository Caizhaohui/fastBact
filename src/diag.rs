//! Diagnostic instrumentation, intermediate stage dumping, and telemetry recording for fastBact.

use crate::common::bitseq::ReadBank;
use crate::common::kmer::RollingNtHash;
use crate::common::sketch::CountMinSketch;
use crate::graph::cdbg::CdbgGraph;
use crate::polish::output::AssembledContig;
use rustc_hash::FxHashMap;
use std::fs::{create_dir_all, File};
use std::io::{BufWriter, Write};
use std::path::Path;

/// Stage-level graph statistics.
#[derive(Clone, Debug, Default)]
pub struct StageGraphTelemetry {
    pub stage_name: String,
    pub k: usize,
    pub active_unitigs: usize,
    pub active_edges: usize,
    pub isolated_cycles: usize,
    pub deleted_tips_count: usize,
    pub deleted_tips_bp: usize,
    pub popped_bubbles_count: usize,
    pub popped_bubbles_bp: usize,
    pub total_graph_bp: usize,
    pub genome_size_source: String,
    pub genome_size_used: u64,
    pub cms_width: usize,
    pub cms_allocated_bytes: usize,
    pub upgrade_executed: bool,
    pub early_stop_reason: String,
}

/// Ingest statistics.
#[derive(Clone, Debug, Default)]
pub struct IngestTelemetry {
    pub input_read_pairs: usize,
    pub retained_read_pairs: usize,
    pub bases_before_trim: usize,
    pub bases_after_trim: usize,
    pub merged_pairs_count: usize,
    pub merged_bases: usize,
    pub unmerged_pairs_count: usize,
    pub effective_coverage: f64,
    pub subsampling_enabled: bool,
    pub subsampling_reason: String,
    pub estimated_genome_size: u64,
    pub estimated_genome_size_note: String,
    pub estimated_coverage: f64,
    pub estimator_confidence: String,
    pub actual_input_pairs: usize,
    pub actual_retained_pairs: usize,
}

/// K-mer histogram and Count-Min Sketch agreement metrics.
#[derive(Clone, Debug, Default)]
pub struct KmerTelemetry {
    pub freq_counts: Vec<(u8, usize)>, // counts at freq 1..=20
    pub estimated_t_solid: u8,
    pub total_unique_kmers: usize,
    pub solid_kmers_retained: usize,
    pub solid_retention_rate: f64,
    pub cms_sampled_kmers: usize,
    pub cms_exact_match_count: usize,
    pub cms_overestimated_count: usize,
    pub cms_overestimation_rate: f64,
    pub cms_mean_error: f64,
}

/// Dumps all active unitigs in `graph` to a FASTA file.
pub fn dump_graph_fasta<P: AsRef<Path>>(graph: &CdbgGraph, path: P) -> std::io::Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    let mut count = 0;
    for id in 0..graph.nodes.len() as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted {
            continue;
        }
        count += 1;
        let seq = graph.get_unitig_seq(id);
        writeln!(
            writer,
            ">unitig_{} len={} cov={:.2} circular={}",
            count,
            seq.len(),
            node.kmer_cov,
            node.is_circular
        )?;
        writer.write_all(&seq)?;
        writeln!(writer)?;
    }
    writer.flush()?;
    Ok(())
}

/// Dumps curated contigs to a FASTA file.
pub fn dump_contigs_fasta<P: AsRef<Path>>(
    contigs: &[AssembledContig],
    path: P,
) -> std::io::Result<()> {
    let mut writer = BufWriter::new(File::create(path)?);
    for c in contigs {
        writeln!(
            writer,
            ">{} len={} cov={:.2} circular={}",
            c.name, c.len, c.cov, c.is_circular
        )?;
        writer.write_all(&c.seq)?;
        writeln!(writer)?;
    }
    writer.flush()?;
    Ok(())
}

/// Inspects graph and returns (active_unitigs, active_edges, isolated_cycles, total_graph_bp).
pub fn inspect_graph(graph: &CdbgGraph) -> (usize, usize, usize, usize) {
    let mut active_unitigs = 0;
    let mut active_edges = 0;
    let mut isolated_cycles = 0;
    let mut total_graph_bp = 0;

    for id in 0..graph.nodes.len() as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted {
            continue;
        }
        active_unitigs += 1;
        total_graph_bp += node.seq_len as usize;
        let fwd = node.edges_fwd.len();
        let rev = node.edges_rev.len();
        active_edges += fwd + rev;
        if node.is_circular && fwd == 0 && rev == 0 {
            isolated_cycles += 1;
        }
    }
    (
        active_unitigs,
        active_edges,
        isolated_cycles,
        total_graph_bp,
    )
}

/// Canonical strand-invariant k-mer hash used by diagnostic telemetry
/// (M1A-05, FB-AUD-020.1): `hash(seq) == hash(rc(seq))` for every ACGT
/// window.
///
/// Replaces the legacy polynomial-31 byte hash, which counted a k-mer and
/// its reverse complement as two distinct values and made the telemetry
/// histogram orientation-dependent.
pub fn canonical_kmer_hash(window: &[u8]) -> u64 {
    crate::common::kmer::nthash_canonical(window)
}

/// Tallies every k-mer window in `seq` into `counts` and the CMS sketch with
/// the canonical strand-invariant hash, using an O(1) rolling update per
/// window (M1A-05, FB-AUD-020.1).
fn tally_canonical_kmers(
    seq: &[u8],
    k: usize,
    counts: &mut FxHashMap<u64, u16>,
    cms: &CountMinSketch,
) {
    if seq.len() < k {
        return;
    }
    let mut rolling = RollingNtHash::new(&seq[..k]);
    *counts.entry(rolling.canonical()).or_insert(0) += 1;
    cms.add(rolling.canonical());
    for i in k..seq.len() {
        let h = rolling.roll(seq[i - k], seq[i]);
        *counts.entry(h).or_insert(0) += 1;
        cms.add(h);
    }
}

/// Computes k-mer frequency histogram and CMS agreement on a sample of reads from `ReadBank`.
pub fn sample_kmer_telemetry(bank: &ReadBank, k: usize, genome_size: u64) -> KmerTelemetry {
    let cms = CountMinSketch::for_genome_size(genome_size.max(50_000));
    let mut sample_counts: FxHashMap<u64, u16> = FxHashMap::default();
    let sample_limit = 50_000.min(bank.merged_reads.len());

    let mut buf = Vec::with_capacity(300);
    for id in 0..sample_limit as u32 {
        if bank.merged_reads.get_len(id) as usize >= k {
            bank.merged_reads.extract_ascii_into(id, &mut buf);
            tally_canonical_kmers(&buf, k, &mut sample_counts, &cms);
        }
    }

    if sample_counts.is_empty() {
        let pe_limit = 50_000.min(bank.pe_forward.len());
        for id in 0..pe_limit as u32 {
            if bank.pe_forward.get_len(id) as usize >= k {
                bank.pe_forward.extract_ascii_into(id, &mut buf);
                tally_canonical_kmers(&buf, k, &mut sample_counts, &cms);
            }
        }
    }

    let mut freq_histogram = [0usize; 21];
    let total_unique = sample_counts.len();
    let mut solid_retained = 0usize;

    let mut sampled_for_cms = 0usize;
    let mut cms_exact_match = 0usize;
    let mut cms_overestimated = 0usize;
    let mut total_error: f64 = 0.0;

    for (&h, &exact_cov) in &sample_counts {
        let freq_idx = (exact_cov as usize).min(20);
        freq_histogram[freq_idx] += 1;
        if exact_cov >= 2 {
            solid_retained += 1;
        }

        if sampled_for_cms < 10_000 {
            sampled_for_cms += 1;
            let cms_cov = cms.estimate(h) as u16;
            if cms_cov == exact_cov {
                cms_exact_match += 1;
            } else if cms_cov > exact_cov {
                cms_overestimated += 1;
                total_error += (cms_cov - exact_cov) as f64;
            }
        }
    }

    let mut freq_pairs = Vec::new();
    for (f, &count) in freq_histogram.iter().enumerate().skip(1) {
        freq_pairs.push((f as u8, count));
    }

    let retention_rate = if total_unique > 0 {
        solid_retained as f64 / total_unique as f64
    } else {
        0.0
    };

    let overestimation_rate = if sampled_for_cms > 0 {
        cms_overestimated as f64 / sampled_for_cms as f64
    } else {
        0.0
    };

    let mean_error = if sampled_for_cms > 0 {
        total_error / sampled_for_cms as f64
    } else {
        0.0
    };

    KmerTelemetry {
        freq_counts: freq_pairs,
        estimated_t_solid: 2,
        total_unique_kmers: total_unique,
        solid_kmers_retained: solid_retained,
        solid_retention_rate: retention_rate,
        cms_sampled_kmers: sampled_for_cms,
        cms_exact_match_count: cms_exact_match,
        cms_overestimated_count: cms_overestimated,
        cms_overestimation_rate: overestimation_rate,
        cms_mean_error: mean_error,
    }
}

/// Writes `stage_telemetry.json` in standard JSON format.
pub fn write_stage_telemetry_json<P: AsRef<Path>>(
    path: P,
    ingest: &IngestTelemetry,
    kmer: &KmerTelemetry,
    stages: &[StageGraphTelemetry],
) -> std::io::Result<()> {
    if let Some(parent) = path.as_ref().parent() {
        create_dir_all(parent)?;
    }
    let mut writer = BufWriter::new(File::create(path)?);

    writeln!(writer, "{{")?;
    writeln!(
        writer,
        "  \"input_read_pairs\": {},",
        ingest.input_read_pairs
    )?;
    writeln!(
        writer,
        "  \"retained_read_pairs\": {},",
        ingest.retained_read_pairs
    )?;
    writeln!(
        writer,
        "  \"bases_before_trim\": {},",
        ingest.bases_before_trim
    )?;
    writeln!(
        writer,
        "  \"bases_after_trim\": {},",
        ingest.bases_after_trim
    )?;
    writeln!(
        writer,
        "  \"merged_pairs_count\": {},",
        ingest.merged_pairs_count
    )?;
    writeln!(writer, "  \"merged_bases\": {},", ingest.merged_bases)?;
    writeln!(
        writer,
        "  \"unmerged_pairs_count\": {},",
        ingest.unmerged_pairs_count
    )?;
    writeln!(
        writer,
        "  \"effective_coverage\": {:.2},",
        ingest.effective_coverage
    )?;
    writeln!(
        writer,
        "  \"subsampling_enabled\": {},",
        ingest.subsampling_enabled
    )?;
    writeln!(
        writer,
        "  \"subsampling_reason\": \"{}\",",
        ingest.subsampling_reason
    )?;
    writeln!(
        writer,
        "  \"estimated_genome_size\": {},",
        ingest.estimated_genome_size
    )?;
    writeln!(
        writer,
        "  \"estimated_genome_size_note\": \"{}\",",
        ingest.estimated_genome_size_note
    )?;
    writeln!(
        writer,
        "  \"estimated_coverage\": {:.2},",
        ingest.estimated_coverage
    )?;
    writeln!(
        writer,
        "  \"estimator_confidence\": \"{}\",",
        ingest.estimator_confidence
    )?;
    writeln!(
        writer,
        "  \"actual_input_pairs\": {},",
        ingest.actual_input_pairs
    )?;
    writeln!(
        writer,
        "  \"actual_retained_pairs\": {},",
        ingest.actual_retained_pairs
    )?;

    // kmer_histogram_summary
    writeln!(writer, "  \"kmer_histogram_summary\": {{")?;
    for (i, &(freq, count)) in kmer.freq_counts.iter().enumerate() {
        let comma = if i + 1 == kmer.freq_counts.len() {
            ""
        } else {
            ","
        };
        writeln!(writer, "    \"freq_{}\": {}{}", freq, count, comma)?;
    }
    writeln!(writer, "  }},")?;
    writeln!(
        writer,
        "  \"estimated_t_solid\": {},",
        kmer.estimated_t_solid
    )?;
    writeln!(
        writer,
        "  \"total_unique_kmers\": {},",
        kmer.total_unique_kmers
    )?;
    writeln!(
        writer,
        "  \"solid_kmers_retained\": {},",
        kmer.solid_kmers_retained
    )?;
    writeln!(
        writer,
        "  \"solid_retention_rate\": {:.4},",
        kmer.solid_retention_rate
    )?;

    // cms_vs_exact_agreement
    writeln!(writer, "  \"cms_vs_exact_agreement\": {{")?;
    writeln!(writer, "    \"sampled_kmers\": {},", kmer.cms_sampled_kmers)?;
    writeln!(
        writer,
        "    \"exact_match_count\": {},",
        kmer.cms_exact_match_count
    )?;
    writeln!(
        writer,
        "    \"overestimated_count\": {},",
        kmer.cms_overestimated_count
    )?;
    writeln!(
        writer,
        "    \"overestimation_rate\": {:.4},",
        kmer.cms_overestimation_rate
    )?;
    writeln!(writer, "    \"mean_error\": {:.4}", kmer.cms_mean_error)?;
    writeln!(writer, "  }},")?;

    // stages
    writeln!(writer, "  \"stages\": [")?;
    for (idx, st) in stages.iter().enumerate() {
        let comma = if idx + 1 == stages.len() { "" } else { "," };
        writeln!(writer, "    {{")?;
        writeln!(writer, "      \"stage_name\": \"{}\",", st.stage_name)?;
        writeln!(writer, "      \"k\": {},", st.k)?;
        writeln!(writer, "      \"active_unitigs\": {},", st.active_unitigs)?;
        writeln!(writer, "      \"active_edges\": {},", st.active_edges)?;
        writeln!(writer, "      \"isolated_cycles\": {},", st.isolated_cycles)?;
        writeln!(
            writer,
            "      \"deleted_tips_count\": {},",
            st.deleted_tips_count
        )?;
        writeln!(writer, "      \"deleted_tips_bp\": {},", st.deleted_tips_bp)?;
        writeln!(
            writer,
            "      \"popped_bubbles_count\": {},",
            st.popped_bubbles_count
        )?;
        writeln!(
            writer,
            "      \"popped_bubbles_bp\": {},",
            st.popped_bubbles_bp
        )?;
        writeln!(writer, "      \"total_graph_bp\": {},", st.total_graph_bp)?;
        writeln!(
            writer,
            "      \"genome_size_source\": \"{}\",",
            st.genome_size_source
        )?;
        writeln!(
            writer,
            "      \"genome_size_used\": {},",
            st.genome_size_used
        )?;
        writeln!(writer, "      \"cms_width\": {},", st.cms_width)?;
        writeln!(
            writer,
            "      \"cms_allocated_bytes\": {},",
            st.cms_allocated_bytes
        )?;
        writeln!(
            writer,
            "      \"upgrade_executed\": {},",
            st.upgrade_executed
        )?;
        writeln!(
            writer,
            "      \"early_stop_reason\": \"{}\"",
            st.early_stop_reason
        )?;
        writeln!(writer, "    }}{}", comma)?;
    }
    writeln!(writer, "  ]")?;
    writeln!(writer, "}}")?;
    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::bitseq::reverse_complement_ascii;
    use crate::common::sketch::splitmix64;

    // ------------------------------------------------------------------
    // M1A-05 (FB-AUD-020.1): canonical strand-invariant diagnostic hashing
    // ------------------------------------------------------------------

    #[test]
    fn test_diag_canonical_kmer_hash_strand_invariant() {
        // Required regression: hash(seq) == hash(rc(seq)) for every window.
        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut seq = Vec::with_capacity(300);
        let mut rng: u64 = 0xD1A6_5EE5;
        for _ in 0..300 {
            rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            seq.push(alphabet[(rng % 4) as usize]);
        }
        let rc = reverse_complement_ascii(&seq);

        for k in [11usize, 15, 21, 31, 63] {
            for i in 0..=(seq.len() - k) {
                let fwd = canonical_kmer_hash(&seq[i..i + k]);
                let rev = canonical_kmer_hash(&rc[rc.len() - i - k..rc.len() - i]);
                assert_eq!(
                    fwd, rev,
                    "canonical hash must be strand-invariant at k={} window={}",
                    k, i
                );
            }
        }
    }

    #[test]
    fn test_diag_canonical_kmer_hash_matches_rolling_telemetry_path() {
        // The exposed helper and the rolling path used by
        // sample_kmer_telemetry must agree window-for-window.
        let seq = b"ACGTTGCAACCGGTTACGTACGTACGTACGTTTGCAACCGGTT";
        let k = 21;
        let mut rolling = RollingNtHash::new(&seq[..k]);
        assert_eq!(rolling.canonical(), canonical_kmer_hash(&seq[..k]));
        for i in k..seq.len() {
            let h = rolling.roll(seq[i - k], seq[i]);
            assert_eq!(h, canonical_kmer_hash(&seq[i + 1 - k..=i]));
        }
    }

    #[test]
    fn test_sample_kmer_telemetry_strand_invariant() {
        // The telemetry hash must be canonical: adding the reverse
        // complements of already-present reads adds NO new unique k-mers,
        // and produces exactly the frequency histogram of literal read
        // duplicates. The pre-fix polynomial-31 hash counted a k-mer and
        // its reverse complement as two distinct values (inflating
        // total_unique_kmers ~2x on dual-strand data).
        let alphabet = [b'A', b'C', b'G', b'T'];
        let gen = |seed: u64, len: usize| -> Vec<u8> {
            (0..len)
                .map(|i| {
                    let r = splitmix64(seed.wrapping_add(i as u64));
                    alphabet[(r % 4) as usize]
                })
                .collect()
        };

        let mut bank = ReadBank::new();
        let mut dup_bank = ReadBank::new();
        let mut both_bank = ReadBank::new();
        let mut rc_bank = ReadBank::new();
        for i in 0..20 {
            let read = gen(0x7E1E_5000 + i as u64, 120);
            let rc_read = reverse_complement_ascii(&read);
            bank.merged_reads.push_seq(&read);
            dup_bank.merged_reads.push_seq(&read);
            dup_bank.merged_reads.push_seq(&read);
            both_bank.merged_reads.push_seq(&read);
            both_bank.merged_reads.push_seq(&rc_read);
            rc_bank.merged_reads.push_seq(&rc_read);
        }

        let t_fwd = sample_kmer_telemetry(&bank, 21, 100_000);
        let t_dup = sample_kmer_telemetry(&dup_bank, 21, 100_000);
        let t_both = sample_kmer_telemetry(&both_bank, 21, 100_000);
        let t_rev = sample_kmer_telemetry(&rc_bank, 21, 100_000);

        // RC duplicates add no new unique canonical k-mers.
        assert_eq!(
            t_fwd.total_unique_kmers, t_both.total_unique_kmers,
            "reverse-complement copies must not create new unique k-mers"
        );
        // RC duplicates produce exactly the literal-duplicate histogram.
        assert_eq!(
            t_dup.freq_counts, t_both.freq_counts,
            "RC duplication and literal duplication must agree"
        );
        // An all-RC bank sees the same canonical k-mer universe.
        assert_eq!(t_fwd.total_unique_kmers, t_rev.total_unique_kmers);
        assert_eq!(t_fwd.freq_counts, t_rev.freq_counts);
        assert!(
            t_fwd.total_unique_kmers > 0,
            "fixture must exercise the telemetry path"
        );
    }
}
