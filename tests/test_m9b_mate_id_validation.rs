//! M9B (FB-V020-07): PE FASTQ mate-ID consistency validation in
//! `src/ingest/trim_merge.rs`.
//!
//! The ingest path must accept normalized-equivalent mate IDs (identical
//! IDs, `/1`-`/2` suffixes, Illumina CASAVA 1.8+ `1:N:0:ACT` vs `2:N:0:ACT`
//! comments, SRA/ENA comment and `.1/1`-`.1/2` styles, plain or gzipped
//! inputs) and must reject reordered R2, wrong-sample FASTQs with matching
//! record counts, unequal record counts / missing mates, and corrupt records
//! with a clear non-zero error carrying the 1-based record index and the
//! raw R1/R2 IDs.

use fastbact::ingest::trim_merge::ingest_reads_ext_with_seed;
use std::io::Write;
use std::path::Path;

/// Deterministic 80 bp ACGT sequence for record `i` (local xorshift so the
/// test has no dependency on internal sketch utilities).
fn seq_for(i: usize) -> String {
    let mut state = 0x9E37_79B9_7F4A_7C15u64 ^ (i as u64).wrapping_mul(0x2545_F491_4F6C_DD1D);
    let alphabet = [b'A', b'C', b'G', b'T'];
    (0..80)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            alphabet[((state >> 33) % 4) as usize] as char
        })
        .collect()
}

fn write_fastq(path: &Path, records: &[(String, String)]) {
    let mut buf = String::new();
    for (id, seq) in records {
        buf.push_str(&format!("@{id}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
    }
    std::fs::write(path, buf).unwrap();
}

fn write_fastq_gzip(path: &Path, records: &[(String, String)]) {
    let f = std::fs::File::create(path).unwrap();
    let mut gz = flate2::write::GzEncoder::new(f, flate2::Compression::fast());
    for (id, seq) in records {
        gz.write_all(format!("@{id}\n{seq}\n+\n{}\n", "I".repeat(seq.len())).as_bytes())
            .unwrap();
    }
    gz.finish().unwrap();
}

fn ids(base: &str, n: usize) -> Vec<(String, String)> {
    (0..n)
        .map(|i| (format!("{base}_{}", i + 1), seq_for(i)))
        .collect()
}

fn ingest_ok(r1: &Path, r2: &Path, n: usize) {
    let (bank, stats) = ingest_reads_ext_with_seed(r1, r2, 1.0, 30, 20, false, false, 0)
        .unwrap_or_else(|e| panic!("valid mate IDs must ingest cleanly, got: {e:#}"));
    assert_eq!(stats.input_read_pairs, n);
    assert_eq!(bank.pe_forward.len(), n);
    assert_eq!(bank.pe_reverse.len(), n);
}

fn ingest_err(r1: &Path, r2: &Path) -> String {
    match ingest_reads_ext_with_seed(r1, r2, 1.0, 30, 20, false, false, 0) {
        Ok(_) => panic!("expected a non-zero error for mismatched mate inputs"),
        Err(e) => format!("{e:#}"),
    }
}

// ----------------------------------------------------------------------
// Accepted mate-ID conventions
// ----------------------------------------------------------------------

#[test]
fn test_m9b07_identical_ids_accepted() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq");
    let r2 = tmp.path().join("r2.fastq");
    write_fastq(&r1, &ids("read", 4));
    write_fastq(&r2, &ids("read", 4));
    ingest_ok(&r1, &r2, 4);
}

#[test]
fn test_m9b07_mate_suffix_slash1_slash2_accepted() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq");
    let r2 = tmp.path().join("r2.fastq");
    let records = ids("read", 4);
    let r1_records: Vec<(String, String)> = records
        .iter()
        .map(|(id, seq)| (format!("{id}/1"), seq.clone()))
        .collect();
    let r2_records: Vec<(String, String)> = records
        .iter()
        .map(|(id, seq)| (format!("{id}/2"), seq.clone()))
        .collect();
    write_fastq(&r1, &r1_records);
    write_fastq(&r2, &r2_records);
    ingest_ok(&r1, &r2, 4);
}

#[test]
fn test_m9b07_casava_1_8_headers_accepted() {
    // Illumina CASAVA 1.8+: R1 carries `1:N:0:ACT` where R2 carries
    // `2:N:0:ACT`; the full instrument prefix must match.
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq");
    let r2 = tmp.path().join("r2.fastq");
    let inst = "INST:RUN:FC:LANE:TILE:X:Y";
    let r1_records: Vec<(String, String)> = (0..4)
        .map(|i| (format!("{inst} 1:N:0:ACT"), seq_for(i)))
        .collect();
    let r2_records: Vec<(String, String)> = (0..4)
        .map(|i| (format!("{inst} 2:N:0:ACT"), seq_for(i)))
        .collect();
    write_fastq(&r1, &r1_records);
    write_fastq(&r2, &r2_records);
    ingest_ok(&r1, &r2, 4);
}

#[test]
fn test_m9b07_sra_ena_comment_style_accepted() {
    // SRA/ENA style: identical accession with mate-specific trailing comment.
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq");
    let r2 = tmp.path().join("r2.fastq");
    let r1_records: Vec<(String, String)> = (0..4)
        .map(|i| (format!("SRR123.{} 1 length=80", i + 1), seq_for(i)))
        .collect();
    let r2_records: Vec<(String, String)> = (0..4)
        .map(|i| (format!("SRR123.{} 2 length=80", i + 1), seq_for(i)))
        .collect();
    write_fastq(&r1, &r1_records);
    write_fastq(&r2, &r2_records);
    ingest_ok(&r1, &r2, 4);
}

#[test]
fn test_m9b07_sra_ena_slash_suffix_accepted() {
    // SRA/ENA accession with `.1/1` vs `.1/2` mate suffixes.
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq");
    let r2 = tmp.path().join("r2.fastq");
    let r1_records: Vec<(String, String)> = (0..4)
        .map(|i| (format!("SRR123.{}/1", i + 1), seq_for(i)))
        .collect();
    let r2_records: Vec<(String, String)> = (0..4)
        .map(|i| (format!("SRR123.{}/2", i + 1), seq_for(i)))
        .collect();
    write_fastq(&r1, &r1_records);
    write_fastq(&r2, &r2_records);
    ingest_ok(&r1, &r2, 4);
}

#[test]
fn test_m9b07_gzip_inputs_accepted() {
    // Gzipped inputs (detected by magic bytes, not extension) must flow
    // through the same mate-ID validation and be accepted.
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq.gz");
    let r2 = tmp.path().join("r2.fq"); // gzip stream named without .gz
    write_fastq_gzip(&r1, &ids("read", 4));
    write_fastq_gzip(&r2, &ids("read", 4));
    ingest_ok(&r1, &r2, 4);
}

// ----------------------------------------------------------------------
// Rejected mate-ID violations
// ----------------------------------------------------------------------

#[test]
fn test_m9b07_reordered_r2_rejected_with_index_and_raw_ids() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq");
    let r2 = tmp.path().join("r2.fastq");
    write_fastq(&r1, &ids("read", 2));
    // R2 holds the same records but in swapped order.
    let mut swapped = ids("read", 2);
    swapped.reverse();
    write_fastq(&r2, &swapped);

    let err = ingest_err(&r1, &r2);
    assert!(
        err.contains("mate ID mismatch at record #1"),
        "reordered R2 must fail at the first (1-based) record: {err}"
    );
    assert!(
        err.contains("read_1") && err.contains("read_2"),
        "error must contain the raw R1/R2 IDs: {err}"
    );
}

#[test]
fn test_m9b07_different_sample_same_record_count_rejected() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("sampleA.fastq");
    let r2 = tmp.path().join("sampleB.fastq");
    write_fastq(&r1, &ids("sampleA", 3));
    write_fastq(&r2, &ids("sampleB", 3)); // same count, wrong library

    let err = ingest_err(&r1, &r2);
    assert!(
        err.contains("mate ID mismatch at record #1"),
        "wrong-sample FASTQ must be rejected by ID comparison: {err}"
    );
    assert!(
        err.contains("sampleA_1") && err.contains("sampleB_1"),
        "error must contain the raw R1/R2 IDs: {err}"
    );
}

#[test]
fn test_m9b07_unequal_record_counts_rejected() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq");
    let r2 = tmp.path().join("r2.fastq");
    write_fastq(&r1, &ids("read", 4));
    write_fastq(&r2, &ids("read", 3)); // R2 truncated

    let err = ingest_err(&r1, &r2);
    assert!(
        err.contains("Mismatched paired-end FASTQ mate counts"),
        "unequal record counts must fail: {err}"
    );
    assert!(
        err.contains("orphan record #4"),
        "error must identify the 1-based index of the orphan mate: {err}"
    );
}

#[test]
fn test_m9b07_missing_mate_file_rejected() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq");
    let r2 = tmp.path().join("r2_does_not_exist.fastq"); // mate file absent
    write_fastq(&r1, &ids("read", 2));

    let err = ingest_err(&r1, &r2);
    assert!(
        err.contains("Failed to open file") && err.contains("r2_does_not_exist.fastq"),
        "missing mate file must fail fast with a clear error: {err}"
    );
}

#[test]
fn test_m9b07_corrupt_r1_record_rejected_with_index_and_mate_id() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq");
    let r2 = tmp.path().join("r2.fastq");
    // Two valid pairs followed by a corrupt record #3 (third line is not a
    // '+' line). R2's record #3 parses fine, so the error must carry both
    // the 1-based index and R2's raw mate ID.
    let mut r1_text = String::new();
    for i in 0..3 {
        let id = format!("pair_{}", i + 1);
        if i == 2 {
            r1_text.push_str(&format!("@{id}\nACGT\nX\nIIII\n"));
        } else {
            let seq = seq_for(i);
            r1_text.push_str(&format!("@{id}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
        }
    }
    std::fs::write(&r1, r1_text).unwrap();
    write_fastq(&r2, &ids("pair", 3));

    let err = ingest_err(&r1, &r2);
    assert!(
        err.contains("Corrupted record in R1 FASTQ at record #3"),
        "corrupt R1 must fail with the 1-based record index: {err}"
    );
    assert!(
        err.contains("pair_3"),
        "error must carry the raw ID of the intact R2 mate record: {err}"
    );
}

#[test]
fn test_m9b07_corrupt_r2_record_rejected_with_index_and_mate_id() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq");
    let r2 = tmp.path().join("r2.fastq");
    write_fastq(&r1, &ids("pair", 3));
    let mut r2_text = String::new();
    for i in 0..3 {
        let id = format!("pair_{}", i + 1);
        if i == 2 {
            r2_text.push_str(&format!("@{id}\n{}\nX\n{}\n", "ACGT", "IIII"));
        } else {
            let seq = seq_for(i);
            r2_text.push_str(&format!("@{id}\n{seq}\n+\n{}\n", "I".repeat(seq.len())));
        }
    }
    std::fs::write(&r2, r2_text).unwrap();

    let err = ingest_err(&r1, &r2);
    assert!(
        err.contains("Corrupted record in R2 FASTQ at record #3"),
        "corrupt R2 must fail with the 1-based record index: {err}"
    );
}
