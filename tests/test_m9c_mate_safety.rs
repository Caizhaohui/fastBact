//! M9C-02 (P1-02): paired-end input safety layers in `src/ingest`.
//!
//! Layer 1 (file identity): the same physical file passed as both -1 and -2 is
//! rejected via canonical path and Unix (dev, ino), including symlinks,
//! hard links, relative aliases, and gzip-compressed inputs.
//! Layer 2 (normalized ID consistency): existing M9B behavior preserved.
//! Layer 3 (explicit mate orientation): explicit `/1`/`/2` and Illumina
//! CASAVA 1.8+ `1:`/`2:` markers require R1=1 / R2=2, while unmarked pairs
//! (`@read001` vs `@read001`, `@SRR.1` vs `@SRR.1`) remain accepted.

use fastbact::ingest::estimator::{count_fastx_exact, estimate_genome, MateMarker};
use fastbact::ingest::trim_merge::ingest_reads_ext_with_seed;
use std::io::Write;
use std::path::Path;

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

fn records_for(ids: &[String]) -> Vec<(String, String)> {
    ids.iter()
        .enumerate()
        .map(|(i, id)| (id.clone(), seq_for(i)))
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

fn ingest_result(
    r1: &Path,
    r2: &Path,
) -> anyhow::Result<(
    fastbact::common::bitseq::ReadBank,
    fastbact::ingest::trim_merge::IngestStats,
)> {
    ingest_reads_ext_with_seed(r1, r2, 1.0, 30, 20, false, false, 0)
}

fn assert_both_ok(r1: &Path, r2: &Path, n: usize) {
    let (bank, stats) = ingest_result(r1, r2)
        .unwrap_or_else(|e| panic!("valid pair inputs must ingest cleanly: {e:#}"));
    assert_eq!(stats.input_read_pairs, n);
    assert_eq!(bank.pe_forward.len(), n);
    assert_eq!(bank.pe_reverse.len(), n);

    let counted = count_fastx_exact(r1, r2)
        .unwrap_or_else(|e| panic!("valid pair inputs must count cleanly: {e:#}"));
    assert_eq!(counted.exact_read_pairs, n);
}

fn assert_ingest_err(r1: &Path, r2: &Path, needle: &str) -> String {
    match ingest_result(r1, r2) {
        Ok(_) => panic!("expected ingest error containing {needle:?}"),
        Err(e) => {
            let msg = format!("{e:#}");
            assert!(
                msg.contains(needle),
                "ingest error must contain {needle:?}, got: {msg}"
            );
            msg
        }
    }
}

fn assert_count_err(r1: &Path, r2: &Path, needle: &str) -> String {
    match count_fastx_exact(r1, r2) {
        Ok(_) => panic!("expected count error containing {needle:?}"),
        Err(e) => {
            let msg = format!("{e:#}");
            assert!(
                msg.contains(needle),
                "count error must contain {needle:?}, got: {msg}"
            );
            msg
        }
    }
}

// ----------------------------------------------------------------------
// Layer 1: file identity
// ----------------------------------------------------------------------

#[test]
fn test_m9c02_layer1_same_plain_path_rejected_everywhere() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("reads.fastq");
    let ids: Vec<String> = (0..4).map(|i| format!("read_{i}")).collect();
    write_fastq(&r1, &records_for(&ids));

    let msg = assert_ingest_err(&r1, &r1, "same file");
    assert!(msg.contains("R1 and R2"), "clear identity error: {msg}");
    assert_count_err(&r1, &r1, "same file");
    match estimate_genome(&r1, &r1, 250_000, 120.0) {
        Ok(_) => panic!("estimate_genome must reject the same file as both -1 and -2"),
        Err(e) => assert!(format!("{e:#}").contains("same file")),
    }
}

#[test]
fn test_m9c02_layer1_same_file_via_relative_alias_rejected() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("reads_R1.fastq");
    let ids: Vec<String> = (0..2).map(|i| format!("read_{i}/1")).collect();
    write_fastq(&r1, &records_for(&ids));

    // Construct a relative alias with `..` components that resolves to r1.
    let sub = tmp.path().join("sub");
    std::fs::create_dir_all(&sub).unwrap();
    let alias = sub.join("..").join("reads_R1.fastq");
    assert_ne!(alias, r1);
    assert_ingest_err(&r1, &alias, "same file");
    assert_count_err(&r1, &alias, "same file");
}

#[cfg(unix)]
#[test]
fn test_m9c02_layer1_same_file_via_symlink_rejected() {
    use std::os::unix::fs::symlink;

    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("reads_R1.fastq");
    let link = tmp.path().join("reads_R2_link.fastq");
    let ids: Vec<String> = (0..4).map(|i| format!("read_{i}")).collect();
    write_fastq(&r1, &records_for(&ids));
    symlink(&r1, &link).unwrap();

    assert_ingest_err(&r1, &link, "same file");
    assert_count_err(&r1, &link, "same file");
}

#[cfg(unix)]
#[test]
fn test_m9c02_layer1_same_file_via_hardlink_rejected() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("reads_R1.fastq");
    let hard = tmp.path().join("reads_R2_hardlink.fastq");
    let ids: Vec<String> = (0..4).map(|i| format!("read_{i}")).collect();
    write_fastq(&r1, &records_for(&ids));
    std::fs::hard_link(&r1, &hard).unwrap();
    // Canonical paths differ for hard links; (dev, ino) identity must catch it.
    assert_ne!(
        std::fs::canonicalize(&r1).unwrap(),
        std::fs::canonicalize(&hard).unwrap()
    );

    assert_ingest_err(&r1, &hard, "same file");
    assert_count_err(&r1, &hard, "same file");
}

#[cfg(unix)]
#[test]
fn test_m9c02_layer1_same_gzip_file_and_symlink_rejected() {
    use std::os::unix::fs::symlink;

    let tmp = tempfile::tempdir().unwrap();
    let gz = tmp.path().join("reads.fastq.gz");
    let gz_link = tmp.path().join("reads_alias.fq");
    let ids: Vec<String> = (0..4).map(|i| format!("read_{i}/1")).collect();
    write_fastq_gzip(&gz, &records_for(&ids));
    symlink(&gz, &gz_link).unwrap();

    // Direct same gzip path and symlink alias both rejected.
    assert_ingest_err(&gz, &gz, "same file");
    assert_count_err(&gz, &gz, "same file");
    assert_ingest_err(&gz, &gz_link, "same file");
    assert_count_err(&gz, &gz_link, "same file");
}

#[test]
fn test_m9c02_layer1_distinct_gzip_files_with_same_content_accepted() {
    // Separate physical files (same bytes) are legitimate distinct mates.
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("r1.fastq.gz");
    let r2 = tmp.path().join("r2.fastq.gz");
    let ids: Vec<String> = (0..4).map(|i| format!("read_{i}")).collect();
    let records = records_for(&ids);
    write_fastq_gzip(&r1, &records);
    write_fastq_gzip(&r2, &records);
    assert_both_ok(&r1, &r2, 4);
}

// ----------------------------------------------------------------------
// Layer 3: explicit mate orientation (valid conventions)
// ----------------------------------------------------------------------

fn run_valid_case(name: &str, ids1: Vec<String>, ids2: Vec<String>) {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join(format!("{name}_1.fastq"));
    let r2 = tmp.path().join(format!("{name}_2.fastq"));
    write_fastq(&r1, &records_for(&ids1));
    write_fastq(&r2, &records_for(&ids2));
    assert_both_ok(&r1, &r2, ids1.len());
}

#[test]
fn test_m9c02_layer3_unmarked_identical_and_sra_ids_accepted() {
    // @read001 vs @read001 (no explicit marker).
    run_valid_case(
        "unmarked_plain",
        (0..3).map(|i| format!("read00{}", i + 1)).collect(),
        (0..3).map(|i| format!("read00{}", i + 1)).collect(),
    );
    // @SRR.1 vs @SRR.1 (dot ordinal is part of the ID, not a mate marker).
    run_valid_case(
        "unmarked_sra",
        (0..3).map(|i| format!("SRR123.{}", i + 1)).collect(),
        (0..3).map(|i| format!("SRR123.{}", i + 1)).collect(),
    );
    // SRA numeric comment without `:` is not a CASAVA 1.8+ orientation marker.
    run_valid_case(
        "sra_number_comment",
        (0..3)
            .map(|i| format!("SRR123.{} 1 length=80", i + 1))
            .collect(),
        (0..3)
            .map(|i| format!("SRR123.{} 2 length=80", i + 1))
            .collect(),
    );
}

#[test]
fn test_m9c02_layer3_explicit_slash_and_casava_valid_pairs_accepted() {
    run_valid_case(
        "slash",
        (0..3).map(|i| format!("read_{}/1", i + 1)).collect(),
        (0..3).map(|i| format!("read_{}/2", i + 1)).collect(),
    );
    run_valid_case(
        "casava",
        (0..3)
            .map(|i| format!("INST:RUN:FC:LANE:TILE:X:{} 1:N:0:ACT", i + 1))
            .collect(),
        (0..3)
            .map(|i| format!("INST:RUN:FC:LANE:TILE:X:{} 2:N:0:ACT", i + 1))
            .collect(),
    );
}

#[test]
fn test_m9c02_layer3_gzip_valid_markers_accepted() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("valid_1.fq.gz");
    let r2 = tmp.path().join("valid_2.fq");
    let ids1: Vec<String> = (0..3).map(|i| format!("read_{}/1", i + 1)).collect();
    let ids2: Vec<String> = (0..3).map(|i| format!("read_{}/2", i + 1)).collect();
    write_fastq_gzip(&r1, &records_for(&ids1));
    write_fastq_gzip(&r2, &records_for(&ids2));
    assert_both_ok(&r1, &r2, 3);
}

// ----------------------------------------------------------------------
// Layer 3: explicit mate orientation (invalid combinations rejected)
// ----------------------------------------------------------------------

fn assert_orientation_rejected(label: &str, ids1: Vec<String>, ids2: Vec<String>) {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join(format!("{label}_1.fastq"));
    let r2 = tmp.path().join(format!("{label}_2.fastq"));
    write_fastq(&r1, &records_for(&ids1));
    write_fastq(&r2, &records_for(&ids2));

    let ingest_msg = assert_ingest_err(&r1, &r2, "mate orientation mismatch");
    assert!(
        ingest_msg.contains(&ids1[0]) && ingest_msg.contains(&ids2[0]),
        "ingest error must carry raw R1/R2 IDs: {ingest_msg}"
    );
    assert_count_err(&r1, &r2, "mate orientation error");
}

#[test]
fn test_m9c02_layer3_invalid_slash_orientations_rejected() {
    assert_orientation_rejected(
        "slash_1_1",
        (0..2).map(|i| format!("read_{}/1", i + 1)).collect(),
        (0..2).map(|i| format!("read_{}/1", i + 1)).collect(),
    );
    assert_orientation_rejected(
        "slash_2_2",
        (0..2).map(|i| format!("read_{}/2", i + 1)).collect(),
        (0..2).map(|i| format!("read_{}/2", i + 1)).collect(),
    );
    assert_orientation_rejected(
        "slash_2_1",
        (0..2).map(|i| format!("read_{}/2", i + 1)).collect(),
        (0..2).map(|i| format!("read_{}/1", i + 1)).collect(),
    );
}

#[test]
fn test_m9c02_layer3_invalid_casava_orientations_rejected() {
    assert_orientation_rejected(
        "casava_1_1",
        (0..2)
            .map(|i| format!("INST:RUN:FC:LANE:TILE:X:{} 1:N:0:ACT", i + 1))
            .collect(),
        (0..2)
            .map(|i| format!("INST:RUN:FC:LANE:TILE:X:{} 1:N:0:ACT", i + 1))
            .collect(),
    );
    assert_orientation_rejected(
        "casava_2_2",
        (0..2)
            .map(|i| format!("INST:RUN:FC:LANE:TILE:X:{} 2:N:0:ACT", i + 1))
            .collect(),
        (0..2)
            .map(|i| format!("INST:RUN:FC:LANE:TILE:X:{} 2:N:0:ACT", i + 1))
            .collect(),
    );
    assert_orientation_rejected(
        "casava_2_1",
        (0..2)
            .map(|i| format!("INST:RUN:FC:LANE:TILE:X:{} 2:N:0:ACT", i + 1))
            .collect(),
        (0..2)
            .map(|i| format!("INST:RUN:FC:LANE:TILE:X:{} 1:N:0:ACT", i + 1))
            .collect(),
    );
}

#[test]
fn test_m9c02_layer3_one_sided_marker_rejected() {
    assert_orientation_rejected(
        "one_sided_r1",
        (0..2).map(|i| format!("read_{}/1", i + 1)).collect(),
        (0..2).map(|i| format!("read_{}", i + 1)).collect(),
    );
    assert_orientation_rejected(
        "one_sided_r2",
        (0..2).map(|i| format!("read_{}", i + 1)).collect(),
        (0..2).map(|i| format!("read_{}/2", i + 1)).collect(),
    );
}

#[test]
fn test_m9c02_layer3_gzip_invalid_orientation_rejected() {
    let tmp = tempfile::tempdir().unwrap();
    let r1 = tmp.path().join("bad_1.fastq.gz");
    let r2 = tmp.path().join("bad_2.fq");
    let ids1: Vec<String> = (0..2).map(|i| format!("read_{}/1", i + 1)).collect();
    let ids2: Vec<String> = (0..2).map(|i| format!("read_{}/1", i + 1)).collect();
    write_fastq_gzip(&r1, &records_for(&ids1));
    write_fastq_gzip(&r2, &records_for(&ids2));
    assert_ingest_err(&r1, &r2, "mate orientation mismatch");
    assert_count_err(&r1, &r2, "mate orientation error");
}

#[test]
fn test_m9c02_mate_marker_parser_unit_semantics() {
    assert_eq!(
        fastbact::ingest::extract_mate_marker(b"@read001/1"),
        MateMarker::Read1
    );
    assert_eq!(
        fastbact::ingest::extract_mate_marker(b"@read001/2"),
        MateMarker::Read2
    );
    assert_eq!(
        fastbact::ingest::extract_mate_marker(b"@read001"),
        MateMarker::Unmarked
    );
    assert_eq!(
        fastbact::ingest::extract_mate_marker(b"@SRR.1"),
        MateMarker::Unmarked
    );
    assert_eq!(
        fastbact::ingest::extract_mate_marker(b"@SRR.1 1 length=80"),
        MateMarker::Unmarked
    );
    assert_eq!(
        fastbact::ingest::extract_mate_marker(b"@INST:RUN:FC:LANE:TILE:X:Y 1:N:0:ACT"),
        MateMarker::Read1
    );
    assert_eq!(
        fastbact::ingest::extract_mate_marker(b"@INST:RUN:FC:LANE:TILE:X:Y 2:N:0:ACT"),
        MateMarker::Read2
    );
    assert_eq!(
        fastbact::ingest::extract_mate_marker(b"@read/1 2:N:0:ACT"),
        MateMarker::Conflicting
    );
}
