//! M9B (FB-V020-13): FASTA/GFA staged output integrity contract in
//! `src/polish/output.rs`.
//!
//! `write_outputs` must stage `contigs.fa` and `assembly_graph.gfa` inside an
//! isolated `.fastbact.tmp.<pid>.<nonce>` directory within the target output
//! directory, fsync and verify both, and only then rename them into place.
//! On any failure the staging directory and any partially committed file from
//! the current run must be cleaned up so no partial `contigs.fa` or mixed
//! FASTA/GFA state is ever visible.

use fastbact::graph::cdbg::{CdbgGraph, UnitigNode};
use fastbact::polish::output::{write_outputs, AssembledContig};
use std::path::Path;

/// Deterministic 600 bp ACGT sequence (local xorshift; no dependency on
/// internal sketch utilities).
fn gen_seq(seed: u64, len: usize) -> Vec<u8> {
    let mut state = seed;
    let alphabet = [b'A', b'C', b'G', b'T'];
    (0..len)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            alphabet[((state >> 33) % 4) as usize]
        })
        .collect()
}

/// Single linear 600 bp unitig at 40.0x coverage with its matching curated
/// contig (contig coverage must equal the node's `kmer_cov` for the GFA
/// writer's consistency checks to pass).
fn make_graph_and_contigs() -> (CdbgGraph, Vec<AssembledContig>) {
    let seq = gen_seq(0x9B13_0001, 600);
    let mut graph = CdbgGraph::new(31);
    let seq_id = graph.arena.push_seq(&seq);
    graph
        .nodes
        .push(UnitigNode::new(0, seq_id, seq.len() as u32, 40.0));
    let contigs = vec![AssembledContig {
        id: 1,
        node_id: 0,
        name: "contig_1".to_string(),
        seq: seq.clone(),
        len: seq.len(),
        cov: 40.0,
        is_circular: false,
    }];
    (graph, contigs)
}

/// Collects every staging-directory leftover (`.fastbact.tmp.*`) in `outdir`.
fn staging_leftovers(outdir: &Path) -> Vec<String> {
    match std::fs::read_dir(outdir) {
        Ok(entries) => entries
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|n| n.starts_with(".fastbact.tmp."))
            .collect(),
        Err(_) => Vec::new(),
    }
}

// ----------------------------------------------------------------------
// Normal and idempotent-write paths
// ----------------------------------------------------------------------

#[test]
fn test_m9b13_normal_write_creates_both_outputs_without_staging_leftovers() {
    let (graph, contigs) = make_graph_and_contigs();
    let dir = tempfile::tempdir().unwrap();
    let outdir = dir.path().join("out");

    write_outputs(&graph, &contigs, &outdir)
        .unwrap_or_else(|e| panic!("normal write must succeed: {e:#}"));

    let fa = std::fs::read(outdir.join("contigs.fa")).unwrap();
    assert!(!fa.is_empty(), "contigs.fa must be non-empty");
    assert!(
        fa.starts_with(b">contig_1 len=600 cov=40.0"),
        "unexpected FASTA header: {}",
        String::from_utf8_lossy(&fa)
    );

    let gfa = std::fs::read(outdir.join("assembly_graph.gfa")).unwrap();
    assert!(
        gfa.starts_with(b"H\tVN:Z:1.0"),
        "GFA must start with the v1.0 header: {}",
        String::from_utf8_lossy(&gfa)
    );
    assert!(
        gfa.windows("contig_1".len()).any(|w| w == b"contig_1"),
        "GFA must contain the contig segment"
    );

    let leftovers = staging_leftovers(&outdir);
    assert!(
        leftovers.is_empty(),
        "staging directories must be cleaned up after success: {leftovers:?}"
    );
}

#[test]
fn test_m9b13_existing_output_dir_preserves_unrelated_files_and_overwrites() {
    let (graph, contigs) = make_graph_and_contigs();
    let dir = tempfile::tempdir().unwrap();
    let outdir = dir.path().join("existing_out");
    std::fs::create_dir_all(&outdir).unwrap();

    // Pre-existing unrelated file plus a stale run's contigs.fa.
    std::fs::write(outdir.join("notes.txt"), "user notes").unwrap();
    std::fs::write(outdir.join("contigs.fa"), ">stale_run\nAAA\n").unwrap();

    write_outputs(&graph, &contigs, &outdir)
        .unwrap_or_else(|e| panic!("write into an existing output dir must succeed: {e:#}"));

    // The stale FASTA is replaced by the fresh one; the unrelated file and
    // the GFA are intact.
    let fa = std::fs::read(outdir.join("contigs.fa")).unwrap();
    assert!(
        fa.starts_with(b">contig_1 len=600 cov=40.0"),
        "stale contigs.fa must be replaced by the fresh staged output: {}",
        String::from_utf8_lossy(&fa)
    );
    assert_eq!(
        std::fs::read_to_string(outdir.join("notes.txt")).unwrap(),
        "user notes",
        "unrelated files must never be touched"
    );
    assert!(outdir.join("assembly_graph.gfa").exists());
    assert!(staging_leftovers(&outdir).is_empty());
}

// ----------------------------------------------------------------------
// Fault-injection paths
// ----------------------------------------------------------------------

#[test]
fn test_m9b13_gfa_write_failure_leaves_no_partial_contigs_fa() {
    let (graph, mut contigs) = make_graph_and_contigs();
    // Inject a fault that write_gfa rejects AFTER contigs.fa was already
    // staged and fsynced: the contig coverage disagrees with the graph node.
    contigs[0].cov = 77.7;

    let dir = tempfile::tempdir().unwrap();
    let result = write_outputs(&graph, &contigs, dir.path());
    let err = result.expect_err("GFA consistency fault must fail the whole write");
    let msg = format!("{err:#}");
    assert!(
        msg.contains("coverage"),
        "the injected coverage-disagreement fault must surface: {msg}"
    );

    // Nothing may be committed: no partial contigs.fa, no GFA, and no
    // leftover staging directory.
    assert!(
        !dir.path().join("contigs.fa").exists(),
        "a failed run must never leave a partial contigs.fa"
    );
    assert!(!dir.path().join("assembly_graph.gfa").exists());
    let leftovers = staging_leftovers(dir.path());
    assert!(
        leftovers.is_empty(),
        "staging directory must be cleaned up on failure: {leftovers:?}"
    );
}

#[cfg(unix)]
#[test]
fn test_m9b13_read_only_target_dir_fails_without_outputs_or_staging_leftovers() {
    use std::os::unix::fs::PermissionsExt;

    let (graph, contigs) = make_graph_and_contigs();
    let dir = tempfile::tempdir().unwrap();
    let outdir = dir.path().join("readonly_out");
    std::fs::create_dir_all(&outdir).unwrap();

    std::fs::set_permissions(&outdir, std::fs::Permissions::from_mode(0o555)).unwrap();

    // Root (or a capability holder) bypasses directory permissions; skip
    // rather than fail when the read-only mode is not actually enforced.
    let probe = outdir.join(".m9b_probe");
    if std::fs::File::create(&probe).is_ok() {
        let _ = std::fs::remove_file(&probe);
        std::fs::set_permissions(&outdir, std::fs::Permissions::from_mode(0o755)).unwrap();
        return;
    }

    let result = write_outputs(&graph, &contigs, &outdir);

    // Restore permissions before any assertion so tempdir cleanup works.
    std::fs::set_permissions(&outdir, std::fs::Permissions::from_mode(0o755)).unwrap();

    let err = result.expect_err("read-only target directory must fail the write");
    let msg = format!("{err:#}");
    assert!(
        msg.contains("staging"),
        "the failure must be attributed to the staging directory creation: {msg}"
    );

    assert!(!outdir.join("contigs.fa").exists());
    assert!(!outdir.join("assembly_graph.gfa").exists());
    assert!(
        staging_leftovers(&outdir).is_empty(),
        "no staging directory may survive a failed run: {:?}",
        staging_leftovers(&outdir)
    );
}

#[test]
fn test_m9b13_second_rename_failure_rolls_back_first_commit() {
    let (graph, contigs) = make_graph_and_contigs();

    let dir = tempfile::tempdir().unwrap();
    let outdir = dir.path().join("second_rename_fail_out");
    std::fs::create_dir_all(&outdir).unwrap();
    // Pre-create a directory at assembly_graph.gfa so the first rename
    // (contigs.fa) succeeds and the second rename (assembly_graph.gfa) fails.
    std::fs::create_dir_all(outdir.join("assembly_graph.gfa")).unwrap();

    let result = write_outputs(&graph, &contigs, &outdir);
    assert!(
        result.is_err(),
        "second rename onto a directory must fail write_outputs"
    );

    assert!(
        !outdir.join("contigs.fa").exists(),
        "rollback must remove contigs.fa committed by the first rename"
    );
    assert!(
        staging_leftovers(&outdir).is_empty(),
        "no staging directory may survive a failed second rename: {:?}",
        staging_leftovers(&outdir)
    );
}
