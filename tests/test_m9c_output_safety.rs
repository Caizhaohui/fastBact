//! M9C-01 (P1-01): exclusive output-directory lock and pre-existing output
//! backup/restore safety in `src/polish/output.rs`.
//!
//! Fault-injection coverage:
//! (a) pre-existing `contigs.fa` + `assembly_graph.gfa` with a failing second
//!     commit rename must restore the old `contigs.fa` (and old GFA) 100%
//!     byte-for-byte and never leave half-committed new outputs behind;
//! (b) a concurrent writer holding `.fastbact.output.lock` must be rejected
//!     cleanly by the second writer without touching existing outputs.

use fastbact::graph::cdbg::{CdbgGraph, UnitigNode};
use fastbact::polish::output::{
    write_outputs, write_outputs_with_fault_injection, AssembledContig,
};
use std::path::Path;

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

fn make_graph_and_contigs(seed: u64) -> (CdbgGraph, Vec<AssembledContig>) {
    let seq = gen_seq(seed, 600);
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

/// Collects temporary staging/backup leftovers (`.fastbact.tmp.*`,
/// `.fastbact.bak.*`) in `outdir`.
fn temp_leftovers(outdir: &Path) -> Vec<String> {
    match std::fs::read_dir(outdir) {
        Ok(entries) => entries
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|n| n.starts_with(".fastbact.tmp.") || n.starts_with(".fastbact.bak."))
            .collect(),
        Err(_) => Vec::new(),
    }
}

#[test]
fn test_m9c01_second_rename_failure_restores_pre_existing_outputs() {
    let (graph, contigs) = make_graph_and_contigs(0x9C01_0001);

    let dir = tempfile::tempdir().unwrap();
    let outdir = dir.path().join("out");
    std::fs::create_dir_all(&outdir).unwrap();

    let old_fa = b">old_contig_1 len=12 cov=9.9 circular=false\nACGTACGTACGT\n".to_vec();
    let old_gfa =
        b"H\tVN:Z:1.0\nS\told_contig_1\tACGTACGTACGT\tLN:i:12\tKC:i:12\tdp:f:9.9\n".to_vec();
    std::fs::write(outdir.join("contigs.fa"), &old_fa).unwrap();
    std::fs::write(outdir.join("assembly_graph.gfa"), &old_gfa).unwrap();

    let err = write_outputs_with_fault_injection(&graph, &contigs, &outdir, true)
        .expect_err("injected second-rename failure must fail write_outputs");
    let msg = format!("{err:#}");
    assert!(
        msg.contains("Injected fault") && msg.contains("assembly_graph.gfa"),
        "expected injected second-rename failure, got: {msg}"
    );

    // Both pre-existing user outputs must be restored byte-for-byte.
    assert_eq!(
        std::fs::read(outdir.join("contigs.fa")).unwrap(),
        old_fa,
        "pre-existing contigs.fa must be 100% preserved after 2nd rename failure"
    );
    assert_eq!(
        std::fs::read(outdir.join("assembly_graph.gfa")).unwrap(),
        old_gfa,
        "pre-existing assembly_graph.gfa must be restored after 2nd rename failure"
    );

    // Lock, staging, and backup artifacts must all be cleaned up.
    assert!(
        !outdir.join(".fastbact.output.lock").exists(),
        "output lock must be released after failure"
    );
    let leftovers = temp_leftovers(&outdir);
    assert!(
        leftovers.is_empty(),
        "no staging/backup leftovers may survive failure: {leftovers:?}"
    );
}

#[test]
fn test_m9c01_second_rename_filesystem_failure_preserves_old_contigs_fa() {
    let (graph, contigs) = make_graph_and_contigs(0x9C01_0002);

    let dir = tempfile::tempdir().unwrap();
    let outdir = dir.path().join("out_dir_failure");
    std::fs::create_dir_all(&outdir).unwrap();

    let old_fa = b">old_user_contig\nTTTTTTTTTTTT\n".to_vec();
    std::fs::write(outdir.join("contigs.fa"), &old_fa).unwrap();
    // A directory at assembly_graph.gfa forces the real second rename to fail.
    std::fs::create_dir_all(outdir.join("assembly_graph.gfa")).unwrap();

    let result = write_outputs(&graph, &contigs, &outdir);
    assert!(
        result.is_err(),
        "second rename onto a directory must fail write_outputs"
    );

    assert_eq!(
        std::fs::read(outdir.join("contigs.fa")).unwrap(),
        old_fa,
        "old contigs.fa must be restored when the 2nd rename fails"
    );
    assert!(
        outdir.join("assembly_graph.gfa").is_dir(),
        "pre-existing directory at assembly_graph.gfa must not be removed"
    );
    assert!(!outdir.join(".fastbact.output.lock").exists());
    assert!(temp_leftovers(&outdir).is_empty());
}

#[test]
fn test_m9c01_concurrent_lock_conflict_rejects_second_writer_without_corruption() {
    let dir = tempfile::tempdir().unwrap();
    let outdir = dir.path().join("shared_out");

    // Writer 1 commits a complete, valid output pair.
    let (graph1, contigs1) = make_graph_and_contigs(0x9C01_0011);
    write_outputs(&graph1, &contigs1, &outdir).unwrap();
    let good_fa = std::fs::read(outdir.join("contigs.fa")).unwrap();
    let good_gfa = std::fs::read(outdir.join("assembly_graph.gfa")).unwrap();
    assert!(!outdir.join(".fastbact.output.lock").exists());

    // Simulate Writer 1 still holding the exclusive lock.
    let lock_path = outdir.join(".fastbact.output.lock");
    std::fs::write(&lock_path, b"pid=424242\n").unwrap();

    // Writer 2 targets the same directory with different contig bytes.
    let (graph2, contigs2) = make_graph_and_contigs(0x9C01_0022);
    let err = write_outputs(&graph2, &contigs2, &outdir)
        .expect_err("second concurrent writer must fail cleanly on lock conflict");
    let msg = format!("{err:#}");
    assert!(
        msg.contains(".fastbact.output.lock") && msg.contains("locked"),
        "lock conflict error must name the lock and refusal: {msg}"
    );

    // Existing outputs must be untouched and no staging/backup leftovers.
    assert_eq!(std::fs::read(outdir.join("contigs.fa")).unwrap(), good_fa);
    assert_eq!(
        std::fs::read(outdir.join("assembly_graph.gfa")).unwrap(),
        good_gfa
    );
    assert!(
        lock_path.exists(),
        "the losing writer must never delete another writer's lock file"
    );
    let leftovers = temp_leftovers(&outdir);
    assert!(
        leftovers.is_empty(),
        "lock-conflict loser must clean its staging directory: {leftovers:?}"
    );
}
