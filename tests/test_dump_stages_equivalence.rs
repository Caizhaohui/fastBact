//! M1A-05 (FB-AUD-020.1): `--dump-stages` observer invariance.
//!
//! Runs the real `fastBact` binary twice on the same deterministic synthetic
//! dataset — once with default settings and once with `--dump-stages` — and
//! asserts that the final `contigs.fa` and `assembly_graph.gfa` are
//! SHA-256-identical. The dump path must be a strictly read-only snapshot
//! hook over the exact same Stage-3 simplification pass schedule as the
//! default mode; the pre-M1A dump branch inserted an extra explicit
//! tip-clip mutation pass before the simplification cycle.

use fastbact::common::bitseq::reverse_complement_ascii;
use fastbact::common::sketch::splitmix64;
use sha2::{Digest, Sha256};
use std::path::Path;
use std::process::Command;
use tempfile::tempdir;

fn sha256_of(path: &Path) -> String {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("failed to read {:?}: {}", path, e));
    let mut hasher = Sha256::new();
    hasher.update(&bytes);
    let digest = hasher.finalize();
    digest.iter().map(|b| format!("{:02x}", b)).collect()
}

fn gen_random_dna(seed: u64, len: usize) -> Vec<u8> {
    let alphabet = [b'A', b'C', b'G', b'T'];
    (0..len)
        .map(|i| {
            let r = splitmix64(seed + i as u64);
            alphabet[(r % 4) as usize]
        })
        .collect()
}

/// Writes deterministic synthetic PE reads of a branching genome
/// (chromosome with a 2-copy repeat + circular plasmid) so the pipeline
/// actually exercises multi-k upgrades and repeat resolution.
fn write_synthetic_reads(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
    let rep60 = gen_random_dna(0x6060_6060, 60);
    let u1 = gen_random_dna(0x1111_0000, 12_000);
    let u2 = gen_random_dna(0x2222_0000, 6_000);
    let u3 = gen_random_dna(0x3333_0000, 12_000);

    // 30 kb chromosome with the 60 bp repeat in two distinct contexts.
    let mut chrom = Vec::with_capacity(30_060);
    chrom.extend_from_slice(&u1);
    chrom.extend_from_slice(&rep60);
    chrom.extend_from_slice(&u2);
    chrom.extend_from_slice(&rep60);
    chrom.extend_from_slice(&u3);

    let plasmid = gen_random_dna(0x4000_4000, 3_000);

    let r1_path = dir.join("R1.fastq");
    let r2_path = dir.join("R2.fastq");
    let mut r1 = String::new();
    let mut r2 = String::new();

    let read_len = 150usize;
    let num_chrom_pairs = (chrom.len() * 40) / 300;
    let num_plasmid_pairs = (plasmid.len() * 200) / 300;

    let mut read_rng: u64 = 0xCAFE_1234_5678_9ABC;
    let mut pair_counter = 0usize;

    for i in 0..num_chrom_pairs {
        read_rng = splitmix64(read_rng + i as u64);
        let ins_delta = (splitmix64(read_rng) % 61) as i64 - 30;
        let insert_size = (350 + ins_delta) as usize;
        if chrom.len() <= insert_size {
            continue;
        }
        let start = (read_rng as usize) % (chrom.len() - insert_size);
        pair_counter += 1;

        let r1_seq = chrom[start..start + read_len].to_vec();
        let r2_frag = chrom[start + insert_size - read_len..start + insert_size].to_vec();
        let r2_seq = reverse_complement_ascii(&r2_frag);

        let qual = "I".repeat(read_len);
        r1.push_str(&format!(
            "@read_{}/1\n{}\n+\n{}\n",
            pair_counter,
            String::from_utf8_lossy(&r1_seq),
            qual
        ));
        r2.push_str(&format!(
            "@read_{}/2\n{}\n+\n{}\n",
            pair_counter,
            String::from_utf8_lossy(&r2_seq),
            qual
        ));
    }

    for i in 0..num_plasmid_pairs {
        read_rng = splitmix64(read_rng + (i as u64) * 17);
        let start = (read_rng as usize) % plasmid.len();
        pair_counter += 1;

        let mut r1_seq = Vec::with_capacity(read_len);
        for j in 0..read_len {
            r1_seq.push(plasmid[(start + j) % plasmid.len()]);
        }
        let r2_start = (start + 350 - read_len) % plasmid.len();
        let mut r2_frag = Vec::with_capacity(read_len);
        for j in 0..read_len {
            r2_frag.push(plasmid[(r2_start + j) % plasmid.len()]);
        }
        let r2_seq = reverse_complement_ascii(&r2_frag);

        let qual = "I".repeat(read_len);
        r1.push_str(&format!(
            "@plasmid_{}/1\n{}\n+\n{}\n",
            pair_counter,
            String::from_utf8_lossy(&r1_seq),
            qual
        ));
        r2.push_str(&format!(
            "@plasmid_{}/2\n{}\n+\n{}\n",
            pair_counter,
            String::from_utf8_lossy(&r2_seq),
            qual
        ));
    }

    std::fs::write(&r1_path, r1).unwrap();
    std::fs::write(&r2_path, r2).unwrap();
    (r1_path, r2_path)
}

fn run_binary(r1: &Path, r2: &Path, outdir: &Path, dump_stages: Option<&Path>) {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_fastBact"));
    cmd.arg("-1").arg(r1);
    cmd.arg("-2").arg(r2);
    cmd.arg("-o").arg(outdir);
    cmd.arg("-t").arg("4");
    if let Some(dir) = dump_stages {
        cmd.arg("--dump-stages").arg(dir);
    }
    // Keep the log output quiet-but-visible on test failure.
    cmd.env("RUST_LOG", "error");
    let output = cmd.output().expect("failed to spawn fastBact binary");
    assert!(
        output.status.success(),
        "fastBact run failed (dump={:?}): {}",
        dump_stages.is_some(),
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn test_dump_stages_off_vs_on_sha256_identical_outputs() {
    let tmp = tempdir().unwrap();
    let (r1, r2) = write_synthetic_reads(tmp.path());

    let out_no_dump = tmp.path().join("out_nodump");
    let out_dump = tmp.path().join("out_dump");
    let dump_dir = tmp.path().join("stages");

    run_binary(&r1, &r2, &out_no_dump, None);
    run_binary(&r1, &r2, &out_dump, Some(&dump_dir));

    // The dump directory must actually have been written (the dump path ran).
    for expected in [
        "stage_01_raw_k1_cdbg.fa",
        "stage_02_k1_simplified.fa",
        "stage_telemetry.json",
    ] {
        let p = dump_dir.join(expected);
        assert!(
            p.exists(),
            "dump directory must contain {} (dump path did not run?)",
            expected
        );
    }

    // M1A-05 acceptance: 100% SHA-256-identical final outputs.
    let contigs_a = sha256_of(&out_no_dump.join("contigs.fa"));
    let contigs_b = sha256_of(&out_dump.join("contigs.fa"));
    assert_eq!(
        contigs_a, contigs_b,
        "contigs.fa must be SHA-256-identical with --dump-stages OFF vs ON"
    );

    let gfa_a = sha256_of(&out_no_dump.join("assembly_graph.gfa"));
    let gfa_b = sha256_of(&out_dump.join("assembly_graph.gfa"));
    assert_eq!(
        gfa_a, gfa_b,
        "assembly_graph.gfa must be SHA-256-identical with --dump-stages OFF vs ON"
    );

    // Byte-level confirmation (SHA-256 equality implies it; make it explicit).
    let fa_a = std::fs::read(out_no_dump.join("contigs.fa")).unwrap();
    let fa_b = std::fs::read(out_dump.join("contigs.fa")).unwrap();
    assert_eq!(fa_a, fa_b, "contigs.fa bytes must be identical");
    let gfa_bytes_a = std::fs::read(out_no_dump.join("assembly_graph.gfa")).unwrap();
    let gfa_bytes_b = std::fs::read(out_dump.join("assembly_graph.gfa")).unwrap();
    assert_eq!(
        gfa_bytes_a, gfa_bytes_b,
        "assembly_graph.gfa bytes must be identical"
    );
}
