//! M1A-05 (FB-AUD-020.1): `--dump-stages` observer invariance.
//!
//! Runs the real `fastBact` binary twice on the same deterministic synthetic
//! dataset — once with default settings and once with `--dump-stages` — and
//! asserts that the final `contigs.fa` and `assembly_graph.gfa` are
//! SHA-256-identical. The dump path must be a strictly read-only snapshot
//! hook over the exact same Stage-3 simplification pass schedule as the
//! default mode; the pre-M1A (A3) dump branch inserted an extra explicit
//! `clip_tips_with_params` mutation pass before the simplification cycle
//! (an observer effect that could perturb the graph).
//!
//! Sensitivity (Repair 2, M1A-REV M1A-05) — this test detects a
//! reconstructed pre-fix dump branch through two independent,
//! filename-agnostic detectors:
//!
//! 1. PASS TRACE: the dump hook must write exactly the dump points of the
//!    default pipeline schedule (counted, never named). The pre-fix branch
//!    executed the extra tip-clip mutation as its own dump point (writing
//!    two post-mutation k1 snapshots instead of one), which breaks the
//!    count.
//! 2. OUTPUT DIVERGENCE: the SHA-256 comparison below catches any dump-path
//!    schedule asymmetry that changes the final outputs.
//!
//! Both detectors were verified against a reconstruction of the pre-fix A3
//! dump branch on `qfree` (logged, untracked:
//! `target/m1a_r2_dump_divergence_demo.log`): the pass-trace count fails
//! against the pre-fix branch, and the reconstruction additionally showed
//! the extra clip pass mutating the raw k=31 graph mid-schedule (hundreds
//! of tips) while the final outputs stayed identical — the shared
//! fixed-point simplification cycle absorbs that specific extra pass, so
//! the output comparator is the detector for asymmetries that are NOT
//! fixed-point-absorbed. All dump-path checks below are FILENAME-AGNOSTIC
//! (extension/arity only): the pre-fix branch wrote differently-named
//! snapshots, and a check tied to fixed names would fail there on a
//! missing file, masking the detectors.
//!
//! The reads carry simulated substitution errors (~5%, adversarial): real
//! sequencing noise leaves short erroneous dead-end tips and tip chains in
//! the raw k=31 graph — the live mutation target the pre-fix extra clip
//! pass acted on. Without errors the raw graph is essentially tip-free and
//! any dump-path mutation would be a no-op (see the liveness assertion).
//!
//! Both runs use `-t 1` and an explicit `-k 31,79` schedule: this test is a
//! bit-determinism comparator between two runs of the same input, so rayon
//! work-stealing order must not leak into the OFF/ON comparison
//! (thread-count determinism is M1B's gate, not this one), and the explicit
//! schedule makes the dump-point arity a pure function of the CLI contract
//! instead of the estimator-driven `auto` schedule.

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
///
/// Repair 2 (M1A-REV M1A-05): reads carry simulated substitution errors
/// (~5%, adversarial) so the raw k=31 graph contains genuine short
/// dead-end tips and tip chains — the live target the pre-fix
/// `--dump-stages` observer effect mutated. Without errors the raw graph
/// is essentially tip-free and any dump-path mutation would be a no-op.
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
    // Simulated substitution errors (~5%, adversarial): keeps the raw k=31
    // graph tip-rich (see module docs).
    const ERROR_DENOMINATOR: u64 = 20;
    let mut err_state: u64 = 0x5EED_5EED_5EED_5EED;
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

        let r1_seq = apply_substitution_errors(
            &chrom[start..start + read_len],
            &mut err_state,
            ERROR_DENOMINATOR,
        );
        let r2_frag = chrom[start + insert_size - read_len..start + insert_size].to_vec();
        let r2_seq = reverse_complement_ascii(&apply_substitution_errors(
            &r2_frag,
            &mut err_state,
            ERROR_DENOMINATOR,
        ));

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
        let r1_seq = apply_substitution_errors(&r1_seq, &mut err_state, ERROR_DENOMINATOR);
        let r2_seq = reverse_complement_ascii(&apply_substitution_errors(
            &r2_frag,
            &mut err_state,
            ERROR_DENOMINATOR,
        ));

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

/// Deterministic substitution-error model for simulated reads (Repair 2).
///
/// `state` is a splitmix64 stream advanced per base, so the whole read set
/// stays a pure function of its seeds. Each base is corrupted with
/// probability `1 / error_denominator`, always to a *different* base.
fn apply_substitution_errors(seq: &[u8], state: &mut u64, error_denominator: u64) -> Vec<u8> {
    const ALPHABET: [u8; 4] = [b'A', b'C', b'G', b'T'];
    seq.iter()
        .map(|&b| {
            *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let r = splitmix64(*state);
            if r % error_denominator == 0 {
                let idx = ALPHABET.iter().position(|&x| x == b).unwrap_or(0);
                ALPHABET[(idx + 1 + (r / error_denominator % 3) as usize) % 4]
            } else {
                b
            }
        })
        .collect()
}

fn run_binary(r1: &Path, r2: &Path, outdir: &Path, dump_stages: Option<&Path>) {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_fastBact"));
    cmd.arg("-1").arg(r1);
    cmd.arg("-2").arg(r2);
    cmd.arg("-o").arg(outdir);
    // Single-threaded: this test is a bit-determinism comparator between
    // two runs of the same input; rayon work-stealing order must not leak
    // into the OFF/ON comparison (thread-count determinism is M1B's gate).
    cmd.arg("-t").arg("1");
    // Explicit schedule: makes the dump-point arity (asserted below) a
    // pure function of the CLI contract instead of the estimator-driven
    // `auto` schedule.
    cmd.arg("-k").arg("31,79");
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

    // The dump path must actually have run. This check is deliberately
    // FILENAME-AGNOSTIC (M1A-REV M1A-05): the pre-fix A3 dump branch wrote
    // differently-named snapshots (`stage_02_k1_tip_clipped.fa`,
    // `stage_03_k1_bubble_popped.fa`), so a check tied to the fixed
    // snapshot names would fail there on a missing file and MASK the
    // output divergence this test exists to detect. Any `.fa` graph
    // snapshots plus a `.json` telemetry file prove the dump hook ran,
    // whatever the snapshot naming scheme is.
    let dump_entries: Vec<std::path::PathBuf> = std::fs::read_dir(&dump_dir)
        .unwrap_or_else(|e| panic!("failed to list dump dir {:?}: {}", dump_dir, e))
        .map(|e| e.unwrap().path())
        .collect();
    let fa_snapshots: Vec<&std::path::PathBuf> = dump_entries
        .iter()
        .filter(|p| p.extension().is_some_and(|e| e == "fa"))
        .collect();
    assert!(
        !fa_snapshots.is_empty(),
        "dump directory must contain at least one .fa graph snapshot \
         (dump path did not run?)"
    );
    assert!(
        dump_entries
            .iter()
            .any(|p| p.extension().is_some_and(|e| e == "json")),
        "dump directory must contain a .json telemetry file (dump path did not run?)"
    );

    // PASS TRACE (detector 1 of 2, M1A-REV M1A-05): the dump hook must
    // write EXACTLY the dump points of the default pipeline schedule for
    // the explicit `-k 31,79` schedule — counted by arity, never by name:
    //   2  k1 points (raw build + the SINGLE shared Stage-3 simplification
    //      cycle)
    // + 2  multi-k points for the k=79 upgrade (raw + simplified)
    // + 1  post-exSPAnder Stage-5 point
    // + 1  final polished Stage-6 point
    // = 6 `.fa` snapshots. The pre-fix (A3) dump branch executed an extra
    // tip-clip MUTATION pass before the shared cycle and wrote its own
    // dump point for it, which would appear here as a 7th `.fa` snapshot:
    // this count detects that extra mutation point through its pass
    // trace, independent of what the snapshots are named.
    assert_eq!(
        fa_snapshots.len(),
        6,
        "the dump hook must write exactly the default schedule's 6 dump \
         points for -k 31,79 (k1 raw + single shared k1 simplification, \
         multi-k k=79 raw + simplified, post-exSPAnder, final); found {} — \
         an extra mutation point was inserted into the dump path",
        fa_snapshots.len()
    );

    // Liveness: the fixture must give the Stage-3 pass schedule something
    // to mutate. The simulated substitution errors leave short erroneous
    // dead-end tips in the raw k=31 graph; if every dumped `.fa` snapshot
    // were byte-identical, the simplification schedule would be a no-op on
    // this fixture and the OFF/ON hash comparison below could pass
    // vacuously — the pre-fix extra tip-clip pass would have had no live
    // target to perturb.
    let first_snapshot = std::fs::read(fa_snapshots[0]).unwrap();
    let all_snapshots_identical = fa_snapshots
        .iter()
        .all(|p| std::fs::read(p).unwrap() == first_snapshot);
    assert!(
        !all_snapshots_identical,
        "the dumped .fa snapshots must not all be byte-identical: the \
         Stage-3 simplification pass schedule must actually mutate the graph \
         on this fixture (otherwise the pre-fix extra tip-clip pass had no \
         live target and the OFF/ON hash comparison below would be vacuous)"
    );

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
