//! M1A-02 (FB-AUD-019.1): CLI `-k/--kmers` schedule validation end-to-end.
//!
//! Runs the real `fastBact` binary with invalid `-k` values and asserts a
//! clean non-zero exit with a diagnostic message (no panic, no silent
//! `filter_map` drops) BEFORE Stage 1 executes. Validation happens before
//! any file access, so dummy read paths are sufficient.

use std::process::Command;
use tempfile::tempdir;

fn run_cli_with_kmers(spec: &str) -> (i32, String) {
    let tmp = tempdir().unwrap();
    let outdir = tmp.path().join("out");
    let r1 = tmp.path().join("dummy_R1.fastq");
    let r2 = tmp.path().join("dummy_R2.fastq");
    // The dummy read files are intentionally NOT created: validation must
    // fail fast before Stage 1 ever touches the filesystem.
    let output = Command::new(env!("CARGO_BIN_EXE_fastBact"))
        .arg("-1")
        .arg(&r1)
        .arg("-2")
        .arg(&r2)
        .arg("-o")
        .arg(&outdir)
        .arg("-k")
        .arg(spec)
        .env("RUST_LOG", "error")
        .output()
        .expect("failed to spawn fastBact binary");
    let code = output.status.code().unwrap_or(-1);
    let combined = format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    (code, combined)
}

#[test]
fn test_invalid_kmers_specs_exit_nonzero_with_clean_diagnostic() {
    // Every invalid specification from the M1A-02 contract must be rejected
    // with a clean non-zero exit and a diagnostic naming --kmers.
    let invalid_specs = [
        "",       // empty
        "abc",    // non-numeric
        "31,bad", // mixed valid/invalid (pre-fix: silently dropped "bad")
        "32",     // even
        "33,63",  // k1 > 31
        "31,129", // k > 127 (runtime MAX_K)
        "63,31",  // decreasing
        "31,31",  // duplicate / non-increasing
        "0",      // zero
    ];

    for spec in &invalid_specs {
        let (code, output) = run_cli_with_kmers(spec);
        assert_ne!(
            code, 0,
            "invalid -k {:?} must exit non-zero (exit code {})",
            spec, code
        );
        assert!(
            output.contains("--kmers"),
            "invalid -k {:?} must produce a diagnostic naming --kmers, got: {}",
            spec,
            output
        );
        assert!(
            !output.contains("panicked"),
            "invalid -k {:?} must fail cleanly without panicking, got: {}",
            spec,
            output
        );
    }
}

#[test]
fn test_empty_kmers_spec_does_not_reach_stage_one() {
    // The pre-fix pipeline either silently produced an empty schedule
    // (panicking at kmers[0]) or silently dropped bad entries. The clean
    // failure must occur before Stage 1, i.e. before the (nonexistent)
    // read files are opened: the error must NOT be a file-open error.
    let (code, output) = run_cli_with_kmers("");
    assert_ne!(code, 0);
    assert!(
        output.contains("invalid --kmers"),
        "expected an --kmers validation error, got: {}",
        output
    );
    assert!(
        !output.contains("No such file"),
        "validation must fire before the read files are opened, got: {}",
        output
    );
}

#[test]
fn test_valid_kmers_specs_pass_validation() {
    // Valid schedules pass validation and proceed into Stage 1 (they will
    // then fail on the dummy nonexistent read paths — a file error, not a
    // validation error). This proves validation is not over-strict.
    for spec in ["31", "31,63", "31,63,127", "auto"] {
        let (code, output) = run_cli_with_kmers(spec);
        // With dummy paths, Stage 1 fails to open the files: non-zero exit
        // but a *file* error, never an --kmers validation error.
        assert_ne!(code, 0, "dummy read paths must fail the run");
        assert!(
            !output.contains("invalid --kmers"),
            "valid -k {:?} must pass validation, got: {}",
            spec,
            output
        );
        assert!(
            output.contains("Failed to open file") || output.contains("No such file"),
            "valid -k {:?} should fail on the dummy input files, got: {}",
            spec,
            output
        );
    }
}
