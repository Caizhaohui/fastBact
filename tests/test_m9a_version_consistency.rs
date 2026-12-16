//! M9A-01 (FB-V020-01, FB-V020-12): CLI version and startup-log consistency.
//!
//! The binary version reported by `--version` / `-V` and the startup log
//! banner must both come from `CARGO_PKG_VERSION` (no hard-coded version
//! strings left behind).

use std::process::Command;
use tempfile::tempdir;

#[test]
fn test_cli_version_and_startup_log_match_cargo_pkg_version() {
    let expected_version = env!("CARGO_PKG_VERSION");
    let expected_line = format!("fastBact {expected_version}");

    for flag in ["--version", "-V"] {
        let output = Command::new(env!("CARGO_BIN_EXE_fastBact"))
            .arg(flag)
            .output()
            .expect("failed to spawn fastBact binary");
        assert!(
            output.status.success(),
            "fastBact {flag} must exit successfully: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let stdout = String::from_utf8_lossy(&output.stdout);
        assert_eq!(
            stdout.trim(),
            expected_line,
            "fastBact {flag} must report {expected_line:?}"
        );
    }

    // Invalid `-k` fails fast after the startup banner is logged, so no
    // assembly or input file access is required to observe the banner.
    let tmp = tempdir().unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_fastBact"))
        .arg("-1")
        .arg(tmp.path().join("missing_R1.fastq"))
        .arg("-2")
        .arg(tmp.path().join("missing_R2.fastq"))
        .arg("-o")
        .arg(tmp.path().join("out"))
        .arg("-k")
        .arg("32")
        .env("RUST_LOG", "info")
        .output()
        .expect("failed to spawn fastBact binary");
    assert!(
        !output.status.success(),
        "invalid -k must fail fast with a non-zero exit code"
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    let stdout = String::from_utf8_lossy(&output.stdout);
    let combined = format!("{stdout}\n{stderr}");
    let expected_banner =
        format!("=== fastBact v{expected_version} (Rust Bacterial Genome Assembler) ===");
    assert!(
        combined.contains(&expected_banner),
        "startup log must contain {expected_banner:?}, got: {combined}"
    );
    assert!(
        !combined.contains("fastBact v0.1.0"),
        "startup log must not contain a stale hard-coded version, got: {combined}"
    );
}
