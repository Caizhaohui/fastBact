# M9A Benchmark Sanitization Audit (`FB-V020-06`)

- **Package:** `benchmarks/` (sanitized public evidence package)
- **Status:** `M9A_BENCHMARK_PACKAGE_SANITIZED`
- **Files:** 36 files, 5740600 bytes
- **Forbidden content scan:** zero absolute cluster filesystem paths, zero usernames, zero internal AI logs/transcripts, zero FASTQ/BAM/SAM/GFA data files.
- **File extensions:** `.md`=17, `.py`=2, `.tsv`=17

## Requiremente coverage (`M9A-05`)

| Requirement | Status | Evidence |
|---|---|---|
| Sanitized benchmarks/ tree (README, protocols, manifests, results, audits, scripts) | `DONE` | See directory map in `benchmarks/README.md`. |
| No absolute cluster paths, usernames, internal AI logs | `DONE` | Replaced paths with `<DATA_ROOT>`/`<HPC_PATH>`/`<WORKTREES>`/`<HOME>` and username with `<USER>`; excluded all `*_STDOUT*`, `*_STDERR*`, `WORKER_PROMPT`, AI logs. |
| No FASTQ/BAM/GFA files | `DONE` | Binary/data extensions explicitly absent; `verify_checksums.py` enforces. |
| PRCA-v2 (27) & M7 (16/80) manifests | `DONE` | `manifests/PRCA_V2_POOLED27_MANIFEST.tsv` (27), `manifests/M7_PANEL_16_MANIFEST.tsv` (16), `manifests/M7_RUN_80_MANIFEST.tsv` (80). |
| Per-isolate 500/200 matrices | `DONE` | `results/M7_COMPARATIVE_MATRIX_500_200.tsv` (80x500/200), `results/PRCA_V2_FASTBACT_PER_ISOLATE_500_200.tsv` (27x500/200 fastBact), `results/PRCA_V2_COMPARATIVE_MATRIX.tsv` (163 rows, 500-channel all arms). |
| Paired stats with POOLED27 shared BioSample note, ERR351267 heterologous note, Unicycler n=13 | `DONE` | `results/M7_PAIRED_STATISTICS.tsv`, `results/PRCA_V2_PAIRED_STATISTICS.tsv`, manifest notes, `benchmarks/README.md`, `PRCA_V2_ACCEPTANCE_RECORD.md`. |
| Raw vs adjudicated structural table | `DONE` | `results/STRUCTURAL_CALLS_RAW_VS_ADJUDICATED.tsv` (E0/E1/E2/E3/E4 + M7 G2C1/G2C2). |
| F23 Path B + E1 + M7 G2/G8 disclosures | `DONE` | `audits/M7_BLIND_PATH_B_DISCLOSURES.md`, `benchmarks/README.md`, `M6B4_CAUSAL_ACCEPTANCE_AND_PATH_B_RECORD.md`, `M7_FINAL_RELEASE_DECISION.md`, `M7_BLIND_G2_ADJUDICATION.md`. |
| SHA-256 bindings to raw HPC audits | `DONE` | `audits/SHA256_BINDINGS.tsv` (32 public-to-raw bindings, relative raw archive paths + raw SHA-256 + public SHA-256). |
| M7 completed (not unopened blind); 0 unique misassemblies != 0% universal rate | `DONE` | Stated in `benchmarks/README.md`, M7 manifests (`m7_status_note`), audit reports. |
| FB-V020-04 & FB-V020-05 documented as known limitations / M10 research | `DONE` | `benchmarks/README.md` Known limitations section and `M9A_FINDINGS_TRACKER.tsv`. |
| Public verification scripts | `DONE` | `scripts/verify_checksums.py` (VERIFY_OK) and `scripts/summarize_public_results.py` (SUMMARY_CHECK_OK). |

## Public checksum verification

Command: `python3 benchmarks/scripts/verify_checksums.py` → `VERIFY_OK bindings_rows=32 checked_public_files=30`.

Command: `python3 benchmarks/scripts/summarize_public_results.py` → `SUMMARY_CHECK_OK` (all M7/PRCA-v2 published medians re-derived).

## Raw HPC audit binding

Raw HPC audit files are not modified. `audits/SHA256_BINDINGS.tsv` binds each public file to the immutable raw archive relative path and raw SHA-256 (plus the public SHA-256).
