# PRCA Contract & Resource Preflight

- **Task**: `W2-A` — Contract & Resource Preflight
- **Date (UTC)**: `2026-12-10T02:35:00Z`
- **Production Code Freeze**: `PRODUCTION_CODE_FROZEN = TRUE` (`main` `23e60aaf`, `m5` `a96e099`)
- **Held-Out Lock**: `HELDOUT_PANEL_LOCKED = TRUE` (see [`PRCA_HELDOUT_LOCK_RECEIPT.md`](file://<DATA_ROOT>/reports/prca/PRCA_HELDOUT_LOCK_RECEIPT.md))

---

## 1. Frozen Evaluation Contracts Discovered

1. **[`BENCHMARK_PLAN.md`](file://<WORKTREES>/01_fastBact/BENCHMARK_PLAN.md)** (`FB-BENCH-001-EXEC` / `FB-BENCH-001`):
   - **Priority Order**: Correctness → Biological Assembly Accuracy → Reproducibility & Resource Limits → Speed.
   - **Two Comparison Tracks (Do Not Mix)**:
     - **Track 1 — Mode A (E2E Product Comparison, `track=E2E`)**: Identical raw paired-end FASTQ inputs to each tool (`fastBact`, `SPAdes --isolate`, `Shovill`, `SKESA`), measuring full end-to-end wall time, CPU time, peak RSS, and scratch usage.
     - **Track 2 — Mode B (Controlled Core Comparison, `track=CORE`)**: Identical pre-trimmed, depth-normalized (`60x` / `120x`) FASTQ inputs with subsampling/read-correction/polishing bypassed (`fastBact --no-subsample`, `spades.py --only-assembler --isolate`, `shovill --depth 0 --noreadcorr --nostitch --nocorr`).
   - **QUAST Evaluation**: Dual passes (`--min-contig 500` primary headline, `--min-contig 200` secondary small-contig/plasmid pass) using QUAST v5.2.0.
   - **Anti-Cheating Rules**: No modifying reference truth, datasets, or QUAST thresholds; no dropping failed/timed-out/OOM runs (record `null` in JSON, `NA` in TSV; never backfill `0`).
2. **[`F26_COMPETITOR_BENCHMARK_CONTRACT.md`](file://<WORKTREES>/01_fastBact/F26_COMPETITOR_BENCHMARK_CONTRACT.md)** (`FASTBACT-F26-BM-CONTRACT-01`, rev `F26-BM-002`):
   - Pins exact competitor CLI invocations, environment variables (`OMP_NUM_THREADS=8`, `RAYON_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `LC_ALL=C`, `TZ=UTC`), `ulimit -v` unset (peak RSS measured), and 1-dataset × 1-tool Slurm job granularity on `qfree` (`-t 03:00:00`, `--mem=14G`).
3. **[`M4_CONTRACT.md`](file://<DATA_ROOT>/reports/M4_CONTRACT.md)** & **[`M5A_CONTRACT.md`](file://<DATA_ROOT>/reports/M5A_CONTRACT.md)**:
   - Freezes `--read-correction off` as the **primary** default mode (with `--read-correction auto` as **secondary** comparison mode).
   - Freezes `F23_ALGORITHM_CONTRACT_BLOCKED`, `FB-AUD-008.1`, `FB-AUD-024.1`, `FB-AUD-012.1b`, and `M3` / `M4` regression baselines.

---

## 2. Slurm & Disk Resource Preflight

### 2.1 Slurm Partitions (`sinfo -p qfree,qcpu_18i`)

| Partition | State | Time Limit | Nodes | CPUs / Node | Memory / Node | Node List | PRCA Usage |
|---|---|---|---:|---:|---:|---|---|
| `qfree*` | `up` | `3:00:00` | 4 | 16 | `15500` MB (~15.1 GiB) | `vnode[1-4]` | `cargo build --release`, Rust unit/integration tests, and 8-thread / `<=14G` assemblies |
| `qcpu_18i` | `up` | `infinite` | 30 | 24 | `64000` MB (~62.5 GiB) | `bnode[1-30]` | Required for any `8 threads / 32 GiB` (`--mem=32G`) `FB-BENCH-001` runs (exceeds `qfree` 15.5 GB node RAM) |

> [!IMPORTANT]
> `FB-BENCH-001` specifies `8 threads / 32 GiB` default, whereas `qfree` nodes (`vnode[1-4]`) only have `15500` MB (~15.1 GiB) total RAM. Therefore, `qfree` jobs MUST cap at `--mem=14G` (per `F26_COMPETITOR_BENCHMARK_CONTRACT.md`), and any `32 GiB` (`--mem=32G`) runs MUST be dispatched to `qcpu_18i` (`64000` MB/node).

### 2.2 Disk Space (`df -h`)

| Mount / Path | Filesystem | Total | Used | Available | Use% |
|---|---|---:|---:|---:|---:|
| `<HPC_FS>` (`<DATA_ROOT>`, `01_fastBact`) | `tibhpcfs` | 11P | 3.5P | 7.5P | 32% |
| `/` (`/tmp`) | `/dev/mapper/xcatvg-root` | 526G | 17G | 510G | 4% |

---

## 3. Frozen Statistical & Comparability Protocol

1. **Release Binary Requirement — SATISFIED**: `01_fastBact/target/release/fastBact` has been rebuilt from exact `main` `23e60aaf` on `qfree` Job `3517537` (`cargo build --release --offline --bin fastBact`, `COMPLETED 0:0`) with SHA-256 `fcc175334b7d9502cbf567ddc3066ada0ca3d3ae0bc9ccb23b8ca975435dd6cf` (`SOURCE_AND_BINARY_IDENTITY_CONFIRMED_UNIQUE`). The stale Oct-30 pre-M3 binary `51740265…` is superseded. `fastBact-m5-worktree` still has only `target/debug/fastBact` plus diagnostic `m5_*` binaries and is not a release source; no further rebuild is required for PRCA identity.
2. **Track Separation**: Mode A (E2E) and Mode B (Controlled Core) results are never pooled or mixed in summary tables.
3. **Read Correction Modes**: `fastBact --read-correction off` is the **primary** evaluation arm; `--read-correction auto` is the **secondary** arm.
4. **Matched Paired Analysis**: All compared tools (`fastBact`, `SPAdes`, `Shovill`, `SKESA`, and historical `Unicycler`) are evaluated on identical dataset sets with identical QUAST v5.2.0 (`--min-contig 500` primary, `--min-contig 200` secondary) on the same partition/resource tier.
5. **Strict Integrity**: Zero post-hoc threshold changes; zero dropped failures (`TIMEOUT`/`OOM_KILLED`/crash recorded explicitly as `NA`/`null`).

---

## 4. Partition Exception Authority & Allocated Resource Accounting

> [!IMPORTANT]
> **Partition Exception Authority (W7-R2-A / P1-4).** PRCA Authorization §16 explicitly authorizes the `qcpu_18i` partition for PRCA benchmark runs. `M2B_RESOURCE_PROFILE_AMENDMENT.md` (`M2B-RES-V2.0`, line 10) assigns the `B4` profile — 8 threads / 16 GiB — and the `B5` profile — 8 threads / 32 GiB — to `qcpu_18i` (`bnode[1-30]`). This governing resource-profile exception **supersedes the `AGENTS.md:35` `qfree`-only rule for 16/32 GiB runs**, because `qfree` nodes (`vnode[1-4]`) have only **15,500 MB RAM** (~15.1 GiB) and cannot host those profiles. The W4-A competitor backfills and the M3/M4 historical baselines therefore ran on the authorized B4-matching `qcpu_18i` tier; this is an authorized partition exception, not an unapproved substitution. `qfree` remains mandatory for Rust compilation, tests, and runs at or below the 14 GiB cap.

| Resource item | Recorded value |
|---|---:|
| W4-A actual allocated CPU-hours | **61.99 CPU-hours** (sum of `Elapsed × AllocCPUS` over all 57 `PRCA_SLURM_ACCOUNTING.tsv` rows = 61.9911 h, rounded to 2 dp) |
| W4-A CPU-hour estimate | **175.77 CPU-hours** (`PRCA_BENCHMARK_PLAN.tsv` `total_est_cpu_hours`) |
| Scratch peak | **`NOT_MEASURED`** (the 158.7 GiB plan figure is an estimated retained output/workdir footprint, not a measured peak) |

The 61.99 figure is derived from the retained accounting rows for jobs `3517641`, `3517649`, and `3518158`; it is an allocation total (`Elapsed × AllocCPUS`), not aggregate CPU time consumed.
