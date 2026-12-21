# fastBact

[![CI](https://github.com/Caizhaohui/fastBact/actions/workflows/ci.yml/badge.svg)](https://github.com/Caizhaohui/fastBact/actions/workflows/ci.yml)
[![Rust](https://img.shields.io/badge/language-Rust%202021-orange.svg)](https://www.rust-lang.org/)
[![License](https://img.shields.io/badge/license-MIT%20%7C%20Apache--2.0-blue.svg)](#-license--citation-开源协议与引用)
[![Release](https://img.shields.io/badge/release-v0.2.2-green.svg)](https://github.com/Caizhaohui/fastBact/releases)
[![Platform](https://img.shields.io/badge/platform-Linux%20x86__64%20VERIFIED-lightgrey.svg)](#-installation--requirements-安装与构建)

> **Memory-efficient bacterial short-read *de novo* genome assembler in pure Rust**  
> 纯 Rust 细菌短读段从头组装工具：流式预处理、多尺度紧凑 de Bruijn 图（cDBG）、保守 exSPAnder 配对末端重复解析与一致性打磨。

---

## 📖 Table of Contents (目录)

- [Overview (概述)](#-overview-概述)
- [Key Features (核心特性)](#-key-features-核心特性)
- [Algorithmic Architecture (算法架构)](#-algorithmic-architecture-算法架构)
- [Benchmark & Performance (性能测试与竞品对比)](#-benchmark--performance-性能测试与竞品对比)
- [Installation & Requirements (安装与构建)](#-installation--requirements-安装与构建)
- [Quick Start (快速上手)](#-quick-start-快速上手)
- [CLI Reference (命令行完整参数)](#-cli-reference-命令行完整参数)
- [Output Files (输出文件规范)](#-output-files-输出文件规范)
- [Testing & Quality Gates (自动化测试)](#-testing--quality-gates-自动化测试)
- [Disclosures & Known Limitations (披露与已知限制)](#-disclosures--known-limitations-披露与已知限制)
- [License & Citation (开源协议与引用)](#-license--citation-开源协议与引用)

---

## 🌟 Overview (概述)

High-throughput short-read sequencing (Illumina PE150) remains widely used for bacterial surveillance, clinical epidemiology, and microbial genomics. Existing assemblers span a range of runtime, memory, and contiguity trade-offs:

- **SPAdes / Unicycler**: strong contiguity and repeat handling, with higher runtime and peak memory in the evaluated panels. In the PRCA-v2 27-isolate `POOLED27` panel, median peak RSS was 5.12 GiB for SPAdes and Shovill and 10.13 GiB for SKESA (`10.128 GiB`). Unicycler 0.5.1 is compared only on the historical `B4` subset (`n = 13`, **not** the 27-isolate panel), where its median peak RSS was 5.13 GiB (`5.126 GiB`). In the M7 16-strain panel, median peak RSS was 5.12–5.19 GiB for Shovill–SPAdes (Shovill `5.122 GiB`, SPAdes `5.192 GiB`) and 10.12 GiB for SKESA (`10.121 GiB`).
- **SKESA / MegaHit**: fast execution with differing contiguity/memory trade-offs (SKESA median peak RSS 10.13 GiB in PRCA-v2 `POOLED27`; 10.12 GiB in the M7 16-strain panel).
- **Shovill wrapper**: combines multiple external tools (including SPAdes and read preprocessing) behind a wrapper.

**fastBact** is a pure Rust native executable that integrates read preprocessing, compacted de Bruijn graph construction, conservative paired-end repeat resolution, and consensus polishing without external aligner or assembler runtime dependencies. On the frozen release candidate evaluated in the M7 16-strain panel (`--read-correction off`, 8 CPUs / 16 GiB per run), median peak RSS was **1.186 GiB** (max **1.663 GiB**) and median wall-clock time was **375.5 s** (max **519 s**), while median genome fraction was **98.1815%** and median NGA50 was **75,065 bp**. See [Benchmark & Performance](#-benchmark--performance-性能测试与竞品对比) and the sanitized reproducible artifacts in [`benchmarks/`](benchmarks/README.md) for exact scope, trade-offs, and limitations.

---

## ⚡ Key Features (核心特性)

1. **Single Native Executable (单一原生可执行文件)**:
   - Built with Rust; no Python, Java, BWA, Samtools, or external aligner/assembler is invoked at runtime.
   - Produces a native dynamically linked Linux executable against the platform C runtime (not a static binary; see `ldd` in [`benchmarks/audits/`](benchmarks/audits/) and [Installation](#-installation--requirements-安装与构建)).
2. **Integrated Preprocessing (内建预处理流)**:
   - Streaming Illumina adapter trimming and sliding-window quality filtering.
   - Built-in FLASH-style read-pair overlap merging.
3. **Adaptive Genome Size & Coverage Estimation (自适应基因组估计)**:
   - HyperLogLog (HLL) sketching and Count-Min Sketch (CMS) for genome size/coverage estimation.
   - **Opt-in** depth subsampling (`--enable-auto-subsample`): disabled by default; `--no-subsample` has highest priority; passing `--depth` or `--genome-size` alone never discards reads. When enabled, a conservative trigger (default `1.5 × --depth`) and estimator-confidence guards govern subsampling.
4. **Compacted de Bruijn Graph (cDBG)**:
   - 64/128/256-bit k-mer primitives with rolling `ntHash`.
   - Unitig compaction, tip clipping, bubble popping, and local multi-k upgrading.
   - **M6B-1**: incoming-adjacency graph simplification speedup (bit-identical output).
   - **M6B-2**: direction-symmetric exclusive k-mer unitig coverage accounting (`src/graph/build.rs`).
5. **Conservative Paired-End Repeat Resolution**:
   - exSPAnder-inspired fragment-span validation, candidate competition, shadow-candidate guards, and cyclic repeat boundary guards.
   - **M6B-3**: Stage-4 outer relative dead-end pruning (`src/main.rs`). The frozen conservative resolver (`src/resolve/exspander.rs`, `src/resolve/mapper.rs`) is unchanged; repeat-resolution limitations are disclosed below.
6. **Consensus Polishing (一致性打磨)**:
   - In-memory consensus pileup polishing of final unitigs.
7. **Opt-in Read Error Correction (`--read-correction`, default `off`)**:
   - Default is `off` (frozen release-gate primary arm). `auto`/`on` are optional secondary modes; `auto` applies only when post-ingest coverage is `>= 40x` within the memory budget.
   - Deterministic 3-pass `k=23` Bloom-prefiltered trusted k-mer corrector running in Stage 2.5; preservation of read count, order, length, and R1/R2 mate correspondence is enforced by the corrector's design, while preservation of low-copy plasmids and minority variants (minority alleles) is a **design goal**, not a measured guarantee. The default remains `--read-correction off`: in the completed M7 16-strain panel, enabling `auto` cost a median **+205.5 s** wall time with a median paired ΔNGA50 of **0 bp** (no contiguity benefit on that panel).

---

## 🏗 Algorithmic Architecture (算法架构)

fastBact executes a six-stage pipeline plus an optional Stage 2.5 read-correction step:

```
Raw FASTQ (R1 + R2)
        │
        ▼
┌────────────────────────────────────────────────────────────┐
│ Stage 1/6: Genome Size & Coverage Estimation               │
│ • HLL/CMS k-mer estimation; confidence assessment          │
│ • Optional auto-subsampling decision (opt-in only)         │
└────────────────────────────────────────────────────────────┘
        │
        ▼
┌────────────────────────────────────────────────────────────┐
│ Stage 2/6: Streaming Ingest                                │
│ • Adapter & sliding-window quality trimming                │
│ • FLASH-style overlapping pair merging                     │
│ • Deterministic depth subsampling only when requested       │
└────────────────────────────────────────────────────────────┘
        │
        ▼
┌────────────────────────────────────────────────────────────┐
│ Stage 2.5/6: Opt-in Read Error Correction (default off)    │
│ • Disabled by default (--read-correction off)              │
│ • auto: applies at >=40x within memory budget              │
│ • Deterministic k=23 trusted k-mer substitution correction │
└────────────────────────────────────────────────────────────┘
        │
        ▼
┌────────────────────────────────────────────────────────────┐
│ Stage 3/6: Initial cDBG Construction (k1)                  │
│ • Rolling ntHash + CMS filtering                           │
│ • Atomic unitig compaction; Stage 3b initial simplify      │
└────────────────────────────────────────────────────────────┘
        │
        ▼
┌────────────────────────────────────────────────────────────┐
│ Stage 4/6: Local Multi-k Graph Upgrading                   │
│ • Iterative local k-mer upgrading (k1 -> k2 -> k3)         │
│ • Outer post-upgrade simplification (M6B-3 RDE)            │
└────────────────────────────────────────────────────────────┘
        │
        ▼
┌────────────────────────────────────────────────────────────┐
│ Stage 5/6: Paired-End Repeat Resolution (exSPAnder-style)  │
│ • Fragment-span validation & candidate competition         │
│ • Shadow guards and cyclic boundary guards                 │
└────────────────────────────────────────────────────────────┘
        │
        ▼
┌────────────────────────────────────────────────────────────┐
│ Stage 6/6: Consensus Polishing & Output Curation           │
│ • Reverse-strand-invariant pileup polishing                │
│ • min-len / min-cov filtering                              │
│ • Writes contigs.fa and assembly_graph.gfa                 │
└────────────────────────────────────────────────────────────┘
        │
        ▼
   contigs.fa + assembly_graph.gfa
```

---

## 📊 Benchmark & Performance (性能测试与竞品对比)

All published metrics below are linked to sanitized public TSVs in [`benchmarks/`](benchmarks/README.md) and to the evidence matrix [`benchmarks/protocols/M9A_README_CLAIM_EVIDENCE_MATRIX.tsv`](benchmarks/protocols/M9A_README_CLAIM_EVIDENCE_MATRIX.tsv). The M7 panel has been completed and audited; it is no longer an unopened blind panel. Results are limited to the evaluated panels and do not extrapolate to arbitrary genomes.

### 1. M7 Independent Touch-Once Evaluation (completed 2026-12-16)

Frozen release candidate `768a6c2` (`edaab15e...` binary), 16 strains / 80 groups (`fastBact off`, `fastBact auto`, SPAdes 4.2.0, Shovill 1.1.0, SKESA 2.5.1), 8 CPUs / 16 GiB, QUAST v5.2.0 dual-channel (`--min-contig 500` primary; `--min-contig 200` secondary).

| Metric (primary arm: `fastBact --read-correction off`) | Result |
| :--- | :---: |
| Median Genome Fraction (GF) | **98.1815%** |
| Median NGA50 | **75,065 bp** |
| Median mismatches | **0.020 / 100 kbp** |
| Median indels | **0.010 / 100 kbp** |
| Median wall-clock time | **375.5 s** (max 519 s) |
| Peak RSS (median / max) | **1.186 GiB / 1.663 GiB** |
| Median peak RSS vs SKESA 2.5.1 | **8.50× lower** |
| Median peak RSS vs Shovill 1.1.0 / SPAdes 4.2.0 | **4.3–4.4× lower** |

Scope and trade-offs: on this panel fastBact was non-dominated on the 10-metric median vector, with lower base-error and resource metrics but **lower contiguity** than the competitors (median NGA50: fastBact 75,065 bp vs SPAdes 204,137.5 bp, Shovill 248,331 bp, SKESA 223,060.5 bp) and slightly lower median GF (98.1815% vs 98.4790% SPAdes, 98.5495% Shovill, 98.4560% SKESA). Protocol v1.1 gate outcomes: `G0/G1/G3/G4/G5/G6/G7 = PASS`; `G2` net algorithm veto `PASS` (`0` fastBact-unique misassemblies) while the **raw paired layer failed** (`1` local call on `SRR1501122` vs SKESA `0`) and is transparently waived/disclosed; `G8` closed `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (16-row Shovill auxiliary-table formatting defect). All 80 groups reconciled; total compute `105.6533 / 200.0` allocated CPU-hours. `0` unique misassemblies on this panel is **not** a universal `0%` misassembly-rate claim.

### 2. PRCA-v2 Cross-Species Panel (27 strains, 2026-12-15)

`PRCA-v2` was accepted `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS`: 27 strains (25 unique BioSamples; `POOLED27` includes a shared-BioSample note), frozen binary `edaab15e`, `--read-correction off`, 8 CPUs / 16 GiB. Medians over `POOLED27`: NGA50 `64,509.5 bp`, N50 `66,337 bp`, contigs ≥500 bp `175`, GF `97.568%`, peak RSS `1.06 GiB`, wall time `195.35 s`. Limitations: `ERR351267` uses a heterologous reference (unfiltered alignment coverage `92.851%`; excluded from `POOLED26` structural aggregation); Unicycler 0.5.1 comparison scope is strictly limited to the historical `B4` subset (`n = 13`), **not** the 27-isolate panel; compute accounting distinguishes `10.7931` newly incurred CPU-hours from `19.2533` cumulative CPU-hours including reused M6B-3 runs. Structural regressions are disclosed below.

### 3. Core Changes in v0.2.1

- Version/reporting hardening (`0.2.1`): CLI `--version`/`-V` and startup banner derived from `CARGO_PKG_VERSION`; startup summary label `Circular Contigs:`.
- Reproducibility: sanitized `benchmarks/` artifact set with SHA-256 bindings; release asset + build provenance; pinned CI (Rust 1.89.0 primary + `stable` compatibility channel, `--locked`).
- **No scientific algorithm changes** relative to v0.2.0/M6B-3. M6B-1/2/3 changes were already present in v0.2.0:
  - **M6B-1**: incoming-adjacency graph simplification speedup (bit-identical).
  - **M6B-2**: exclusive k-mer unitig coverage accounting (`src/graph/build.rs`).
  - **M6B-3**: Stage-4 outer relative dead-end pruning (`src/main.rs`).

### 4. Core Changes in v0.2.2 (M9B — Input & Output Reliability Hardening)

- **PE FASTQ mate-ID consistency validation** (`src/ingest/trim_merge.rs`): every record pair is checked before trimming/merging using normalized IDs (whitespace comment stripped, `/1`-`/2` suffix removed). Accepts identical IDs, `/1`-`/2` suffixes, Illumina CASAVA 1.8+ (`1:N:0:ACT` vs `2:N:0:ACT`), and SRA/ENA headers, for plain and gzipped inputs. Reordered R2, wrong-sample FASTQs, unequal record counts, missing mates, and corrupt records fail fast with a non-zero error carrying the 1-based record index and the raw R1/R2 IDs.
- **Staged FASTA/GFA output integrity** (`src/polish/output.rs`): `contigs.fa` and `assembly_graph.gfa` are written into an isolated `.fastbact.tmp.<pid>.<nonce>` staging directory inside the output directory, flushed, fsynced, and integrity-verified (one `>` header per curated contig; GFA starts with the `H\tVN:Z:1.0` header) before being atomically renamed into place. Any failure cleans up the staging directory and anything the current run already committed, so a failed run can never leave a partial `contigs.fa`, a truncated GFA, or mixed FASTA/GFA state.
- **Explicit peak-RSS reporting** (`src/main.rs`): the peak-memory summary uses an explicit measurement result; unsupported platforms and read failures log `NA (platform_unsupported)` or `NA (read_failed: <reason>)` instead of a fabricated `0.0 MB`.
- **No scientific algorithm changes**; frozen files (`src/resolve/exspander.rs`, `src/resolve/mapper.rs`, `src/graph/build.rs`, `src/graph/simplify.rs`, `src/graph/local_multik.rs`) are untouched.

### 5. Scope of Species/GC/Coverage Testing

- Tested panels include isolates spanning various GC contents (e.g., *Staphylococcus aureus* ~32.8% GC and *Pseudomonas aeruginosa* ~66.6% GC), but this is **not** a claim of generalized performance across all low/high-GC organisms.
- Coverage-gradient experiments (30×/50×/100×/150×) are specific to the historical small-benchmark study and do not establish universal 100% completeness. See [`benchmarks/`](benchmarks/README.md) for disclosed scope.

---

## 💻 Installation & Requirements (安装与构建)

### Requirements (tested)

- **OS/Arch**: **Linux x86_64 — VERIFIED**. macOS and Linux aarch64 are **UNTESTED**.
- **Compiler**: **Rust 1.89.0** is the primary pinned CI toolchain (`rustc 1.89.0`, Cargo 1.89.0). A `stable` compatibility channel is also checked in CI; other Rust versions are untested. CI runs with `--locked`.

### Build from Source

```bash
# 1. Clone repository
git clone https://github.com/Caizhaohui/fastBact.git
cd fastBact

# 2. Build optimized release binary (locked dependencies)
cargo build --locked --release

# 3. Check binary version
./target/release/fastBact --version
# Output: fastBact 0.2.3
```

Optionally install into `$PATH`:

```bash
cargo install --locked --path .
```

### Prebuilt Release Asset

Release assets reference `fastBact-v0.2.2-linux-x86_64.tar.gz` with `SHA256SUMS` and `BUILD_INFO.txt`. The executable is dynamically linked against the platform C library; verify with `ldd` on the target system.

---

## 🚀 Quick Start (快速上手)

### 1. Basic Assembly (基本组装)

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out
```

Results: `assembly_out/contigs.fa` and `assembly_out/assembly_graph.gfa`. Startup and progress logs are emitted to stdout and stderr. Create the output directory first and capture both streams (with `set -o pipefail` so the pipeline preserves `fastBact`'s exit code):

```bash
mkdir -p assembly_out
set -o pipefail
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out \
  2>&1 | tee assembly_out/fastbact.log
```

### 2. Multi-threaded Assembly (多线程加速)

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out -t 16
```

### 3. Opt-in High-Depth Auto-Subsampling (可选深度降采样)

Auto-subsampling is **off by default**. To opt in for high-depth libraries:

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out \
  --enable-auto-subsample --depth 100
```

`--no-subsample` overrides and retains 100% of reads. Specifying `--depth` or `--genome-size` without `--enable-auto-subsample` does not discard reads.

### 4. Explicit Genome Size Prior (显式指定基因组大小)

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out \
  --genome-size 4640000
```

### 5. Custom K-mer Ladder (自定义 k-mer 梯度)

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out -k 21,33,55,77,99
```

### 6. Opt-in Pre-Assembly Read Error Correction (可选预组装读段纠错)

Default is `--read-correction off`. To enable `auto` (applies at `>= 40x` within the memory budget):

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out \
  --read-correction auto
```

---

## ⚙️ CLI Reference (命令行完整参数)

```text
Usage: fastBact [OPTIONS] --r1 <R1> --r2 <R2>

Arguments & Input/Output:
  -1, --r1 <R1>                 Forward paired-end reads (FASTQ, plain or .gz) [required]
  -2, --r2 <R2>                 Reverse paired-end reads (FASTQ, plain or .gz) [required]
  -o, --outdir <OUTDIR>         Output directory for assembly results [default: fastbact_out]

Performance & Resources:
  -t, --threads <THREADS>       Number of CPU worker threads [default: 8]
  -k, --kmers <KMERS>           Comma-separated list of k-mers, or "auto" [default: auto]

Filtering & Assembly Parameters:
      --min-len <MIN_LEN>       Minimum contig length in final FASTA output (bp) [default: 500]
      --min-cov <MIN_COV>       Minimum k-mer coverage depth for contig retention [default: 1.0]
      --genome-size <SIZE>      Explicit expected genome size in base pairs (e.g. 4640000)
      --read-correction <MODE>  Pre-assembly read error correction mode (off, auto, on) [default: off]

Depth & Subsampling Options:
      --depth <DEPTH>           Target subsampling sequencing depth (0 to disable) [default: 120.0]
      --enable-auto-subsample   Enable automatic depth subsampling based on calibrated genome size [default: false]
      --no-subsample            Bypass coverage subsampling (keep 100% of reads) [default: false]
      --subsample-seed <SEED>   Random seed for deterministic depth subsampling [default: 0]

General:
  -h, --help                    Print help information
  -V, --version                 Print version information
```

---

## 📁 Output Files (输出文件规范)

After execution, the output directory contains:

| File | Description |
| :--- | :--- |
| `contigs.fa` | Final curated bacterial contigs in FASTA format. |
| `assembly_graph.gfa` | Assembly graph in GFA v1.0 format. |

The assembly log is printed to stdout and stderr (create the output directory first and capture both streams, e.g. `mkdir -p assembly_out && set -o pipefail && fastBact ... -o assembly_out 2>&1 | tee assembly_out/fastbact.log`); it includes read trimming statistics, estimated genome size, k-mer metrics, peak RSS, and timing.

Outputs are staged and validated before per-file atomic replacement. Pre-existing outputs are backed up for best-effort restoration on recoverable commit failures, and an output-directory lock guards against concurrent writes. A failed or interrupted run cleans up after itself — no partial `contigs.fa`, truncated `assembly_graph.gfa`, or leftover `.fastbact.tmp.*` staging directories remain.

The peak RSS in the summary log reports a real measurement when available; when the platform does not provide `VmHWM` accounting or the read fails, the log shows `NA (platform_unsupported)` or `NA (read_failed: <reason>)` rather than a fabricated number.

Contig FASTA headers follow standard conventions:
```fasta
>contig_1 length=285140 coverage=42.3
ATGCTA...
>contig_2 length=194320 coverage=41.8
CGGCTA...
```

---

## 🧪 Testing & Quality Gates (自动化测试)

Run the locked test suite (debug: 463 tests = 441 existing tests plus the M9B mate-ID validation, staged-output contract, and peak-RSS unit/integration tests; release: 462 tests because one existing `#[cfg(debug_assertions)]` library test is compiled out in release, while the M9B tests pass in both profiles):

```bash
cargo fmt --check
cargo clippy --locked --all-targets
cargo test --locked --offline --lib
cargo test --locked --offline --tests
cargo test --locked --offline --release --lib
cargo test --locked --offline --release --tests
cargo build --locked --offline --release --bin fastBact
```

The suites verify:
- CLI `-k` schedule validation, version reporting, and startup-log consistency
- PE FASTQ mate-ID consistency validation (M9B `FB-V020-07`: CASAVA 1.8+/SRA/`/1`-`/2` acceptance; reordered R2, wrong-sample, unequal-count, missing-mate, and corrupt-record rejection; `tests/test_m9b_mate_id_validation.rs`)
- Staged FASTA/GFA output integrity contract (M9B `FB-V020-13`: normal/existing output dir writes, read-only target-dir failure, GFA-fault injection leaving no partial `contigs.fa`; `tests/test_m9b_output_contract.rs`)
- Peak-RSS `NA` reporting semantics (M9B `FB-V020-11`, unit tests in `src/main.rs`)
- Deterministic `k=23` read error correction, `off` parity, thread determinism, and low-copy allele retention
- Pairwise fragment-span validation and reverse-strand coordinate invariance
- Atomic graph commit/rollback and circular/tandem repeat guards
- M6B-1/2/3 graph simplification, exclusive k-mer coverage accounting, and Stage-4 dead-end pruning
- Synthetic low/high-GC and end-to-end assembly scenarios

CI (`.github/workflows/ci.yml`) pins Rust `1.89.0` as the primary toolchain plus a `stable` compatibility channel, uses `--locked` on all Cargo commands, prints runner OS/arch and toolchain versions, and runs fmt, clippy, debug/release tests, and release build.

---

## ⚠️ Disclosures & Known Limitations (披露与已知限制)

**Standing F23 / C0-02R disclosure (verbatim Path B disclosure):**

> The repeat-resolution loop/re-entrancy contract (`F9(b)` versus `T34`) remains formally unresolved (`F23_ALGORITHM_CONTRACT_BLOCKED`; `C0-02R NOT ACCEPTED`). The M5 repeat-resolution optimization line was closed NO-GO on 2026-12-10 with zero validated production admissions and real-data witness feasibility untested. The frozen conservative resolver is unchanged.

- **`F23_ALGORITHM_CONTRACT_BLOCKED`** / **`C0-02R NOT ACCEPTED`**: standing release blockers for the repeat-resolution contract; unchanged by v0.2.1 or M7 results.
- **`M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED`** (2026-12-10): M5 line terminal; no production integration; real-data witness feasibility untested; `0` validated production admissions.
- **`--read-correction off` frozen default policy**: primary release-gate arm; `auto` is optional/secondary and never silently substituted.
- **`POOLED26` `SRR1501128` E1 single-strain cross-repeat event**: known single-strain structural event on `POOLED26` under M6B-3 (`edaab15e`), transparently disclosed; `M6B-4-Causal` record is `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (2026-12-15), with E1 Attribution/Flank Phasing and E2 local-junction limits as authorized limitations.
- **M7 completed evaluation (no longer unopened blind)**: 16 strains / 80 groups completed and audited. `G2` raw paired layer failed (`fastBact off` local misassemblies `1` on `SRR1501122` `contig_181`, 886 bp biological plasmid insertion, 168/122 QNAME-deduplicated strict FR pairs, shared by SPAdes/Shovill) vs SKESA `0`; net algorithm veto `PASS` (`0` fastBact-unique misassemblies verified on raw QUAST & indexed BAMs). `G8` closed `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (16-row Shovill auxiliary-table formatting defect; audited artifacts immutable).
- **`0` unique misassemblies on a panel is not a universal `0%` misassembly rate**: `PRCA-v2` contains disclosed structural regressions (`SRR1501128` E1, `SRR2812570`, `SRR1505904`) and a heterologous-reference GF drop (`ERR351267`). No extrapolation beyond the 27-isolate PRCA-v2 and 16-strain M7 panels is claimed.
- **Known limitations / M10 research items (`FB-V020-04`, `FB-V020-05`)**: (1) repeat-resolution loop/re-entrancy contract and conservative-resolver structural residuals (F23/C0-02R/E1/M7 G2) remain unresolved research limitations for M10; (2) benchmark scope limitations (single panel family, heterologous reference `ERR351267`, historical `Unicycler n=13`, M7 G8 auxiliary table) are documented, not fixed by release engineering. See [`benchmarks/README.md`](benchmarks/README.md) and the disclosures under `benchmarks/audits/`.
- **Path B disposition**: frozen baseline released with explicit authorized limitations; no claim that F23/C0-02R are resolved, no claim of zero real-misassembly rate for all data, and no extrapolation beyond the evaluated panels.

---

## 📄 License & Citation (开源协议与引用)

### License

This project is dual-licensed under:

- **MIT License** ([LICENSE-MIT](LICENSE-MIT) or <http://opensource.org/licenses/MIT>)
- **Apache License, Version 2.0** ([LICENSE-APACHE](LICENSE-APACHE) or <http://www.apache.org/licenses/LICENSE-2.0>)

The root [`LICENSE`](LICENSE) file contains the MIT license text (identical to [`LICENSE-MIT`](LICENSE-MIT)). `Cargo.toml` declares `license = "MIT OR Apache-2.0"`.

### Citation

```bibtex
@software{fastbact2026,
  author       = {Zhaohui Cai and fastBact Contributors},
  title        = {fastBact: Ultra-fast, Memory-efficient Bacterial Short-Read De Novo Genome Assembler},
  year         = {2026},
  publisher    = {GitHub},
  journal      = {GitHub repository},
  howpublished = {\url{https://github.com/Caizhaohui/fastBact}}
}
```
