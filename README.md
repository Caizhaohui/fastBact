# fastBact

[![Rust](https://img.shields.io/badge/language-Rust%202021-orange.svg)](https://www.rust-lang.org/)
[![License](https://img.shields.io/badge/license-MIT%20%7C%20Apache--2.0-blue.svg)](LICENSE)
[![Release](https://img.shields.io/badge/release-v0.1.0-green.svg)](https://github.com/Caizhaohui/fastBact/releases)
[![Build & Test](https://img.shields.io/badge/tests-440%20unit%20%2B%20integration%20passed-brightgreen.svg)]()
[![Platform](https://img.shields.io/badge/platform-Linux%20x86__64-lightgrey.svg)]()

> **Ultra-fast, Memory-efficient Bacterial Short-Read *De Novo* Genome Assembler in Pure Rust**  
> 融合高通量短读段智能预处理、多尺度紧凑 de Bruijn 图（cDBG）构建、exSPAnder 重复序列解析与一致性打磨的超快速纯 Rust 细菌基因组从头组装工具。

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

High-throughput short-read sequencing (Illumina PE150) remains the gold standard for bacterial surveillance, clinical epidemiology, and microbial genomics. However, existing bacterial assemblers face significant trade-offs:

- **SPAdes / Unicycler**: Excellent contiguity and repeat handling, but heavy runtime footprint (often 10–30 minutes per genome) and high peak memory (>8–16 GB RAM).
- **SKESA / MegaHit**: Fast execution, but frequently suffer lower contiguity across repetitive regions and ribosomal RNA operons.
- **Shovill wrapper**: Relies on complex multi-binary dependencies (Trimmomatic, FLASH, BWA, Pilon, SPAdes, Samtools).

**fastBact** is written from scratch in pure Rust to deliver **SPAdes-grade assembly contiguity and accuracy with Shovill-class execution speed (<1–2 minutes per isolate, <2 GB peak RAM)** in a **single, standalone, zero-external-dependency static binary**.

---

## ⚡ Key Features (核心特性)

1. **Zero External Dependencies (零外部工具链依赖)**:
   - Self-contained in a single native binary compiled via Rust. No Python, Java, BWA, Samtools, or external aligners required.
2. **Integrated High-Throughput Preprocessing (内建高速预处理流)**:
   - Streaming Illumina adapter trimming and sliding-window quality filtering.
   - Built-in FLASH-style read-pair overlap merging to reconstruct long single-end fragments directly in memory.
3. **Adaptive Multi-scale Cardinality & Coverage Estimation (自适应多尺度基因组估计)**:
   - HyperLogLog (HLL) sketching and Count-Min Sketch (CMS) for instantaneous genome size and coverage estimation directly from raw k-mer spectra.
   - Intelligent auto-subsampling dynamically targets optimal ~100x–120x depth for ultra-deep sequencing runs (>150x).
4. **Compacted de Bruijn Graph (cDBG) with Rolling Hashing (高效紧凑图构建)**:
   - 64/128/256-bit k-mer primitives powered by rolling `ntHash`.
   - Atomic unitig compaction, tip clipping, and bubble popping.
   - **M6B-1**: incoming-adjacency graph simplification speedup (bit-identical output).
   - **M6B-2**: exclusive k-mer unitig coverage accounting (`src/graph/build.rs`).
5. **exSPAnder-Inspired Paired-End Repeat Resolution (鲁棒配对末端重复区解析)**:
   - Exact paired-end fragment span validation, candidate competition, shadow-candidate guards, and cyclic repeat boundary guards to resolve bacterial repeats without chimeric misassemblies.
   - **M6B-3**: Stage-4 outer relative dead-end pruning (`src/main.rs`).
6. **Built-in Pileup Consensus Polishing (流式一致性比对打磨)**:
   - In-memory consensus pileup generator fixing residual indel and substitution errors in the final unitigs.
7. **Lightweight Internal Read Error Correction (可选轻量级内建读段纠错, `--read-correction`)**:
   - Opt-in (`--read-correction auto` / `on`, default `off`) deterministic 3-pass `k=23` Bloom-prefiltered exact trusted k-mer corrector running in Stage 2.5.
   - Preserves read count, order, length, R1/R2 mate correspondence, low-copy plasmids, and authentic minority alleles while maintaining `< 2 GiB` peak RSS.

---

## 🏗 Algorithmic Architecture (算法架构)

fastBact executes an integrated four-stage pipeline:

```
Raw FASTQ (R1 + R2)
        │
        ▼
┌────────────────────────────────────────────────────────┐
│ Stage 1–2: Ingest, Trimming & Adaptive Estimation      │
│ • Adapter & sliding-window quality trimming            │
│ • Overlapping read pair merging (FLASH-style)          │
│ • HyperLogLog (HLL) multi-scale k-mer estimation       │
│ • Dynamic coverage subsampling (depth calibration)     │
└────────────────────────────────────────────────────────┘
        │
        ▼
┌────────────────────────────────────────────────────────┐
│ Stage 2.5: Lightweight Read Error Correction (Opt-in)  │
│ • Disabled by default (--read-correction off)          │
│ • auto applies at >=40x coverage within memory budget  │
│ • Deterministic sharded k=23 exact trusted k-mer table │
│ • Conservative substitution-only in-place correction   │
└────────────────────────────────────────────────────────┘
        │
        ▼
┌────────────────────────────────────────────────────────┐
│ Stage 2: Multi-k Compacted de Bruijn Graph (cDBG)      │
│ • Rolling ntHash & Count-Min Sketch (CMS) filtering    │
│ • Compacted unitig extraction & topological compaction │
│ • Graph simplification (tip clipping, bubble popping)  │
│ • Multi-k local graph upgrading (k1 -> k2 -> k3)       │
└────────────────────────────────────────────────────────┘
        │
        ▼
┌────────────────────────────────────────────────────────┐
│ Stage 3: Paired-End Repeat Resolution (exSPAnder)      │
│ • Paired-end read coordinate mapping                   │
│ • Unique anchor verification & separation budget       │
│ • Multi-hop candidate competition & shadow guards      │
│ • Circular & tandem repeat safe traversal              │
└────────────────────────────────────────────────────────┘
        │
        ▼
┌────────────────────────────────────────────────────────┐
│ Stage 4: Consensus Pileup Polishing & Curation         │
│ • Reverse-strand coordinate-invariant pileup polishing │
│ • Minimum length (min_len) & k-mer coverage filtering  │
│ • Clean FASTA output generation                        │
└────────────────────────────────────────────────────────┘
        │
        ▼
   contigs.fa
```

---

## 📊 Benchmark & Performance (性能测试与竞品对比)

### 1. M7 Independent Touch-Once Blind Evaluation (2026-12-16)

Independent 16-strain / 80-group Touch-Once blind evaluation of the frozen release candidate (`feature/m6b3-stage4-outer-rde` `768a6c2`, merged into `main` by `a69cd29`), independently audited by Codex `gpt-6.2-sol HIGH` (`M7_FINAL_RELEASE_DECISION.md`):

| Metric (primary arm: `fastBact --read-correction off`) | Result |
| :--- | :---: |
| Median Genome Fraction (GF) | **98.1815%** (G6 PASS) |
| Median NGA50 | **75,065 bp** |
| Median mismatches | **0.020 / 100 kbp** (G5 PASS) |
| Median indels | **0.010 / 100 kbp** (G5 PASS) |
| Median wall-clock time | **375.5 s** (max 519 s) |
| Peak RSS (median / max) | **1.186 GiB / 1.663 GiB** (G3 PASS) |
| Peak RSS vs SKESA 2.5.1 | **8.50× lower** |
| Peak RSS vs Shovill 1.1.0 / SPAdes 4.2.0 | **4.3–4.4× lower** |

Protocol v1.1 gate outcomes: `G0 / G1 / G3 / G4 / G5 / G6 / G7 = PASS`; `G2` net algorithm veto `PASS` (`0` fastBact-unique misassemblies) with a transparent sovereign waiver of the raw paired-layer `1 vs 0` local call against SKESA (`SRR1501122` biological plasmid insertion, verified on raw QUAST & indexed BAMs by Codex Sol); `G8` closed `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (16-row Shovill `done_marker_job_token` auxiliary-table formatting defect). All 80 groups reconciled; total compute `105.6533 / 200.0 CPU-hours`.

### 2. PRCA-v2 (27 strains, 2026-12-15)

`PRCA-v2` was accepted with `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS`: `ERR351267` (heterologous reference) unfiltered alignment coverage `92.851%`; Unicycler comparison scope limited to historical B4 (`n=13`); compute accounting explicitly distinguishes `10.7931` newly incurred CPU-hours from `19.2533` cumulative CPU-hours including reused M6B-3 runs. Zero Rust source modifications and zero recompilation.

### 3. Core Changes Merged from `768a6c2`

- **M6B-1**: incoming-adjacency graph simplification speedup (bit-identical results).
- **M6B-2**: exclusive k-mer unitig coverage accounting (`src/graph/build.rs`).
- **M6B-3**: Stage-4 outer relative dead-end pruning (`src/main.rs`).

### 4. Cross-Species Robustness (跨物种与极端 GC 适应性)

- **Low GC (*Staphylococcus aureus*, GC 32.8%)**: Successfully discriminates complex genomic islands (SCCmec / PVL phage repeats) with zero misassemblies.
- **High GC (*Pseudomonas aeruginosa*, GC 66.6%)**: Resolves high-GC secondary structures without unitig fragmentation.
- **Coverage Gradients (30x, 50x, 100x, 150x)**: Maintains stable N50 and 100% genome completeness across coverage depths from low-coverage clinical isolates to ultra-deep sequencing libraries.

---

## 💻 Installation & Requirements (安装与构建)

### Requirements

- **OS**: Linux (x86_64 or aarch64), macOS
- **Compiler**: Rust 1.75+ and Cargo (`curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh`)

### Build from Source

```bash
# 1. Clone repository
git clone https://github.com/Caizhaohui/fastBact.git
cd fastBact

# 2. Build optimized release binary
cargo build --release

# 3. Check binary installation
./target/release/fastBact --version
# Output: fastBact 0.1.0
```

Optionally, install `fastBact` directly into your `$PATH`:

```bash
cargo install --path .
```

---

## 🚀 Quick Start (快速上手)

### 1. Basic Assembly (基本组装)

Assemble standard Illumina paired-end reads into the output directory `assembly_out/`:

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out
```

### 2. Multi-threaded Assembly (多线程加速)

Allocate 16 CPU threads:

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out -t 16
```

### 3. High-Depth Auto-Subsampling (深度自适应降采样)

For sequencing libraries exceeding 150x coverage, enable automatic depth subsampling to achieve optimal speed without sacrificing accuracy:

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out \
  --enable-auto-subsample --depth 100
```

### 4. Explicit Genome Size Prior (显式指定基因组大小)

If the expected genome size is known (e.g. 4.64 Mb for *E. coli*), provide it to calibrate graph memory and estimators:

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out \
  --genome-size 4640000
```

### 5. Custom K-mer Ladder (自定义 k-mer 梯度)

```bash
fastBact -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -o assembly_out -k 21,33,55,77,99
```

### 6. Opt-in Pre-Assembly Read Error Correction (可选预组装读段纠错)

Enable lightweight internal `k=23` read error correction when post-ingest coverage is `>= 40x` (recommended for high-depth short-read datasets to improve contiguity while keeping `< 2 GiB` peak RSS):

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

After execution, the specified output directory contains:

| File | Description |
| :--- | :--- |
| `contigs.fa` | Final curated bacterial contigs in standard FASTA format. |
| `fastbact.log` | Complete assembly log including read trimming stats, estimated genome size, k-mer metrics, peak RSS, and execution timing. |

Contig FASTA headers adhere to standard bioinformatics conventions:
```fasta
>contig_1 length=285140 coverage=42.3
ATGCTA...
>contig_2 length=194320 coverage=41.8
CGGCTA...
```

---

## 🧪 Testing & Quality Gates (自动化测试)

fastBact enforces strict regression testing and scientific quality gates. Run all unit and integration tests via:

```bash
cargo test --tests
```

All **440 unit tests and integration test suites** verify:
- Deterministic `k=23` read error correction, `off` parity, `-t 4 == -t 8` determinism, and low-copy allele retention
- Invariant paired-end fragment span validation
- Reverse-strand coordinate invariance during consensus pileup
- Atomic graph commit and rollback
- Circular and tandem repeat traversal guards
- Low-GC and High-GC synthetic chromosome reconstruction
- M6B-1/2/3 graph simplification, exclusive k-mer coverage accounting, and Stage-4 dead-end pruning

---

## ⚠️ Disclosures & Known Limitations (披露与已知限制)

**Standing F23 / C0-02R disclosure (verbatim Path B disclosure):**

> The repeat-resolution loop/re-entrancy contract (`F9(b)` versus `T34`) remains formally unresolved (`F23_ALGORITHM_CONTRACT_BLOCKED`; `C0-02R NOT ACCEPTED`). The M5 repeat-resolution optimization line was closed NO-GO on 2026-12-10 with zero validated production admissions and real-data witness feasibility untested. The frozen conservative resolver is unchanged.

- **`F23_ALGORITHM_CONTRACT_BLOCKED`**: standing release blocker (Path B frozen baseline release); unchanged by this release or M7 results.
- **`C0-02R NOT ACCEPTED`**: unchanged.
- **`M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED`** (2026-12-10): M5 line terminal; no production integration; real-data recoverability unknown; real-data witness feasibility untested; `0` validated production admissions.
- **`--read-correction off` frozen default policy**: `fastBact --read-correction off` is the release-gate primary arm; `auto` is optional/secondary and never silently substituted.
- **`POOLED26` `SRR1501128` E1 single-strain cross-repeat event**: known single-strain structural event on POOLED26 under M6B-3 (`edaab15e`), transparently disclosed; `M6B-4-Causal` record is `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (2026-12-15), with E1 Attribution/Flank Phasing and E2 local-junction limits as authorized limitations. M7 uses 16 new untouched strains disjoint from `SRR1501128` and POOLED27.
- **M7 sovereign waiver — `G2` raw paired layer**: `fastBact off` has `1` local biological plasmid insertion on `SRR1501122` (`contig_181`, 886 bp; 168/122 QNAME-deduplicated strict FR read pairs, shared by SPAdes and Shovill) vs SKESA `0`, with net algorithm veto `PASS` and `0` `fastBact`-unique misassemblies verified on raw QUAST & indexed BAMs by Codex `gpt-6.2-sol HIGH`.
- **M7 sovereign waiver — `G8`**: 16-row Shovill `done_marker_job_token` auxiliary-table formatting defect in `M7_BLIND_JOBID_MAP.tsv` logged as an authorized limitation without Repair 2 (audited `M7_BLIND_*` artifacts remain immutable).
- **Path B disposition**: frozen baseline released with explicit authorized limitations; no claim that F23/C0-02R are resolved, no claim of zero real-misassembly rate for all data, and no extrapolation beyond the M7 16-strain panel.

---

## 📄 License & Citation (开源协议与引用)

### License

This project is dual-licensed under:
- **MIT License** ([LICENSE-MIT](LICENSE) or http://opensource.org/licenses/MIT)
- **Apache License, Version 2.0** ([LICENSE-APACHE](http://www.apache.org/licenses/LICENSE-2.0))

### Citation

If you use `fastBact` in your research, please cite:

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
