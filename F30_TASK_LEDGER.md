# fastBact Phase F30 — Task Ledger

**Phase:** F30 — Measured Memory Recovery & Scientific Validation  
**Feature Branch:** `feature/f30-memory-validation-recovery`  
**Base Commit:** `b8be6d3a6e93701d59ef4fff5a36203eb3324950`  
**Controller:** Antigravity CLI / Gemini 3.8 Flash Medium  
**Operating Policy:** Multi-AI Collaboration V3.2 (`~/.config/ai-collaboration/POLICY.md`)  
**Execution Mode:** `DELEGATION_FIRST_STRICT`  
**Worktree:** `/hpcfs/fhome/caizhh/Desktop/03_Tool_Development/fastBact-phase-f30-memory-validation-worktree`  

---

## Task Registry

| Task ID | Stage & Description | Assigned Worker | Status | Inputs / Dependencies | Deliverables | Verification Gate | Notes |
|:---|:---|:---:|:---:|:---|:---|:---:|:---|
| **F30-T01** | Stage A: Baseline Verification & Comparator Freezing | Controller / Gemini | `COMPLETED` | F29 worktree, Git history | `baselines/`, F30 worktree setup | Exact SHA-256 binary verification | A0, A1, A2 frozen and verified |
| **F30-T02** | Stage B: Repair Peak-Memory Instrumentation & Audit | Cursor (`grok-4.7-high`) / Codex | `RUNNING` | `src/graph/build.rs`, audit findings G-F1 | `F30_MEMORY_INSTRUMENTATION_AUDIT.md`, `F30_TRUE_PEAK_RSS_BASELINE.tsv` | Independent audit by Codex Sol | Remove clear_refs reset, add true peak telemetry & tests |
| **F30-T03** | Stage C: Memory Ownership Profiling & Architecture Review | Claude Code (`claude-opus-5-5`) | `TODO` | T02 true peak measurements | `F30_MEMORY_PROFILE_ANALYSIS.md`, Architecture Rulings | Controller Review | Profile buckets, inboxes, buffers |
| **F30-T04** | Stage D: Bounded Memory Optimization Implementation | Cursor Pro (`grok-4.7-high`) | `TODO` | T03 Architecture rulings | `src/graph/build.rs`, feature commits | Cargo tests (72/72 lib, 249/249 test) | Targeted Rust engineering |
| **F30-T05** | Stage E: Controlled Memory & Causal Performance A/B | OpenCode (`glm-5.3`) / Slurm | `TODO` | T04 binary, Slurm cluster | `F30_CAUSAL_PERFORMANCE_REPORT.md`, `F30_ABLATION_MATRIX.tsv` | Matched timer comparisons across A0-A3 | Controlled ablation experiments |
| **F30-T06** | Stage F: Complete Four-Taxon Determinism Matrix | OpenCode (`glm-5.3`) / Slurm | `TODO` | 24 assembly runs (4 taxa × {1t, 8t} × 3 reps) | `F30_DETERMINISM_MATRIX.tsv`, `F30_DETERMINISM_REPORT.md` | 100% cryptographic SHA-256 byte identity | 24 full-input assemblies |
| **F30-T07** | Stage G: Scientific Regression Evaluation | OpenCode (`glm-5.3`) / Slurm | `TODO` | 4-taxa QUAST reports, plasmid forensics | `F30_SCIENTIFIC_REGRESSION_REPORT.md` | GF >= 98.0%, 0 local misassemblies | Accuracy and completeness intact |
| **F30-T08** | Stage H: Final Independent Scientific Acceptance Audit | Codex (`gpt-6.1-sol`) | `TODO` | Full F30 candidate diff & artifacts | `F30_FINAL_ACCEPTANCE_AUDIT.md` | Formal 8-gate audit | Mandatory independent acceptance |
| **F30-T09** | Stage I: Final Controller Presentation | Gemini Controller | `TODO` | All audited deliverables | `F30_FINAL_INTEGRATION_REPORT.md`, `docs/` | User direction | Ready for user acceptance |

---

## Baseline Ledger

| Comparator | Revision | Source Commit | Binary SHA-256 | Description |
|:---|:---:|:---:|:---|:---|
| **A0** | Pre-streaming | `0264b15` | `76ec832cb6944cda3b2e20106e8082b71dbc06fd21dcbcfd0be4d1de68bb65a8` | RDE-fixed, compact sorted K-mer table |
| **A1** | F28 streaming | `3c7c2e3` | `fb2d13cda12cf424e642c9b313714260a9d4e5927f5c71ff77be9920da45209d` | 1024-bucket prefix-owned streaming engine |
| **A2** | F29 rejected | `b8be6d3` | `5ede120e6dd3c6bd57257e8ffb8035ffdb6deb34901a04aa367546a646b783ae` | R1-R7 bounded streaming (HWM reset flaw) |
| **A3** | F30 candidate | TBD | TBD | Corrected telemetry + targeted memory optimization |
