# fastBact Phase F30 — Worker Dispatch Ledger

**Phase:** F30 — Measured Memory Recovery & Scientific Validation  
**Feature Branch:** `feature/f30-memory-validation-recovery`  
**Base Commit:** `b8be6d3a6e93701d59ef4fff5a36203eb3324950`  
**Operating Policy:** Multi-AI Collaboration V3.2 (`~/.config/ai-collaboration/POLICY.md`)  
**Execution Mode:** `DELEGATION_FIRST_STRICT`  
**Worktree:** `/hpcfs/fhome/caizhh/Desktop/03_Tool_Development/fastBact-phase-f30-memory-validation-worktree`  

---

## Worker Dispatch Registry

| Dispatch ID | Task Ref | Target Worker CLI | Target Model | Scope & Mandate | Target Artifact | Status | Details / Logs / Notes |
|:---|:---:|:---:|:---:|:---|:---|:---:|:---|
| **DISP-F30-001** | `F30-T01` | Gemini Controller | `gemini-3.8-flash` | Worktree initialization, baseline verification, and comparator freezing | `F30_TASK_LEDGER.md`, `baselines/` | **COMPLETED** | Verified A0, A1, A2 binary SHA-256 hashes; created F30 worktree and task ledgers |
| **DISP-F30-002** | `F30-T02` | `cursor-agent` | `grok-4.7-high-fast` | Repair Peak-Memory Instrumentation & eliminate `/proc/self/clear_refs` resets | `src/graph/build.rs`, tests | **RUNNING** | Read-only telemetry, true peak measurement, regression tests preventing HWM resets |
| **DISP-F30-003** | `F30-T02` | `codex` | `gpt-6.1-sol` | Independent Audit of Memory Instrumentation Fix | `F30_MEMORY_INSTRUMENTATION_AUDIT.md` | **TODO** | Mandatory gate: verify instrumentation cannot discard or falsify peak memory |
| **DISP-F30-004** | `F30-T03` | `claude` | `claude-opus-5-5` | Memory Ownership Profiling & Architecture Evaluation of Bottlenecks | `F30_MEMORY_PROFILE_ANALYSIS.md` | **TODO** | Evaluate buckets, inboxes, buffers, evaluate R8 two-pass partitioning empirically |
| **DISP-F30-005** | `F30-T04` | `cursor-agent` | `grok-4.7-high-fast` | Implementation of Bounded Memory Optimization | `src/graph/build.rs` | **TODO** | Targeted Rust implementation supported by profiling |
| **DISP-F30-006** | `F30-T05` | `opencode` | `glm-5.3-flash` | Controlled Causal Performance & Ablation Matrix on Slurm | `F30_CAUSAL_PERFORMANCE_REPORT.md`, `F30_ABLATION_MATRIX.tsv` | **TODO** | A0 vs A1 vs A2 vs A3 matched comparisons |
| **DISP-F30-007** | `F30-T06` | `opencode` | `glm-5.3-flash` | Complete 24-Run Four-Taxon Determinism Matrix | `F30_DETERMINISM_MATRIX.tsv`, `F30_DETERMINISM_REPORT.md` | **TODO** | 4 taxa × {1t, 8t} × 3 reps bit identity |
| **DISP-F30-008** | `F30-T07` | `opencode` | `glm-5.3-flash` | Four-Taxon Scientific Regression & QUAST Evaluation | `F30_SCIENTIFIC_REGRESSION_REPORT.md` | **TODO** | Completeness (>=98.0%), accuracy (0 local misassemblies), plasmids |
| **DISP-F30-009** | `F30-T08` | `codex` | `gpt-6.1-sol` | Final Independent Scientific Acceptance Audit | `F30_FINAL_ACCEPTANCE_AUDIT.md` | **TODO** | Formal 8-gate binding audit |
| **DISP-F30-010** | `F30-T09` | Gemini Controller | `gemini-3.8-flash` | Final Controller Integration & User Presentation | `F30_FINAL_INTEGRATION_REPORT.md` | **TODO** | Ready for user authorization |
