# ACTIVE TASK: fastBact — Authoritative Status Index

**Status (2026-12-21):** `M9C_HARDENING_IN_PROGRESS` on local branch `feature/m9c-v023-hardening` (HEAD `f57243c` = v0.2.3 integration merge). **This file is the single authoritative current-status index.** All milestone records are immutable historical archives — see [Pointers (immutable archives)](#pointers-immutable-archives). Never edit archive records to make them look current.

> Standing execution rule: no `git merge` to `main`, no `git push`, no `git tag`, and no GitHub Release without separate `FINAL_AUTHORIZATION_AUTHORITY`. All compilation/tests/benchmarks run on Slurm `qfree`/`qcpu_18i`, never on login nodes.

---

## 1. Release state

- **`v0.2.3` RELEASED (M9B — Input & Output Reliability Hardening).** `Cargo.toml` `version = 0.2.3`; integrated on this branch as `09ae51b` (feat) + `328ce8d` (version bump) + `f57243c` (merge). Scope: PE FASTQ mate-ID consistency validation (`src/ingest/trim_merge.rs`), staged FASTA/GFA output integrity (`src/polish/output.rs`), explicit peak-RSS `NA (platform_unsupported)` / `NA (read_failed)` reporting (`src/main.rs`). Zero scientific algorithm changes; frozen resolver files untouched. Release exists locally only until push/tag/release are authorized.
- **`v0.2.1` RELEASED (M9A — release engineering, documentation & reproducibility hardening).** Integrated as `c536b63` (merge of `35da447`). Full M9A task record archived at `docs/development/archive/ACTIVE_TASK_M9A_V021.md`.

## 2. Closed research lines (NO_GO)

- **M10 = `NO_GO_CLOSED`** (v0.3.0 campaign line "restrict outer Stage-4 RDE to actual dead ends (H2)", local branch `feature/m10-v030-campaign`, commit `2fdf1b5`). Closed NO_GO per Controller dispatch (2026-12): not integrated into any release; the frozen conservative resolver remains the shipped algorithm.
- **M11 = `NO_GO_CLOSED`** (clean-room `resolver_v2` contiguity line, local branch `feature/m11-contiguity-v030`, commits `32a127b` Wave 1 + `998d5b0` Wave 1-R1). Closed NO_GO per Controller dispatch (2026-12): not integrated into any release; the frozen conservative resolver remains the shipped algorithm.
- **M5 = `NO_GO_CLOSED`** (2026-12-10, standing record): repeat-resolution optimization terminal; `0` validated production admissions; real-data witness feasibility untested.

## 3. Current work

- **M9C (v0.2.3-prep reliability/documentation hardening)** — branch `feature/m9c-v023-hardening`, two tracks under single-writer isolation:
  - **Track 2 (implementation; owned by its own Developer — do not touch from other tracks):** `src/ingest/estimator.rs`, `src/ingest/mod.rs`, `src/ingest/trim_merge.rs`, `src/polish/output.rs` (mate-safety + output backup/restore and output-directory lock extensions), with gate tests `tests/test_m9c_mate_safety.rs` and `tests/test_m9c_output_safety.rs`. In flight; Slurm `qfree` G1/G4 gates then independent review (`R8`/`R9`) still pending.
  - **Track 1 (docs/CI/repro; Engineering Developer) — implemented 2026-12-21:**
    - `M9C-03`: README ↔ `Cargo.toml` version sync at 0.2.3 (Release badge, install example, download tarball) + CI **Release Doc Consistency Check** step (anchored checks; historical v0.2.0/v0.2.1/M7 references in benchmark sections remain allowed).
    - `M9C-04`: README wording tightened — output atomicity (staged + validated, per-file atomic replacement, best-effort backup/restore, output-directory lock) and read-correction low-copy-plasmid/minority-variant claims reframed as design goals with default `--read-correction off` (M7: median +205.5 s wall time, median paired ΔNGA50 = 0).
    - `M9C-05`: this file rewritten as the single authoritative status index; stale M9A/M9B records archived to `docs/development/archive/ACTIVE_TASK_M9A_V021.md`.
    - `M9C-06`: `benchmarks/scripts/recompute_benchmark_stats.py` (pure stdlib, offline; Overall Medians, Paired Delta Medians, Strict W/T/L for M7 + PRCA-v2 matrices; verified to reproduce the published headline numbers) + CI step. `.gitignore` negation `!benchmarks/scripts/` added so the script ships with the repo.
- **M12 Phase 1** — authorized as the next campaign phase per Controller dispatch; phase-1 planning/records are not yet committed to this repository and are tracked by the Controller. No implementation has started here.

## 4. Standing invariants & disclosures (unchanged)

- `F23_ALGORITHM_CONTRACT_BLOCKED` / `C0-02R NOT ACCEPTED`: standing release blockers; unchanged.
- Frozen files untouched by M9A/M9B/M9C: `src/resolve/exspander.rs`, `src/resolve/mapper.rs`, `src/graph/build.rs`, `src/graph/simplify.rs`, `src/graph/local_multik.rs` (`git diff` over `src/resolve/` + `src/graph/` verified empty on this worktree, 2026-12-21).
- `--read-correction off` frozen default policy (`auto`/`on` optional secondary, never silently substituted).
- M7 sovereign waivers: `G2` raw paired layer (`1` local biological plasmid insertion vs SKESA `0`; net algorithm veto `PASS`, `0` fastBact-unique misassemblies) and `G8` (`ACCEPTED_WITH_AUTHORIZED_LIMITATIONS`).
- `POOLED26` `SRR1501128` E1 single-strain cross-repeat event (`M6B-4-Causal` `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS`); `FB-V020-04` / `FB-V020-05` documented known limitations.
- Audited `M7_BLIND_*` / PRCA-v2 raw artifacts immutable; `benchmarks/results/*.tsv` are the published evidence of record (`benchmarks/scripts/recompute_benchmark_stats.py` recomputes, never rewrites, them).
- Zero scientific algorithm semantic changes in M9A/M9B/M9C; no test deleted or disabled.

## 5. Pointers (immutable archives)

- `docs/development/HANDOFF.md` — banner-marked historical archive (M8 integration, M7 blind evaluation, PRCA-v2, routing records).
- `docs/development/archive/ACTIVE_TASK_M9A_V021.md` — archived M9A (`v0.2.1`) task record + M9B (`v0.2.3`) implementation record (verbatim, 2026-12-21).
- `benchmarks/README.md`, `benchmarks/protocols/`, `benchmarks/manifests/`, `benchmarks/audits/` — sanitized public benchmark evidence.
- Remote M9A acceptance package: `/hpcfs/fhome/caizhh/fastbact-benchmark-data/reports/m9a/` (`M9A_FINAL_ACCEPTANCE_PACKAGE.md`).
- Governing policy: `~/.config/ai-collaboration/POLICY.md` (Multi-AI Collaboration V4.0 + hotfixes).

## 6. Next actions

1. Track 2 developer: finish M9C src/tests implementation, run Slurm `qfree` G1/G4 gates (fmt, clippy, debug+release tests, release build), then `R8`/`R9` independent review.
2. Track 1 (this file's sibling tasks): complete; awaiting independent review of the README/CI/script changes.
3. Controller: integrate M9C into the release branch; only after `FINAL_AUTHORIZATION_AUTHORITY` may `git merge` to `main`, `git push`, tag `v0.2.3`, GitHub Release, and remote CI (`G5`) verification proceed.
