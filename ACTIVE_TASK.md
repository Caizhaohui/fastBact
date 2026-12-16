# ACTIVE TASK: fastBact — M8 Local Integration (M6B-1/2/3 Release Candidate `768a6c2`)

**Status (2026-12-16):** `M8_LOCAL_INTEGRATE_PENDING_POST_INTEGRATION_GATE` — release candidate merged locally into `main`; standalone pure-docs release commit and Slurm `qfree` post-integration gate in progress.
- **Source Merge:** `feature/m6b3-stage4-outer-rde` (`768a6c2dba4c56bd73ea29b8a635e56fd99eea9e`) merged (`--no-ff`) into `main` as `a69cd29eeeb63afacbfa3423bb965ce867db0145`.
- **Authority:** `M7_FINAL_RELEASE_DECISION.md` (`RELEASE_AUTHORIZED_WITH_WAIVER_AND_DISCLOSURES`; M7-B closure `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS`).
- **Core Improvements Merged from `768a6c2`:**
  - `M6B-1`: incoming-adjacency graph simplification speedup (bit-identical output; `src/graph/simplify.rs`).
  - `M6B-2`: exclusive k-mer unitig coverage accounting (`src/graph/build.rs`).
  - `M6B-3`: Stage-4 outer relative dead-end pruning (`src/main.rs`).
- **PRCA-v2:** 27 strains, `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS`; `ERR351267` unfiltered coverage `92.851%`; Unicycler limited to historical B4 (`n=13`); `10.7931` new vs `19.2533` cumulative CPU-hours.
- **M7 Independent Touch-Once Blind Evaluation:** 16 strains / 80 groups; primary arm `fastBact --read-correction off`: median GF `98.1815%`, NGA50 `75,065 bp`, mismatches `0.020/100 kbp`, indels `0.010/100 kbp`, wall `375.5 s`, peak RSS median `1.186 GiB` / max `1.663 GiB`, `8.50x` lower RSS than SKESA and `4.3–4.4x` lower than Shovill/SPAdes; `G0/G1/G3/G4/G5/G6/G7 = PASS`.
- **Standing Invariants & Disclosures:**
  - `F23_ALGORITHM_CONTRACT_BLOCKED` (Path B frozen baseline release)
  - `C0-02R NOT ACCEPTED`
  - `M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED` (2026-12-10; `0` validated production admissions; real-data witness feasibility untested)
  - `--read-correction off` frozen default policy (`auto` optional/secondary)
  - `POOLED26` `SRR1501128` E1 single-strain cross-repeat event (`M6B-4-Causal` `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS`)
  - Sovereign waiver `M7 G2` raw paired layer: `1` local biological plasmid insertion on `SRR1501122` vs SKESA `0`, net algorithm veto `PASS` / `0` `fastBact`-unique misassemblies verified on raw QUAST & indexed BAMs by Codex Sol
  - Sovereign waiver `M7 G8`: 16-row Shovill `done_marker_job_token` auxiliary-table formatting defect
  - ZERO modifications under `src/`, `tests/`, `Cargo.toml`, or `Cargo.lock`; `git diff 768a6c2..HEAD -- src/` strictly empty
  - `M5_DEVELOPMENT_PLAN.md` remains untracked
  - Never push or create tags; audited `M7_BLIND_*` artifacts immutable
- **Post-Integration Gate:** Slurm `qfree` (8 CPUs) `cargo test --offline` (440 passed / 0 failed / 0 warnings) and `cargo build --release --offline --bin fastBact`; receipt at `/hpcfs/fhome/caizhh/fastbact-benchmark-data/reports/m8_integration/M8_LOCAL_INTEGRATION_RECEIPT.md`.
- **Governing Policy:** `~/.config/ai-collaboration/POLICY.md` (Multi-AI Collaboration V4.0).
- **Next Action:** Complete post-integration Slurm gate and write `M8_LOCAL_INTEGRATION_RECEIPT.md`; await separate authorization for push/tag.
