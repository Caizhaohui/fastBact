# fastBact M7 Blind Evaluation — Final Report

- **Record**: `M7_BLIND_FINAL_REPORT`
- **Task**: M7-B Part 2 — 16-strain / 80-group Touch-Once blind evaluation
- **Repair 1**: M7-B Repair 1 — document/table/manifest remediation only (P1-1 job-ID crosswalk, P1-2 F23 Path B disclosure coverage, P1-3 paired-statistics extrema/dominance accounting, P2 numeric corrections, P0 G8 flat raw-evidence manifest). ZERO Rust source modifications, ZERO recompilation, ZERO new assembly/QUAST jobs, ZERO merge/push/tag; protocol v1.1 unchanged (SHA-256 `68cd5c5de5757c59db94a5504cd4488b2f280ad37883657c613a5449e0765348`); G2 raw paired layer remains FAIL, net algorithm veto remains PASS, recommendation remains HOLD.
- **Protocol**: `benchmarks/audits/M7_BLIND_EVALUATION_PROTOCOL.md` v1.1, SHA-256 `68cd5c5de5757c59db94a5504cd4488b2f280ad37883657c613a5449e0765348` (verified unchanged at report time and after Repair 1)
- **Governing policy**: `<HOME>/.config/ai-collaboration/POLICY.md` V4.0 (read in full before acting)
- **Frozen release candidate binding (verified in-job and again at report time)**:
  - Worktree `<WORKTREES>/fastBact-m6b3-worktree`, `HEAD = 768a6c2dba4c56bd73ea29b8a635e56fd99eea9e`, tracked worktree clean
  - Release binary `target/release/fastBact` SHA-256 `edaab15e2e9274d013c5c31a9ae8410f5fc8099dec23c742abf2e7335653c43c`
  - `src/resolve/exspander.rs` `310e0c080bf8abb62bd4a300a285f9560d4da781b3ca889636640c90cf500d94`
  - `src/resolve/mapper.rs` `f93e6c9b62b5d5ab38d954f70729c79b70a888c01aa083ad02ad5f80be90ccb1`
  - `src/graph/simplify.rs` `25dc5468fbd790174f24e047b79498b3aa8deef4c2f746a9e7d67b13dde32ace`
  - `src/graph/local_multik.rs` `58122a0279885e112620e83b372fe3fca2c71279fc62e4015dadb67fc6925900`
  - `main = 23e60aafade665b54ce3a8450f9d833172a62297` — untouched; tracked worktree clean; pre-existing untracked `M5_DEVELOPMENT_PLAN.md` not modified
  - QUAST binary `<HOME>/.local/bin/quast.py` SHA-256 `c4eb3a06ad55da56dd1a22fc87748ce066277088d59f8bc9673418d4b69f347a`, v5.2.0
  - ZERO Rust source modifications, ZERO recompilation (`cargo build`/`cargo test` never run), ZERO changes to protocol/panel/references.

---

## 1. Executive recommendation

**Recommendation: `HOLD`.**

The only objective gate failures/blockers are:

1. **G2 FAIL → HOLD (raw paired layer)**: on `--min-contig 500` primary and `--min-contig 200` secondary, `fastBact --read-correction off` aggregated raw **local misassemblies = 1** vs **SKESA = 0** (both channels). The gate requires each aggregated raw extensive/local count to be ≤ **all** completed paired competitors. Both individual raw calls were adjudicated as non-fastBact-unique (`VERIFIED_BIOLOGICAL_SV` for SRR1501122; `VERIFIED_REF_OR_PLASMID_ARTIFACT` for SRR2821773), so the **net algorithm veto layer did not trigger**, but the raw paired-layer criterion independently fails and its failure consequence is `HOLD`.
2. **G8 NOT_VERIFIED (pending)**: mandatory independent Codex `gpt-6.2-sol HIGH` review and deterministic `gpt-6-luna` validation on the raw M7 evidence have not yet been performed/accepted. The worker cannot self-certify G8; per Protocol §6.1/§6.2, G8 failing/unverified means `HOLD` until passed.

G0, G1, G3, G4, G5, G6, G7 pass on the recorded raw evidence (with two explicitly documented infrastructure protocol events in §2 below). No gate is relaxed, no composite score is used, and no panel member was retuned, rerun, dropped, or substituted. All 80 group outcomes and all raw outputs are retained.

---

## 2. Execution, protocol events, and compliance

### 2.1 Panel and matrix

- Panel: 16 frozen M5 held-out strains; 32/32 FASTQ MD5 + byte-size verified; 16/16 `BIOSAMPLE_EXACT` references verified (M7-A receipts + re-checked SHA in matrix; `M7A_DATA_VERIFICATION_SUMMARY.json`).
- 80 planned groups = 32 fastBact (`off` 16, `auto` 16) + 48 competitors (`SPAdes 4.2.0` 16, `Shovill 1.1.0` 16, `SKESA 2.5.1` 16).
- All 80 main array elements ran on `qcpu_18i` with `--cpus-per-task=8 --mem=16G --time=01:30:00`; each group executed its assembler exactly once (80 `*.attempt` markers for 80 unique arm×isolate groups; no rerun, no strain substitution, no parameter change).
- All 80 groups have a terminal outcome recorded in `M7_BLIND_COMPARATIVE_MATRIX.tsv`; final assembly status is `COMPLETED` for 80/80 with dual-channel QUAST 500/200 reports, valid contigs hashes, and in-job binary/HEAD/source/reference/FASTQ binding checks (`binding_verified=TRUE`, `hard_abort=NA`).
- Per-arm completion/failure/timeout/OOM summary: every arm 16/16 `COMPLETED`; **0** `FAILED`, **0** `TIMEOUT`, **0** `OOM_KILLED`, **0** `CANCELLED` assembly group outcomes. All 3 competitors completed all 16 isolates; SKESA maximum observed peak RSS was 13.749 GiB (<16 GiB allocation); SPAdes 7.964 GiB; Shovill 5.132 GiB; fastBact-off 1.663 GiB; fastBact-auto 1.572 GiB.

### 2.2 Documented infrastructure events (full retention, no assembly rerun)

1. **Preflight abort attempt 1 (80 array elements: 3558849, 3558850, 3558881, 3558882, 3558883)**: the frozen manifest had CRLF line endings; `cut -f8` carried a trailing `\r` on `ref_sha256`, causing `HARD_ABORT=REF_SHA256_MISMATCH` in 2–5 s for all 80 elements before any attempt marker was written (`0` attempt markers, `0` done markers, 0 reads opened for assembly, 0 assembler/QUAST processes). Under Protocol §2.3 these are not group attempts. Infrastructure-only fix: strip CR when parsing the manifest in the four sbatch scripts; no parameter/threshold/strain change. Resubmitted once as attempt 2. Logs retained in `m7_blind/logs/preflight_abort_attempt1/`; event record `m7_blind/M7B_PREFLIGHT_ABORT_EVENT_01.md`; Slurm CPU-time charged conservatively (0.5067 CPU-h).
2. **SPAdes 4.2.0 output filename / QUAST-only postprocess**: all 16 SPAdes assemblies exited the assembler with `SPADES_RC=0`, wrote complete `contigs.fasta` and logged `SPAdes pipeline finished`; the harness checked for `contigs.fa` (SPAdes 4.x writes `contigs.fasta`) and exited 3 before launching QUAST. **No SPAdes assembly was rerun and no FASTQ was reopened.** A QUAST-only Slurm array (`3559260`, 16 elements, no assembler, no FASTQ input) ran the required missing dual-channel QUAST v5.2.0 on the existing `runs/spades/<ISO>/contigs.fasta`. Original assembly logs and original exit-3 records are retained in the accounting ledger; matrix records `assembly_exit_code=0`, `slurm_harness_exit_code=3:0`, `spades_quast_only_postprocess_recovered=TRUE`. Event record `m7_blind/M7B_POSTPROCESS_EVENT_SPADES_QUAST.md`. Postprocess allocation 0.3400 CPU-h, charged.
3. **G2 adjudication forensics**: read-only array `3559331` (2 elements) on `qcpu_18i` (8C/16G/00:30:00), 0.6156 CPU-h, charged; no assembly, no mutation of inputs.

### 2.3 CPU-hours accounting (hard cap 200.0)

From `M7_BLIND_SLURM_ACCOUNTING.tsv` (all 178 array-element rows + TOTAL; `ElapsedRaw_s × AllocCPUS / 3600`, all `qcpu_18i`, all charged `TRUE`):

| Phase | Rows | Allocated CPU-h |
|---|---:|---:|
| Attempt 1 preflight aborts (non-group attempts) | 80 | 0.5067 |
| Attempt 2 main 80-group matrix | 80 | 104.1911 |
| SPAdes QUAST-only postprocess (no assembly rerun) | 16 | 0.3400 |
| G2 read-only BAM forensics | 2 | 0.6156 |
| **TOTAL** | **178** | **105.6533 / 200.0** |

Raw Slurm states in the ledger retain the original outcomes (`96 FAILED` rows = 80 preflight aborts + 16 original SPAdes harness exits; `82 COMPLETED` = 64 main elements + 16 QUAST-only + 2 forensics). Budget headroom = 94.3467 CPU-h; no submission approached the cap.

### 2.4 Slurm Array job-ID / log-filename crosswalk (Repair 1, closes P1-1)

- Crosswalk artifact: `benchmarks/audits/M7_BLIND_JOBID_MAP.tsv` (80 rows = all 80 matrix rows; `M7_BLIND_SLURM_ACCOUNTING.tsv` links to it via `jobid_crosswalk_ref`/`jobid_crosswalk_note`).
- **Exact submission mechanism**: attempt 2 submitted each arm as a 16-element Slurm job array (`sbatch --array=0-15`, one array per arm): fastBact-off master `3558936`, fastBact-auto `3558937`, SPAdes `3558968`, Shovill `3558969`, SKESA `3558970`. Each array element ran one isolate×arm group under `m7_fastbact_run.sbatch` / `m7_spades_run.sbatch` / `m7_shovill_run.sbatch` / `m7_skesa_run.sbatch`.
- In `sacct`, array-element job IDs are rendered as array notation `<array_master>_<array_task_id>` (e.g., `3558936_0`); these are the `slurm_array_job_id` / `slurm_element_job_id` / `slurm_job_id` values stored in the matrix and the `JobID` values in the accounting ledger.
- Inside the element, however, the shell variable `SLURM_JOB_ID` is the element's unique numeric `JobIDRaw` (confirmed by `sacct -o JobID,JobIDRaw`), not the array-master ID. The sbatch scripts named logs and wrote attempt/done markers with `${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}`, so 75/80 log filenames carry a `JobIDRaw` numeric prefix different from the matrix/ledger `<master>_<task>` ID, while 5/80 logs (task 15 of each arm, whose `JobIDRaw` equals the array master ID) carry the master prefix: e.g., fastBact-off SRR1427243 matrix/ledger `3558936_0` ↔ `sacct JobIDRaw=3558938` ↔ log `fastbact_off_3558938_0.log`; task 15 SRR2823701 matrix/ledger `3558936_15` ↔ `JobIDRaw=3558936` ↔ log `fastbact_off_3558936_15.log`.
- **Verification result: 0 mismatches, 0 overwrite contamination.** All 80 log filenames and paths are unique; every log header `JobID=`/`ArrayTaskID=` matches `sacct JobIDRaw` and task index; every embedded `ARM=`/`ISO=` (Shovill logs use `ISO=` + arm-specific OUT) matches its matrix row; every attempt marker `job=`/`task=` matches; all 64 fastBact/Shovill/SKESA done markers carry the same `JobIDRaw_task` token (the 16 SPAdes groups retain their original harness exit-3 and `quast_postprocess.marker`, no done.marker); log timestamps align with Slurm Submit/Start/End. The apparent 75-file prefix difference is Slurm array `JobID` vs `JobIDRaw` notation, not a group/ID mismatch or log overwrite.

---

## 3. Objective gate verdicts (G0–G8)

| Gate | Verdict | Objective evidence |
|---|---|---|
| **G0 — Panel integrity & touch-once** | **PASS** (with §2.2 events disclosed) | 32/32 FASTQ MD5/bytes verified; 16/16 BIOSAMPLE_EXACT refs verified; 80/80 terminal outcomes in matrix; 80 unique assembly attempt markers; 0 unauthorized assembly reruns/substitutions; every element log has `COMMIT_BINDING=PASS`, binary/HEAD/four source hashes match; no hard abort on attempt 2. Two infrastructure events disclosed in §2.2 (preflight CRLF abort; SPAdes QUAST-only postprocess with no assembly rerun). Slurm array job-ID / log-filename crosswalk `M7_BLIND_JOBID_MAP.tsv` maps all 80 matrix rows to `sacct JobID`/`JobIDRaw` and actual logs: 0 mismatches, 0 overwrite contamination (75 logs use `SLURM_JOB_ID=JobIDRaw`, 5 task-15 logs equal array-master ID; §2.4). |
| **G1 — fastBact primary completeness** | **PASS** | `fastBact --read-correction off`: 16/16 `COMPLETED`, 16 valid QUAST-500 and 16 valid QUAST-200 reports; 0 FAILED, 0 TIMEOUT, 0 OOM_KILLED. |
| **G2 — Accuracy hard veto (both channels, v1.1)** | **FAIL → HOLD** | **Raw paired layer FAILS**: aggregated local misassemblies fastBact-off = 1 vs SKESA = 0 on both 500 and 200 channels (extensive 1 vs SPAdes 8/10, Shovill 10/10, SKESA 5 ≤ all; local 1 vs SPAdes 11/11, Shovill 7/7, SKESA 0/0 fails vs SKESA on both channels); no NA misassembly values. **Net veto layer does not trigger**: both raw events adjudicated non-fastBact-unique (`VERIFIED_BIOLOGICAL_SV` SRR1501122; `VERIFIED_REF_OR_PLASMID_ARTIFACT` SRR2821773); 0 unique TRUE_ALGORITHM_MISASSEMBLY/UNRESOLVED. Raw layer failure independently mandates HOLD. Full evidence: `M7_BLIND_G2_ADJUDICATION.md`. |
| **G3 — Resource gate** | **PASS** | Every primary off run: max wall = **519 s** (≤5,400 s); max peak RSS = **1.663 GiB** (<4.0 GiB); 0 OOM; 16/16 ≤2.0 GiB product target (observed max 1.663 GiB, median 1.186 GiB). |
| **G4 — No comparator dominance** | **PASS** | 10-metric median vector (`q500` primary and `q200` secondary): **no dominance pairs at all**; non-dominated frontier = `{fastBact off, fastBact auto, SPAdes, Shovill, SKESA}` on both channels. No competitor dominates fastBact-off. `n_valid_pairs = 16/16` for each comparator (≥14 required). Runner-up: no missing-value dominance; NA => False. |
| **G5 — Base-accuracy competitiveness (v1.1)** | **PASS** | Primary 500 medians (mismatches / indels per 100 kbp): fastBact-off **0.02 / 0.01**; SPAdes 1.58 / 0.455; Shovill 1.365 / 0.635; SKESA 0.025 / 0.000. Mismatch: 0.02 ≤ min(0.025)+0.10=0.125 and ≤ SPAdes & Shovill; Indel: 0.01 ≤ min(0.000)+0.10=0.10 and ≤ SPAdes & Shovill. Complete pairs only (16/16); no NA counted as win. |
| **G6 — Completeness floor** | **PASS** | fastBact-off median GF = **98.1815%** ≥97.0%; no NA GF. Median paired GF deficits: SPAdes 0.3245 pp, Shovill 0.4480 pp (best comparator by median GF 98.5495%), SKESA 0.2620 pp; max deficit vs best comparator **0.4480 pp ≤1.0 pp**. |
| **G7 — Secondary arm transparency** | **PASS** | `fastBact --read-correction auto`: 16/16 terminal outcomes recorded, 16/16 COMPLETED with valid QUAST 500/200; 0 failures/OOM/timeout; auto never substitutes off. Auto vs off median deltas: wall 577.0 vs 375.5 s (median paired diff +205.5 s); assembly wall 529.75 vs 343.87 s; RSS 1.196 vs 1.186 GiB (paired diff −0.0035); GF 98.1715 vs 98.1815% (paired diff +0.0135 pp); NGA50 76,643 vs 75,065 bp (paired diff 0.0); raw structural calls auto = 1 local (SRR1501122) + 1 extensive (SRR2821773), same two events, both channels. |
| **G8 — Independent review & deterministic validation** | **NOT_VERIFIED (HOLD until passed)** | Mandatory independent review (Codex `gpt-6.2-sol HIGH`) and deterministic validation (`opencode-go/gpt-6-luna`) on raw M7 evidence are required after worker completion; worker cannot self-certify G8. Raw tables/hashes are auditable: matrix 80 rows; paired statistics 260 rows (120 paired summaries + 100 panel medians + 40 pairwise dominance evaluation rows; 0 dominance holds); per-isolate 1,920 rows; accounting 178 rows + TOTAL; job-ID crosswalk 80 rows; flat raw-evidence manifest `M7_RAW_EVIDENCE_MANIFEST.tsv` (561 rows, 0 missing paths); protocol SHA verified unchanged; frozen binary/source/HEAD/main re-verified. |

**Decision under Protocol §6.2**: `GO_FOR_RELEASE_WITH_DISCLOSURES` requires G0–G8 all pass. G2 fails (raw paired layer) and G8 is not verified → **`HOLD`**. Do not rerun, alter, or retune the panel; any remediation requires new explicit `FINAL_AUTHORIZATION_AUTHORITY` authorization and a fresh blinded evaluation protocol/panel.

---

## 4. Comparative results summary

Full per-isolate rows, output hashes, `/usr/bin/time -v` telemetry, and dual-channel QUAST values are in `M7_BLIND_COMPARATIVE_MATRIX.tsv` (80 rows × 96 columns: 93 matrix data columns + 3 mandatory F23 Path B disclosure columns). Full paired medians/IQR/bootstrap 95% CI (10,000 resamples, seed `20261214`), W/T/L, failure counts, separately labeled difference and ratio extrema, panel medians, and pairwise dominance checks are in `M7_BLIND_PAIRED_STATISTICS.tsv` (260 rows: 120 paired summaries + 100 panel-median rows + 40 ordered-arm-pair dominance evaluation rows = 20 per channel, all `dominance_holds=FALSE`; 0 dominance pairs; plus `M7_BLIND_PAIRED_PER_ISOLATE.tsv` and `M7_BLIND_PARETO_FRONTIER.tsv`). Extrema are separated as `min_paired_diff`/`max_paired_diff` (fastBact − comparator over `n_valid_pairs`) and `min_paired_ratio`/`max_paired_ratio` (comparator / fastBact over `n_ratio_pairs`; `NA` when `n_ratio_pairs=0`); every paired summary was recomputed from the matrix with identical existing median/IQR/bootstrap/W-T/L values.

### 4.1 Panel medians (all 16/16 completed; primary QUAST 500; wall = Slurm ElapsedRaw; RSS = /usr/bin/time -v)

| Arm | Ext sum / med | Local sum / med | Mismatch/100kbp | Indel/100kbp | GF % | NGA50 bp | N50 bp | Contigs ≥500 | Wall s | Peak RSS GiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| fastBact off | 1 / 0 | 1 / 0 | 0.020 | 0.010 | 98.1815 | 75,065 | 76,506.5 | 152.5 | 375.5 | 1.186 |
| fastBact auto | 1 / 0 | 1 / 0 | 0.020 | 0.010 | 98.1715 | 76,643 | 78,084.5 | 142.0 | 577.0 | 1.196 |
| SPAdes 4.2.0 | 8 / 0 | 11 / 1 | 1.580 | 0.455 | 98.4790 | 204,137.5 | 187,933 | 122.5 | 1,000.0 | 5.192 |
| Shovill 1.1.0 | 10 / 1 | 7 / 0 | 1.365 | 0.635 | 98.5495 | 248,331 | 248,331 | 50.5 | 655.0 | 5.122 |
| SKESA 2.5.1 | 5 / 0 | 0 / 0 | 0.025 | 0.000 | 98.4560 | 223,060.5 | 243,571 | 47.0 | 433.5 | 10.121 |

Secondary QUAST-200 medians: fastBact-off ext/local 0/0, mismatch 0.020, indel 0.010, GF 98.1815%, NGA50 75,065, N50 76,506.5, contigs ≥200 = 152.5; SPAdes ext/local 0.5/1, mismatch 1.760, indel 0.455, GF 98.5735%, NGA50 204,137.5, contigs ≥200 333; Shovill ext/local 1/0, mismatch 1.365, indel 0.640, GF 98.6655%, NGA50 248,331, contigs ≥200 67; SKESA ext/local 0/0, mismatch 0.025, indel 0.000, GF 98.4855%, NGA50 223,060.5, contigs ≥200 53.5.

### 4.2 Selected paired comparisons, fastBact-off vs competitors (primary 500; ratio = competitor / fastBact)

- **SPAdes**: fastBact wins mismatches/100 kbp 16/0/0 (median diff −1.405, ratio 7.75), indels 16/0/0 (diff −0.455, ratio 2.058), wall 16/0/0 (ratio 2.499), RSS 16/0/0 (ratio 4.448); loses GF 1/0/15 (median diff −0.3245 pp), NGA50 1/0/15 (diff −109,784.5 bp, ratio 2.624), N50 1/0/15 (ratio 2.628), contigs 5/0/11 (diff +52.5). Local misassemblies 9/7/0 (diff −1.0).
- **Shovill**: fastBact wins mismatches 14/1/1 (diff −1.250, ratio 6.0), indels 16/0/0 (diff −0.540, ratio 3.408), wall 16/0/0 (ratio 1.577), RSS 16/0/0 (ratio 4.319); loses GF 1/0/15 (diff −0.448 pp), NGA50 1/0/15 (ratio 3.542), N50 1/0/15 (ratio 3.689), contigs 0/0/16 (diff +104). Extensive 8/8/0 (diff −0.5); local 6/10/0.
- **SKESA**: fastBact wins mismatches 5/5/6 (diff 0.0; median paired mismatch ratio **0.8235 across 11 defined ratios**, vs 1.0 in the prior narrative), indels 4/7/5 (diff 0.0), wall 12/0/4 (ratio 1.139), RSS 16/0/0 (ratio 8.504), loses local misassemblies **0/15/1** (diff 0.0; SRR1501122 fastBact 1 vs SKESA 0, ratio 0), GF 3/0/13 (diff −0.262 pp), NGA50 1/0/15 (ratio 2.907), N50 1/0/15 (ratio 2.873), contigs 0/0/16 (diff +93.5). Extensive 4/12/0.
- **Failures/missing in paired statistics**: 0 missing pairs for all primary/secondary comparisons; fastBact-off and each competitor failure rate 0.0000; 0 derived FAILED/TIMEOUT/OOM_KILLED counts in all five arms.

---

## 5. Mandatory F23 Path B disclosures (verbatim from Protocol §7)

### 5.1 Standing F23 / C0-02R disclosure

> The repeat-resolution loop/re-entrancy contract (`F9(b)` versus `T34`) remains formally unresolved (`F23_ALGORITHM_CONTRACT_BLOCKED`; `C0-02R NOT ACCEPTED`). The M5 repeat-resolution optimization line was closed NO-GO on 2026-12-10 with zero validated production admissions and real-data witness feasibility untested. The frozen conservative resolver is unchanged.

### 5.2 Additional Path B required disclosures

- **`F23_ALGORITHM_CONTRACT_BLOCKED`**: standing release blocker; unchanged by this protocol or M7 results.
- **`C0-02R NOT ACCEPTED`**: unchanged.
- **`M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED`** (2026-12-10; `FINAL_AUTHORIZATION_AUTHORITY` `CLOSED (NO-GO)`): M5 line terminal; no production integration; real-data recoverability unknown; real-data witness feasibility untested; `0` validated production admissions. M7 evaluates only the frozen release candidate and does not reopen, repair, waive, or accept M5.
- **Default policy `--read-correction off`**: frozen default; `FastBact` release-gate primary arm is `off`; `auto` is optional/secondary and never silently substituted.
- **`SRR1501128` E1 single-strain case**: known single-strain structural event on POOLED26 under M6B-3 (`edaab15e`), disclosed transparently; M6B-4 code freeze — no code iteration for `SRR1501128` E1. The M6B-4-Causal record is `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (authorized 2026-12-15); E1 Attribution/Flank Phasing and E2 local-junction limits remain authorized limitations. M7 contains 16 new untouched strains disjoint from `SRR1501128` and POOLED27; results do not modify that disclosure.
- **Path B disposition**: frozen baseline released with explicit authorized limitations; no claim that F23/C0-02R are resolved, no claim of zero real-misassembly rate for all data, and no extrapolation beyond the M7 16-strain panel.

**Repair 1 disclosure coverage**: the verbatim §7 block above is also embedded in `M7_BLIND_G2_ADJUDICATION.md` §5 and in every M7 deliverable TSV as columns `path_b_standing_disclosure`, `path_b_additional_disclosures`, and `path_b_disclosure_ref`; the standalone companion copy is `M7_BLIND_PATH_B_DISCLOSURES.md`. Protocol §7 coverage is therefore complete across the M7 package.

---

## 6. Deliverables (all in `benchmarks/audits/`)

1. `M7_BLIND_COMPARATIVE_MATRIX.tsv` — 80 groups × 96 columns (93 data + 3 F23 Path B disclosure columns): frozen bindings, exact commands, input/reference hashes, Slurm metadata, `/usr/bin/time -v` telemetry, output hashes (`contigs.fa` / SPAdes `contigs.fasta`, `assembly_graph.gfa` for fastBact), dual-channel QUAST 500/200 verbatim metrics, status and missing reasons.
2. `M7_BLIND_PAIRED_STATISTICS.tsv` — 260 rows: 120 paired-summary rows (`off` & `auto` vs 3 competitors × 2 channels × 10 metrics) with n_valid_pairs, W/T/L, medians/IQR, separately labeled `min_paired_diff`/`max_paired_diff` and `min_paired_ratio`/`max_paired_ratio`, bootstrap 95% CI (10,000 resamples, seed 20261214) of median ratio/diff, failure/timeout/OOM counts; plus 100 panel-median rows and 40 ordered-arm-pair dominance evaluation rows (20 per channel; all `dominance_holds=FALSE`, 0 dominance pairs; non-dominated frontier = all 5 arms on both channels), plus 3 F23 Path B disclosure columns. Supporting: `M7_BLIND_PAIRED_PER_ISOLATE.tsv` (1,920 rows), `M7_BLIND_PARETO_FRONTIER.tsv`.
3. `M7_BLIND_G2_ADJUDICATION.md` — full coordinate + competitor + QNAME-dedup/orientation/insert-size BAM adjudication of all 4 raw call rows (2 events), raw paired-layer FAIL, net veto layer no-trigger, verdict JSON/TSVs/BAMs under `m7_blind/g2_forensics/`; includes mandatory F23 Path B disclosures in §5.
4. `M7_BLIND_FINAL_REPORT.md` — this report (objective G0–G8 verdicts, HOLD recommendation, full F23 Path B mandatory disclosures).
5. `M7_BLIND_SLURM_ACCOUNTING.tsv` — all 178 Slurm array-element job rows + TOTAL, partitions (`qcpu_18i`), states, exit codes, elapsed/allocated CPU, CPU-hours **105.6533 ≤ 200.0**, with preflight-abort/QUAST-only/forensics phases distinguished and charged; includes `jobid_crosswalk_ref`/`jobid_crosswalk_note` linking every row to `M7_BLIND_JOBID_MAP.tsv` and the 3 F23 Path B disclosure columns. Supporting: `m7_blind/M7B_SUBMITTED_JOBS.tsv`, `m7_blind/M7B_PREFLIGHT_ABORT_EVENT_01.md`, `m7_blind/M7B_POSTPROCESS_EVENT_SPADES_QUAST.md`, `m7_blind/derived/` summaries.
6. `M7_BLIND_JOBID_MAP.tsv` — Repair 1 P1-1 crosswalk of all 80 matrix rows ↔ Slurm array master/element IDs ↔ `sacct JobIDRaw` ↔ actual log filenames/headers ↔ attempt/done markers and `job_header.txt` snapshots; 75 logs carry `SLURM_JOB_ID=JobIDRaw` prefix, 5 task-15 logs equal array-master ID; 0 mismatches, 0 overwrite contamination.
7. `M7_RAW_EVIDENCE_MANIFEST.tsv` — Repair 1 P0 G8 flat manifest (561 rows, 0 missing paths) of exact absolute paths with sizes/hashes for all 80 groups' QUAST-500/200 `report.tsv`, `/usr/bin/time -v` logs, raw execution logs and `job_header.txt` snapshots; G2 `contigs_reports/misassemblies_report.{txt,tsv}` and `all_alignments_contigs.tsv`, competitor comparison files, BAM evidence raw count files/BAMs; 32 FASTQ ENA MD5 verification table + 32 FASTQ paths; 16 references; frozen binary `edaab15e…`, source hashes, QUAST, protocol, and Slurm metadata.
8. `M7_BLIND_PATH_B_DISCLOSURES.md` — Repair 1 companion verbatim F23 Path B disclosure block referenced by TSVs and the G2 adjudication.
9. Supporting `job_headers/<arm>/<iso>/job_header.txt` — 80 verbatim header snapshots extracted from existing execution logs (no new jobs) for raw-evidence traceability.
