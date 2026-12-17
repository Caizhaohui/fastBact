# M7-B Final Release Decision & Sovereign Waiver Record

- **Record**: `M7_FINAL_RELEASE_DECISION`
- **Date**: `2026-12-16`
- **Authority**: `FINAL_AUTHORIZATION_AUTHORITY`
- **M7-B Closure Verdict**: **`ACCEPTED_WITH_AUTHORIZED_LIMITATIONS`** (no Repair 2; all audited `M7_BLIND_*` reports, TSVs, and `M7_BLIND_EVALUATION_PROTOCOL.md` v1.1 SHA-256 `68cd5c5de5757c59db94a5504cd4488b2f280ad37883657c613a5449e0765348` remain 100% immutable)
- **Release Disposition**: **`RELEASE_AUTHORIZED_WITH_WAIVER_AND_DISCLOSURES`** (authorizes `M8-Local-Integrate` local merge into `main`; `git push` and `git tag` remain withheld pending post-integration verification and separate authorization)

---

## 1. Frozen Release Candidate Binding

| Item | Verified Value |
|---|---|
| Source Branch | `feature/m6b3-stage4-outer-rde` |
| Source Commit (`HEAD`) | `768a6c2dba4c56bd73ea29b8a635e56fd99eea9e` |
| Blind-Evaluated Binary SHA-256 | `edaab15e2e9274d013c5c31a9ae8410f5fc8099dec23c742abf2e7335653c43c` |
| Pre-Merge `main` Commit | `23e60aafade665b54ce3a8450f9d833172a62297` |
| Frozen `src/resolve/exspander.rs` SHA-256 | `310e0c080bf8abb62bd4a300a285f9560d4da781b3ca889636640c90cf500d94` |
| Frozen `src/resolve/mapper.rs` SHA-256 | `f93e6c9b62b5d5ab38d954f70729c79b70a888c01aa083ad02ad5f80be90ccb1` |
| M7 Protocol v1.1 SHA-256 | `68cd5c5de5757c59db94a5504cd4488b2f280ad37883657c613a5449e0765348` |
| Independent Scientific Audit (R1) | Codex `gpt-6.2-sol HIGH` (`M7_BLIND_INDEPENDENT_AUDIT_R1.md`: 0 P0 / 1 P1 / 0 P2; P0 raw-evidence integrity & G2 indexed BAM verification CLOSED) |
| Deterministic Validation (R1) | `opencode-go/gpt-6-luna` (`M7_BLIND_LUNA_CHECK_R1.txt`: 5/5 PASS) + `M7_BLIND_RE0463_REFRESH_RECEIPT.txt` (561/561 paths & sizes, 525/525 <50 MB SHA-256 PASS) |

---

## 2. Objective Protocol v1.1 Gate Outcomes & Sovereign Waivers

All objective Protocol v1.1 outcomes are preserved verbatim without post-hoc relaxation of the blind protocol:

- **`G0` (Panel Integrity & Touch-Once)**: **`PASS`** (16 frozen blind strains, 80/80 groups completed, `105.6533 / 200.0 CPU-hours`, zero unauthorized reruns).
- **`G1` (Primary Completeness)**: **`PASS`** (`fastBact --read-correction off` 16/16 `COMPLETED`, dual QUAST `500/200`, 0 failures/timeouts/OOMs).
- **`G2` (Structural Accuracy — Dual Layer)**:
  - **Raw Paired Layer**: **`FAIL`** (`fastBact off` aggregated local misassemblies = `1` vs `SKESA 2.5.1` = `0` on both `--min-contig 500` and `--min-contig 200`; extensive = `1` <= all competitors `SPAdes 8/10`, `Shovill 10/10`, `SKESA 5/5`).
  - **Net Algorithm Veto Layer**: **`PASS`** (`0` `fastBact`-unique `TRUE_ALGORITHM_MISASSEMBLY` or `UNRESOLVED` calls).
  - **Sovereign Waiver Issued (`G2` Raw Paired Layer)**: Based on independent Codex `gpt-6.2-sol HIGH` verification of raw QUAST coordinates and indexed BAM queries:
    1. `SRR1501122` `contig_181` (886 bp plasmid insertion, local misassembly) is supported by **168** and **122** QNAME-deduplicated strict FR read pairs across its two junctions (0/837 50-mers in reference; shared by `SPAdes 4.2.0` and `Shovill 1.1.0`) → `VERIFIED_BIOLOGICAL_SV`.
    2. `SRR2821773` `contig_11` (26,909 bp circular-origin terminal overlap, extensive relocation) is supported by **391** QNAME-deduplicated strict FR read pairs across the origin junction and is shared by all three competitors (`SPAdes 4.2.0`, `Shovill 1.1.0`, `SKESA 2.5.1`) → `VERIFIED_REF_OR_PLASMID_ARTIFACT`.
    - Accordingly, `FINAL_AUTHORIZATION_AUTHORITY` formally grants a transparent public waiver of the `G2` raw paired-layer `1 vs 0` local call against SKESA while retaining the objective `G2 raw FAIL` record in all release documentation.
- **`G3` (Resources)**: **`PASS`** (max wall `519 s <= 5,400 s`, max peak RSS `1.663 GiB < 2.0 GiB` product target; median `1.186 GiB`, `8.50x` lower RSS than SKESA and `4.3–4.4x` lower than Shovill/SPAdes).
- **`G4` (No Comparator Dominance)**: **`PASS`** (`0` dominance pairs across all 5 arms on both `500` and `200` channels; 16/16 valid pairs).
- **`G5` (Base Accuracy v1.1)**: **`PASS`** (median `0.020` mismatches/100 kbp and `0.010` indels/100 kbp on `q500`, within `min + 0.10` and strictly <= SPAdes & Shovill).
- **`G6` (Completeness Floor)**: **`PASS`** (median GF `98.1815% >= 97.0%`; median paired deficit vs best comparator Shovill `0.4480 pp <= 1.0 pp`).
- **`G7` (Secondary Arm Transparency)**: **`PASS`** (`fastBact --read-correction auto` 16/16 completed and fully disclosed; never substitutes `off`).
- **`G8` (Independent Review & Deterministic Validation — Sovereign Closure)**:
  - Codex `gpt-6.2-sol HIGH` (`M7_BLIND_INDEPENDENT_AUDIT_R1.md`) closed P0 raw-evidence integrity, P1-2, P1-3, P2, and independently confirmed all 80/80 matrix, Slurm accounting, and log identities reconcile.
  - The sole remaining P1 (`P1-1`) was a column-extraction formatting defect in `M7_BLIND_JOBID_MAP.tsv` where the 16 Shovill rows populated `done_marker_job_token` from field 3 (binary SHA-256) instead of field 2 (e.g. `3558987_1`).
  - `FINAL_AUTHORIZATION_AUTHORITY` formally logs this 16-row Shovill auxiliary-table formatting defect as an authorized limitation without Repair 2 (preserving audited artifact immutability) and closes `G8` under `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS`.

---

## 3. Mandatory F23 Path B & Known-Limitations Disclosures (Verbatim from Protocol §7)

### 3.1 Standing F23 / C0-02R Disclosure
> The repeat-resolution loop/re-entrancy contract (`F9(b)` versus `T34`) remains formally unresolved (`F23_ALGORITHM_CONTRACT_BLOCKED`; `C0-02R NOT ACCEPTED`). The M5 repeat-resolution optimization line was closed NO-GO on 2026-12-10 with zero validated production admissions and real-data witness feasibility untested. The frozen conservative resolver is unchanged.

### 3.2 Additional Path B Required Disclosures
- **`F23_ALGORITHM_CONTRACT_BLOCKED`**: standing release blocker; unchanged by this protocol or M7 results.
- **`C0-02R NOT ACCEPTED`**: unchanged.
- **`M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED`** (2026-12-10; `FINAL_AUTHORIZATION_AUTHORITY` `CLOSED (NO-GO)`): M5 line terminal; no production integration; real-data recoverability unknown; real-data witness feasibility untested; `0` validated production admissions. M7 evaluates only the frozen release candidate and does not reopen, repair, waive, or accept M5.
- **Default policy `--read-correction off`**: frozen default; `FastBact` release-gate primary arm is `off`; `auto` is optional/secondary and never silently substituted.
- **`SRR1501128` E1 single-strain case**: known single-strain structural event on POOLED26 under M6B-3 (`edaab15e`), disclosed transparently; M6B-4 code freeze — no code iteration for `SRR1501128` E1. The M6B-4-Causal record is `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (authorized 2026-12-15); E1 Attribution/Flank Phasing and E2 local-junction limits remain authorized limitations. M7 contains 16 new untouched strains disjoint from `SRR1501128` and POOLED27; results do not modify that disclosure.
- **Path B disposition**: frozen baseline released with explicit authorized limitations; no claim that F23/C0-02R are resolved, no claim of zero real-misassembly rate for all data, and no extrapolation beyond the M7 16-strain panel.
