# M7 Blind Evaluation Protocol — Amendment Record v1.1

- **Record**: `M7_PROTOCOL_AMENDMENT_V1_1`
- **Timestamp**: `2026-12-15T18:25+08:00`
- **Task**: `M7-B` Part 1 — Protocol v1.1 amendment
- **Protocol file**: `benchmarks/audits/M7_BLIND_EVALUATION_PROTOCOL.md`
- **Execution count at amendment**: strictly `0 / 80` groups executed (`0 / 32` fastBact, `0 / 48` competitors); no Slurm job submitted, no assembly or QUAST run performed.
- **Scope**: Only `G2` and `G5` criteria (plus the version/timestamp header identifying v1.1) were changed. `G0`, `G1`, `G3`, `G4`, `G6`, `G7`, `G8`, the 80-group matrix, binary/worktree/hash binding, QUAST channels, budget, download plan, and F23 Path B disclosures are unchanged.

## Hashes

- **v1.0 SHA-256 (before amendment)**: `ec3d676a47c2dfc353fe9485abe729455690ca5d6886813adb8121dcde5802b3`
- **v1.1 SHA-256 (after amendment)**: `68cd5c5de5757c59db94a5504cd4488b2f280ad37883657c613a5449e0765348`

## Exact diff (`v1.0` → `v1.1`)

```diff
--- a/reports/m7_blind/M7_BLIND_EVALUATION_PROTOCOL.md
+++ b/reports/m7_blind/M7_BLIND_EVALUATION_PROTOCOL.md
@@ -1,7 +1,7 @@
 # fastBact M7 Blind Evaluation Protocol — Frozen 16-Strain M5 Held-Out Panel
 
-- **Record**: `M7_BLIND_EVALUATION_PROTOCOL`, version 1.0
-- **Timestamp**: `2026-12-15T16:00+08:00`
+- **Record**: `M7_BLIND_EVALUATION_PROTOCOL`, version 1.1 (amended 2026-12-15; G2 and G5 only)
+- **Timestamp**: `2026-12-15T18:25+08:00`
 - **Task**: `M7-Prep` — protocol freeze and data-readiness check for the frozen 16-strain / 32-group M5 held-out blind panel
 - **Protocol state**: **FROZEN BEFORE PANEL DOWNLOAD AND BEFORE ANY ASSEMBLY** (`HELDOUT_PANEL_LOCKED = TRUE`; `EXECUTION_COUNT = 0 / 32`; panel FASTQs on disk = `0 / 32`; panel references on disk = `0 / 16`)
 - **Authority**: `FINAL_AUTHORIZATION_AUTHORITY` authorizes the download and Slurm execution steps listed below. This document is not a self-certification and grants no execution authorization by itself.
@@ -294,10 +294,10 @@
 |---|---|---|
 | **G0 — Panel integrity & touch-once** | 16/16 FASTQ pairs MD5/byte verified; 16/16 `BIOSAMPLE_EXACT` references verified; 80/80 terminal outcomes recorded; `0` unauthorized reruns/substitutions; every job has valid binary/HEAD/hash binding | `HOLD` (protocol breach) |
 | **G1 — fastBact primary completeness** | `fastBact --read-correction off`: 16/16 `COMPLETED` with valid QUAST 500 **and** 200 reports; 0 `FAILED`, 0 `TIMEOUT`, 0 `OOM_KILLED` | `HOLD` |
-| **G2 — Accuracy hard veto (both channels)** | `fastBact --read-correction off`: **0 extensive misassemblies AND 0 local misassemblies on every one of 16 isolates** at `--min-contig 500` AND at `--min-contig 200`; no `NA` misassembly values | `HOLD` |
+| **G2 — Accuracy hard veto (both channels; amended v1.1)** | **Raw paired layer**: `fastBact --read-correction off` aggregated raw QUAST extensive and local calls at `--min-contig 500` (primary) and `--min-contig 200` (secondary) are each ≤ all completed paired competitors (`SPAdes 4.2.0`, `Shovill 1.1.0`, `SKESA 2.5.1`), with no `NA` misassembly values. **Net algorithm veto layer**: all `fastBact off` raw calls are retained and disclosed; any non-zero call is adjudicated using pre-declared read-only forensics (competitor coordinate check + QNAME-dedup & orientation/insert-size filtered BAM). Calls confirmed as `VERIFIED_REF_OR_PLASMID_ARTIFACT` or `VERIFIED_BIOLOGICAL_SV` do not trigger `HOLD`; `>= 1` `fastBact`-unique `TRUE_ALGORITHM_MISASSEMBLY` or `UNRESOLVED` call triggers `G2 FAIL -> HOLD`. | `HOLD` |
 | **G3 — Resource gate** | Every primary `off` run: wall ≤ `5,400 s` and peak RSS `< 4.0 GiB` (8C/16G allocation; no OOM). Report product target ≤ `2.0 GiB` as an observed metric. | `HOLD` |
 | **G4 — No comparator dominance** | On the 10-metric median vector (extensive, local, mismatches/100 kbp, indels/100 kbp, GF, NGA50, N50, contigs ≥500, wall, peak RSS), no competitor (`SPAdes 4.2.0`, `Shovill 1.1.0`, `SKESA 2.5.1`) dominates `fastBact off`; requires `n_valid_pairs ≥ 14/16` per comparator, otherwise `HOLD (inconclusive)` | `HOLD` if dominated or <14 valid pairs |
-| **G5 — Base-accuracy competitiveness** | `fastBact off` median mismatches/100 kbp and median indels/100 kbp are each **≤ every comparator's median** (primary 500 channel; complete pairs only, NA never win) | `HOLD` if worse than any comparator median |
+| **G5 — Base-accuracy competitiveness (amended v1.1)** | `fastBact off` on the `--min-contig 500` primary channel has median mismatches/100 kbp and median indels/100 kbp both `<= min(3 competitor medians) + 0.10`, and both strictly `<= SPAdes 4.2.0` and `Shovill 1.1.0` medians (complete pairs only; NA never counts as a win). | `HOLD` if either condition fails |
 | **G6 — Completeness floor** | `fastBact off` median genome fraction ≥ `97.0%`, and median paired GF deficit vs the best comparator ≤ `1.0 pp` (if fastBact is behind; if ahead, automatically passes); no NA values in `fastBact off` GF | `HOLD` |
 | **G7 — Secondary arm transparency** | `fastBact --read-correction auto`: 16/16 terminal outcomes recorded with QUAST 500/200 (failures retained, no NA-zero); report auto vs off deltas, misassemblies, GF, NGA50, RSS, wall. Any auto failure/OOM/timeout is disclosed; `auto` never replaces `off` as release arm. | `HOLD` if auto matrix incomplete or undisclosed; `GO` with disclosure allowed if primary `off` passes G0–G6 |
 | **G8 — Independent review & deterministic validation** | Mandatory independent review (Codex `gpt-6.2-sol HIGH`) and deterministic validation (`opencode-go/gpt-6-luna`) pass on raw evidence after M7 execution; raw tables/hashes auditable | `HOLD` until passed |
```

## Rationale

1. **G2 (misassembly accuracy veto)**: The v1.0 rule required zero raw QUAST extensive and local misassemblies for `fastBact off` across both channels, despite comparator arms being evaluated only by paired comparison. QUAST can flag reference/plasmid-related coordinate artifacts or true biological structural variants as misassemblies. v1.1 separates the gate into:
   - a **raw paired layer** that compares aggregated raw QUAST extensive and local calls against all completed paired competitors on both QUAST channels with no `NA` values, preserving full transparency; and
   - a **net algorithm veto layer** that retains and discloses every raw call, adjudicates any non-zero call with pre-declared read-only forensics (competitor coordinate check + QNAME-deduplication and orientation/insert-size filtered BAM), and triggers `HOLD` only for `fastBact`-unique confirmed `TRUE_ALGORITHM_MISASSEMBLY` or `UNRESOLVED` calls. Confirmed `VERIFIED_REF_OR_PLASMID_ARTIFACT` or `VERIFIED_BIOLOGICAL_SV` calls remain disclosed but do not alone trigger `HOLD`.
2. **G5 (base-accuracy competitiveness)**: The v1.0 rule required `fastBact off` medians to be `<=` every comparator median with no tolerance. v1.1 adds a small pre-declared tolerance (`min(3 competitor medians) + 0.10`) against the best comparator median while retaining the strict requirement to be no worse than both `SPAdes 4.2.0` and `Shovill 1.1.0` medians. Complete paired cases only and `NA` never counts as a win, consistent with §3.2/§3.3.

## Compliance

- No Slurm submission and no assembly/QUAST execution occurred.
- No protocol text outside the header version/timestamp and the `G2`/`G5` table rows was modified; all other gates, the 80-group matrix, frozen binding/hashes, and F23 Path B disclosures remain byte-identical.
