# M6B-4 Forensics — Version Bisection & Raw-Read Breakpoint Forensics

- **Task**: `M6B-4-Forensics` (read-only version bisection and raw-FASTQ breakpoint verification for the 4 new PRCA-v2 structural events)
- **Date**: 2026-12-15
- **Scope**: `SRR1501128`, `SRR2812570`, `SRR1505904` (4 new PRCA-v2 events + 1 pre-existing context locus)
- **Guardrails observed**: **ZERO Rust source modifications**, **ZERO recompilation** (`cargo build`/`cargo test` not run), `main` (`23e60aaf`) untouched, `src/resolve/exspander.rs` (`310e0c08…`) and `src/resolve/mapper.rs` (`f93e6c9b…`) untouched, 16-strain / 32-group M5 held-out set not touched (`0/32`). All assembly, QUAST and raw-read scanning ran on Slurm `qcpu_18i` compute nodes.
- **Total M6B-4 compute**: **0.666667 allocated CPU-hours** across 9 jobs (exact `ElapsedRaw × AllocCPUS / 3600`; 3 failed preflight jobs consumed only seconds and executed no assembly/QUAST), cap **≤ 10.0 CPU-hours** (headroom 9.333333). Partition discrepancy recorded: jobs ran on `qcpu_18i` as required by the M6B-4 worker brief, whereas repository `AGENTS.md` normally specifies `qfree` for assembly/QUAST.

---

## 1. Executive conclusion

**One likely true algorithm regression was found — not zero.**

| Event | Strain / M6B-3 contig | First appeared | Raw-read verdict | Evidence grade | Final classification |
|---|---|---|---|---|---|
| **E1** | `SRR1501128` `contig_8` (M6B-2 identical `contig_5`, 101,171 bp) | **M6B-2** (`4ff5bd55`, HEAD `1fc51892`) | Reference-like allele phasing; assembly uses repeat copy A at a right-locus junction where reads link repeat copy B; **0** cross-locus PE pairs; 3/3 competitors collinear; mechanism attribution revision-scoped | **`[LIKELY]`** | **`TRUE_ALGORITHM_MISASSEMBLY`** |
| E2 | `SRR1501128` `contig_95` (19,663 bp) | **M6B-3** (`edaab15e`, HEAD `768a6c2d`) | Underlying **297 bp D inversion** (shared with all 3 competitors as local gap) detected in raw reads (22 fragments; ASM_J50 probes match reverse complement of SPAdes/Shovill/SKESAH contigs); reference-order junction 11 fragments; `contig_95` bases 4–19,663 exact substring of SPAdes NODE_1 reverse complement | `[VERIFIED]` | `VERIFIED_BIOLOGICAL_SV` |
| E3 | `SRR2812570` `contig_167` (M6B-2 identical `contig_170`, 8,486 bp) | **M6B-2** (`4ff5bd55`) | Junction 50-mers are continuously present in reference `NZ_CP014101.1`; two reference plasmids are 99.97% identical reverse-complement circular duplicates; all 3 competitors share same translocation | `[VERIFIED]` | `VERIFIED_REF_OR_PLASMID_ARTIFACT` |
| E4 | `SRR1505904` `contig_173` (M6B-2 identical `contig_179`, 3,467 bp) | **M6B-2** (`4ff5bd55`) | Both novel junctions and the 899 bp insert detected in raw reads; exact 899 bp insert is identical in archived SPAdes `NODE_124` and Shovill `contig00086` | `[VERIFIED]` | `VERIFIED_BIOLOGICAL_SV` |

- The **only likely true algorithm regression is E1, introduced by the M6B-2 lineage** (`4ff5bd55`, HEAD `1fc51892`; M6B-1 was proven semantics-preserving / bit-identical), graded **`[LIKELY] TRUE_ALGORITHM_MISASSEMBLY`**: the exact internal decision/path is not causally traced because recompilation/replay is prohibited, but the first appearance and M6B-2 diff scope localize it to the M6B-2 `build.rs` change. E1 is **not** caused by the M6B-3 outer-RDE change.
- **M6B-3 outer-RDE change introduced no fastBact-unique algorithm-invented junction in this panel.** E2 first appeared at M6B-3 but the underlying 297 bp D inversion (bounded by an 11 bp inverted repeat) is present in all 3 mature competitors and in raw reads; fastBact `contig_95` spans the inverted-D allele on the complementary strand and lacks the downstream flank, which changes QUAST's label from competitor-local gap to extensive inversion. E3 is a verified duplicate-plasmid reference artifact; E4 is a verified 899 bp biological insertion.
- **Release prep recommendation:** **`M6B4_ONE_LIKELY_TRUE_REGRESSION_E1_M6B2_BUILD_RS`** — do not claim `0 true regressions` and do not proceed to release prep unchanged. The exact single-variable remediation scope is the **M6B-2 `src/graph/build.rs` exclusive k-mer coverage / repeat-bridging compaction change** (`walk_linear_extension` path) that permits the 101,171 bp repeat-copy chimeric join on `SRR1501128`. M6B-3's outer RDE is not implicated by E1/E3/E4 and is only the version where the real E2 structural allele was assembled.
- **Pre-existing context event E0:** `SRR1501128` also carries an extensive inversion in M6B-3 `contig_41` (43,169 bp) at `NZ_CP008797.1:3,909,599–3,913,110 / 3,913,098–3,952,754` (13 bp overlap). **The exact same breakpoint is already present in PRCA-v1 `contig_86` (17,710 bp) and M6B-2 `contig_42` (43,169 bp).** It is recorded as context row `E0` in the ledger and is **not** one of the new events; this reconciles the PRCA-v2 count `1 → 3 (+2)` for `SRR1501128`: 3 M6B-3 events = E0 pre-existing + E1 new + E2 new.

---

## 2. Exact version bisection (`PRCA-v1` → `M6B-2` → `M6B-3`)

### 2.1 Binary and baseline binding

| Arm | Binary / source | Notes |
|---|---|---|
| PRCA-v1 frozen baseline | `SRR1501128`: M3 `ff90ff6` off (job `3455761`); `SRR2812570` / `SRR1505904`: M4 `a96e099` off (jobs `3496465` / `3496463`) | Frozen PRCA-v1 baseline (`reports/prca_v2/PRCA_V2_FAILURE_AND_REGRESSION_AUDIT.tsv`); M3 accepted `ff90ff6` is code-identical to `main 23e60aaf`; M4 `a96e099` was byte-identical to `ff90ff6` on B4. **Provenance caveat:** archived PRCA-v1 commands specify only `-t 8 --read-correction off` and rely on binary defaults for `--min-len`, `--kmers`, and `--depth`; M6B-2/M6B-3 made these explicit as `--min-len 500 --kmers auto --depth 120 --read-correction off` (all archived QUAST channels are `--min-contig 500`). |
| M6B-2 bisection | archived binary `<WORKTREES>/fastBact-m6b2-worktree/target/release/fastBact`, SHA-256 `4ff5bd55a67def9d4dfd7ac8c735bd51f06fcdd9a1c6cffe3d163d77f8c7409d`, HEAD `1fc518921e8609edfa215f17e55064d42f72ce7c` | Re-ran all 3 strains on `qcpu_18i` 8 CPUs / 16 GiB with exact PRCA-v2 parameters `-t 8 --min-len 500 --kmers auto --depth 120 --read-correction off`, then dual QUAST v5.2.0 `--min-contig 500` and `--min-contig 200` (jobs `3557448`/`3557449`/`3557450`, all COMPLETED 0:0). M6B-1 (`416beab5`) was semantics-preserving: M6B-1 final report G2 = **14/14 `contigs.fa` + `assembly_graph.gfa` bit-identical**; thus first appearance at M6B-2 isolates the M6B-2 `src/graph/build.rs` single variable. |
| M6B-3 / PRCA-v2 | HEAD `768a6c2dba4c56bd73ea29b8a635e56fd99eea9e`, binary SHA-256 `edaab15e2e9274d013c5c31a9ae8410f5fc8099dec23c742abf2e7335653c43c` | PRCA-v2 runs `prca_v2/runs/*` (jobs `3552065_9`, `3552041_1`, `3552075_0`). Single variable vs M6B-2: Stage-4 outer post-upgrade `simplify_graph_with` with `enable_relative_dead_ends = true` (`src/main.rs` only). |

### 2.2 Per-strain metrics (QUAST `--min-contig 500`, with `--min-contig 200` structural counts)

All M6B-2 and M6B-3 runs have **identical misassembly counts on the 500 bp and 200 bp channels**.

| Strain | Tool / arm | Ext / Loc 500 | Ext / Loc 200 | GF % | NGA50 (bp) | N50 (bp) | Contigs ≥500 | Total length (bp) | mm/100kbp | indel/100kbp | Wall (s) | Peak RSS (GiB) | Event loci present |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| SRR1501128 | fastBact PRCA-v1 | 1 / 0 | NA / NA | 97.515 | 15,092 | 15,092 | 827 | 5,758,848 | 0.35 | 0.00 | 119.73 | 0.976 | E0 only |
| SRR1501128 | fastBact **M6B-2** | **2 / 0** | **2 / 0** | 97.669 | 44,027 | 44,027 | 435 | 5,730,484 | 0.39 | 0.00 | 85.23 | 0.952 | E0 + **E1 new** |
| SRR1501128 | fastBact **M6B-3** | **3 / 0** | **3 / 0** | 97.693 | 45,849 | 45,920 | 427 | 5,730,896 | 0.62 | 0.02 | 86.54 | 0.916 | E0 + E1 + **E2 new** |
| SRR1501128 | SPAdes 4.2.0 | 1 / 1 | 1 / 1 | 97.720 | 116,609 | 100,503 | 1,329 | 6,670,237 | 1.03 | 0.14 | 394.55 | 5.091 | no E1 relocation; shares underlying 297 bp D-inversion junction (QUAST calls 297 bp local gap) + other misassemblies |
| SRR1501128 | Shovill 1.1.0 | 3 / 1 | 4 / 1 | 97.983 | 161,542 | 165,814 | 129 | 5,671,757 | 2.21 | 0.28 | 422.56 | 5.073 | no E1 relocation; shares underlying 297 bp D-inversion junction (local gap) + other misassemblies |
| SRR1501128 | SKESA 2.5.1 | 0 / 1 | 0 / 1 | 97.585 | 130,323 | 130,323 | 223 | 5,694,052 | 0.05 | 0.00 | 195.93 | 4.594 | no E1 relocation; shares underlying 297 bp D-inversion junction (local gap) |
| SRR2812570 | fastBact PRCA-v1 | 0 / 0 | NA / NA | 86.920 | 2,792 | 3,151 | 2,004 | 4,426,537 | 0.34 | 0.02 | 95.81 | 0.715 | E3 absent (fragmented) |
| SRR2812570 | fastBact **M6B-2** | **1 / 0** | **1 / 0** | 89.517 | 15,093 | 17,585 | 546 | 4,493,096 | 0.34 | 0.02 | 69.46 | 0.726 | **E3 new** |
| SRR2812570 | fastBact **M6B-3** | **1 / 0** | **1 / 0** | 89.526 | 15,711 | 18,340 | 524 | 4,492,957 | 0.34 | 0.02 | 74.63 | 0.721 | E3 (identical) |
| SRR2812570 | SPAdes 4.2.0 | 2 / 1 | NA / NA | 90.285 | 21,570 | 23,233 | 457 | 4,648,617 | 5.99 | 0.78 | 219.14 | 3.876 | E3 shared (NODE_161, 8,464 bp) |
| SRR2812570 | Shovill 1.1.0 | 4 / 2 | NA / NA | 90.795 | 21,689 | 24,134 | 412 | 4,618,936 | 3.09 | 0.49 | 272.32 | 3.722 | E3 shared (contig00163, 8,490 bp) |
| SRR2812570 | SKESA 2.5.1 | 1 / 0 | NA / NA | 89.625 | 21,003 | 23,235 | 413 | 4,520,615 | 0.13 | 0.02 | 814.80 | 3.618 | E3 shared (Contig_5_88.8419_Circ, 8,423 bp) |
| SRR1505904 | fastBact PRCA-v1 | 0 / 0 | NA / NA | 98.349 | 16,462 | 16,374 | 681 | 5,666,696 | 1.57 | 0.09 | 95.71 | 0.925 | E4 absent (fragmented) |
| SRR1505904 | fastBact **M6B-2** | **0 / 1** | **0 / 1** | 98.466 | 47,561 | 46,445 | 294 | 5,639,509 | 1.50 | 0.11 | 73.29 | 0.889 | **E4 new** |
| SRR1505904 | fastBact **M6B-3** | **0 / 1** | **0 / 1** | 98.483 | 48,741 | 47,561 | 287 | 5,639,950 | 1.52 | 0.11 | 74.17 | 0.899 | E4 (identical) |
| SRR1505904 | SPAdes 4.2.0 | 1 / 0 | NA / NA | 98.534 | 126,054 | 126,054 | 153 | 5,630,913 | 2.67 | 0.55 | 339.47 | 4.208 | E4 underlying 899 bp insert in NODE_124 (QUAST downgraded); 1 unrelated relocation |
| SRR1505904 | Shovill 1.1.0 | 0 / 0 | NA / NA | 98.769 | 204,200 | 204,200 | 102 | 5,657,533 | 2.94 | 0.26 | 433.36 | 4.882 | E4 underlying 899 bp insert in contig00086 (QUAST downgraded) |
| SRR1505904 | SKESA 2.5.1 | 0 / 0 | NA / NA | 98.399 | 115,358 | 107,886 | 139 | 5,629,430 | 1.02 | 0.11 | 149.42 | 4.385 | fragmented at E4 locus (no full 899 bp contig) |

Machine-readable full table: `M6B4_FORENSICS_BISECT.tsv`.

### 2.3 First-appearance result

- **E1** (`SRR1501128` 3.25 Mb ↔ 3.95–4.04 Mb relocation): **absent PRCA-v1 → present M6B-2 (`contig_5`) → present M6B-3 (`contig_8`)**; **first appeared M6B-2**. Evidence grade **`[LIKELY] TRUE_ALGORITHM_MISASSEMBLY`**: first appearance at M6B-2 + M6B-1 bit-identity narrows the scope to M6B-2 `src/graph/build.rs`; exact internal decision still requires causal trace/replay outside this read-only mandate. Raw evidence: QNAME-verified probes/phasing contradict contig allele at right junction (see §5), 601 bp repeat exceeds read length, and 0 cross-locus pairs are consistent with (but do not alone prove) no biological join.
- **E2** (`SRR1501128` `contig_95`, QUAST extensive inversion at the 297 bp D-inversion locus): **absent PRCA-v1 → absent M6B-2 → present M6B-3 (`contig_95`)**; **first appeared M6B-3** (underlying 297 bp D inversion is shared by competitors as local gap and supported by raw reads; fastBact contig spans the inverted-D allele on the complementary strand).
- **E3** (`SRR2812570` `contig_167`/`contig_170` duplicate-plasmid translocation): **absent PRCA-v1 off (0/0, fragmented) → present M6B-2 (`contig_170`) → present M6B-3 (`contig_167`)**; **first appeared M6B-2**. (PRCA-v1 `auto` in M3/M4 historical runs already showed the same 8,486 bp contig_146 translocation; the frozen PRCA-v1 `off` baseline did not span the plasmid.)
- **E4** (`SRR1505904` `contig_173`/`contig_179` 899 bp insertion local misassembly): **absent PRCA-v1 → present M6B-2 (`contig_179`) → present M6B-3 (`contig_173`)**; **first appeared M6B-2**.

M6B-2 vs M6B-3 graph telemetry shows the M6B-3 outer-RDE change fires on these genomes but E1/E3/E4 contigs are essentially unchanged between M6B-2 and M6B-3 (E1 101,171→101,171 bp, E3 8,486→8,486 bp, E4 3,467→3,467 bp at identical alignment coordinates; only `SRR1501128` gains the E2 contig_95 path, with `Graph after multi-k` 4,567→4,514, total contigs 435→427).

---

## 3. Coordinate-level QUAST dissection

Source files: `quast_500/report.tsv`, `quast_500/contigs_reports/all_alignments_contigs.tsv`, `contigs_report_contigs.stdout`, `misassemblies_report.txt` under each run directory (PRCA-v1, `m6b4_forensics/runs/<iso>`, `prca_v2/runs/<iso>`, and archived competitor QUAST trees).

### E1 — `SRR1501128` `contig_8` (M6B-2 `contig_5`), 101,171 bp, extensive `c. relocation`

- **Alignment 1**: `NZ_CP008797.1:3,251,266–3,267,547` (16,282 bp) forward, `contig_8:2–16,283`, IDY `100.0%`.
- **Alignment 2**: `NZ_CP008797.1:3,952,633–4,037,520` (84,888 bp) **reverse**, `contig_8:16,284–101,171` (QUAST query `101,171→16,284`), IDY `99.99%`.
- **QUAST overlap/gap**: **internal overlap 601 bp**; **unaligned 1 bp**; **inconsistency = 685,085**; misassembled contig length 101,171 bp.
- **Repeat-level dissection (unique sequence junction)**: the 601 bp overlap is a pair of repeat copies differing at **8 SNPs** (contig-repeat positions 14, 44, 65, 74, 143, 293, 302, 347):
  - repeat copy A: `NZ_CP008797.1:3,267,548–3,268,148` (forward; identical to `contig_8:16,284–16,884`);
  - repeat copy B: `NZ_CP008797.1:4,036,920–4,037,520` (reverse-complemented in contig orientation).
  - The unique sequence switch is at **`contig_8:16,884|16,885`** = repeat-A end joined to `rc(NZ_CP008797.1:3,952,633–4,036,919)`. `contig_8` uses **allele A at all 8 diagnostic SNPs** in the repeat tract adjacent to the right-locus sequence.
- **Reference junctions**: left local `NZ_CP008797.1:3,268,148|3,268,149`; right local (contig orientation) is `rc(repeat B) → rc(right unique)`. The last 25 bp of repeat A and rc(repeat B) are identical, so every 50-mer crossing the boundary has `ref_occ = 1` and is non-discriminating; the allele difference lies 254 bp upstream (SNP347 at contig 16,630).

### E2 — `SRR1501128` `contig_95`, 19,663 bp, extensive `c. inversion` (QUAST flags ambiguously mapped contig; same underlying 297 bp D inversion as competitor local gap)

- **Alignment 1**: `NZ_CP008797.1:1,457,580–1,457,890` (311 bp) forward, `contig_95:1–311`, IDY `100.0%`.
- **Alignment 2**: `NZ_CP008797.1:1,438,242–1,457,593` (19,352 bp) reverse, `contig_95:312–19,663` (QUAST query `19,663→312`), IDY `100.0%`.
- **QUAST overlap/gap**: QUAST excluded internal overlap **11 bp**; unaligned **0 bp**; reference overlap interval `1,457,580–1,457,593` (14 bp in direct sequence comparison).
- **Exact ASM junction**: `contig_95:311|312` = `NZ_CP008797.1:1,457,890(+)` joined to `comp(NZ_CP008797.1:1,457,593)` (7 50-mer probes, `ref_occ=0` in reference, BUT all 7 match the **reverse complement** of archived SPAdes `NODE_1`, Shovill `contig00004` and SKESA `Contig_141` at the shared 297 bp inverted-D junction, e.g. SPAdes `NODE_1` rc position 31,4104). It is **not** a fastBact-unique junction.
- **Sequence dissection**: the isolate allele differs from reference by a **297 bp inversion of D = `NZ_CP008797.1:1,457,594–1,457,890`**, bounded by an 11 bp inverted repeat `CAATTGGGGCC` (`NZ_CP008797.1:1,457,583–1,457,593` and the reverse-complement at the Q flank). `contig_95` bases 4–19,663 are an **exact substring of the reverse complement of SPAdes `NODE_1`** (same inverted-D allele, complementary strand); the first 3 bp are `AGA` (reference-P side of the 11 bp microhomology) vs `GGT` (Q side in SPAdes rc). It lacks the downstream Q flank, which is why QUAST places the 19,352 bp P block reversed and reports extensive inversion instead of the competitor local gap/unplaced 297 bp tract.
- **Reference collinear junction**: `NZ_CP008797.1:1,457,890|1,457,891` (7 50-mer probes `ref_occ=1`, absent from `contig_95`).
- **Frequency in raw reads**: both junctions are detected; inverted-D junction 22 fragments vs reference-order junction 11 fragments (~2:1), see §5. M6B-2 had only forward contigs at this locus (`contig_111` 1,441,960–1,457,593; `contig_183` 1,438,242–1,442,096; `contig_159` 1,457,891–1,464,245) and no misassembly call.

### E3 — `SRR2812570` `contig_167` (M6B-2 `contig_170`), 8,486 bp, extensive `c. translocation`

- **Alignment 1**: `NZ_CP014100.1:1–6,672` (6,672 bp) reverse, `contig_167:1–6,673` (QUAST query `6,673→1`), IDY `99.99%` (1 mismatch).
- **Alignment 2**: `NZ_CP014101.1:2,033–3,845` (1,813 bp) forward, `contig_167:6,674–8,486`, IDY `100.0%`.
- **QUAST overlap/gap**: **internal overlap 2,032 bp**; unaligned 0 bp; misassembled contig length 8,486 bp.
- **Junction reference coordinates**: `contig_167:6,673|6,674` and all 9 50-mer probes around the junction occur **exactly once and continuously** in `NZ_CP014101.1` at 1-based positions 1,988–2,077 (junction 50-mer at 2,008–2,057), absent from `NZ_CP014100.1`. Contact with historical §15.3 record is verified in §4.

### E4 — `SRR1505904` `contig_173` (M6B-2 `contig_179`), 3,467 bp, local misassembly

- **Alignment 1**: `NZ_CP008827.1:2,266,677–2,269,127` (2,451 bp) reverse, `contig_173:5–2,455` (QUAST query `2,455→5`), IDY `99.92%`.
- **Alignment 2**: `NZ_CP008827.1:2,266,569–2,266,681` (113 bp) reverse, `contig_173:3,355–3,467` (QUAST query `3,467→3,355`), IDY `100.0%`.
- **QUAST overlap/gap**: **899 bp unaligned insert** (`contig_173:2,456–3,354`) + 4 bp unaligned prefix (`1–4`) = **903 unaligned bases** (aligned 2,564 / 3,467 = 73.95%); **5 bp reference overlap** `2,266,677–2,266,681`; **local misassembly inconsistency = −904**.
- **Exact ASM junctions**: `J1 = contig_173:2,455|2,456`; `J2 = contig_173:3,354|3,355`. Both junction 50-mer sets are unique (`ref_occ=0`, `contig_occ=1`). The 899 bp insert is absent from `NZ_CP008827.1` (all insert 10-probe categories `ref_occ=0`), GC 52.2%.
- **Reference junction**: `NZ_CP008827.1:2,266,679` neighborhood (9 probes `ref_occ=1`, `contig_occ=0`).

### E0 context — `SRR1501128` pre-existing inversion (`contig_41`/`contig_42`/`contig_86`)

- PRCA-v1 `contig_86` (17,710 bp): `NZ_CP008797.1:3,913,098–3,927,295` reverse + `3,909,599–3,913,110` forward, 13 bp overlap, extensive inversion.
- M6B-2 `contig_42` (43,169 bp) and M6B-3 `contig_41` (43,169 bp): identical breakpoint with the forward arm extended to `3,952,754` (`3,909,599–3,913,110` reverse + `3,913,098–3,952,754` forward; 13 bp overlap). Same locus in all three versions → **not a new PRCA-v2 event**.

---

## 4. `SRR2812570` `contig_167` vs PRCA-v1 §15.3 historical audit

The PRCA-v1 §15.3 historical record (`reports/prca/PRE_RELEASE_COMPETITIVENESS_REPORT.md` §15.3; `M3_LOW_COPY_REPLICON_VALIDATION.md` §3; `M4_EXACT_REVISION_REGRESSION_REPORT.md`) states that `SRR2812570` has a QUAST cross-plasmid translocation across two 99.97%-identical reverse-complement circular reference plasmids, shared by all mature assemblers. This is **verified**:

1. **Reference plasmid relationship** (`references/skesa_heldout/SRR2812570_GCF_001558295.2.fna`):
   - `NZ_CP014100.1`: 8,421 bp; `NZ_CP014101.1`: 8,420 bp;
   - reverse-complement circular rotation offset **6,388 bp** gives SequenceMatcher ratio **0.999703 = 99.97% identity**; only **5 single-base indels** (3 deletions + 2 insertions in the rotated alignment), confirming the §15.3/`M3_LOW_COPY_REPLICON_VALIDATION.md` record.
2. **Contig junction equals reference sequence**: all 9 50-mers around `contig_167:6,673|6,674` occur **exactly once** in `NZ_CP014101.1` at 1-based 1,988–2,077 (no novel junction; `ref_occ=1`), and are absent from `NZ_CP014100.1` only because of the sparse inter-plasmid differences.
3. **Raw reads support continuity**: 113 independent fragments (114 read ends) contain the junction 50-mers; 112 paired-end pairs span the left/right flanks across the junction (plus 57 J–left, 27 J–right). This is a real circular plasmid sequence in the reads, not an assembly misjoin.
4. **Competitors at exact same coordinates** (archived QUAST):
   - **SPAdes 4.2.0** `NODE_161_length_8464_cov_45.612320` (8,464 bp): translocation between `NZ_CP014101.1:2,033–4,107` and `NZ_CP014100.1:1–6,388`, 2,032 bp internal overlap;
   - **Shovill 1.1.0** `contig00163` (8,490 bp): translocation between `NZ_CP014100.1:1–6,436` and `NZ_CP014101.1:2,033–4,085`, 2,032 bp overlap;
   - **SKESA 2.5.1** `Contig_5_88.8419_Circ` (8,423 bp): translocation between `NZ_CP014101.1:1–6,697` and `NZ_CP014100.1:2,033–3,758`, 2,032 bp overlap.
   - All three share the same cross-plasmid split with `2,032 bp` internal overlap; M3 report also documents Unicycler sharing it.
5. **Verdict**: **`VERIFIED_REF_OR_PLASMID_ARTIFACT` `[VERIFIED]`**. Note the PRCA-v2 narrative typo “contig_167 (4,486 bp)” is corrected to **8,486 bp** (the actual QUAST/FASTA length). The event first appears in `--read-correction off` at M6B-2 because M6B-2/M6B-3 assemble the full plasmid where PRCA-v1 off was fragmented.

---

## 5. Raw FASTQ cross-breakpoint read support

### 5.1 Method (Slurm compute nodes)

- Jobs `3557488` (r1), `3557559` (r2) and **`3557587` (r3 final)** on `qcpu_18i`, 4 CPUs / 16 GiB, 15–16 s each; tiny standalone C++ scanner compiled on the compute node (no project source touched, no `cargo`). Final scanner v2 verifies R1/R2 QNAME pairing (0 mismatches) and unique QNAMEs. Raw FASTQ pairs processed: `SRR1501128` **1,000,248** pairs (read length 150 bp), `SRR2812570` **1,246,734** pairs (101 bp), `SRR1505904` **951,940** pairs (150 bp).
- **Probe design** (`m6b4_forensics/raw_verify/probes.tsv`, 201 final probes):
  - **50-mer junction probes** spanning assembly breakpoint offsets −45…−5 bp; filtered unique in reference/contig as indicated (`ref_occ`, `contig_occ` columns). For E1, where the 601 bp repeat exceeds read length, additional **allele-specific 50-mers** were built at all 8 SNP positions (allele A = repeat copy used by `contig_8`; allele B = rc(right repeat copy)).
  - **31-mer flank probes** (50–300 bp from junction, or within the 899 bp E4 insert) for **paired-end spanning support**. Unique or low-copy in reference; only probe matches on both forward and reverse-complement orientation counted.
  - Exact matching scans both read mates; QNAME pairing verified (0 mismatches; every QNAME unique), deduplicated by QNAME (**fragment/independent Read ID**) and by **read end**; **paired-end spanning** is counted as orientation-consistent mate1/mate2 category co-occurrence per category pair plus fragment-level both-category counts. No base-quality or insert-distance filter is applied; probe flanks are within ~50–300 bp of junctions. Counts per category pair can share records and are **not additive**.
- Exact match is conservative (sequencing errors only reduce counts); read pairs have 150 bp/101 bp reads.

### 5.2 Raw evidence table (final r3 QNAME-verified, orientation-consistent scan)

| Event | Probe categories | Fragment IDs | Read ends | Paired-end spanning support | Interpretation |
|---|---|---:|---:|---|---|
| **E1** | `E1_ASM_J50` (right-local boundary, ref_occ=1) | 28 | 32 | orientation-consistent 12 with right flank (any-mate 12, reference right-local); **0** left↔right | Non-discriminating boundary sequence; reads are reference-local, not a novel cross-locus junction |
| E1 | `E1_QUAST_SPLIT_50` (left-local, ref_occ=1) | 29 | 37 | orientation-consistent 15 with SNP_A (left-local); left↔right 0 | Reference left-local copy A |
| E1 | `E1_SNP_A` / `E1_SNP_B` allele probes | 68 / 65 | 95 / 81 | left_unique↔SNP_A **4**, left↔SNP_B **0**; right_unique↔SNP_B **4**, right↔SNP_A **0**; ASM_J50↔SNP_B **5**, ASM_J50↔SNP_A **0** | Reads phase left unique to repeat A, right unique to repeat B; `contig_8` uses allele A adjacent to right unique → contradicted |
| **E2** | `E2_ASM_J50` (ref_occ=0, but matches reverse complement of all 3 competitor contigs) | **22** | 24 | orientation-consistent pair records: SHARED_L 11, ASM_R 6, REF_R 0 (any-mate 3); per-category counts not additive | Direct raw-read support of the real 297 bp inverted-D junction (same junction as competitor local gap) |
| E2 | `E2_REF_J50` (reference continuation, ref_occ=1, contig_occ=0) | 11 | 12 | orientation-consistent pair records: REF_R 5, SHARED_L 1, ASM_R 0 (any-mate 1); not additive | Coexisting reference-like junction (record ratio 11:22 vs ASM, not an allele-frequency estimate); heterogeneous orientation/population |
| **E3** | `E3_ASM_J50` (= reference p101 sequence, ref_occ=1) | **113** | 114 | orientation-consistent L_FLANK↔R_FLANK **112** pair records; ASM_J50-L 57, ASM_J50-R 27 | Local continuity across circular-plasmid junction (reference sequence; does not prove de novo circular closure) |
| **E4** | `E4_ASM_J1_50` (novel, ref_occ=0) / `E4_ASM_J2_50` (novel, ref_occ=0) | **52** / **47** | 55 / 54 | orientation-consistent pair records: J1-INS_START 33, J2-INS_END 31, LEFT-INS_START 36, INS_END-RIGHT 31; J1-LEFT 11, J2-RIGHT 9; not additive | Both 899 bp insertion junctions directly supported |
| E4 | insert START/MID/END 31-mer probes | 113 / 109 / 107 | 164 / 150 / 163 | START-MID 36, MID-END 25 | Entire 899 bp novel insert supported; exact sequence absent from reference |
| E4 | `E4_REF_J50` (reference junction) | 17 | 20 | orientation-consistent REF_J50-left 0 (any-mate 9), REF_J50-right 0 (any-mate 4), left↔right 8 | Minor coexisting reference-like allele/tract; orientation-consistent support does not overturn strong insertion-allele support |
| E0 | not probed | NA | NA | NA | Pre-existing PRCA-v1 event, outside new-event raw mandate |

Additional raw detail for E1: QNAME-verified, orientation-consistent pair records link `E1_ASM_J50` to allele B 5 vs 0 to allele A; right-unique flank to allele B 4 vs 0 to A; left-unique to allele A 4 vs 0 to B; **0** left-unique↔right-unique pairs. Because the 601 bp repeat is longer than read pairs, no single fragment bridges both unique flanks; the SNP-phased pairs favor the reference-like allele at the right locus, but the absence of a bridging fragment means the misassembly call is graded `[LIKELY]`, not `[VERIFIED]`. All 3 competitors are collinear.

### 5.3 Evidence-grade and classification mapping

- **Evidence grading**: `[VERIFIED]` is used where raw exact probes/paired reads directly measure the relevant sequence/junction in independent FASTA/FASTQ records (QNAME-verified, all QNAMEs unique, 0 mismatches, orientation-consistent paired counts) and the classification follows without relying on absence alone. **E1 is graded `[LIKELY]`** because its 601 bp repeat prevents a single-fragment unique bridge and the exact internal M6B-2 decision is not causally traced. Exact probes are matched without base-quality filtering; paired-end category co-occurrence counts are reported per category pair and are **not additive** (categories can share records); E2 and E4 hit ratios are record counts, not allele-frequency estimates.
- **Final classification**:
  - E1 → `[LIKELY] TRUE_ALGORITHM_MISASSEMBLY` (first-appearance scope: M6B-2 `src/graph/build.rs` exclusive k-mer coverage change in `walk_linear_extension`; exact internal decision not causally traced)
  - E2 → `VERIFIED_BIOLOGICAL_SV` (real 297 bp D inversion shared with SPAdes/Shovill/SKESAH and present in raw reads; `contig_95` bases 4–19,663 exact substring of SPAdes NODE_1 reverse complement; coexisting reference orientation; M6B-3 outer RDE only exposed the inverted-D contig)
  - E3 → `VERIFIED_REF_OR_PLASMID_ARTIFACT` (duplicate circular reference plasmids; shared by all mature assemblers)
  - E4 → `VERIFIED_BIOLOGICAL_SV` (899 bp insertion; shared exact insertion in SPAdes/Shovill; raw junctions/insert supported)

---

## 6. Competitor cross-check at exact reference coordinates

| Event / locus | SPAdes 4.2.0 | Shovill 1.1.0 | SKESA 2.5.1 |
|---|---|---|---|
| **E1** `NZ_CP008797.1:3.25–3.27Mb ↔ 3.95–4.04Mb` | `NODE_34` 3,247,732–3,305,725 and `NODE_7` 3,913,098–4,105,423; contiguous/collinear, **no E1 relocation** | `contig00007` 3,247,698–3,466,937 and `contig00010` 3,913,098–4,105,662; **no E1 relocation** | `Contig_202` 3,247,810–3,305,647 and `Contig_59` 3,913,119–4,130,150; **no E1 relocation** |
| **E2** `NZ_CP008797.1:1,438,242–1,457,890` | `NODE_1` forward 1,143,313–1,457,593 + inverted 297 bp D + 1,457,891–1,464,413; QUAST local gap/unplaced 297 bp tract; contains reverse-complement of E2_ASM_J50 at ~pos 31,4104 | `contig00004` same forward split + inverted 297 bp D + 1,457,891–1,464,286; contains reverse-complement of E2_ASM_J50 | `Contig_141` 1,291,805–1,457,593 + inverted 297 bp D + 1,457,891–1,464,176; contains forward match to E2_ASM_J50 |
| **E3** `NZ_CP014100.1` / `NZ_CP014101.1` 8.4 kb plasmid | `NODE_161` 8,464 bp: CP014101:2,033–4,107 + CP014100:1–6,388; 2,032 bp overlap; **same E3 translocation** | `contig00163` 8,490 bp: CP014100:1–6,436 + CP014101:2,033–4,085; 2,032 bp overlap; **same E3 translocation** | `Contig_5_88.8419_Circ` 8,423 bp: CP014101:1–6,697 + CP014100:2,033–3,758; 2,032 bp overlap; **same E3 translocation** |
| **E4** `NZ_CP008827.1:2,266,569–2,269,127` | `NODE_124` 1,071 bp contains **exact identical 899 bp insert**, flanks 2,266,605–2,266,681 / 2,266,677–2,266,771; QUAST warning down-ranks (not counted as local) | `contig00086` 1,139 bp contains **exact identical 899 bp insert**, flanks 2,266,571–2,266,681 / 2,266,677–2,266,805; QUAST 0/0 | fragmented at locus (`Contig_31` ends 2,266,660; `Contig_126` 2,266,677–2,266,892; `Contig_52` starts 2,266,915); no full insert contig; 0/0 |

Competitor observations strengthen E1 (3/3 collinear refutes relocation), E3 (3/3 share artifact), and E4 (SPAdes + Shovill carry identical 899 bp insertion sequence, proving biological sequence rather than fastBact-only artifact). For E2, all 3 competitors contain the same underlying 297 bp D inversion at `1,457,594–1,457,890` and their contigs match the reverse complement of all `E2_ASM_J50` probes; QUAST labels competitor contigs a 297 bp local gap/unplaced tract, while fastBact `contig_95` spans the same inverted-D allele on the complementary strand without the downstream Q flank and is therefore labelled extensive inversion. Raw reads independently verify the inverted-D junction (22 fragments) and reference-order junction (11 fragments).

---

## 7. Limitations and reproducibility

1. **Short-read reach limits on E1**: the resolving repeat is 601 bp, longer than the 150 bp reads; no single fragment crosses both unique flanks. E1 is therefore resolved by exact allele-specific 50-mer probes + QNAME-verified orientation-consistent paired-end phasing (left↔A, right↔B, 0 cross-flank pairs) plus 3/3 competitor collinearity, not by a direct unique cross-locus 50-mer (none exists). This is why E1 is graded `[LIKELY] TRUE_ALGORITHM_MISASSEMBLY` with the exact M6B-2 `build.rs` internal decision left for causal trace/replay.
2. **Coexisting alleles at E2 and E4**: raw reads contain both the assembly junction and a reference-order junction at ~2:1 (E2) and ~75:25 (E4). These are recorded transparently; they reflect biological/heterogeneous structural variation or mixed orientation rather than an algorithm-fabricated sequence. E2's underlying 297 bp D inversion is shared by all 3 archived mature assemblers and raw reads; `contig_95` bases 4–19,663 are an exact substring of the reverse-complement strand of SPAdes `NODE_1` (only a 3 bp microhomology prefix differs). E4's exact 899 bp insert is independently present in SPAdes and Shovill.
3. **QUAST reference/evaluator effects**: E3 is a reference duplicate-plasmid artifact; E4's local call is sensitive to contig length/alignment fraction (the same 899 bp insertion in shorter SPAdes/Shovill contigs is down-ranked by QUAST).
4. **No source edits / no recompilation**: all results are from archived binaries, archived competitor runs, and read-only FASTA/QUAST/FASTQ processing; `main` (`23e60aaf`) and frozen `exspander.rs`/`mapper.rs` hashes verified unchanged. M5 held-out set untouched (`0/32`). **Partition discrepancy:** all compute jobs ran on `qcpu_18i` as explicitly instructed by the M6B-4 worker brief (8 CPUs / 16 GiB), while repository `AGENTS.md` normally specifies `qfree` for assembly/QUAST; recorded here per policy.
5. **Reproducibility**: bisection script `m6b4_forensics/scratch/m6b4_bisect_run.sbatch`; probe generator `m6b4_forensics/scratch/gen_probes.py`; final scanner `m6b4_forensics/scratch/probe_scan_v2.cpp` (job `3557587`; QNAME-checked, orientation-consistent); deliverables builder `m6b4_forensics/scratch/build_deliverables.py`. Slurm accounting: `M6B4_FORENSICS_SLURM_ACCOUNTING.tsv` (9 jobs, **0.666667 CPU-h <= 10.0**; 3 failed preflight jobs with zero assembly/QUAST included).

---

## 8. Deliverables

- `M6B4_FORENSICS_BISECT.tsv`
- `M6B4_FORENSICS_BREAKPOINT_LEDGER.tsv`
- `M6B4_FORENSICS_REPORT.md` (this file)
- `M6B4_FORENSICS_SLURM_ACCOUNTING.tsv`

**Final disposition:** **`M6B4_FORENSICS_COMPLETE_ONE_LIKELY_TRUE_REGRESSION_E1_M6B2_BUILD_RS`** — E3 is a verified reference/plasmid artifact; E2 and E4 are verified biological SVs; E1 is a `[LIKELY] TRUE_ALGORITHM_MISASSEMBLY` first appearing in the M6B-2 lineage (`build.rs` exclusive k-mer coverage scope; exact internal decision not causally traced under read-only/no-recompilation constraint). Release prep is **not cleared** until E1 is addressed by a single-variable fix/guard in the M6B-2 coverage/compaction path; no M6B-3 outer-RDE defect was demonstrated.
