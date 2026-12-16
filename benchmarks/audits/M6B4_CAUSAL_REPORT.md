# M6B-4-Causal — Read-Only Causal Tracing for SRR1501128 E1 + E2 Full-Length Verification + BAM QNAME/Geometry Forensics

- **Task**: `M6B-4-Causal` (read-only causal tracing of the M6B-4 E1/E2 events on `SRR1501128`)
- **Date**: 2026-12-15
- **Guardrails observed**: **ZERO Rust source modifications**, **ZERO recompilation** (`cargo build`/`cargo test` not run); `main` (`23e60aaf`), `src/resolve/exspander.rs`, `src/resolve/mapper.rs`, and the 16-strain / 32-group M5 held-out set untouched (`0/32`). All fastBact runs, `minimap2 -ax sr` + `samtools` alignments, and analysis Python jobs ran on Slurm `qcpu_18i` (8 CPUs / 16 GiB, 4 CPUs for lightweight jobs). The login node was used only for scripts, small TSV/markdown assembly, and checking job status.
- **Frozen binaries used**:
  - M6B-1 `a5e35be33f8e38f5f105548c7d3e65c8c6a66739ff1fdd80f6f93825b353f205` (HEAD `416beab5`)
  - M6B-2 `4ff5bd55a67def9d4dfd7ac8c735bd51f06fcdd9a1c6cffe3d163d77f8c7409d` (HEAD `1fc51892`)
  - M6B-3 `edaab15e2e9274d013c5c31a9ae8410f5fc8099dec23c742abf2e7335653c43c` (HEAD `768a6c2d`, used only for E2 M6B-2 vs M6B-3 local graph diff)
- **Compute budget**: **0.968889 allocated CPU-hours** across 12 jobs (including 4 failed preflight/script retries) on `qcpu_18i`; cap **≤ 3.0 CPU-hours** (headroom 2.031111). Max single-job wall time 106 s (cap ≤ 30 min/job). Full job ledger: `M6B4_CAUSAL_SLURM_ACCOUNTING.tsv`.

---

## 1. Executive conclusions

### 1.1 E1 (`contig_8` / M6B-2 `contig_5`, 101,171 bp) — causal trace

1. **First stage that produces the chimeric join `Left_A + Repeat_A + Shared_254bp + Right_B` as a contiguous unitig: `stage_05_exspander`.** In M6B-2, `unitig_4521` (101,171 bp, cov 20.50) is the exact concatenation of the preceding-stage unitigs `unitig_2532` (16,554 bp) + `unitig_1571` (331 bp) + `unitig_2187` (84,540 bp) minus the two 127 bp overlaps: `16554 + 331 + 84540 − 2×127 = 101,171`. It has all 8 allele-A diagnostic SNPs, 0 allele-B hits, full Right_B, and no Right_A. No chimeric unitig exists at stages 01, 02, 04_63, or 04_127 (raw/simplified) in either M6B-1 or M6B-2.
   - Nuance: M6B-2 already has the graph **edge path** `unitig_2532+ —127→ unitig_1571+ —127→ unitig_2187+` at `stage_04_multik_127_raw/simplified`; `stage_05_exspander` resolves the repeat and post-resolution recompaction materialises it as one unitig. M6B-1 never materialises it through `stage_06_final_polished`.
2. **Preceding stage (`stage_04_multik_127_raw/simplified`, raw == simplified) differences M6B-1 vs M6B-2**:
   - **Node splitting**: M6B-1 has Left_A split into 2 disconnected overlapping nodes (`unitig_3002` 10,234 bp + `unitig_4049` 6,401 bp; 81 bp sequence overlap, 45 k-mers missing, no k-1/k graph edge), a dedicated 253 bp shared-tail node (`unitig_2579`), Right_A in 13 fragments, Right_B in 18 fragments. M6B-2 has Left_A single `unitig_2532` 16,554 bp, no dedicated shared node (shared tail absorbed into `unitig_2187` 84,540 bp), Right_A in 7 fragments (main `unitig_2394` 35,327 bp, disconnected), Right_B single `unitig_2187` 84,540 bp.
   - **Coverage**: Left_A `2532` 19.03 vs `3002` 14.09 / `4049` 4.85; Repeat_A tail `1571` 5.72 vs `1841` 5.75; Repeat_B `4477` 13.59 vs `5357` 12.71; Shared_254 `2187` 20.82 vs dedicated `2579` 6.75; Right_A main `2394` 17.63 vs fragmented 4.80–13.16; Right_B single `2187` 20.82 vs fragmented 4.61–8.94.
   - **In/out-edge topology**: M6B-1 `4049+ → 1841+ → 2579- → 2542+ → 3022- ...` through the degree-4 shared hub `2579` (neighbors `1841, 2542, 2543, 2804`); `3002` is isolated. M6B-2 `2532+ → 1571+ → 2187+`, where `1571` has neighbors `{2532, 4477, 2187}` and `2187` is terminal (in from `1571+`/`2400+`, out 0).
3. **Exact code location that must be touched to fix E1: `src/graph/build.rs`** — the M6B-2 exclusive k-mer coverage accounting in `walk_linear_extension` / `UnitigCovAcc` (`is_exclusive_kmer`, `UnitigCovAcc::push/merge/mean`, commit `754156c`; the only functional file diff `416beab..1fc5189`). Stage-1 raw topology/sequences are identical between M6B-1 and M6B-2; only `kmer_cov` differs (e.g., 32 bp fork stub `unitig_8392` 475.00 → 1.00). That coverage delta first changes topology at `stage_02_k1_simplified` via `simplify_graph_with` in `src/graph/simplify.rs` (M6B-1 18,702 tips / 16,974 units vs M6B-2 22,956 tips / 10,475 units), giving the split-vs-compacted nodes carried through `local_multik.rs` (raw == simplified at k=63/127). `exspander.rs` then deterministically resolves/compacts the already-different M6B-2 graph into the chimera; it is not where the M6B-1→M6B-2 delta was introduced, and it is frozen/prohibited. Fixing E1 requires touching the `build.rs` coverage calculation (or its `simplify.rs` Stage-2 pruning interaction), not `local_multik.rs` or `exspander.rs`.

### 1.2 E2 (`contig_95`, 19,663 bp) — full-length verification

- `contig_95[4..19,663]` (19,660 bp) is a **100% exact, mismatch-free, indel-free substring** of `rc(SPAdes NODE_1)` at 1-based target 6,513–26,172, `rc(Shovill contig00004)` at 6,386–26,045, and forward `SKESA Contig_141` at 6,276–25,935. Verified boolean all-3 = true. Preceding 3 bp in every archived competitor target is `GGT`.
- `contig_95[1..3] = AGA` = `NZ_CP008797.1:1,457,580–1,457,582`, the reference **P-side** 3 bp immediately upstream of the 11 bp microhomology `CAATTGGGGCC` (`1,457,583–1,457,593`). Archived competitors carry `GGT` = reverse complement of the reference **Q-side** 3 bp downstream (`ACC` at `1,457,902–1,457,904`) after the reverse-complement motif `GGCCCCAATTG` (`1,457,891–1,457,901`). Full-length `contig_95` vs competitor window has 2 substitutions in the 3 bp prefix and 0 indels; the 19,660 bp aligned body is 100%.
- Exact reference blocks: `contig_95[1..14] = ref 1,457,580–1,457,593`; `contig_95[15..311] = D 1,457,594–1,457,890` (297 bp forward); `contig_95[312..19,663] = rc(ref 1,438,242–1,457,593)` (19,352 bp). No Q continuation after 1,438,242.
- **M6B-2 vs M6B-3 local graph diff**: M6B-3 outer Stage-4 RDE at `stage_04_multik_63_simplified` (6,792 units vs M6B-2 6,902; 15 tips/1,138 bp deleted) prunes low-coverage dead-end stubs around the D/P boundary and recompacts the P block with 52 bp into inverted D (`unitig_107` 19,404 bp cov 19.70 vs M6B-2 `unitig_111` 19,352 bp cov 19.72 pure P block; M6B-2 small boundary nodes `3294`/`30`/`31`/`1896`/`1897`). At k=127 M6B-3 reaches full `unitig_1012`/`unitig_1008` 19,663 bp cov 19.19; M6B-2 remains fragmented (`unitig_839` 15,634 cov 5.40, `unitig_1591` 3,855 cov 5.55, `unitig_1244` 6,471 cov 5.91, plus boundary stubs). Final M6B-2 contigs `contig_111`/`contig_183`/`contig_159` vs M6B-3 `contig_95` 19,663 bp cov 19.19. Details in `M6B4_CAUSAL_E2_FULLSEQ_VERIFY.md`.

### 1.3 BAM QNAME-deduplicated + orientation/insert-size filtered physical evidence

All numbers below are strictly **unique-QNAME fragments** from primary alignments (secondary excluded; supplementary counted separately), with strict physical-pair filter = both mates primary mapped to the same target in **FR orientation**, outer span ≤ empirical p99 = **716 bp** (n = 755,435 same-contig FR pairs; all-span p99 = 716; ≤2,000 bp subset n = 755,049 p50 243, p90 437, p95 520, p99 710). Full rows: `M6B4_CAUSAL_BAM_EVIDENCE.tsv`; JSON: `m6b4_causal/analysis/bam_evidence.json`.

- **Empirical raw-PE insert size (NZ_CP008797.1 same-contig FR pairs, QNAME-dedup):** n=755,435; median **243 bp**; p90 **438**; p95 **521**; p99 **716**; p99.9 **1,062**; min 28; max 4,701,625 (rare multimapping/chimeric outliers; 1,005 pairs >1,000 bp). Distribution subset ≤2,000 bp: n=755,049, median 243, p95 520, p99 710.
- **Do PE fragments span the 601 bp repeat?** **No** for canonical strict pairs: strict proper FR fragments (≤716 bp) whose outer span covers all of `Repeat_A` (`3,267,548–3,268,148`, 601 bp) = **0**; `Repeat_B` (`4,036,920–4,037,520`) = **0** (all-span incl. long-tail outliers >716: 43 and 51 unique QNAMEs respectively, all >cutoff). The median insert 243 / p95 521 / p99 716 cannot bridge a 601 bp repeat with 150 bp reads.
- **Do PE fragments span the 254 bp shared tail?** **Yes, a minority:** strict proper FR fragments with outer span covering all of `Shared_254_A` (`3,267,894–3,268,148`, 254 bp) = **12**; `Shared_254_B` (`4,036,919–4,037,173`) = **13** (all-FR counts 55/65 including >716 bp outliers). On `contig_8` BAM: **0** strict FR fragments span the 601 bp repeat interval and **24** span the 254 bp shared-tail interval; **43** unique-QNAME proper FR fragments cross the chimeric repeat-end junction 16,884 (junction sequence itself is identical to the reference right-local junction in the last 25/253 bp, so this is junction-sequence support, not allele-A linkage evidence).
- **E1 two-copy phasing support (reference BAM, strict FR ≤716):** 8 unique-QNAME fragments link a left-unique anchor to Repeat_A and support **allele A** (0 support allele B); 12 link a right-unique anchor to Repeat_B and support **allele B** (0 support allele A). SNP-window fragment support: Repeat_A windows 89 A vs 2 B (91 fragments); Repeat_B windows 86 B vs 5 A (91 fragments); read records 339 A vs 6 B at A locus, 289 B vs 11 A at B locus. **Cross-locus pairs:** 0 proper FR cross-locus pairs; 4 unique QNAMEs total have one mate in the left repeat window and one in the right repeat window, all **non-FR (same-strand FF/RR)** with TLEN ~768.9–769.8 kb and mapq 0–60 (3 in the local phasing fetch, 4 in global pass): repeat-contained ambiguous pairs, not proper physical bridges; consistent with no biological cross-locus join.
- **E2 inversion/reference proper-pair support:** Reference `NZ_CP008797.1` E2 window 1,437,000–1,466,000: 5,030 unique-QNAME fragments; 4,332 same-contig FR pairs (4,299 ≤716); **31** strict proper FR unique QNAMEs cross the reference D→Q junction at 1-based 1,457,890|1,457,891 (32 all-FR; 13/15 cross P→D 1,457,593|1,457,594); 251 non-FR pairs in E2 window; 40 unique QNAMEs with supplementary alignment in E2 window; 99 primary/supplementary read records with ≥10 bp soft clip near the breakpoints. On `contig_95` BAM: 3,313 unique-QNAME fragments mapped, 2,794 FR pairs (2,768 ≤716), **31** strict proper FR fragments spanning the inverted-D junction at contig_95 311|312 (32 all), 3 strict FR fragments spanning the full 297 bp D tract. Both reference-order and inverted-D junctions are physically represented in proper pairs (mixed allele/heterogeneous locus), and the inverted-D junction sequence is not fastBact-specific.
- **`M6B4_FORENSICS` record-count errata (same QNAME-dedup standard):** M6B4_FORENSICS `read_end_hits` are raw read-end records (up to 2 per QNAME); `fragment_hits` are QNAME-dedup exact-probe fragments before alignment/proper-pair/insert filter; `pe_matrix` `pairs_any_mate` is mirrored/symmetric and counts paired category records, while `fragment_both_pairs` counts QNAMEs containing both categories anywhere (same or opposite mate) and is not independent spanning evidence. BAM deduplicated comparison in `M6B4_CAUSAL_BAM_EVIDENCE.tsv` (`M6B4_FORENSICS_errata_category` and `_pair` sections). Representative category errata (M6B4 read-end records / M6B4 QNAME-probe fragments → BAM any-primary unique QNAMEs / BAM strict proper-FR ≤716):
  - E1_ASM_J50: 32 / 28 → 92 / 76
  - E1_LEFT_FLANK: 90 / 58 → 78 / 68
  - E1_QUAST_SPLIT_50: 37 / 29 → 60 / 53
  - E1_RIGHT_FLANK: 104 / 66 → 86 / 78
  - E1_SNP_A: 95 / 68 → 172 / 139
  - E1_SNP_B: 81 / 65 → 96 / 85
  - E2_ASM_J50: 24 / 22 → 56 / 36
  - E2_REF_J50: 12 / 11 → 71 / 54
  - E2_SHARED_L: 77 / 54 → 68 / 40
  - E2_ASM_R: 84 / 59 → 80 / 61
  - E2_REF_R: 116 / 81 → 89 / 69
  - E2_ASM_J50__E2_REF_R pair: M6B4 orientation-consistent 0 / any-mate 3 / fragment-both 3 → BAM strict proper-FR unique-QNAME pairs 0; E2_ASM_J50__E2_SHARED_L: 11/11/16 → 23; E2_REF_J50__E2_REF_R: 5/5/8 → 31; E2_ASM_J50__E2_ASM_R: 6/6/12 → 21; E2_SHARED_L__E2_ASM_R: 14/16/16 → 20. (BAM counts are alignment-interval approximations of probe loci, not exact-probe re-scans; differences reflect detector + proper-pair/insert filtering and dedup standard.)

---

## 2. Deliverables index

All in `benchmarks/audits/`:

1. `M6B4_CAUSAL_E1_STAGE_TRACE.md` — full stage-by-stage trace, element definitions, three answers, code-location analysis.
2. `M6B4_CAUSAL_E1_GRAPH_DIFF.tsv` — 890 rows (8 stages × 2 arms × 6 elements, significant unitigs; lengths, coverage, SNP allele hits, element bp/coords, inferred in/out edge topology).
3. `M6B4_CAUSAL_E2_FULLSEQ_VERIFY.md` — exact base-level verification vs reference/competitors, P/Q `AGA`/`GGT` microhomology verification, M6B-2 vs M6B-3 local graph diff.
4. `M6B4_CAUSAL_BAM_EVIDENCE.tsv` — 166 rows: global BAM stats, insert distribution, interval spanning, E1 phasing, E2 ref/contig support, M6B4_FORENSICS errata tables.
5. `M6B4_CAUSAL_REPORT.md` — this report.
6. `M6B4_CAUSAL_SLURM_ACCOUNTING.tsv` — complete job ledger, exact allocated CPU-hours.

Supporting raw artifacts (not in reports): `m6b4_causal/stages/{M6B1,M6B2,M6B3}/`, `runs/`, `bam/` (`ref.sorted.bam(.bai)`, `e1e2.sorted.bam(.bai)`), `analysis/` (`e1_local_unitigs.tsv`, `e1_local_edges.tsv`, `e2_verify.json`, `e2_local_unitigs.tsv`, `bam_evidence.json`), `scratch/` scripts (`e1_analyze.py`, `e2_verify.py`, `bam_evidence.py`, sbatch files).

## 3. Limitations / caveats

- `--dump-stages` FASTA contains only active unitig sequences, lengths, coverage and circular flag; it does not record original node IDs or `GraphEdge.support`. Stage-framework in/out topology in the TSV is exact sequence-end overlap topology at the stage k (k and k−1 overlaps, both strands), which recovers the observed paths; edge support values cannot be recovered from the FASTA dump and are not claimed.
- The E1 "first chimeric join" distinction is explicit: graph edge path exists at `stage_04_multik_127_raw/simplified` (M6B-2), while the first contiguous chimeric unitig is emitted at `stage_05_exspander`.
- Raw-PE insert-size distribution was computed from BAM outer aligned spans of all same-contig FR primary pairs; it includes repeat-multimapped long-tail outliers up to 4.7 Mb (1,005 pairs >1,000 bp; 0.13%). The strict filter uses the empirical p99 = 716 bp; both all-pair and ≤716 counts are reported. This raw library median (243 bp) differs from fastBact's reported post-ingest mapped-pair median (328 bp), which reflects fastBact's ingest/merged-read handling and differs methodologically.
- BAM category-errata counts are alignment-interval proxies for the M6B4_FORENSICS exact-probe categories (primary alignment overlap of probe loci), not an exact re-scan of probe strings; exact-probe fragment counts from M6B4_FORENSICS remain the right source for exact sequence-probe hits, while BAM counts enforce QNAME dedup + proper/orientation/insert filtering.
- E1 two-copy phasing from BAM is limited by the 601 bp repeat > insert distribution; no strict proper fragment spans the entire 601 bp repeat. Allele phasing support is from flank-anchored mates crossing into the repeat and SNP-window calls; the 4 cross-locus repeat-window QNAME pairs are non-FR/same-strand and are reported transparently, not counted as physical support.
