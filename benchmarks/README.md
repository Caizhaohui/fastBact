# fastBact Benchmark Artifacts (Sanitized Public Package)

This directory contains sanitized, reproducible benchmark artifacts for fastBact `v0.2.0`/`v0.2.1` release evaluations. It is a **public evidence package**, not raw sequencing data. It contains no FASTQ, BAM, or GFA data files, no absolute cluster filesystem paths, no usernames, and no internal AI agent logs.

Raw HPC audit files remain immutable under the benchmark data archive; the public files here are bound to them by SHA-256 and relative archive path in [`audits/SHA256_BINDINGS.tsv`](audits/SHA256_BINDINGS.tsv).

## Important scope notes

- **M7 is a completed evaluation**, not an unopened blind panel. The 16-strain / 80-group M7 panel completed on 2026-12-16 with all 80 groups terminal (`COMPLETED`). It was frozen and touch-once at execution time; results are now public.
- **`0` fastBact-unique misassemblies on the M7 panel is not a `0%` universal misassembly-rate claim.** The M7 raw paired-layer `G2` gate failed (`fastBact --read-correction off` local call `1` on `SRR1501122` vs SKESA `0`) and was waived with explicit disclosure after adjudication (`VERIFIED_BIOLOGICAL_SV`); net algorithm veto was `PASS` (`0` fastBact-unique). `PRCA-v2` contains one `[LIKELY] TRUE_ALGORITHM_MISASSEMBLY` E1 event on `SRR1501128 contig_8`. See [`results/STRUCTURAL_CALLS_RAW_VS_ADJUDICATED.tsv`](results/STRUCTURAL_CALLS_RAW_VS_ADJUDICATED.tsv).
- **PRCA-v2 panel (`POOLED27`, n=27 accessions, 25 unique BioSamples)**: two pairs share BioSamples — `SAMN01096315` (`SRR530851`, `SRR587217`) and `SAMN03996258` (`SRR2823715`, `SRR2823716`). These shared-BioSample notes are recorded in [`manifests/PRCA_V2_POOLED27_MANIFEST.tsv`](manifests/PRCA_V2_POOLED27_MANIFEST.tsv).
- **`ERR351267` heterologous reference**: unfiltered alignment coverage `92.851%`; the prior claim that unfiltered coverage decreased is retracted. `ERR351267` is excluded from `POOLED26` structural aggregation but retained in `POOLED27` with a note in the manifest and results.
- **Unicycler comparison scope (`n=13`)**: Unicycler `0.5.1` comparisons are strictly limited to the historical B4 subset (`n=13`); they are not a 27-strain comparison.
- **PRCA-v2 compute accounting**: `10.7931` newly incurred CPU-hours vs `19.2533` cumulative CPU-hours including reused M6B-3 runs.
- **Determinism scope**: `DETERMINISM_PASS` (2/2 bit-identical `contigs.fa` and `assembly_graph.gfa`) applies to `SRR498276` and `SRR1284629` only; not extrapolated to the other 25 PRCA-v2 accessions.
- **Per-isolate 500/200 channel availability**: the M7 per-isolate matrix carries full 500 and 200 channel metrics for all 5 arms. The frozen PRCA-v2 derived tables tabulate 200-channel per-isolate metrics for the fastBact arm (`results/PRCA_V2_FASTBACT_PER_ISOLATE_500_200.tsv`); competitor PRCA-v2 per-isolate tables are 500-channel (`results/PRCA_V2_COMPARATIVE_MATRIX.tsv`), and no competitor 200-channel per-isolate TSV was produced by PRCA-v2.
- **Known limitations / M10 research (`FB-V020-04`, `FB-V020-05`)**: (a) the repeat-resolution loop/re-entrancy contract (`F9(b)` vs `T34`) remains unresolved (`F23_ALGORITHM_CONTRACT_BLOCKED`; `C0-02R NOT ACCEPTED`); `M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED`; the conservative resolver is unchanged and E1 / M7 G2 structural residuals remain M10 research topics; (b) evaluation scope limits (single major panel families; heterologous `ERR351267`; historical Unicycler `n=13`; M7 G8 auxiliary-table formatting flaw) are documented limitations, not release-engineering fixes.

## Directory map

| Path | Contents |
|---|---|
| `protocols/` | Frozen M7 protocol v1.1 + amendment, PRCA benchmark plan/preflight, and `M9A_README_CLAIM_EVIDENCE_MATRIX.tsv` linking every README claim to public TSVs |
| `manifests/` | `PRCA_V2_POOLED27_MANIFEST.tsv` (27 accessions + BioSample/heterologous notes), `M7_PANEL_16_MANIFEST.tsv` (16 strains), `M7_RUN_80_MANIFEST.tsv` (80 runs) |
| `results/` | Per-isolate 500/200 matrices (`M7_COMPARATIVE_MATRIX_500_200.tsv`, `PRCA_V2_FASTBACT_PER_ISOLATE_500_200.tsv`, `PRCA_V2_COMPARATIVE_MATRIX.tsv`), paired statistics (`M7_PAIRED_STATISTICS.tsv`, `PRCA_V2_PAIRED_STATISTICS.tsv`), per-isolate paired rows, Pareto frontier, panel medians, failure/regression audit, Slurm accounting, and `STRUCTURAL_CALLS_RAW_VS_ADJUDICATED.tsv` |
| `audits/` | Frozen audit reports and disclosures (PRCA-v2 acceptance/competitiveness/failure/determinism, M6B-4 forensics/causal, M7 final reports/G2 adjudication/Path B disclosures/final release decision, SHA-256 bindings) |
| `scripts/` | Public verification/aggregation scripts (`verify_checksums.py`, `summarize_public_results.py`) |

## Mandatory F23 Path B disclosures

### Standing disclosure (verbatim)

> The repeat-resolution loop/re-entrancy contract (`F9(b)` versus `T34`) remains formally unresolved (`F23_ALGORITHM_CONTRACT_BLOCKED`; `C0-02R NOT ACCEPTED`). The M5 repeat-resolution optimization line was closed NO-GO on 2026-12-10 with zero validated production admissions and real-data witness feasibility untested. The frozen conservative resolver is unchanged.

### Additional required disclosures

- **`F23_ALGORITHM_CONTRACT_BLOCKED`**: standing release blocker; unchanged by v0.2.1 or M7 results.
- **`C0-02R NOT ACCEPTED`**: unchanged.
- **`M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED`** (2026-12-10): M5 line terminal; no production integration; real-data recoverability unknown; real-data witness feasibility untested; `0` validated production admissions.
- **`--read-correction off` frozen default policy**: primary release-gate arm; `auto` optional/secondary and never silently substituted.
- **`SRR1501128` E1 single-strain case**: known single-strain structural event on `POOLED26` under M6B-3 (`edaab15e`); `M6B-4-Causal` is `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (2026-12-15), with E1 Attribution/Flank Phasing (`5 B vs 0 A`) and E2 local-junction limits as authorized limitations.
- **M7 `G2` raw paired layer**: raw paired-layer local misassemblies `1` (`SRR1501122` `contig_181`, 886 bp biological insertion, 168/122 QNAME-deduplicated strict FR pairs) vs SKESA `0`; net algorithm veto `PASS` (`0` fastBact-unique); waiver recorded in [`audits/M7_FINAL_RELEASE_DECISION.md`](audits/M7_FINAL_RELEASE_DECISION.md).
- **M7 `G8`**: 16-row Shovill `done_marker_job_token` auxiliary-table formatting defect in the raw audit crosswalk; logged as an authorized limitation without Repair 2; audited artifacts immutable.
- **Path B disposition**: frozen baseline released with explicit authorized limitations; no claim that F23/C0-02R are resolved, no claim of zero real-misassembly rate for all data, and no extrapolation beyond the evaluated M7/PRCA-v2 panels.

Full verbatim disclosure companion: [`audits/M7_BLIND_PATH_B_DISCLOSURES.md`](audits/M7_BLIND_PATH_B_DISCLOSURES.md).

## Verify the package

```bash
python3 benchmarks/scripts/verify_checksums.py
python3 benchmarks/scripts/summarize_public_results.py
```

`verify_checksums.py` verifies each public file's SHA-256 against `audits/SHA256_BINDINGS.tsv`, checks that no absolute cluster path or username leaks remain, and confirms no FASTQ/BAM/GFA files are present. `summarize_public_results.py` recomputes key M7/PRCA-v2 medians from the public per-isolate matrices and checks them against the published README/report values.
