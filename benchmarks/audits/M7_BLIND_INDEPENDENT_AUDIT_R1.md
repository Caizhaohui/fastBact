**AMEND_REQUIRED — M7-B Repair 1. Release disposition: HOLD.** The raw-evidence integrity checks passed, but the job-ID crosswalk still has a systematic field error, so G8 remains open. G2 independently mandates HOLD under Protocol v1.1. Its raw paired layer **FAILS** on both QUAST channels, and its net algorithm veto layer **PASSES**. [Protocol v1.1](benchmarks/audits/M7_BLIND_EVALUATION_PROTOCOL.md:287)

## P0 / P1 / P2 findings

| Finding | Verdict | Evidence |
|---|---|---|
| **P0 — Raw-evidence integrity** | **Closed** | All 561 manifest paths were unique and present, and all recorded byte sizes matched. I independently verified the refreshed `RE0463` digest, the manifest and protocol digests, and hashes and contents for 30 sampled groups across all five arms. The sample covered both QUAST channels, `/usr/bin/time -v`, header snapshots, and execution logs. I also checked the G2 QUAST evidence and queried the indexed BAMs at the reported breakpoints. [Manifest](benchmarks/audits/M7_RAW_EVIDENCE_MANIFEST.tsv:464) · [Refresh receipt](benchmarks/audits/M7_BLIND_RE0463_REFRESH_RECEIPT.txt:5) |
| **P1-1 — Job-ID crosswalk** | **Open** | All 80 matrix, accounting, and log identities reconcile, including the five task-15 IDs that equal their array masters. However, `done_marker_job_token` contains the **binary SHA-256 in all 16 Shovill rows**. For `SRR1501122`, the matrix’s recorded marker contains `3558987_1` in its second field, while the crosswalk takes the hash from its third field. Correct the Shovill field extraction and rerun deterministic validation on the marker tokens. The raw markers were outside the manifest-listed scope of this audit. [Crosswalk](benchmarks/audits/M7_BLIND_JOBID_MAP.tsv:51) · [Matrix](benchmarks/audits/M7_BLIND_COMPARATIVE_MATRIX.tsv:51) · [Luna check](benchmarks/audits/M7_BLIND_LUNA_CHECK_R1.txt:7) |
| **P1-2 — F23 Path B disclosures** | **Closed** | The standing disclosure and all six additional disclosures match Protocol §7 in the final report, G2 adjudication, companion, and every row of all five in-scope TSVs. [Protocol §7](benchmarks/audits/M7_BLIND_EVALUATION_PROTOCOL.md:313) · [Companion](benchmarks/audits/M7_BLIND_PATH_B_DISCLOSURES.md:7) |
| **P1-3 — Paired extrema and dominance** | **Closed** | Recomputed all 120 paired summaries, including separate difference and ratio extrema, valid denominators, win/tie/loss counts, and bootstrap intervals. All 100 panel medians and 40 ordered dominance rows reproduced. No arm dominates another on either channel. [Paired statistics](benchmarks/audits/M7_BLIND_PAIRED_STATISTICS.tsv) |
| **P2 — Final-report values** | **Closed** | Shovill has **10 extensive / 7 local** calls on each channel. The primary fastBact-off versus SKESA median mismatch ratio is **0.8235 across 11 defined ratios**. The gate inputs and total Slurm charge of **105.6533 CPU-hours** also reproduced. [Final report](benchmarks/audits/M7_BLIND_FINAL_REPORT.md:74) · [Slurm accounting](benchmarks/audits/M7_BLIND_SLURM_ACCOUNTING.tsv) |

## Protocol v1.1 gate verdicts

| Gate | Verdict | Basis |
|---|---|---|
| G0 — Panel integrity and touch-once | **PASS on the recorded evidence** | Frozen panel identifiers, input MD5 records, and reference bindings reconcile. Accounting retains 80 assembly attempts, the preflight aborts, and the SPAdes QUAST-only recovery. |
| G1 — Primary completeness | **PASS** | 16/16 fastBact-off groups completed with both QUAST reports. |
| G2 — Structural accuracy | **FAIL → HOLD** | FastBact-off has **1** raw local call versus SKESA’s **0** at both 500 and 200 bp. The extensive-call comparison passes on both channels. The net algorithm veto separately **PASSES**. |
| G3 — Resources | **PASS** | FastBact-off maximum wall time was **519 s** and peak RSS was **1.663 GiB**. |
| G4 — Dominance | **PASS** | No comparator dominates fastBact-off, with **16/16** valid pairs per comparator. |
| G5 — Base accuracy | **PASS** | Primary median mismatches and indels per 100 kbp were **0.020** and **0.010**, both within the v1.1 limits. |
| G6 — Completeness floor | **PASS** | Median genome fraction was **98.1815%**, with a **0.4480 percentage-point** median paired deficit versus Shovill, the best comparator. |
| G7 — Secondary transparency | **PASS** | All 16 auto outcomes and both QUAST channels are reported, with auto/off deltas and structural calls disclosed. |
| G8 — Independent review and validation | **NOT_VERIFIED** | The raw-evidence check passed. The open P1-1 finding prevents acceptance of Repair 1. |

The G2 BAM spot checks reproduced **168 and 122** qualifying fragments across the two SRR1501122 insertion junctions and **391** across the SRR2821773 circular-origin junction. Raw QUAST coordinates show the insertion locus in SPAdes and Shovill and the origin event in all three competitors. This supports the biological-variant and reference-artifact adjudications, with zero fastBact-unique calls triggering the net veto. [G2 adjudication](benchmarks/audits/M7_BLIND_G2_ADJUDICATION.md:18)

The audit used only the named core reports and exact manifest paths for the raw spot checks. Whole-file FASTQ and large-BAM digests were outside the independent spot check.