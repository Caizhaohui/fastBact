# M7-B G2 Structural Call Adjudication — Read-Only Coordinate + Competitor + BAM Forensics

- **Task**: M7-B Part 2, blind 16-strain / 80-group evaluation
- **Protocol**: `M7_BLIND_EVALUATION_PROTOCOL.md` v1.1, SHA-256 `68cd5c5de5757c59db94a5504cd4488b2f280ad37883657c613a5449e0765348`
- **Raw call layer source**: `reports/m7_blind/M7_BLIND_COMPARATIVE_MATRIX.tsv` (QUAST v5.2.0 dual-channel, `--min-contig 500` primary and `--min-contig 200` secondary)
- **Scope**: All non-zero raw structural calls of `fastBact --read-correction off`; both channels retained and disclosed. There were **4 raw call rows** (2 distinct genomic events, each present at both 500 and 200 channels). Therefore the `0_RAW_CALLS` branch does not apply; full read-only adjudication was executed.
- **Forensics resource use**: Slurm array `3559331` on `qcpu_18i`, elements `3559331_0` (SRR1501122) and `3559331_1` (SRR2821773), `--cpus-per-task=8 --mem=16G --time=00:30:00`, elapsed 115 s and 162 s, **0.6156 allocated CPU-h**, both `COMPLETED` (total M7 allocated CPU-h including all attempts/postprocess/forensics = **105.6533 / 200.0**). No assembly was run and no inputs were modified.

## 1. Raw fastBact-off structural call inventory

| Call ID | Isolate | Contig | Channels | Extensive | Local | QUAST coordinate statement |
|---|---|---|---:|---:|---:|---|
| G2C1 | SRR1501122 | `contig_181` (5,912 bp) | 500 & 200 | 0 | 1 | Local gap: `NZ_CP008790.1:163641-168540` (contig 4900→1, 100.00%) + `886` unaligned contig bases `4901-5786` + `NZ_CP008790.1:163515-163640` (contig 5912→5787, 100.00%); inconsistency `-886` |
| G2C2 | SRR2821773 | `contig_11` (118,794 bp) | 500 & 200 | 1 | 0 | Extensive relocation: ref `NZ_CP014030.2:26671-64919` (contig 38249→1, 99.62%) joined to ref `NZ_CP014030.2:4646984-4727498` (contig 118794→38250, 99.94%); internal overlap `26,909 bp`; inconsistency `-4,700,828` |

All other 14 `fastBact --read-correction off` isolates had 0 extensive and 0 local QUAST misassemblies at both channels. No misassembly value was `NA`. `fastBact --read-correction auto` had the same 2 events (SRR1501122 local 1, SRR2821773 extensive 1, both channels), also disclosed.

## 2. Coordinate and competitor check

Source table: `m7_blind/g2_forensics/G2_COMPETITOR_COORDINATE_CHECK.tsv` (parsed directly from QUAST `report.tsv` and `contigs_reports/*` for all 5 arms × 2 isolates × 2 channels).

### 2.1 SRR1501122 (plasmid `NZ_CP008790.1` locus 163,515–168,540)

| Arm | Channel 500 ext / local | Channel 200 ext / local | Coordinate observation |
|---|---:|---:|---|
| `fastBact off` | 0 / 1 | 0 / 1 | `contig_181`: identical 886 bp gap between ref `163640|163641` flanks, inconsistency `-886` |
| `fastBact auto` | 0 / 1 | 0 / 1 | `contig_165`: identical 886 bp gap at same `NZ_CP008790.1` locus |
| `SPAdes 4.2.0` | 0 / 2 | 2 / 2 | `NODE_87_length_5813_cov_97.156381`: same gap at ref `163564-163640` / `163641-168490`, 886 unaligned bases, inconsistency `-886` (plus unrelated 200-channel short-contig calls and other local calls) |
| `Shovill 1.1.0` | 1 / 2 | 1 / 2 | `contig00068`: same gap at ref `163514/163640` / `163641-168540`, 886 unaligned bases, inconsistency `-886` (plus unrelated extensive relocation `contig00049` ref `NZ_CP008791.1:192903-205586` vs `98605-100890`) |
| `SKESA 2.5.1` | 0 / 0 | 0 / 0 | `Contig_70_128.515` maps a single block `163641-168412` (contig 885-5656); QUAST does not make a two-alignment local call; the SKESA assembly does not bridge the insertion the same way |

**Competitor conclusion**: The 886 bp event is shared by `fastBact off`, `fastBact auto`, `SPAdes 4.2.0`, and `Shovill 1.1.0` at the same reference plasmid boundary; it is **not fastBact-unique**.

### 2.2 SRR2821773 (circular chromosome `NZ_CP014030.2`, 4,727,498 bp)

| Arm | Channel 500 ext / local | Channel 200 ext / local | Coordinate observation |
|---|---:|---:|---|
| `fastBact off` | 1 / 0 | 1 / 0 | `contig_11` junction `38249|38250`: ref `26671-64919` (−) to `4646984-4727498` (−), overlap `26,909 bp`, inconsistency `-4,700,828` |
| `fastBact auto` | 1 / 0 | 1 / 0 | `contig_11`: identical relocation and same `26,909 bp` overlap |
| `SPAdes 4.2.0` | 1 / 0 | 1 / 0 | `NODE_3_length_460043_cov_108.776370`: relocation between contig `141374|141375`; ref `4559246-4700619` to ref `1-318597`; same `26,909 bp` internal overlap; inconsistency `-4,700,619` |
| `Shovill 1.1.0` | 1 / 0 | 1 / 0 | `contig00003`: relocation between contig `169624|169625`; ref `4530996-4700619` to ref `1-318609`; same `26,909 bp` overlap; inconsistency `-4,700,619` |
| `SKESA 2.5.1` | 1 / 0 | 1 / 0 | `Contig_20_193.717`: relocation between contig `141648|141649`; ref `4558972-4700619` to ref `1-318557`; same `26,909 bp` overlap; inconsistency `-4,700,619` |

**Competitor conclusion**: All three competitors and both fastBact arms carry the **same** relocation/overlap at the circular-chromosome origin/terminal repeat of `NZ_CP014030.2`; the fastBact call differs only slightly in the exact contig split coordinate due to the 26,909 bp terminal repeat. It is **not fastBact-unique**.

## 3. QNAME-dedup / orientation / insert-size filtered BAM forensics

Implementation: `m7_blind/g2_forensics/m7_g2_forensics.sbatch` + `g2_forensics/scripts/m7_g2_bam_evidence.py`. Reads were aligned with `minimap2 2.26-r1175 -ax sr` and sorted/indexed with `samtools 1.18` to (a) the frozen reference FASTA and (b) the fastBact target contig FASTA. BAM analysis used `pysam 0.21.0`, counting **unique-QNAME primary** fragments: both mates primary mapped, same contig, proper-pair flag, **FR inward orientation** (leftmost forward, rightmost reverse), and outer aligned span ≤ empirical same-contig FR p99 insert size. Secondary/unmapped records excluded; supplementary and soft-clip geometry reported separately. No read or alignment file was modified.

### 3.1 SRR1501122 BAM evidence

- Reference BAM (`g2_forensics/SRR1501122/ref.sorted.bam`): 2,852,782 primary mapped records, 1,467,438 unique QNAMEs; 1,233,758 same-contig FR proper unique-QNAME pairs; insert median **436 bp**, p95 **713 bp**, p99 **777 bp** (strict cutoff = 777 bp).
- Target BAM (`g2_forensics/SRR1501122/target.sorted.bam`, `contig_181` only): 6,268 primary mapped records, 3,853 unique QNAMEs; 2,129 FR proper pairs, median **419 bp**, p99 **769.7 bp**.
- Insertion sequence (`contig_181` 4901–5786, 886 bp, GC 37.02%): **0** exact full-length hits in the reference; **0 / 837** 50-mers present anywhere in the reference (forward or reverse complement). The sequence is absent from the reference.
- Physical junction support on `contig_181`: **168** unique-QNAME strict FR fragments (≤777 bp) span junction `4900|4901`; **122** span junction `5786|5787`. 0 fragments span the full 886 bp tract (expected; p99 insert 777 bp < 886 bp). Both junctions are physically bridged by inward-facing read pairs.
- Mean primary depth on `contig_181`: left anchor `1-4900` = **160.6×**, insertion `4901-5786` = **165.0×**, right anchor `5787-5912` = **1097.1×**, whole contig = **181.2×**. The insertion is uniformly covered by raw reads.
- Reference BAM at `NZ_CP008790.1:163640|163641`: only 1 strict FR pair spans the breakpoint (≈1,000 primary records / 640 QNAMEs in ±500 bp, with **215** ≥10 bp soft-clipped records), while depth flanks are 126.2× / 168.5×. Reads carrying the insertion end at the reference boundary, consistent with the insertion being absent from the linear reference.
- **Verdict G2C1**: **`VERIFIED_BIOLOGICAL_SV`**. The 886 bp plasmid insertion is an isolate-specific structural variant relative to the RefSeq reference, physically supported across both junctions by QNAME-deduplicated FR ≤p99 read pairs and ~165× coverage, and shared with SPAdes/Shovill/fastBact-auto. It is **not fastBact-unique** and does **not** trigger the net algorithm veto.

### 3.2 SRR2821773 BAM evidence

- Reference BAM (`g2_forensics/SRR2821773/ref.sorted.bam`): 9,694,405 primary mapped records, 4,864,314 unique QNAMEs; 4,797,466 same-contig FR proper unique-QNAME pairs; insert median **347 bp**, p95 **527 bp**, p99 **615 bp** (strict cutoff = 615 bp).
- Target BAM (`g2_forensics/SRR2821773/target.sorted.bam`, `contig_11` only): 287,563 primary mapped records, 145,896 unique QNAMEs; 141,381 FR proper pairs, median **348 bp**, p99 **616 bp**.
- Physical junction support on `contig_11`: **391** unique-QNAME strict FR fragments (≤615 bp; **396** all FR) span junction `38249|38250`. Window ±500 bp geometry: 2,418 primary records / 1,504 unique QNAMEs, 32 ≥10 bp soft-clipped records, 1 supplementary record. The circular-origin junction is strongly supported by normal inward-facing pairs.
- Mean primary depth on `contig_11`: left `1-38249` = **250.6×**, right `38250-118794` = **240.1×**, whole contig = **243.5×**.
- Reference BAM linear-origin geometry: 0 same-contig FR pairs have mates within 2 kb of both linear reference ends (expected: median insert 347 bp cannot bridge a 4.73 Mb linearized reference); first 2 kb depth = 41.2×, last 2 kb depth = 28.7×; soft-clip/supplementary geometry near first/last 500 bp is 152/220 primary records (2/1 soft-clipped; 0 supplementary). The last 2 kb of the reference is under-covered relative to the 240× chromosome interior.
- Junction flank sequence check: `contig_11[38199..38249]` (left 50 bp) maps exactly to `NZ_CP014030.2:26671` (−); `contig_11[38250..38299]` (right 50 bp) maps exactly to `NZ_CP014030.2:4727449` (−) and also `NZ_CP014030.2:26621` (−) within the 26,909 bp terminal repeat. The contig crosses from ref coordinate ~26.7 kb through the circular origin to the ref end 4,727,498.
- **Verdict G2C2**: **`VERIFIED_REF_OR_PLASMID_ARTIFACT`** (specifically circular-chromosome linear-reference origin + 26,909 bp terminal-repeat representation artifact). The assembled junction is physically present in raw reads, and all competitors reconstruct the same circular origin/overlap; it is **not fastBact-unique** and does **not** trigger the net algorithm veto.

## 4. G2 v1.1 gate evaluation

### 4.1 Raw paired layer (aggregated raw QUAST calls, 16/16 completed pairs)

| Channel | Metric | fastBact-off sum | SPAdes sum | Shovill sum | SKESA sum | fastBact ≤ all? | Result |
|---|---|---:|---:|---:|---:|---:|---|
| 500 | extensive misassemblies | 1 | 8 | 10 | 5 | YES | pass |
| 500 | local misassemblies | 1 | 11 | 7 | **0** | **NO** | **FAIL** |
| 200 | extensive misassemblies | 1 | 10 | 10 | 5 | YES | pass |
| 200 | local misassemblies | 1 | 11 | 7 | **0** | **NO** | **FAIL** |

No `NA` misassembly values; all 16 isolates per arm completed. **Raw paired layer = FAIL** because `fastBact --read-correction off` aggregated local misassemblies = 1 exceeds SKESA = 0 on both `--min-contig 500` and `--min-contig 200`.

### 4.2 Net algorithm veto layer

- All 4 raw call rows (2 events × 2 channels) are retained and disclosed above.
- Adjudication verdicts: `G2C1 = VERIFIED_BIOLOGICAL_SV`; `G2C2 = VERIFIED_REF_OR_PLASMID_ARTIFACT`.
- Both events are shared with competitors (`fastBact-unique = FALSE` on both); **0** unique `TRUE_ALGORITHM_MISASSEMBLY` or `UNRESOLVED` calls. Net algorithm veto layer does **not** trigger.

### 4.3 G2 verdict

**G2 = FAIL → HOLD.** Under Protocol §6.1 the raw paired layer is an independent requirement and is not satisfied on local misassemblies at either channel (fastBact 1 vs SKESA 0). The net algorithm veto layer alone does not trigger, but it cannot waive the failed raw paired layer. Machine-readable verdicts: `m7_blind/g2_forensics/G2_ADJUDICATION_VERDICTS.json`; per-isolate evidence: `m7_blind/g2_forensics/SRR1501122/SRR1501122_bam_evidence.{json,tsv}`, `m7_blind/g2_forensics/SRR2821773/SRR2821773_bam_evidence.{json,tsv}`; raw BAMs/indices and logs retained under `m7_blind/g2_forensics/{SRR1501122,SRR2821773}/` and `m7_blind/logs/g2_forensics_*.log`. Flat raw-evidence path manifest: `reports/m7_blind/M7_RAW_EVIDENCE_MANIFEST.tsv`.

---

## 5. Mandatory F23 Path B disclosures (verbatim from Protocol §7)

Repair 1 (document/table/manifest remediation only) added this mandatory disclosure block to the G2 adjudication to satisfy Protocol §7 coverage across every M7 artifact; all G2 gate arithmetic and verdicts above are unchanged.

### 5.1 Standing F23 / C0-02R disclosure

> The repeat-resolution loop/re-entrancy contract (`F9(b)` versus `T34`) remains formally unresolved (`F23_ALGORITHM_CONTRACT_BLOCKED`; `C0-02R NOT ACCEPTED`). The M5 repeat-resolution optimization line was closed NO-GO on 2026-12-10 with zero validated production admissions and real-data witness feasibility untested. The frozen conservative resolver is unchanged.

### 5.2 Additional Path B required disclosures

- **`F23_ALGORITHM_CONTRACT_BLOCKED`**: standing release blocker; unchanged by this protocol or M7 results.
- **`C0-02R NOT ACCEPTED`**: unchanged.
- **`M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED`** (2026-12-10; `FINAL_AUTHORIZATION_AUTHORITY` `CLOSED (NO-GO)`): M5 line terminal; no production integration; real-data recoverability unknown; real-data witness feasibility untested; `0` validated production admissions. M7 evaluates only the frozen release candidate and does not reopen, repair, waive, or accept M5.
- **Default policy `--read-correction off`**: frozen default; `FastBact` release-gate primary arm is `off`; `auto` is optional/secondary and never silently substituted.
- **`SRR1501128` E1 single-strain case**: known single-strain structural event on POOLED26 under M6B-3 (`edaab15e`), disclosed transparently; M6B-4 code freeze — no code iteration for `SRR1501128` E1. The M6B-4-Causal record is `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (authorized 2026-12-15); E1 Attribution/Flank Phasing and E2 local-junction limits remain authorized limitations. M7 contains 16 new untouched strains disjoint from `SRR1501128` and POOLED27; results do not modify that disclosure.
- **Path B disposition**: frozen baseline released with explicit authorized limitations; no claim that F23/C0-02R are resolved, no claim of zero real-misassembly rate for all data, and no extrapolation beyond the M7 16-strain panel.

Companion machine-readable/reference copy of the same verbatim disclosures: `reports/m7_blind/M7_BLIND_PATH_B_DISCLOSURES.md`.
