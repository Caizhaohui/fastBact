# PRCA-v2 Failure & Regression Audit

| Field | Value |
|---|---|
| Task | `PRCA-v2` per-isolate regression audit against the PRCA-v1 fastBact arm |
| Candidate arm | `edaab15e` (HEAD `768a6c2d`), `--read-correction off`, 8C/16G, QUAST v5.2.0 `--min-contig 500` |
| Reference arm | PRCA-v1 fastBact: `a96e099`/off (B4, M4), `ff90ff6`/off (M3) |
| Audited isolates | **27/27** |
| Verdict | **`REGRESSIONS_PRESENT`** — 4 isolate(s) flagged, 23 clean |
| Evidence | `prca_v2/derived/PRCA_V2_FAILURE_AND_REGRESSION_AUDIT.tsv` (+ delivered copy in `reports/prca_v2/`) |

---

## 1. Criteria (frozen before inspection)

Each of the 27 isolates was tested against four pre-declared regression criteria:

1. **`NEW_EXTENSIVE`** — v2 `# misassemblies` > v1.

2. **`NEW_LOCAL`** — v2 `# local misassemblies` > v1.

3. **`GF_DROP_GT_0P2`** — genome fraction falls by more than 0.2 percentage points.

4. **`NGA50_REGRESSION`** — v2 NGA50 < v1 NGA50 (`NGA50_NON_EVALUABLE` when either side is `NA`, never scored as a win).

5. **`RUNTIME_TAIL`** — v2/v1 wall-time ratio ≥ **1.317**, i.e. `max(1.25, P75 + 1.5×IQR)` of the 27 observed ratios (P75 = 0.994, IQR = 0.215).

`NA` is never zero-filled. QUAST was run on two channels (`--min-contig 500` primary, `--min-contig 200` secondary); misassembly and contig counts are **identical** on both channels for all 27 isolates (no contig in the 200–499 bp band), so the secondary channel introduces no additional structural flag.

---

## 2. Per-isolate results

| Isolate | Panel | Ext. v1→v2 | Local v1→v2 | GF v1→v2 (Δ pp) | NGA50 v1→v2 (bp) | Wall v1→v2 (s, ratio) | Flags |
|---|---|---|---|---|---|---|---|
| `SRR1206476` | B4 | 0→0 | 0→0 | 94.167→97.080 (+2.913) | 3099→21784 | 1026.73→941.33 (0.917) | CLEAN |
| `SRR1284629` | B4 | 0→0 | 0→0 | 98.761→98.917 (+0.156) | 23215→125085 | 221.30→180.11 (0.814) | CLEAN |
| `SRR1505904` | B4 | 0→0 | 0→1 | 98.349→98.483 (+0.134) | 16462→48741 | 95.71→74.17 (0.775) | NEW_LOCAL |
| `SRR1576778` | B4 | 1→1 | 0→0 | 97.767→98.026 (+0.259) | 11694→64281 | 248.05→192.59 (0.776) | CLEAN |
| `SRR2812570` | B4 | 0→1 | 0→0 | 86.920→89.526 (+2.606) | 2792→15711 | 95.81→74.63 (0.779) | NEW_EXTENSIVE |
| `SRR2815879` | B4 | 0→0 | 0→0 | 97.138→97.517 (+0.379) | 10145→94275 | 504.51→425.90 (0.844) | CLEAN |
| `SRR2820668` | B4 | 0→0 | 0→0 | 97.474→98.799 (+1.325) | 4828→45573 | 456.66→401.33 (0.879) | CLEAN |
| `SRR2820674` | B4 | 0→0 | 0→0 | 96.629→97.222 (+0.593) | 8946→50419 | 353.10→352.69 (0.999) | CLEAN |
| `SRR2823707` | B4 | 0→0 | 0→0 | 96.842→96.827 (-0.015) | 90119→102622 | 381.99→379.76 (0.994) | CLEAN |
| `SRR2823715` | B4 | 0→0 | 0→0 | 97.277→97.568 (+0.291) | 10297→19763 | 139.32→131.45 (0.944) | CLEAN |
| `SRR498276` | B4 | 0→0 | 0→0 | 98.779→98.852 (+0.073) | 24664→119802 | 119.82→114.65 (0.957) | CLEAN |
| `SRR530851` | B4 | 0→0 | 0→0 | 95.291→95.308 (+0.017) | 64233→124404 | 148.82→157.49 (1.058) | CLEAN |
| `SRR587217` | B4 | 0→0 | 0→0 | 95.198→95.292 (+0.094) | 34379→99809 | 180.69→195.35 (1.081) | CLEAN |
| `ERR351267` | M3_HELDOUT | 6→5 | 10→9 | 40.189→39.174 (-1.015) | NA→NA | 96.21→95.16 (0.989) | GF_DROP_GT_0P2, NGA50_NON_EVALUABLE |
| `SRR1501128` | M3_HELDOUT | 1→3 | 0→0 | 97.515→97.693 (+0.178) | 15092→45849 | 119.73→86.54 (0.723) | NEW_EXTENSIVE |
| `SRR1515967` | M3_HELDOUT | 0→0 | 0→0 | 96.276→96.483 (+0.207) | 17902→97714 | 9766.00→1088.23 (0.111) | CLEAN |
| `SRR2817447` | M3_HELDOUT | 0→0 | 0→0 | 97.482→97.720 (+0.238) | 12294→78245 | 370.73→331.47 (0.894) | CLEAN |
| `SRR2822469` | M3_HELDOUT | 0→0 | 0→0 | 98.734→98.767 (+0.033) | 85990→100224 | 298.88→278.35 (0.931) | CLEAN |
| `SRR2824043` | M3_HELDOUT | 0→0 | 0→0 | 82.736→88.307 (+5.571) | 1542→4976 | 1144.13→760.67 (0.665) | CLEAN |
| `SRR1427234` | M4_HELDOUT | 0→0 | 0→0 | 97.889→97.946 (+0.057) | 31873→71545 | 2757.69→296.25 (0.107) | CLEAN |
| `SRR1576808` | M4_HELDOUT | 0→0 | 0→0 | 98.181→98.401 (+0.220) | 12972→64738 | 223.56→179.19 (0.802) | CLEAN |
| `SRR2814419` | M4_HELDOUT | 1→1 | 0→0 | 97.804→97.851 (+0.047) | 23005→25173 | 111.96→116.03 (1.036) | CLEAN |
| `SRR2818092` | M4_HELDOUT | 0→0 | 0→0 | 97.215→97.351 (+0.136) | 16413→180820 | 404.14→411.14 (1.017) | CLEAN |
| `SRR2822404` | M4_HELDOUT | 0→0 | 0→0 | 97.025→97.499 (+0.474) | 21230→42818 | 374.51→406.89 (1.086) | CLEAN |
| `SRR2822449` | M4_HELDOUT | 0→0 | 0→0 | 98.489→98.842 (+0.353) | 25149→190471 | 293.95→285.22 (0.970) | CLEAN |
| `SRR2823716` | M4_HELDOUT | 0→0 | 0→0 | 96.992→97.633 (+0.641) | 6702→18481 | 149.47→138.88 (0.929) | CLEAN |
| `SRR941212` | M4_HELDOUT | 0→0 | 0→0 | 96.139→96.135 (-0.004) | 21970→35540 | 76.75→75.94 (0.989) | CLEAN |

---

## 3. Flagged isolates — mechanism analysis

### 3.1 `SRR1501128` — *K. pneumoniae* KPNIH24 (M3_HELDOUT): +2 extensive

v1 `1/0` → v2 `3/0`. The three misassembled contigs carrying events:

- `contig_8` (101,171 bp, mean cov 20.5×): relocation, inconsistency = 685,085 — the largest discordance signal in the panel.

- `contig_41` (43,169 bp, mean cov **6.4×**): inversion in a low-copy region — consistent with a low-copy plasmid/repeat where read support is thin.

- `contig_95` (19,663 bp, mean cov 19.2×): inversion.

The v1 event was a single contig-end inversion (`contig_86`, 17,710 bp). Simultaneously v2 improved N50 15,092 → 45,920 bp, NGA50 15,092 → 45,849 bp (3.04×) and GF +0.178 pp. **Reading:** the contiguity gain was paid for with two additional extensive joins in repeat/low-coverage sequence. Contig length carrying events (not the length of sequence proven wrong) is 164,003 bp ≈ 2.86% of the 5.73 Mb assembly. This is a real accuracy regression under the project's hard-constraint rule and the most material flag in this audit.

### 3.2 `SRR2812570` — *Shigella sonnei* (B4): +1 extensive

v1 `0/0` → v2 `1/0`. A single translocation in `contig_167` (4,486 bp, mean cov **53.3×**, ≈2.2× the genome median) — the coverage signature of a collapsed IS/repeat element in an IS-rich genome. GF +2.606 pp, NGA50 2,792 → 15,711 bp (+5.63×). Affected contig = 0.10% of the 4.5 Mb assembly. Localised, repeat-associated, but still a new extensive event.

### 3.3 `SRR1505904` — *K. pneumoniae* KPNIH1 (B4): +1 local

v1 `0/0` → v2 `0/1`. A single local misassembly inside `contig_173` (3,467 bp): two 100.0%-identity alignments separated by a 112 bp overlap, inconsistency = −904. Extensive count unchanged; GF +0.134 pp and NGA50 16,462 → 48,741 bp. Affected contig = 0.06% of the 5.64 Mb assembly. Minor, but it is a new local event at the QUAST threshold.

### 3.4 `ERR351267` — *H. pylori* SJM180 (M3_HELDOUT): GF −1.015 pp

This isolate is scored against a **non-cognate** reference (`GCF_062090905.1`, ≈6.1% divergent, documented in `M3_HELDOUT_VALIDATION_REPORT.md` §6). v2 GF 40.189% → 39.174%, while N50 16,173 → 36,751 bp (+2.27×), extensive 6 → 5 and local 10 → 9. NGA50 is `NA` on both sides (non-evaluable).

A cutoff-artefact explanation was tested rather than assumed: unfiltered minimap2 block coverage of the reference fell from **40.50% to 39.50%** (−1.00 pp) and the passing-block union from 40.18% to 39.17%, with mean identity unchanged (95.70% vs 95.69%). **The GF drop is therefore not solely a QUAST 95%-identity artefact** — roughly 1.0 pp of genuine mappable-coverage loss accompanies the merge, at a divergence level where longer contigs lose sub-threshold matches that shorter contigs retained. `ERR351267` is excluded from POOLED26 for exactly this reason, but it remains flagged in POOLED27.

---

## 4. Runtime tail, NGA50 and global checks

- **Runtime tail:** none. Median v2/v1 ratio **0.929** (v2 faster), threshold 1.317; the slowest observed ratio is **1.086×** (`SRR2822404`). No isolate exceeded the tail threshold.

- **Provenance caveat:** two v1 wall-time records look batch-attributed rather than per-run (`SRR1515967` 9,766 s, `SRR1427234` 2,757.7 s). Both make v1 look *slower*, so the 'no runtime tail' conclusion is conservative, not favourable.

- **NGA50 regressions:** none — **26/26 evaluable isolates improved**; `ERR351267` is non-evaluable on both sides.

- **GF direction:** 24/27 isolates improved, 2 flat/worse by <0.02 pp (`SRR2823707` −0.015, `SRR941212` −0.004), 1 material drop (`ERR351267` −1.015).

- **Misassembly totals (sum over 27):** extensive **9 → 11** and local **10 → 10**. The pooled extensive total therefore **worsened by 2** in aggregate: `SRR1501128` +2 and `SRR2812570` +1 outweigh the `ERR351267` −1. This is a genuine aggregate accuracy regression, not a redistribution, and it is why the audit verdict is `REGRESSIONS_PRESENT`.

- **Peak RSS:** max 1.962 GiB (`SRR1206476`); all 27 below the 4 GiB gate.

---

## 5. Verdict and required follow-up

**`REGRESSIONS_PRESENT`** — 3 isolates carry new structural events (`SRR1501128` +2 extensive, `SRR2812570` +1 extensive, `SRR1505904` +1 local) and 1 isolate shows a material GF drop on a heterologous reference (`ERR351267` −1.015 pp). 23/27 isolates are clean on all criteria.

Because scientific accuracy is a hard constraint in this project, these events block a `GO_FOR_RELEASE_PREP` recommendation. Required follow-up (see `PRCA_V2_COMPETITIVENESS_REPORT.md`):

1. Locus-level inspection of `SRR1501128` `contig_8`/`contig_41` (repeat/low-copy join) and `SRR2812570` `contig_167` (IS collapse) with the frozen `edaab15e` graph, without changing the binary for this evidence set.

2. Decide whether the `ERR351267` GF trade-off is acceptable under a cognate reference or an adjusted identity threshold; re-score without altering the frozen reference for the current record.

3. Re-check `SRR1505904` local event under the same treatment; it is the lowest-severity flag.

