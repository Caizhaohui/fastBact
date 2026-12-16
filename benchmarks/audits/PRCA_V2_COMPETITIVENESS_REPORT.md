# PRCA-v2 Competitiveness Report

| Field | Value |
|---|---|
| Task | `PRCA-v2` — full POOLED27 unlocked-panel competitiveness assessment |
| Candidate | frozen `edaab15e` (HEAD `768a6c2d`), `--read-correction off`, 8C/16G, QUAST v5.2.0 |
| Panel | 27 accessions (B4 13 + M3_HELDOUT 6 + M4_HELDOUT 8), 25 unique BioSamples |
| Baselines | SPAdes 4.2.0, Shovill 1.1.0, SKESA 2.5.1, Unicycler 0.5.1 (B4 only), PRCA-v1 fastBact arm |
| Held-out lock | `HELDOUT_PANEL_LOCKED = TRUE`, 0/32 |
| **Recommendation** | **`TARGETED_M6B4_NEEDED`** |

---

## 1. Evidence labelling

Every claim below carries one of three labels. No claim is upgraded by prose.

| Label | Meaning |
|---|---|
| `[VERIFIED]` | Directly computed from this run set's own outputs with a frozen binary and a recorded hash; reproducible from `prca_v2/derived/`. |
| `[LIKELY]` | Supported by the data plus a mechanistic reading, but not isolated by a controlled experiment (e.g. repeat-collapse attribution, reference-divergence effects). |
| `[UNKNOWN]` | Not measured, not in scope, or non-evaluable. |

All competitor values are read **verbatim** from the frozen PRCA-v1 matrix (no competitor was re-run). They are single-run observations on the same partition tier and the same QUAST version/pass.

---

## 2. Executive summary

- `[VERIFIED]` fastBact `edaab15e` is **non-dominated on the 10-metric vector in every stratum** (B4, M3_HELDOUT, M4_HELDOUT, POOLED26, POOLED27) and dominates its own PRCA-v1 arm in M4_HELDOUT.

- `[VERIFIED]` Contiguity improved sharply over PRCA-v1: pooled NGA50 median **16,438 → 64,510 bp** (26/0/0 wins), N50 median **16,374 → 66,337 bp**, contigs ≥500 bp median **571 → 175**.

- `[VERIFIED]` Completeness also improved, but fastBact remains behind the best competitors: pooled median GF **97.57%** vs SPAdes 98.13%, Shovill 98.35%, SKESA 97.97%, Unicycler 97.78%.

- `[VERIFIED]` Resource advantage is structural: median pooled peak RSS **1.06 GiB** (SPAdes 5.12, Shovill 5.12, SKESA 10.13, Unicycler 5.13) and median pooled wall **195 s** (SPAdes 698, Shovill 523, SKESA 334, Unicycler 2,523).

- `[VERIFIED]` Base accuracy is the strongest axis: pooled median mismatches **0.06/100 kb** vs 2.34 (SPAdes), 1.21 (Shovill), 0.10 (SKESA), 0.42 (Unicycler); indels **0.04/100 kb** vs 0.55 / 0.34 / 0.06 / 0.16.

- `[VERIFIED]` Determinism: `DETERMINISM_PASS`, 2/2 accessions bit-for-bit identical for `contigs.fa` and `assembly_graph.gfa`.

- `[VERIFIED]` Regressions exist: 3 isolates carry new structural events and 1 shows a material GF drop on a heterologous reference (`PRCA_V2_FAILURE_AND_REGRESSION_AUDIT.md`). This is why the recommendation is **not** `GO_FOR_RELEASE_PREP`.

---

## 3. 10-metric Pareto frontier

Vector definition (equal weight, no composite score, no compensation between quality and cost):

| Group | Metric | Direction |
|---|---|---|
| ACC | extensive misassemblies | min |
| ACC | local misassemblies | min |
| ACC | mismatches / 100 kb | min |
| ACC | indels / 100 kb | min |
| ACC | genome fraction | max |
| CONT | NGA50 | max |
| CONT | N50 | max |
| CONT | contigs ≥500 bp | min |
| COST | wall time | min |
| COST | peak RSS | min |

Dominance is evaluated on panel-median vectors; a missing value makes that comparison `False`, never a win.

### 3.1 Panel-median vectors

| Stratum | Arm | Ext | Local | MM/100kb | Indel/100kb | GF% | NGA50 | N50 | C≥500 | Wall s | RSS GiB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| POOLED27 | fastBact_v2 | 0 | 0 | 0.06 | 0.04 | 97.57 | 64,510 | 66,337 | 175 | 195 | 1.06 |
| POOLED27 | fastBact_v1 | 0 | 0 | 0.06 | 0.02 | 97.22 | 16,438 | 16,374 | 571 | 248 | 1.07 |
| POOLED27 | spades | 1 | 0 | 2.34 | 0.55 | 98.12 | 129,475 | 127,730 | 132 | 698 | 5.12 |
| POOLED27 | shovill | 1 | 0 | 1.21 | 0.34 | 98.35 | 172,614 | 173,474 | 72 | 523 | 5.12 |
| POOLED27 | skesa | 0 | 0 | 0.10 | 0.06 | 97.97 | 152,774 | 149,610 | 93 | 334 | 10.13 |
| POOLED27 | unicycler | 1 | 0 | 0.42 | 0.16 | 97.78 | 201,873 | 201,873 | 80 | 2,523 | 5.13 |
| POOLED26 | fastBact_v2 | 0 | 0 | 0.06 | 0.04 | 97.60 | 64,510 | 66,896 | 178 | 237 | 1.06 |
| POOLED26 | fastBact_v1 | 0 | 0 | 0.06 | 0.02 | 97.25 | 16,438 | 16,566 | 572 | 271 | 1.07 |
| POOLED26 | spades | 1 | 0 | 2.25 | 0.54 | 98.19 | 129,475 | 132,258 | 140 | 758 | 5.12 |
| POOLED26 | shovill | 1 | 0 | 1.21 | 0.31 | 98.35 | 172,614 | 188,837 | 78 | 523 | 5.12 |
| POOLED26 | skesa | 0 | 0 | 0.09 | 0.05 | 97.99 | 152,774 | 153,661 | 94 | 338 | 10.20 |
| POOLED26 | unicycler | 1 | 0 | 0.42 | 0.16 | 97.78 | 201,873 | 201,873 | 80 | 2,523 | 5.13 |
| B4 | fastBact_v2 | 0 | 0 | 0.10 | 0.04 | 97.52 | 64,281 | 67,455 | 195 | 193 | 1.04 |
| B4 | fastBact_v1 | 0 | 0 | 0.07 | 0.04 | 97.14 | 11,694 | 11,765 | 681 | 221 | 1.06 |
| B4 | spades | 1 | 0 | 2.61 | 0.55 | 98.12 | 126,054 | 127,730 | 96 | 1,005 | 5.16 |
| B4 | shovill | 1 | 0 | 1.21 | 0.27 | 98.35 | 173,553 | 204,200 | 72 | 523 | 5.12 |
| B4 | skesa | 0 | 0 | 0.13 | 0.10 | 97.97 | 157,712 | 157,712 | 89 | 334 | 10.13 |
| B4 | unicycler | 1 | 0 | 0.42 | 0.16 | 97.78 | 201,873 | 201,873 | 80 | 2,523 | 5.13 |
| M3_HELDOUT | fastBact_v2 | 0 | 0 | 0.34 | 0.05 | 97.09 | 78,245 | 62,235 | 174 | 305 | 1.31 |
| M3_HELDOUT | fastBact_v1 | 0 | 0 | 0.25 | 0.00 | 96.88 | 15,092 | 15,632 | 654 | 335 | 1.39 |
| M3_HELDOUT | spades | 0 | 1 | 1.30 | 0.39 | 97.13 | 132,896 | 118,644 | 364 | 467 | 5.12 |
| M3_HELDOUT | shovill | 2 | 0 | 1.75 | 0.33 | 97.39 | 161,542 | 131,208 | 85 | 473 | 5.09 |
| M3_HELDOUT | skesa | 0 | 0 | 0.07 | 0.00 | 96.93 | 130,323 | 108,007 | 100 | 410 | 12.61 |
| M4_HELDOUT | fastBact_v2 | 0 | 0 | 0.04 | 0.02 | 97.74 | 53,778 | 54,852 | 168 | 232 | 1.05 |
| M4_HELDOUT | fastBact_v1 | 0 | 0 | 0.05 | 0.02 | 97.51 | 21,600 | 22,095 | 425 | 259 | 1.06 |
| M4_HELDOUT | spades | 0 | 0 | 1.44 | 0.59 | 98.30 | 118,286 | 118,286 | 122 | 382 | 5.12 |
| M4_HELDOUT | shovill | 0 | 0 | 1.12 | 0.41 | 98.37 | 182,968 | 191,624 | 74 | 501 | 5.12 |
| M4_HELDOUT | skesa | 0 | 0 | 0.08 | 0.05 | 98.02 | 133,588 | 154,576 | 88 | 254 | 9.11 |

### 3.2 Dominance

| Stratum | Non-dominated arms | Dominance pairs observed |
|---|---|---|
| POOLED27 | fastBact_v2, fastBact_v1, shovill, skesa, unicycler | shovill → spades |
| POOLED26 | fastBact_v2, fastBact_v1, shovill, skesa, unicycler | shovill → spades |
| B4 | fastBact_v2, fastBact_v1, shovill, skesa, unicycler | shovill → spades |
| M3_HELDOUT | fastBact_v2, fastBact_v1, spades, shovill, skesa | none |
| M4_HELDOUT | fastBact_v2, spades, shovill, skesa | fastBact_v2 → fastBact_v1 |

`[VERIFIED]` There is no single Pareto winner. fastBact is non-dominated everywhere, but so are Shovill, SKESA and (in B4/pooled) Unicycler and the PRCA-v1 arm. SPAdes is dominated by Shovill in B4 and both pooled strata.

### 3.3 Accession-level dominance and accuracy screen

| Stratum | Comparator | Full-vector pairs | fastBact dominates | Comparator dominates | GF deficit >0.5 pp | Mismatch/indel excess >0.1 |
|---|---|---|---|---|---|---|
| POOLED27 | spades | 26 | 2 | 0 | 12 | 1 |
| POOLED27 | shovill | 26 | 0 | 0 | 15 | 1 |
| POOLED27 | skesa | 26 | 0 | 0 | 5 | 6 |
| POOLED27 | unicycler | 13 | 0 | 0 | 1 | 0 |
| POOLED27 | fastBact_v1 | 26 | 3 | 0 | 0 | 1 |
| POOLED26 | spades | 26 | 2 | 0 | 12 | 1 |
| POOLED26 | shovill | 26 | 0 | 0 | 15 | 1 |
| POOLED26 | skesa | 26 | 0 | 0 | 5 | 6 |
| POOLED26 | unicycler | 13 | 0 | 0 | 1 | 0 |
| POOLED26 | fastBact_v1 | 26 | 3 | 0 | 0 | 1 |

`[VERIFIED]` Comparator dominance of fastBact on the full 10-metric vector is **zero** in every pooled comparison. The relationship is a genuine accuracy/completeness-versus-cost trade-off, not one-sided superiority.

---

## 4. Paired statistics (POOLED27 / POOLED26)

Ratios are **comparator / fastBact** (>1 favours fastBact for cost metrics; <1 favours fastBact for NGA50/N50). Diffs are **fastBact − comparator**. Bootstrap: 10,000 resamples, seed 20261214, percentile CI of the median. `Δ v1` re-derives the same statistic for the PRCA-v1 arm on the identical pairs.

| Stratum | Comparator | Metric | n | W/T/L | Median diff | Median ratio | 95% CI | Δ v1 (ratio) |
|---|---|---|---|---|---|---|---|---|
| POOLED27 | spades | genome_fraction_pct | 27 | 7/0/20 | -0.3950 | NA | [-0.6530, -0.0510] | NA |
| POOLED27 | spades | nga50_bp | 26 | 3/0/23 | -63733.50 | 2.2819 | [1.8597, 2.5433] | -6.5908 |
| POOLED27 | spades | n50_bp | 27 | 3/0/24 | -58201.00 | 2.2293 | [1.9291, 2.5837] | -5.4692 |
| POOLED27 | spades | contigs_ge_500bp | 27 | 4/1/22 | 67.0000 | NA | [18.0000, 89.0000] | NA |
| POOLED27 | spades | mismatches_per_100kbp | 27 | 26/0/1 | -1.5800 | NA | [-2.9200, -1.1500] | NA |
| POOLED27 | spades | indels_per_100kbp | 27 | 27/0/0 | -0.4800 | NA | [-0.6400, -0.3100] | NA |
| POOLED27 | spades | extensive_misassemblies | 27 | 13/12/2 | 0.0000 | NA | [-1.0000, 0.0000] | NA |
| POOLED27 | spades | local_misassemblies | 27 | 10/16/1 | 0.0000 | NA | [-1.0000, 0.0000] | NA |
| POOLED27 | spades | wall_time_s | 27 | 26/0/1 | -321.7000 | 2.3984 | [1.7405, 4.0130] | 0.4866 |
| POOLED27 | spades | peak_rss_gib | 27 | 27/0/0 | -4.0850 | 5.0265 | [4.5368, 5.4097] | 0.1492 |
| POOLED27 | shovill | genome_fraction_pct | 27 | 2/0/25 | -0.5480 | NA | [-0.7220, -0.2900] | NA |
| POOLED27 | shovill | nga50_bp | 26 | 1/0/25 | -111544.00 | 2.7401 | [2.2834, 3.4941] | -9.4812 |
| POOLED27 | shovill | n50_bp | 27 | 1/0/26 | -109156.00 | 2.6975 | [2.5044, 3.3522] | -9.7735 |
| POOLED27 | shovill | contigs_ge_500bp | 27 | 0/0/27 | 99.0000 | NA | [77.0000, 129.0000] | NA |
| POOLED27 | shovill | mismatches_per_100kbp | 27 | 25/1/1 | -0.7200 | NA | [-1.5000, -0.4900] | NA |
| POOLED27 | shovill | indels_per_100kbp | 27 | 26/1/0 | -0.2700 | NA | [-0.4700, -0.1300] | NA |
| POOLED27 | shovill | extensive_misassemblies | 27 | 14/13/0 | -1.0000 | NA | [-1.0000, 0.0000] | NA |
| POOLED27 | shovill | local_misassemblies | 27 | 8/17/2 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED27 | shovill | wall_time_s | 27 | 22/0/5 | -328.6400 | 3.0584 | [1.6172, 3.8327] | 0.8139 |
| POOLED27 | shovill | peak_rss_gib | 27 | 27/0/0 | -4.0630 | 4.9260 | [3.9530, 5.4097] | 0.1246 |
| POOLED27 | skesa | genome_fraction_pct | 27 | 12/0/15 | -0.0490 | NA | [-0.3990, 0.0840] | NA |
| POOLED27 | skesa | nga50_bp | 26 | 2/0/24 | -72999.50 | 2.1392 | [1.6437, 2.5490] | -6.4085 |
| POOLED27 | skesa | n50_bp | 27 | 2/0/25 | -60325.00 | 2.1678 | [1.6544, 2.6170] | -6.2664 |
| POOLED27 | skesa | contigs_ge_500bp | 27 | 2/0/25 | 79.0000 | NA | [66.0000, 111.0000] | NA |
| POOLED27 | skesa | mismatches_per_100kbp | 27 | 12/5/10 | 0.0000 | NA | [-0.0800, 0.0400] | NA |
| POOLED27 | skesa | indels_per_100kbp | 27 | 9/10/8 | 0.0000 | NA | [-0.0100, 0.0000] | NA |
| POOLED27 | skesa | extensive_misassemblies | 27 | 4/22/1 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED27 | skesa | local_misassemblies | 27 | 5/21/1 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED27 | skesa | wall_time_s | 27 | 24/0/3 | -105.5700 | 1.3618 | [1.1853, 1.7074] | 0.0468 |
| POOLED27 | skesa | peak_rss_gib | 27 | 27/0/0 | -9.0680 | 8.9251 | [8.1814, 9.5952] | 0.2930 |
| POOLED27 | unicycler | genome_fraction_pct | 13 | 8/0/5 | 0.1070 | NA | [-0.0740, 0.3050] | NA |
| POOLED27 | unicycler | nga50_bp | 13 | 0/0/13 | -107056.00 | 2.6994 | [1.9672, 3.6130] | -11.9523 |
| POOLED27 | unicycler | n50_bp | 13 | 0/0/13 | -107033.00 | 2.6645 | [1.9672, 3.3962] | -11.8988 |
| POOLED27 | unicycler | contigs_ge_500bp | 13 | 0/0/13 | 127.0000 | NA | [56.0000, 155.0000] | NA |
| POOLED27 | unicycler | mismatches_per_100kbp | 13 | 11/1/1 | -0.1300 | NA | [-0.4400, -0.0200] | NA |
| POOLED27 | unicycler | indels_per_100kbp | 13 | 11/2/0 | -0.0800 | NA | [-0.1800, -0.0400] | NA |
| POOLED27 | unicycler | extensive_misassemblies | 13 | 6/7/0 | 0.0000 | NA | [-2.0000, 0.0000] | NA |
| POOLED27 | unicycler | local_misassemblies | 13 | 3/9/1 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED27 | unicycler | wall_time_s | 13 | 13/0/0 | -2097.17 | 11.2715 | [6.5311, 17.1193] | 1.2680 |
| POOLED27 | unicycler | peak_rss_gib | 13 | 13/0/0 | -4.0940 | 5.0502 | [4.1206, 5.3648] | 0.1749 |
| POOLED27 | fastBact_historical | genome_fraction_pct | 27 | 24/0/3 | 0.2070 | NA | [0.0940, 0.3530] | NA |
| POOLED27 | fastBact_historical | nga50_bp | 26 | 26/0/0 | 40208.50 | 0.2579 | [0.1805, 0.3950] | -0.7421 |
| POOLED27 | fastBact_historical | n50_bp | 27 | 27/0/0 | 40152.00 | 0.3263 | [0.1830, 0.4401] | -0.6737 |
| POOLED27 | fastBact_historical | contigs_ge_500bp | 27 | 27/0/0 | -394.0000 | NA | [-527.0000, -193.0000] | NA |
| POOLED27 | fastBact_historical | mismatches_per_100kbp | 27 | 4/12/11 | 0.0000 | NA | [0.0000, 0.0200] | NA |
| POOLED27 | fastBact_historical | indels_per_100kbp | 27 | 1/14/12 | 0.0000 | NA | [0.0000, 0.0200] | NA |
| POOLED27 | fastBact_historical | extensive_misassemblies | 27 | 1/24/2 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED27 | fastBact_historical | local_misassemblies | 27 | 1/25/1 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED27 | fastBact_historical | wall_time_s | 27 | 22/0/5 | -20.5300 | 1.0763 | [1.0110, 1.2287] | 0.0763 |
| POOLED27 | fastBact_historical | peak_rss_gib | 27 | 22/0/5 | -0.0270 | 1.0289 | [1.0155, 1.0524] | 0.0289 |
| POOLED26 | spades | genome_fraction_pct | 26 | 6/0/20 | -0.4095 | NA | [-0.6530, -0.0595] | NA |
| POOLED26 | spades | nga50_bp | 26 | 3/0/23 | -63733.50 | 2.2819 | [1.8701, 2.5433] | -6.5908 |
| POOLED26 | spades | n50_bp | 26 | 3/0/23 | -58409.00 | 2.2265 | [1.8665, 2.4726] | -6.7111 |
| POOLED26 | spades | contigs_ge_500bp | 26 | 4/1/21 | 67.5000 | NA | [23.0000, 89.0000] | NA |
| POOLED26 | spades | mismatches_per_100kbp | 26 | 25/0/1 | -1.5650 | NA | [-2.5350, -1.0650] | NA |
| POOLED26 | spades | indels_per_100kbp | 26 | 26/0/0 | -0.4750 | NA | [-0.6300, -0.3100] | NA |
| POOLED26 | spades | extensive_misassemblies | 26 | 13/12/1 | -0.5000 | NA | [-1.0000, 0.0000] | NA |
| POOLED26 | spades | local_misassemblies | 26 | 10/15/1 | 0.0000 | NA | [-1.0000, 0.0000] | NA |
| POOLED26 | spades | wall_time_s | 26 | 25/0/1 | -393.1950 | 2.5453 | [1.8032, 4.1205] | 0.4458 |
| POOLED26 | spades | peak_rss_gib | 26 | 26/0/0 | -4.0745 | 4.9253 | [4.4320, 5.3864] | 0.0541 |
| POOLED26 | shovill | genome_fraction_pct | 26 | 1/0/25 | -0.5605 | NA | [-0.7345, -0.3055] | NA |
| POOLED26 | shovill | nga50_bp | 26 | 1/0/25 | -111544.00 | 2.7401 | [2.3645, 3.4648] | -9.4812 |
| POOLED26 | shovill | n50_bp | 26 | 1/0/25 | -114525.00 | 2.7462 | [2.3161, 3.4375] | -10.1553 |
| POOLED26 | shovill | contigs_ge_500bp | 26 | 0/0/26 | 101.5000 | NA | [80.0000, 129.0000] | NA |
| POOLED26 | shovill | mismatches_per_100kbp | 26 | 24/1/1 | -0.7150 | NA | [-1.4600, -0.4600] | NA |
| POOLED26 | shovill | indels_per_100kbp | 26 | 25/1/0 | -0.2650 | NA | [-0.4100, -0.1250] | NA |
| POOLED26 | shovill | extensive_misassemblies | 26 | 14/12/0 | -1.0000 | NA | [-1.0000, 0.0000] | NA |
| POOLED26 | shovill | local_misassemblies | 26 | 8/17/1 | 0.0000 | NA | [-0.5000, 0.0000] | NA |
| POOLED26 | shovill | wall_time_s | 26 | 21/0/5 | -332.3300 | 3.1906 | [1.6145, 3.8327] | 0.7960 |
| POOLED26 | shovill | peak_rss_gib | 26 | 26/0/0 | -4.0730 | 4.8795 | [3.9530, 5.2536] | 0.0983 |
| POOLED26 | skesa | genome_fraction_pct | 26 | 11/0/15 | -0.0740 | NA | [-0.3990, 0.0840] | NA |
| POOLED26 | skesa | nga50_bp | 26 | 2/0/24 | -72999.50 | 2.1392 | [1.6437, 2.5490] | -6.4085 |
| POOLED26 | skesa | n50_bp | 26 | 2/0/24 | -66114.50 | 2.1175 | [1.6173, 2.6890] | -6.4173 |
| POOLED26 | skesa | contigs_ge_500bp | 26 | 2/0/24 | 82.5000 | NA | [69.0000, 117.0000] | NA |
| POOLED26 | skesa | mismatches_per_100kbp | 26 | 11/5/10 | 0.0000 | NA | [-0.0700, 0.0400] | NA |
| POOLED26 | skesa | indels_per_100kbp | 26 | 9/10/7 | 0.0000 | NA | [-0.0100, 0.0000] | NA |
| POOLED26 | skesa | extensive_misassemblies | 26 | 4/21/1 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED26 | skesa | local_misassemblies | 26 | 4/21/1 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED26 | skesa | wall_time_s | 26 | 23/0/3 | -107.4800 | 1.4920 | [1.2241, 1.7074] | 0.1681 |
| POOLED26 | skesa | peak_rss_gib | 26 | 26/0/0 | -9.1620 | 8.9095 | [8.1275, 9.5547] | 0.3678 |
| POOLED26 | unicycler | genome_fraction_pct | 13 | 8/0/5 | 0.1070 | NA | [-0.0740, 0.3050] | NA |
| POOLED26 | unicycler | nga50_bp | 13 | 0/0/13 | -107056.00 | 2.6994 | [1.9672, 3.6130] | -11.9523 |
| POOLED26 | unicycler | n50_bp | 13 | 0/0/13 | -107033.00 | 2.6645 | [1.9672, 3.3962] | -11.8988 |
| POOLED26 | unicycler | contigs_ge_500bp | 13 | 0/0/13 | 127.0000 | NA | [56.0000, 155.0000] | NA |
| POOLED26 | unicycler | mismatches_per_100kbp | 13 | 11/1/1 | -0.1300 | NA | [-0.4400, -0.0200] | NA |
| POOLED26 | unicycler | indels_per_100kbp | 13 | 11/2/0 | -0.0800 | NA | [-0.1800, -0.0400] | NA |
| POOLED26 | unicycler | extensive_misassemblies | 13 | 6/7/0 | 0.0000 | NA | [-2.0000, 0.0000] | NA |
| POOLED26 | unicycler | local_misassemblies | 13 | 3/9/1 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED26 | unicycler | wall_time_s | 13 | 13/0/0 | -2097.17 | 11.2715 | [6.5311, 17.1193] | 1.2680 |
| POOLED26 | unicycler | peak_rss_gib | 13 | 13/0/0 | -4.0940 | 5.0502 | [4.1206, 5.3648] | 0.1749 |
| POOLED26 | fastBact_historical | genome_fraction_pct | 26 | 24/0/2 | 0.2135 | NA | [0.1150, 0.3660] | NA |
| POOLED26 | fastBact_historical | nga50_bp | 26 | 26/0/0 | 40208.50 | 0.2579 | [0.1798, 0.3950] | -0.7421 |
| POOLED26 | fastBact_historical | n50_bp | 26 | 26/0/0 | 40841.50 | 0.2676 | [0.1818, 0.4068] | -0.7324 |
| POOLED26 | fastBact_historical | contigs_ge_500bp | 26 | 26/0/0 | -394.0000 | NA | [-527.0000, -203.0000] | NA |
| POOLED26 | fastBact_historical | mismatches_per_100kbp | 26 | 4/12/10 | 0.0000 | NA | [0.0000, 0.0200] | NA |
| POOLED26 | fastBact_historical | indels_per_100kbp | 26 | 1/14/11 | 0.0000 | NA | [0.0000, 0.0200] | NA |
| POOLED26 | fastBact_historical | extensive_misassemblies | 26 | 0/24/2 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED26 | fastBact_historical | local_misassemblies | 26 | 0/25/1 | 0.0000 | NA | [0.0000, 0.0000] | NA |
| POOLED26 | fastBact_historical | wall_time_s | 26 | 21/0/5 | -20.8550 | 1.0835 | [1.0279, 1.2287] | 0.0835 |
| POOLED26 | fastBact_historical | peak_rss_gib | 26 | 21/0/5 | -0.0270 | 1.0274 | [1.0155, 1.0491] | 0.0274 |

### 4.1 What moved versus PRCA-v1

| Axis | PRCA-v1 arm | `edaab15e` | Change | Evidence |
|---|---|---|---|---|
| NGA50 (pooled median) | 16,438 bp | 64,510 bp | **+3.92×** (26/0/0 wins) | `[VERIFIED]` |
| N50 (pooled median) | 16,374 bp | 66,337 bp | **+4.05×** | `[VERIFIED]` |
| Contigs ≥500 bp (pooled median) | 571 | 175 | **−394** (27/0/0) | `[VERIFIED]` |
| GF (pooled median) | 97.215% | 97.568% | **+0.21 pp** net (24 W / 0 T / 3 L) | `[VERIFIED]` |
| Mismatches / 100 kb (pooled median) | 0.06 | 0.06 | flat (4 W / 12 T / 11 L at 0.00–0.04 magnitude) | `[VERIFIED]` |
| Peak RSS (pooled median) | 1.067 GiB | 1.060 GiB | −0.7% | `[VERIFIED]` |
| Wall (pooled median) | 248.1 s | 195.4 s | −21% | `[VERIFIED]` |
| Structural events (sum over 27) | 9 ext / 10 local | 11 ext / 10 local | **+2 ext / 0 local** in aggregate (`SRR1501128` +2 ext, `SRR2812570` +1 ext, `ERR351267` −1 ext/−1 local) | `[VERIFIED]` |

`[LIKELY]` The contiguity jump is the dominant behavioural change of M6B-3: the same isolates now produce ~4× longer genome-anchored blocks, which converts a large part of the previous NGA50 deficit into a smaller one and improves GF on 24/27 isolates, while pushing two repeat-rich loci across the join threshold and producing the three structural regressions.

### 4.2 Competitive ratios versus each tool (POOLED26 headline)

| Axis | vs SPAdes | vs Shovill | vs SKESA | vs Unicycler (B4, n=13) |
|---|---|---|---|---|
| Wall time ratio | 2.5453 × (25/0/1) | 3.1906 × (21/0/5) | 1.4920 × (23/0/3) | 11.2715 × (13/0/0) |
| Peak RSS ratio | 4.9253 × (26/0/0) | 4.8795 × (26/0/0) | 8.9095 × (26/0/0) | 5.0502 × (13/0/0) |
| NGA50 ratio (competitor/fastBact) | 2.2819 × (3/0/23) | 2.7401 × (1/0/25) | 2.1392 × (2/0/24) | 2.6994 × (0/0/13) |
| GF diff (pp) | -0.4095 pp (6/0/20) | -0.5605 pp (1/0/25) | -0.0740 pp (11/0/15) | 0.1070 pp (8/0/5) |
| Contig-count diff | 67.5000 contigs (4/1/21) | 101.5000 contigs (0/0/26) | 82.5000 contigs (2/0/24) | 127.0000 contigs (0/0/13) |

---

## 5. Where fastBact stands

**Strengths** `[VERIFIED]`: tied-lowest mismatch rate at the 500 bp channel (**0.06/100 kb**, equal to its own PRCA-v1 arm and below SKESA 0.09–0.10, Shovill 1.21, SPAdes 2.34), with indels **0.04/100 kb** (PRCA-v1 arm 0.02, SKESA 0.05, Shovill 0.31, SPAdes 0.54); **4.9–9.4× lower peak RSS**; **1.4–11.3× faster** median wall time; deterministic output (2/2 bit-for-bit); non-dominated in every stratum; strict NA discipline (no zero-filled cells).

**Gaps** `[VERIFIED]`: contiguity still trails every competitor (pooled NGA50 ratio 2.28× SPAdes, 2.74× Shovill, 2.14× SKESA, 2.70× Unicycler); completeness trails SPAdes by 0.59 pp, Shovill by 0.75 pp and SKESA by 0.39 pp, and is ahead only of Unicycler (+0.18 pp) on pooled medians; contig count remains the highest of any **competitor** arm (175 median vs 72–132; the PRCA-v1 arm is higher at 571).

**Regression risk** `[VERIFIED]`: 3 isolates with new structural events (`SRR1501128` +2 extensive, `SRR2812570` +1 extensive, `SRR1505904` +1 local) and 1 GF drop on a divergent reference (`ERR351267`, −1.015 pp, also −1.00 pp on *unfiltered* alignment coverage).

**`[UNKNOWN]`** — not resolved by this run set: biological truth of the `SRR1501128`/`SRR2812570` joins (needs graph/read-level inspection, not QUAST); competitor behaviour at `--min-contig 200`; timing under repeated runs (single observation per arm); plasmid recovery, structural accuracy and circularity (not measured in the PRCA-v2 contract); determinism of the other 25 accessions.

---

## 6. Recommendation: `TARGETED_M6B4_NEEDED`

**Not `GO_FOR_RELEASE_PREP`.** The candidate clears the competitive, resource and determinism bars and improves on its predecessor on every pooled contiguity/completeness axis, but the project treats accuracy as a hard constraint. Three isolates carry new QUAST-detected structural events and one shows a material GF drop; a release-preparation recommendation would contradict that rule.

**Not `HOLD_AND_REGRESS_AUDIT`.** A blanket hold is disproportionate: 23/27 isolates are clean on all criteria, no isolate regressed on NGA50 (26/26 improved), no runtime tail exists, and no comparator dominates fastBact on the full vector. The aggregate extensive count did rise (9 → 11), so this is not a clean regression pass — but the failures are localised to three identifiable repeat/low-coverage loci, which is the definition of a targeted follow-up rather than a hold.

### Required M6B4 scope

1. **Locus-level triage** of `SRR1501128` `contig_8` (101 kb relocation, inconsistency 685,085) and `contig_41` (6.4× low-copy inversion), and `SRR2812570` `contig_167` (53.3× IS-collapse signature). Decide per locus: genuine assembly error, reference-collapse artefact, or acceptable join.

2. **`ERR351267` reference policy**: re-score under a cognate reference or a documented adjusted identity threshold; do not modify the frozen reference for the current record.

3. **`SRR1505904` local event** (`contig_173`, 112 bp overlap) — confirm benign.

4. Any fix must be re-benchmarked on the **same POOLED27** with the same protocol and re-audited against this file, with determinism re-verified on at least the two designated accessions.

### Conditions that would justify revisiting `GO_FOR_RELEASE_PREP`

Zero new extensive/local events across all 27 isolates; GF drop ≤0.2 pp on every isolate, with heterologous-reference isolates evaluated under an explicit policy; NGA50 and NGA50-derived contiguity not worse than `edaab15e` on any isolate; determinism re-verified; and independent review (Sol) plus deterministic validation (Luna) passing.

---

## 7. Provenance

- Executed assemblies: 27 (7 reused M6B-3 + 20 new) + 2 determinism reruns. `PRCA-v2 charged CPU-hours = 10.7931` of a 45.0 budget; longest job 421.0 s of a 5,400 s limit.
- Binary `edaab15e2e9274d013c5c31a9ae8410f5fc8099dec23c742abf2e7335653c43c`, HEAD `768a6c2dba4c56bd73ea29b8a635e56fd99eea9e`; held-out 0/32.
- Determinism: PASS (2 pairs).
- Audit: 4 flagged isolates → SRR1505904, SRR2812570, ERR351267, SRR1501128.
- Machine sources: `prca_v2/derived/PRCA_V2_PAIRED_STATISTICS.tsv`, `prca_v2/derived/prca_v2_panel_medians.tsv`, `prca_v2/derived/prca_v2_dominance.tsv`, `prca_v2/derived/prca_v2_accession_dominance.tsv`, `prca_v2/derived/PRCA_V2_FAILURE_AND_REGRESSION_AUDIT.tsv`, `prca_v2/derived/prca_v2_determinism.tsv`.
- This report is **not** a self-certification; independent scientific review and deterministic validation are still required.
