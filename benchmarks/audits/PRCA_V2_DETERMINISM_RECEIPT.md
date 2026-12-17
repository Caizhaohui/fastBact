# PRCA-v2 Determinism Receipt

| Field | Value |
|---|---|
| Task | `PRCA-v2` determinism verification |
| Verdict | **`DETERMINISM_PASS` (2/2 bit-for-bit identical)** |
| Binary | frozen M6B-3 release, SHA-256 `edaab15e2e9274d013c5c31a9ae8410f5fc8099dec23c742abf2e7335653c43c` |
| HEAD | `768a6c2dba4c56bd73ea29b8a635e56fd99eea9e` |
| Machine evidence | `prca_v2/derived/prca_v2_determinism.tsv`, `prca_v2/derived/determinism_summary.json` |
| Execution site | Slurm `qcpu_18i`, 8 CPUs / 16 GiB per job (never a login node) |

---

## 1. Protocol

Two accessions were re-assembled from the raw paired-end FASTQ with the **identical** frozen binary, input files, reference and flags used to produce the PRCA-v2 evidence arm:

```
fastBact -1 <R1> -2 <R2> -o <fresh_dir> -t 8 --min-len 500 --kmers auto \
         --depth 120 --read-correction off
```

The rerun wrote to a **fresh directory** (`prca_v2/reruns/<ACC>_rerun2/`), never over the primary output, and re-verified HEAD, clean tree, binary SHA-256 and frozen source hashes inside the job before reading any FASTQ.

| Accession | Primary run | Primary job | Rerun job | Fresh output dir |
|---|---|---|---|---|
| `SRR498276` | `m6b3/runs/SRR498276` (M6B-3, reused) | 3551226 | `3552048_0` | `prca_v2/reruns/SRR498276_rerun2` |
| `SRR1284629` | `m6b3/runs/SRR1284629` (M6B-3, reused) | 3551225 | `3552076_0` | `prca_v2/reruns/SRR1284629_rerun2` |

---

## 2. Results

### `SRR498276` — *Salmonella enterica* Bareilly CFSAN000189 (2x147, 113.8x)

| Artifact | Primary | Rerun | Match |
|---|---|---|---|
| `contigs.fa` SHA-256 | `1d338cdae5dd7064827d9aea4e4999398212e63ee1701a60e54858e34a2a0047` | `1d338cdae5dd7064827d9aea4e4999398212e63ee1701a60e54858e34a2a0047` | ✔ |
| `assembly_graph.gfa` SHA-256 | `eaff7a7aaa353a8787f582b1d1273ecb6c371b752f08ba9840ea292325b9e0db` | `eaff7a7aaa353a8787f582b1d1273ecb6c371b752f08ba9840ea292325b9e0db` | ✔ |
| `contigs.fa` bytes | 4,825,381 | 4,825,381 | ✔ |
| `assembly_graph.gfa` bytes | 4,766,596 | 4,766,596 | ✔ |
| Total contigs / N50 | 83 / 119,802 bp | 83 / 119,802 bp | ✔ |

### `SRR1284629` — *Citrobacter freundii* CFNIH1 (2x200, 124.1x)

| Artifact | Primary | Rerun | Match |
|---|---|---|---|
| `contigs.fa` SHA-256 | `a487823fe59a8b5c06d2b1c74d663539f73bea4f7297d30042c3dfecd4ddd7ce` | `a487823fe59a8b5c06d2b1c74d663539f73bea4f7297d30042c3dfecd4ddd7ce` | ✔ |
| `assembly_graph.gfa` SHA-256 | `e5f92d85cdcec11b98cf97c6429af2a76c866d4c30c78afaa5c312e240c1fb4e` | `e5f92d85cdcec11b98cf97c6429af2a76c866d4c30c78afaa5c312e240c1fb4e` | ✔ |
| `contigs.fa` bytes | 5,364,568 | 5,364,568 | ✔ |
| `assembly_graph.gfa` bytes | 5,300,468 | 5,300,468 | ✔ |
| Total contigs / N50 | 143 / 110,049 bp | 143 / 110,049 bp | ✔ |

---

## 3. Scope and limits of the claim

Confirmed:

- **Bit-for-bit reproducibility of both the FASTA assembly and the GFA assembly graph** for the two designated accessions, under a different Slurm job, a different node allocation and a different output path.
- Path independence: the outputs contain no run-specific path, timestamp or job identifier, so the identical digests are not an artefact of path reuse.

Not claimed:

- Determinism on the other 25 accessions was **not** independently re-run in PRCA-v2 (out of authorized scope); it is `[UNKNOWN]` for them and must not be extrapolated from these two.
- Determinism of `--read-correction auto` and of the polishing stage behaviour on adversarial inputs is outside this receipt.
- Bit-identity is not a statement about biological correctness; accuracy is assessed separately in `PRCA_V2_FAILURE_AND_REGRESSION_AUDIT.md`.

---

## 4. Verdict

`DETERMINISM_PASS` — 2/2 accessions, 4/4 artifacts (2 contigs FASTA + 2 GFA) bit-for-bit identical between independent runs of the frozen `edaab15e` binary. No determinism defect was observed.
