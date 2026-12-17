# fastBact M7 Blind Evaluation Protocol — Frozen 16-Strain M5 Held-Out Panel

- **Record**: `M7_BLIND_EVALUATION_PROTOCOL`, version 1.1 (amended 2026-12-15; G2 and G5 only)
- **Timestamp**: `2026-12-15T18:25+08:00`
- **Task**: `M7-Prep` — protocol freeze and data-readiness check for the frozen 16-strain / 32-group M5 held-out blind panel
- **Protocol state**: **FROZEN BEFORE PANEL DOWNLOAD AND BEFORE ANY ASSEMBLY** (`HELDOUT_PANEL_LOCKED = TRUE`; `EXECUTION_COUNT = 0 / 32`; panel FASTQs on disk = `0 / 32`; panel references on disk = `0 / 16`)
- **Authority**: `FINAL_AUTHORIZATION_AUTHORITY` authorizes the download and Slurm execution steps listed below. This document is not a self-certification and grants no execution authorization by itself.
- **Governing policy**: `<HOME>/.config/ai-collaboration/POLICY.md` V4.0 (read in full before acting)
- **Governing panel**: `<DATA_ROOT>/reports/M5_HELDOUT_PANEL_PREDECLARATION.md` (frozen `2026-12-07T19:00+08:00`)

---

## 1. Frozen Release Candidate Binding

| Item | Frozen value |
|---|---|
| Branch | `feature/m6b3-stage4-outer-rde` |
| Commit (`HEAD`) | `768a6c2dba4c56bd73ea29b8a635e56fd99eea9e` |
| Worktree | `<WORKTREES>/fastBact-m6b3-worktree` (clean at preflight) |
| Release binary | `<WORKTREES>/fastBact-m6b3-worktree/target/release/fastBact` |
| Binary SHA-256 | `edaab15e2e9274d013c5c31a9ae8410f5fc8099dec23c742abf2e7335653c43c` |
| `src/resolve/exspander.rs` SHA-256 | `310e0c080bf8abb62bd4a300a285f9560d4da781b3ca889636640c90cf500d94` |
| `src/resolve/mapper.rs` SHA-256 | `f93e6c9b62b5d5ab38d954f70729c79b70a888c01aa083ad02ad5f80be90ccb1` |
| `main` | `23e60aafade665b54ce3a8450f9d833172a62297` — **untouched**; no merge, push, or tag |
| QUAST | `<HOME>/.local/bin/quast.py` SHA-256 `c4eb3a06ad55da56dd1a22fc87748ce066277088d59f8bc9673418d4b69f347a`, **v5.2.0** |
| Resource profile | `M2B-RES-V2.0` `B4`: Slurm partition `qcpu_18i`, `8` CPUs, `16 GiB` (`--cpus-per-task=8 --mem=16G`) |
| Per-job wall limit | `5,400 s` (`1.5 h`), matching PRCA-v2 |
| Zero-change rule | ZERO Rust source modifications, ZERO recompilation, ZERO changes to `exspander.rs` / `mapper.rs`, ZERO changes to frozen contracts/thresholds/references |

Every assembly job must re-verify inside the job, before opening a FASTQ, that: worktree `HEAD` = `768a6c2d…`, tree is clean, binary SHA-256 = `edaab15e…`, and the four frozen source hashes match. A mismatch aborts the job with a non-zero exit status and is retained as a protocol event.

### 1.1 Frozen commands

**fastBact** (identical to M5/PRCA-v2 parameter set):

```
fastBact -1 <R1.fastq.gz> -2 <R2.fastq.gz> -o <OUT> -t 8 \
         --min-len 500 --kmers auto --depth 120 --read-correction <off|auto>
```

**Competitors** (matching `M2B-RES-V2.0` B4 parameter mapping; native workflows, same 8 threads / 16 GiB):

```
# SPAdes 4.2.0
spades.py -1 <R1.fastq.gz> -2 <R2.fastq.gz> -o <OUT> -t 8 -m 16
# Shovill 1.1.0
shovill --R1 <R1.fastq.gz> --R2 <R2.fastq.gz> --outdir <OUT> --cpus 8 --ram 16
# SKESA 2.5.1
skesa --reads <R1.fastq.gz>,<R2.fastq.gz> --cores 8 --memory 16 --contigs_out <OUT/contigs.fa>
```

**QUAST v5.2.0 dual-channel** (for every completed assembly of every arm):

```
quast.py --threads 8 --min-contig 500 -r <REF.fna> -o <QUAST_500> <contigs.fa>   # PRIMARY channel
quast.py --threads 8 --min-contig 200 -r <REF.fna> -o <QUAST_200> <contigs.fa>   # SECONDARY channel
```

No other assembler (including Unicycler) is in scope for the M7 blind panel. Competitors are evaluated on the same 16 strains, same reference file, same 8C/16G profile, and both QUAST channels. No competitor result may be reused from another panel.

---

## 2. Touch-Once Rule and Blindness Contract

1. **Locked matrix**:
   - fastBact release candidate: **16 strains × 2 read-correction modes (`off`, `auto`) = 32 groups**. This is the frozen M5 predeclaration matrix (§4.4) and the meaning of the `0 / 32` lock.
   - Competitors: **16 strains × 3 tools = 48 groups** (`SPAdes 4.2.0`, `Shovill 1.1.0`, `SKESA 2.5.1`), one mode each (native default matching B4).
   - Total planned assembly groups: **80**. Each completed assembly produces one primary (`500`) and one secondary (`200`) QUAST report.
2. **Current count**: **`0 / 32` fastBact groups executed**; `0 / 48` competitor groups executed; `0 / 32` panel FASTQs present; `0 / 16` panel references present.
3. **Touch-Once**: after preflight passes, each of the 80 groups may be executed **at most once**. No rerun, no parameter tweak, no alternate k/tool setting, no substitution, no drop, no addition, no early stopping, and no result-driven re-execution.
   - A preflight abort that occurs **before any read is opened** (hash/input gate failure) is not counted as an assembly group attempt; it must be logged, fixed only in infrastructure, and re-submitted once.
   - Once a job starts reading FASTQ, any outcome — `COMPLETED`, `FAILED`, `TIMEOUT`, `OOM_KILLED`, cancelled, or partial output — is **terminal and retained**. It is never rerun and never silently repaired.
4. **No peeking / no interim decisions**: all 80 groups and both QUAST channels must finish before unblinding or computing any GO/HOLD gate. Interim outputs may be checked only for file integrity and protocol compliance, not for scientific comparison.
5. **Reserves**: the six predeclared M5 alternates remain unused and are not substituted for any panel member. Panel membership is frozen.
6. **Gate timing**: M7 execution begins only after explicit user approval of (a) the download command list in §5 and (b) the CPU-hours budget in §4. Any failed panel-member fetch/MD5/reference check before execution is handled only per M5 predeclaration §4.3/§4.5 with user authorization and documented in the report.

---

## 3. QUAST Dual-Channel, Failure Retention, and Statistical Contract

### 3.1 QUAST dual-channel reporting

- **Primary channel**: `--min-contig 500`. All GO/HOLD release gates use this channel unless explicitly stated.
- **Secondary channel**: `--min-contig 200`. Reported in full for sensitivity and hard misassembly certainty; a new extensive/local event present only at 200 is still retained and disclosed.
- Per-assembly metrics extracted verbatim from QUAST reports: `# contigs`, `Total length`, `Largest contig`, `N50`, `NGA50`, `L50`, `Genome fraction (%)`, `Duplication ratio`, `# misassemblies` (extensive), `# local misassemblies`, `# mismatches per 100 kbp`, `# indels per 100 kbp`, `# unaligned contigs`, plus contig counts ≥500 bp (500 channel) and ≥200 bp (200 channel).
- Per-assembly telemetry also records: tool/version, binary SHA-256, git revision, exact command, input SHA-256/MD5, reference path + SHA-256, Slurm job ID, node, exit code, wall time (`ElapsedRaw`), peak RSS, allocated CPUs/memory, output hashes (`contigs.fa`, and `assembly_graph.gfa` for fastBact), and QUAST version/hash.
- Any missing metric or missing report is recorded as `NA` with an explicit reason. **`NA` is never converted to 0, never dropped from the failure-rate denominator, and never treated as a win/tie.**

### 3.2 Strict failure / timeout / OOM retention

Every one of the 80 groups has exactly one terminal status row in `M7_BLIND_RESULTS.tsv` (and per-isolate audit):

`COMPLETED` | `FAILED` | `TIMEOUT` | `OOM_KILLED` | `CANCELLED` | `PREFLIGHT_ABORT` (documented separately, not counted as attempt).

- Non-`COMPLETED` rows are **retained in all summary counts and paired-statistics denominators**; metrics stay `NA` with reason.
- For paired comparisons, a pair is valid only when **both** arms are `COMPLETED` with numeric metric values. Complete-case paired statistics are computed on valid pairs; the total eligible isolates is always reported alongside `n_valid_pairs`, per-arm completion/failure/missing rates, and every excluded pair's reason.
- **Never** reclassify a failure as zero, impute, substitute another run, or exclude an isolate from the denominator to improve a result.
- Resource gate handling: timeout at 5,400 s or OOM under 16 GiB is a factual outcome; it triggers **HOLD** when it occurs in the primary fastBact arm and is reported as comparator failure when it occurs in a competitor arm. No escalation to another memory profile is authorized within M7.

### 3.3 Full paired statistics (pre-declared)

For each comparator (`SPAdes`, `Shovill`, `SKESA`) against `fastBact --read-correction off` (primary) and against `fastBact --read-correction auto` (secondary), across both QUAST channels, compute:

1. Per-isolate paired table: fastBact value, comparator value, paired diff (`fastBact − comparator`), paired ratio (`comparator / fastBact`), status flags.
2. Summary per metric: `n_eligible_isolates = 16`, `n_completed` per arm, `n_valid_pairs`, per-arm failure rate, missing-data rate, `win / tie / loss` counts (with missing pairs not counted as wins/ties/losses; separately reported).
3. Median paired difference, median paired ratio, IQR of difference and ratio, min/max, and **bootstrap 95% percentile CI of the median** with **10,000 resamples, seed `20261214`** (same convention as PRCA-v2).
4. Metrics: extensive misassemblies, local misassemblies, mismatches/100 kbp, indels/100 kbp, genome fraction %, NGA50, N50, contigs ≥500 bp (and ≥200 bp for the secondary channel), wall time, peak RSS, plus derived failure/timeout/OOM counts.
5. Ratio convention (PRCA-v2): ratios are `comparator / fastBact`; for cost metrics >1 favors fastBact, for NGA50/N50 <1 favors fastBact. Diffs are `fastBact − comparator`.
6. Pareto dominance on the 10-metric panel-median vector (extensive, local, mismatches, indels, GF, NGA50, N50, contigs ≥500, wall, peak RSS); a missing value makes a dominance comparison `False`, never a win.
7. Tool failure comparison: report per-tool completion counts and reasons verbatim; no NA-fill-zero.

---

## 4. `qcpu_18i` CPU-Hours Budget Estimate (8 CPUs / 16 GiB, `M2B-RES-V2.0` B4)

**Accounting definition**: allocated CPU-hours per job = `ElapsedRaw_s × 8 / 3600`, exactly as in PRCA-v2 / M6B3 ledgers. All assembly + QUAST-on-compute jobs are `qcpu_18i` (`--cpus-per-task=8 --mem=16G`). No fastBact/QUAST/competitor process runs on a login node.

**Panel input volume** (from ENA metadata; MD5/bytes verified against predeclaration): total bases = `16,814,147,660` = **16.814 Gb**; 16 strains; panel genome total = `73,791,718 bp`.

**Pre-declared estimation formula**: historical same-panel B4 rates (`PRCA_V2_COMPARATIVE_MATRIX.tsv` for fastBact `PRCA_V2_B4_8C_16G`; `B4_M2B-RES-V2.0` rows for competitors), expressed as median assembly wall-seconds per Gb of input bases (fastBact off = `281.8 s/Gb`; SPAdes = `1,188.7 s/Gb`; Shovill = `906.0 s/Gb`; SKESA = `429.7 s/Gb`), multiplied by panel `16.814 Gb`, plus a **30 s wall / 8-CPU allowance per run for QUAST v5.2.0 dual-channel** (`1.067 CPU-h` per 16 runs). For `--read-correction auto`, apply the historical M4 held-out median auto/off wall ratio (`1.386`) to assembly time and add the same QUAST allowance.

| Arm | Groups | Point estimate CPU-h | 1.5× cap (`ceil` to 5 CPU-h) |
|---|---:|---:|---:|
| `fastBact edaab15e --read-correction off` (**default / primary release arm**) | 16 | **11.6** | **20.0** |
| `fastBact edaab15e --read-correction auto` (**predeclared secondary arm**) | 16 | **15.7** | **25.0** |
| **fastBact dual-run `{off, auto}` total** | **32** | **27.3** | **45.0** |
| `SPAdes 4.2.0` | 16 | **45.5** | **70.0** |
| `Shovill 1.1.0` | 16 | **34.9** | **55.0** |
| `SKESA 2.5.1` | 16 | **17.1** | **30.0** |
| **Total, fastBact primary `off` only + 3 competitors** | **64** | **109.1** | **175.0** |
| **Total, fastBact dual-run `{off, auto}` + 3 competitors** | **80** | **124.8** | **200.0** |

**Explicit answer on fastBact modes**: The frozen M5 predeclaration (§4.4) requires **both** `--read-correction off` and `--read-correction auto` for all 16 strains (`32` groups = the locked `0 / 32` matrix). `--read-correction off` remains the **default/release-gate primary arm**; `auto` is a frozen secondary arm and is also executed once. Running `off` only would reduce the Touch-Once matrix to 16 and would require an explicit `FINAL_AUTHORIZATION_AUTHORITY` amendment before any run; the default protocol budget is therefore the **200.0 CPU-h** dual-run total (or **175.0 CPU-h** if the user formally narrows to off-only + competitors). Point estimates are central estimates, not guaranteed actuals.

**Budget control**:
- Per-job wall cap `5,400 s` = `12.0 CPU-h`; theoretical worst case if all 80 jobs timed out is 960 CPU-h, but the authorized submission budget is the table cap above.
- Stop submitting if cumulative allocated CPU-hours reaches the approved cap; record every job (`ElapsedRaw × 8 / 3600`), including failed/timed-out/cancelled jobs, in `M7_BLIND_SLURM_ACCOUNTING.tsv`.
- Sensitivity note: using p75 `s/Gb` instead of median raises point estimates to fastBact off `12.1`, SPAdes `53.5`, Shovill `41.5`, SKESA `20.6` CPU-h; the 1.5× caps above provide headroom for the panel's high coverage (up to 484×), high GC (67.8%), 5-plasmid, and two-chromosome strains. SKESA remains the highest OOM-risk arm under 16 GiB (historical max RSS 13.535 GiB); any OOM is retained as a SKESA failure.

---

## 5. Data Readiness Status, Disk Space, and Download Commands (Awaiting User Approval)

### 5.1 Readiness checked on 2026-12-15 (read-only, no download)

| Asset | Required | Present on disk | Status |
|---|---:|---:|---|
| Panel FASTQ pairs / files | 16 pairs / 32 `.fastq.gz` | **0 / 0** | `PENDING_DOWNLOAD` — exact total size `13,993,592,686 bytes` = **13.03 GiB** (ENA `fastq_bytes`, 16/16 rows match predeclaration) |
| ENA MD5s | 32 | metadata file contains 32/32; **32/32 MD5s and 32/32 byte sizes match frozen predeclaration** | `READY` — frozen digests available in `sources/skesa_rts56_ena_metadata.tsv` and M5 predeclaration §2 |
| Panel reference FASTAs | 16 (`{run}_ref.fna`) | **0 / 16** | `PENDING_DOWNLOAD` — `GCF_*_genomic.fna.gz` from frozen `ftppath_refseq`, decompressed; total uncompressed genome length `73,791,718 bp` ≈ **70.4 MiB**; compressed estimate ≈ **21.6 MB (~20.6 MiB)** (historical RefSeq `_genomic.fna.gz`/fna ratio median `0.292`); exact compressed size confirmed at fetch |
| Reference BioSample gate | 16/16 `BIOSAMPLE_EXACT` | verified in predeclaration; must be re-asserted at fetch | `READY_TO_REASSERT` |
| Existing `raw/SKESA_RTS_56/` | 54 files = 27 excluded isolates | 54 files present, untouched | **Do not use** for M7; zero overlap with panel; unchanged |
| Existing `references/` | 27 historical refs | present, untouched | **Do not substitute**; select panel refs by `{run}_ref.fna` under new `references/m5_heldout/` |
| Disk (`df -h ~/fastbact-benchmark-data/`) | sufficient | `<HPC_FS>` (`tibhpcfs`): Size `11P`, Used `3.6P`, **Avail `7.5P` (8,389,057,818,132,480 bytes, 33% used)** | **PASS** |

### 5.2 Disk-space estimate

- Panel FASTQs (exact ENA sizes): `13,993,592,686 B` = **13.03 GiB / 13.99 GB**.
- Panel references: raw `73.79 Mbp` ≈ **70.4 MiB** uncompressed + **~20.6 MiB** `.fna.gz` (≈ `0.09 GiB` total); keep both `.fna.gz` and `{run}_ref.fna` for provenance.
- Assembly/QUAST outputs and temporary files: historical PRCA/M2B B4 worst per-run observed `disk_bytes`: SPAdes `1,870.1 MiB` × 16 = **29.22 GiB** if all 16 retained; fastBact `18.5 MiB` × 16 = `0.29 GiB`; Shovill `23.7 MiB` × 16 = `0.37 GiB`; SKESA `9.7 MiB` × 16 = `0.15 GiB`; plus dual QUAST outputs (small, typically tens of MiB per run) — budget **~31–35 GiB** for all outputs/temp.
- **Total disk needed**: FASTQs `13.03 GiB` + refs `~0.09 GiB` + outputs/temp `~31 GiB` ≈ **44.2 GiB**; recommend reserving **≥50 GiB** free before download/execution. Available `7.5 PiB` exceeds this by >100,000×. No disk blocker.
- Note: FASTQs are read gzipped directly; no decompression space needed. `aria2c` partial files use the same destination size.

### 5.3 Exact download command list (execute ONLY after user approval)

No download has been performed by M7-Prep. The command below is the frozen, resumable, MD5- and BioSample-verified fetch procedure (adapted directly from `m4_validation/fetch_m4_heldout.py`). Save it verbatim as `<DATA_ROOT>/m7_blind/fetch_m7_panel.py` and run:

```
python3 <DATA_ROOT>/m7_blind/fetch_m7_panel.py
```

```python
#!/usr/bin/env python3
"""Fetch + verify the frozen 16-strain M5 held-out panel: 32 FASTQs (ENA MD5) + 16 BIOSAMPLE_EXACT RefSeq genomes."""
import csv, hashlib, json, os, subprocess, time, urllib.parse, urllib.request
from pathlib import Path

ROOT = Path("<DATA_ROOT>")
RAW = ROOT / "raw/SKESA_RTS_56"
REF = ROOT / "references/m5_heldout"
MANIFEST = ROOT / "m7_blind/m7_panel_fetch_manifest.tsv"
ARIA = "<HOME>/.conda/envs/LineaBact/bin/aria2c"

# Frozen panel: run -> (BioSample, RefSeq assembly, R1 md5, R2 md5, R1 bytes, R2 bytes)
PANEL = {
 "SRR2821368": ("SAMN03996294", "GCF_001559195.1", "3cf4c393c298f2c8da0bcfa68e800d25", "fc17a71e6ab16f02044b612494c0154f", 252703347, 255601233),
 "SRR1501122": ("SAMN02786843", "GCF_000714655.1", "3b421b35cfb0da7d3b0288192411540e", "73b28642cc8cd40b9369769a10ef0ebc", 280179009, 260468328),
 "SRR1427243": ("SAMN02713685", "GCF_000695935.1", "cc85bacc174eff8884f9c2513f3ed44c", "c8a0700cd0a5c990ab3f6b3f8249c2bb", 295574500, 263001081),
 "SRR2817810": ("SAMN03996327", "GCF_001558255.2", "9e52ddcde972a9dfe7887d8ccd0d5b7d", "ccef2f3f965224b0bf943c9441717b9e", 120049098, 118914126),
 "SRR2818127": ("SAMN03996334", "GCF_001558515.2", "3839ce5ceb8da9c72c309fc07b893018", "e43bea358d48c5560de6a4cd5b6281d0", 670768897, 674792248),
 "SRR2819094": ("SAMN03996269", "GCF_001559115.2", "0e47cb13efb9161127e6fa7e11367970", "e7a92bd2fa354318c475c97f9967da18", 512891261, 502672514),
 "SRR2820641": ("SAMN03996285", "GCF_001558775.1", "8e962e13d9b6a0919c4efd0030e79007", "7ceee69672bf60a168f77aeec626cd6c", 427257932, 419900449),
 "SRR2820294": ("SAMN03996280", "GCF_001558375.2", "6399f5baa30f1a511a32b5daa6e0b868", "a5704c06dfba89d9d3691d051d8e6333", 480693129, 473335299),
 "SRR2820663": ("SAMN03996292", "GCF_001558855.2", "bfe982f1d56212a6706a95ed527784bd", "297ff32e5290eaf63b41ba938091d8f1", 573336853, 569783153),
 "SRR2823701": ("SAMN03996316", "GCF_001558895.2", "6f11e1d4f005d850ecaaa5ba8c92fd1a", "055f56fd238522f0423288d9068cb2d9", 635678271, 633939154),
 "SRR2819198": ("SAMN03996271", "GCF_001559135.2", "0bd81851aed8801e8972e8b812fb3041", "bce7286c7920431ca7d968d3b502a391", 575296475, 573253899),
 "SRR2822442": ("SAMN03996307", "GCF_001558735.2", "363dc50cb513a62de6d1c536ee47f869", "c8917218145edc3423a632e71e792575", 555039295, 554593637),
 "SRR2822309": ("SAMN03996303", "GCF_001559255.2", "c6665d937c4a8d5a13d14f8e99380d80", "908c0417e071e195b5e858b9ab8791d1", 446375473, 445421647),
 "SRR2820617": ("SAMN03996283", "GCF_001593585.2", "b719508575d450b3171d6c031f86e120", "1bcecd0c7a0d89fa1d34c1a764d233ca", 261670763, 261268344),
 "SRR2821773": ("SAMN03996300", "GCF_001559235.2", "f9e0890b480587560a81692ed458a8dc", "a51aa5c9bceb450b014d13f4970fad76", 423339162, 423747745),
 "SRR2822462": ("SAMN03996309", "GCF_001558935.2", "1206f613350d5ee6dbd8369b5db147dc", "dbcf41c1ea66d46b0236534572becb4e", 526637182, 525409182),
}

def md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def download(url, dest):
    dest = Path(dest)
    for attempt in range(1, 4):
        try:
            if os.path.exists(ARIA):
                subprocess.run([ARIA, "-x", "2", "-s", "2", "-k", "1M", "--continue=true",
                    "--max-tries=5", "--retry-wait=5", "--connect-timeout=20", "--timeout=60",
                    "--console-log-level=warn", "--summary-interval=30",
                    "-d", str(dest.parent), "-o", dest.name, url], check=True)
                return
        except Exception as e:
            print(f"RETRY {attempt} {url}: {e}", flush=True)
            time.sleep(5)
    tmp = str(dest) + ".part"
    urllib.request.urlretrieve(url, tmp)
    os.replace(tmp, dest)

def main():
    RAW.mkdir(parents=True, exist_ok=True)
    REF.mkdir(parents=True, exist_ok=True)
    meta = {r["run_accession"]: r for r in csv.DictReader(
        open(ROOT / "sources/skesa_rts56_ena_metadata.tsv"), delimiter="\t")}
    rows = []
    for acc, (biosample, asm, m1, m2, b1, b2) in sorted(PANEL.items()):
        r = meta[acc]
        assert r["sample_accession"] == biosample
        assert r["fastq_md5"].split(";") == [m1, m2]
        assert [int(x) for x in r["fastq_bytes"].split(";")] == [b1, b2]
        urls = ["https://" + u for u in r["fastq_ftp"].split(";")]
        for u, expected, exp_bytes in zip(urls, [m1, m2], [b1, b2]):
            fname = u.split("/")[-1]
            dest = RAW / fname
            if not (dest.exists() and dest.stat().st_size == exp_bytes and md5_file(dest) == expected):
                print(f"DOWNLOADING {u}", flush=True)
                download(u, dest)
            assert dest.stat().st_size == exp_bytes and md5_file(dest) == expected, f"MD5/size mismatch {fname}"
            print(f"VERIFIED {fname} md5={expected} bytes={exp_bytes}", flush=True)
        # Reference: resolve frozen RefSeq accession via BioSample-exact lookup, fetch ftppath_refseq
        ref_out = REF / f"{acc}_ref.fna"
        gz_out = REF / f"{acc}_{asm}.fna.gz"
        if not (ref_out.exists() and ref_out.stat().st_size > 10000):
            es = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=assembly&term=" + \
                 urllib.parse.quote(f'{biosample}[BioSample] AND "complete genome"[Filter]') + "&retmode=json"
            ids = json.load(urllib.request.urlopen(es, timeout=30))["esearchresult"]["idlist"]
            assert ids, f"no assembly for {acc} {biosample}"
            su = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=assembly&id={ids[0]}&retmode=json"
            doc = json.load(urllib.request.urlopen(su, timeout=30))["result"][ids[0]]
            assert doc.get("assemblyaccession", "").split(".")[0].endswith(asm.split(".")[0]) and \
                   doc.get("assemblyaccession", "") == asm, f"assembly mismatch {acc}: {doc.get('assemblyaccession')} != {asm}"
            ftp = doc.get("ftppath_refseq") or doc.get("ftppath_genbank")
            assert ftp, f"no ftp path for {acc}"
            base = ftp.split("/")[-1]
            rep = ftp.replace("ftp://", "https://") + f"/{base}_assembly_report.txt"
            rep_txt = urllib.request.urlopen(rep, timeout=30).read().decode()
            assert any(line.startswith("# BioSample:") and biosample in line for line in rep_txt.splitlines()), \
                   f"BioSample report mismatch {acc}"
            fna = ftp.replace("ftp://", "https://") + f"/{base}_genomic.fna.gz"
            download(fna, gz_out)
            with open(ref_out, "wb") as out:
                subprocess.run(["gunzip", "-c", str(gz_out)], stdout=out, check=True)
        print(f"REF_VERIFIED {acc} {asm} {biosample} -> {ref_out}", flush=True)
        rows.append((acc, biosample, asm, m1, m2, str(ref_out)))
    with open(MANIFEST, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["run_accession", "biosample", "assembly_accession", "fastq_md5_r1", "fastq_md5_r2", "ref_path"])
        w.writerows(rows)
    print("FETCH_M7_PANEL_DONE_16_ISOLATES_32_FASTQS_16_REFS")

if __name__ == "__main__":
    main()
```

Pre-fetch/post-fetch checks required before any assembly: `32/32` FASTA MD5 and byte size match the frozen table; `16/16` reference `{run}_ref.fna` decompressed successfully; `16/16` assembly report `# BioSample` equals the run BioSample; `32/32` panel FASTQ files present and no extra panel accessions; panel reference MD5s recorded in `m7_panel_fetch_manifest.tsv`. The existing 54 excluded FASTQ files and 41 historical reference files are not modified.

---

## 6. Objective Pre-Declared `GO / HOLD` Release Gates

All gates are evaluated once, after all 80 groups finish, on the **primary QUAST 500 channel** unless stated. `HOLD` is the default if any required condition is unmet, missing, or non-evaluable. No gate may be relaxed or added after unblinding.

### 6.1 Hard gates (all must pass for `GO`)

| Gate | Objective criterion | Failure consequence |
|---|---|---|
| **G0 — Panel integrity & touch-once** | 16/16 FASTQ pairs MD5/byte verified; 16/16 `BIOSAMPLE_EXACT` references verified; 80/80 terminal outcomes recorded; `0` unauthorized reruns/substitutions; every job has valid binary/HEAD/hash binding | `HOLD` (protocol breach) |
| **G1 — fastBact primary completeness** | `fastBact --read-correction off`: 16/16 `COMPLETED` with valid QUAST 500 **and** 200 reports; 0 `FAILED`, 0 `TIMEOUT`, 0 `OOM_KILLED` | `HOLD` |
| **G2 — Accuracy hard veto (both channels; amended v1.1)** | **Raw paired layer**: `fastBact --read-correction off` aggregated raw QUAST extensive and local calls at `--min-contig 500` (primary) and `--min-contig 200` (secondary) are each ≤ all completed paired competitors (`SPAdes 4.2.0`, `Shovill 1.1.0`, `SKESA 2.5.1`), with no `NA` misassembly values. **Net algorithm veto layer**: all `fastBact off` raw calls are retained and disclosed; any non-zero call is adjudicated using pre-declared read-only forensics (competitor coordinate check + QNAME-dedup & orientation/insert-size filtered BAM). Calls confirmed as `VERIFIED_REF_OR_PLASMID_ARTIFACT` or `VERIFIED_BIOLOGICAL_SV` do not trigger `HOLD`; `>= 1` `fastBact`-unique `TRUE_ALGORITHM_MISASSEMBLY` or `UNRESOLVED` call triggers `G2 FAIL -> HOLD`. | `HOLD` |
| **G3 — Resource gate** | Every primary `off` run: wall ≤ `5,400 s` and peak RSS `< 4.0 GiB` (8C/16G allocation; no OOM). Report product target ≤ `2.0 GiB` as an observed metric. | `HOLD` |
| **G4 — No comparator dominance** | On the 10-metric median vector (extensive, local, mismatches/100 kbp, indels/100 kbp, GF, NGA50, N50, contigs ≥500, wall, peak RSS), no competitor (`SPAdes 4.2.0`, `Shovill 1.1.0`, `SKESA 2.5.1`) dominates `fastBact off`; requires `n_valid_pairs ≥ 14/16` per comparator, otherwise `HOLD (inconclusive)` | `HOLD` if dominated or <14 valid pairs |
| **G5 — Base-accuracy competitiveness (amended v1.1)** | `fastBact off` on the `--min-contig 500` primary channel has median mismatches/100 kbp and median indels/100 kbp both `<= min(3 competitor medians) + 0.10`, and both strictly `<= SPAdes 4.2.0` and `Shovill 1.1.0` medians (complete pairs only; NA never counts as a win). | `HOLD` if either condition fails |
| **G6 — Completeness floor** | `fastBact off` median genome fraction ≥ `97.0%`, and median paired GF deficit vs the best comparator ≤ `1.0 pp` (if fastBact is behind; if ahead, automatically passes); no NA values in `fastBact off` GF | `HOLD` |
| **G7 — Secondary arm transparency** | `fastBact --read-correction auto`: 16/16 terminal outcomes recorded with QUAST 500/200 (failures retained, no NA-zero); report auto vs off deltas, misassemblies, GF, NGA50, RSS, wall. Any auto failure/OOM/timeout is disclosed; `auto` never replaces `off` as release arm. | `HOLD` if auto matrix incomplete or undisclosed; `GO` with disclosure allowed if primary `off` passes G0–G6 |
| **G8 — Independent review & deterministic validation** | Mandatory independent review (Codex `gpt-6.2-sol HIGH`) and deterministic validation (`opencode-go/gpt-6-luna`) pass on raw evidence after M7 execution; raw tables/hashes auditable | `HOLD` until passed |

### 6.2 Decision

- **`GO_FOR_RELEASE_WITH_DISCLOSURES`** iff G0–G8 all pass. The release is the frozen baseline under F23 Path B with the §7 mandatory disclosures. Only `FINAL_AUTHORIZATION_AUTHORITY` performs merge/push/release.
- **`HOLD`** otherwise. Record the exact failed gate(s), retain all 80 outcomes and QUAST outputs, do not rerun or alter the panel, and do not propose panel-member retuning as if M7 had not run. Any remediation requires new explicit authorization and a fresh blinded evaluation protocol/panel.
- No composite score, no compensation between gates (e.g., faster wall time never offsets a misassembly or a failed gate).

---

## 7. Mandatory F23 Path B Disclosures (must appear verbatim in every release/acceptance/M7 artifact)

### 7.1 Standing F23 / C0-02R disclosure

> The repeat-resolution loop/re-entrancy contract (`F9(b)` versus `T34`) remains formally unresolved (`F23_ALGORITHM_CONTRACT_BLOCKED`; `C0-02R NOT ACCEPTED`). The M5 repeat-resolution optimization line was closed NO-GO on 2026-12-10 with zero validated production admissions and real-data witness feasibility untested. The frozen conservative resolver is unchanged.

### 7.2 Additional Path B required disclosures

- **`F23_ALGORITHM_CONTRACT_BLOCKED`**: standing release blocker; unchanged by this protocol or M7 results.
- **`C0-02R NOT ACCEPTED`**: unchanged.
- **`M5_REPEAT_RESOLUTION_OPTIMIZATION = NO_GO_CLOSED`** (2026-12-10; `FINAL_AUTHORIZATION_AUTHORITY` `CLOSED (NO-GO)`): M5 line terminal; no production integration; real-data recoverability unknown; real-data witness feasibility untested; `0` validated production admissions. M7 evaluates only the frozen release candidate and does not reopen, repair, waive, or accept M5.
- **Default policy `--read-correction off`**: frozen default; `FastBact` release-gate primary arm is `off`; `auto` is optional/secondary and never silently substituted.
- **`SRR1501128` E1 single-strain case**: known single-strain structural event on POOLED26 under M6B-3 (`edaab15e`), disclosed transparently; M6B-4 code freeze — no code iteration for `SRR1501128` E1. The M6B-4-Causal record is `ACCEPTED_WITH_AUTHORIZED_LIMITATIONS` (authorized 2026-12-15); E1 Attribution/Flank Phasing and E2 local-junction limits remain authorized limitations. M7 contains 16 new untouched strains disjoint from `SRR1501128` and POOLED27; results do not modify that disclosure.
- **Path B disposition**: frozen baseline released with explicit authorized limitations; no claim that F23/C0-02R are resolved, no claim of zero real-misassembly rate for all data, and no extrapolation beyond the M7 16-strain panel.

---

## 8. Execution Checklist (post-approval, in order)

1. User approves download command list (§5.3) and CPU-hours budget (§4: 200.0 CPU-h dual-run + competitors, or 175.0 CPU-h off-only + competitors).
2. Run `python3 .../m7_blind/fetch_m7_panel.py`; verify 32/32 MD5+bytes and 16/16 BioSample + reference checks; record manifest.
3. Freeze `m7_panel_fetch_manifest.tsv` and validate no overlap with POOLED27; confirm `EXECUTION_COUNT = 0 / 32`.
4. Submit 80 single-attempt groups (32 fastBact + 48 competitor) + dual QUAST on `qcpu_18i` 8C/16G with in-job hash binding; retain all terminal states; record allocation in `M7_BLIND_SLURM_ACCOUNTING.tsv`.
5. After all 80 groups finish, unblind once; compute paired statistics (§3.3); evaluate gates G0–G8 (§6); produce `M7_BLIND_EVALUATION_REPORT.md` + `M7_BLIND_RESULTS.tsv` + QUAST raw products with all mandatory disclosures (§7).
6. Independent Sol review and Luna deterministic validation; user receives `GO_FOR_RELEASE_WITH_DISCLOSURES` or `HOLD`. No merge, push, tag, or release without `FINAL_AUTHORIZATION_AUTHORITY`.

---

## 9. Compliance Notes

- M7-Prep wrote only this protocol file; zero Rust edits, zero recompilation, zero assembly/QUAST execution on any panel member, zero FASTQ/reference download into the data tree, zero modification of `main` (`23e60aaf`), `exspander.rs`, `mapper.rs`, or historical evidence.
- Deterministic checks were performed on 2026-12-15 with shell/Python/`sha256sum`/`df`; all numbers in §4–§5 are reproducible from the cited files.
- Evidence anchors: M5 predeclaration; `sources/skesa_rts56_ena_metadata.tsv`; `reports/prca_v2/PRCA_V2_COMPARATIVE_MATRIX.tsv`; `reports/m6b3/M6B3_AB_COMPARISON.tsv`; `reports/m6b3/M6B3_BUILD_RECEIPT.md`; `reports/m6b4_causal/M6B4_CAUSAL_ACCEPTANCE_AND_PATH_B_RECORD.md`; `reports/M5_FINAL_DECISION_RECORD.md`; `reports/M2B_RESOURCE_PROFILE_AMENDMENT.md`; `m4_validation/fetch_m4_heldout.py`.
