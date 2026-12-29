//! Versioned S1 checkpoint save/load (`--save-s1-spill` / `--resume-s1-spill`).
//!
//! Layout of a checkpoint directory:
//! - `manifest.json`: version, median mate length, k schedule, calibration
//!   (`c1`, `mu`, `sigma`), validated spill summaries/CRC32s, seed/island counts
//! - `pe.bin`: byte-for-byte copy of the anonymous `FBCBPE01` corrected-PE spill
//! - `sr.bin`: byte-for-byte copy of the anonymous `FBCBSR01` SR spill
//! - `seeds.bin`: serialized `Vec<SeedSeq>` (all exact struct fields)
//! - `islands.bin`: serialized isolated 500..=999 bp island `Vec<SeedSeq>`

use crate::engine_v2::local_index::SeedSeq;
use crate::engine_v2::spill::{SpillReader, SrSpillReader, TempSpillFile};
use anyhow::{bail, ensure, Context, Result};
use flate2::Crc;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;

/// Current checkpoint format version (v2 adds seeds/islands CRC-32).
pub const S1_CHECKPOINT_VERSION: u32 = 2;
/// Legacy v1 checkpoint format version (no seed/island CRC-32 fields).
const S1_CHECKPOINT_VERSION_V1: u32 = 1;
const SEEDS_MAGIC: &[u8; 8] = b"FBV2SSEQ";
const SEEDS_VERSION: u32 = 1;

/// Manifest metadata persisted alongside the raw checkpoint payloads.
#[derive(Clone, Debug, PartialEq)]
pub struct S1CheckpointManifest {
    pub version: u32,
    pub median_mate_len: usize,
    pub k_schedule: Vec<usize>,
    pub c1: u32,
    pub mu: f64,
    pub sigma: f64,
    pub pe_pairs: u64,
    pub pe_total_bases: u64,
    pub pe_crc32: u32,
    pub sr_count: u64,
    pub sr_total_bases: u64,
    pub sr_crc32: u32,
    pub seeds_count: usize,
    pub islands_count: usize,
    pub seeds_crc32: Option<u32>,
    pub islands_crc32: Option<u32>,
}

/// Loaded checkpoint plus newly materialized anonymous spill handles.
pub struct LoadedS1Checkpoint {
    pub manifest: S1CheckpointManifest,
    pub seeds: Vec<SeedSeq>,
    pub islands: Vec<SeedSeq>,
    pub pe_spill: TempSpillFile,
    pub sr_spill: TempSpillFile,
}

fn write_manifest(path: &Path, manifest: &S1CheckpointManifest) -> Result<()> {
    let file = File::create(path)
        .with_context(|| format!("failed to create checkpoint manifest {}", path.display()))?;
    let mut w = BufWriter::new(file);
    let schedule = manifest
        .k_schedule
        .iter()
        .map(|k| k.to_string())
        .collect::<Vec<_>>()
        .join(", ");
    writeln!(w, "{{")?;
    writeln!(w, "  \"version\": {},", manifest.version)?;
    writeln!(w, "  \"median_mate_len\": {},", manifest.median_mate_len)?;
    writeln!(w, "  \"k_schedule\": [{}],", schedule)?;
    writeln!(w, "  \"c1\": {},", manifest.c1)?;
    writeln!(w, "  \"mu\": {:.6},", manifest.mu)?;
    writeln!(w, "  \"sigma\": {:.6},", manifest.sigma)?;
    writeln!(w, "  \"pe_pairs\": {},", manifest.pe_pairs)?;
    writeln!(w, "  \"pe_total_bases\": {},", manifest.pe_total_bases)?;
    writeln!(w, "  \"pe_crc32\": {},", manifest.pe_crc32)?;
    writeln!(w, "  \"sr_count\": {},", manifest.sr_count)?;
    writeln!(w, "  \"sr_total_bases\": {},", manifest.sr_total_bases)?;
    writeln!(w, "  \"sr_crc32\": {},", manifest.sr_crc32)?;
    writeln!(w, "  \"seeds_count\": {},", manifest.seeds_count)?;
    if let Some(seeds_crc32) = manifest.seeds_crc32 {
        writeln!(w, "  \"seeds_crc32\": {},", seeds_crc32)?;
    }
    if let Some(islands_crc32) = manifest.islands_crc32 {
        writeln!(w, "  \"islands_crc32\": {},", islands_crc32)?;
    }
    writeln!(w, "  \"islands_count\": {}", manifest.islands_count)?;
    writeln!(w, "}}")?;
    w.flush()?;
    w.into_inner()
        .map_err(|e| anyhow::anyhow!("failed to finalize checkpoint manifest: {e}"))?
        .sync_all()
        .with_context(|| format!("failed to sync checkpoint manifest {}", path.display()))?;
    Ok(())
}

fn json_value_after<'a>(text: &'a str, key: &str) -> Result<&'a str> {
    let needle = format!("\"{}\"", key);
    let pos = text
        .find(&needle)
        .ok_or_else(|| anyhow::anyhow!("checkpoint manifest missing field {}", key))?;
    let rest = &text[pos + needle.len()..];
    let rest = rest
        .trim_start()
        .strip_prefix(':')
        .ok_or_else(|| anyhow::anyhow!("checkpoint manifest field {} missing ':'", key))?
        .trim_start();
    if rest.is_empty() {
        bail!("checkpoint manifest field {} has empty value", key);
    }
    Ok(rest)
}

fn json_parse_u64(text: &str, key: &str) -> Result<u64> {
    let rest = json_value_after(text, key)?;
    let digits: String = rest.chars().take_while(|c| c.is_ascii_digit()).collect();
    ensure!(
        !digits.is_empty(),
        "checkpoint manifest field {} is not a non-negative integer",
        key
    );
    digits
        .parse::<u64>()
        .with_context(|| format!("invalid integer in checkpoint manifest field {}", key))
}

fn json_parse_f64(text: &str, key: &str) -> Result<f64> {
    let rest = json_value_after(text, key)?;
    let token: String = rest
        .chars()
        .take_while(|c| c.is_ascii_digit() || matches!(c, '.' | '-' | '+' | 'e' | 'E'))
        .collect();
    ensure!(
        !token.is_empty(),
        "checkpoint manifest field {} is not a floating-point number",
        key
    );
    token
        .parse::<f64>()
        .with_context(|| format!("invalid float in checkpoint manifest field {}", key))
}

fn json_parse_optional_u32(text: &str, key: &str) -> Result<Option<u32>> {
    let needle = format!("\"{}\"", key);
    if !text.contains(&needle) {
        return Ok(None);
    }
    let value = u32::try_from(json_parse_u64(text, key)?)
        .with_context(|| format!("manifest {} overflows u32", key))?;
    Ok(Some(value))
}

fn json_parse_usize_array(text: &str, key: &str) -> Result<Vec<usize>> {
    let rest = json_value_after(text, key)?;
    let rest = rest
        .strip_prefix('[')
        .ok_or_else(|| anyhow::anyhow!("checkpoint manifest field {} must be an array", key))?;
    let end = rest
        .find(']')
        .ok_or_else(|| anyhow::anyhow!("checkpoint manifest array {} is unterminated", key))?;
    let body = &rest[..end];
    let mut out = Vec::new();
    for part in body.split(',') {
        let t = part.trim();
        if t.is_empty() {
            continue;
        }
        out.push(
            t.parse::<usize>()
                .with_context(|| format!("invalid array entry {:?} in manifest {}", t, key))?,
        );
    }
    ensure!(
        !out.is_empty(),
        "checkpoint manifest array {} is empty",
        key
    );
    Ok(out)
}

fn parse_manifest(text: &str) -> Result<S1CheckpointManifest> {
    let manifest = S1CheckpointManifest {
        version: u32::try_from(json_parse_u64(text, "version")?)
            .context("manifest version overflows u32")?,
        median_mate_len: usize::try_from(json_parse_u64(text, "median_mate_len")?)
            .context("manifest median_mate_len overflows usize")?,
        k_schedule: json_parse_usize_array(text, "k_schedule")?,
        c1: u32::try_from(json_parse_u64(text, "c1")?).context("manifest c1 overflows u32")?,
        mu: json_parse_f64(text, "mu")?,
        sigma: json_parse_f64(text, "sigma")?,
        pe_pairs: json_parse_u64(text, "pe_pairs")?,
        pe_total_bases: json_parse_u64(text, "pe_total_bases")?,
        pe_crc32: u32::try_from(json_parse_u64(text, "pe_crc32")?)
            .context("manifest pe_crc32 overflows u32")?,
        sr_count: json_parse_u64(text, "sr_count")?,
        sr_total_bases: json_parse_u64(text, "sr_total_bases")?,
        sr_crc32: u32::try_from(json_parse_u64(text, "sr_crc32")?)
            .context("manifest sr_crc32 overflows u32")?,
        seeds_count: usize::try_from(json_parse_u64(text, "seeds_count")?)
            .context("manifest seeds_count overflows usize")?,
        islands_count: usize::try_from(json_parse_u64(text, "islands_count")?)
            .context("manifest islands_count overflows usize")?,
        seeds_crc32: json_parse_optional_u32(text, "seeds_crc32")?,
        islands_crc32: json_parse_optional_u32(text, "islands_crc32")?,
    };
    ensure!(
        manifest.version == S1_CHECKPOINT_VERSION || manifest.version == S1_CHECKPOINT_VERSION_V1,
        "unsupported S1 checkpoint version {} (expected {} or {})",
        manifest.version,
        S1_CHECKPOINT_VERSION,
        S1_CHECKPOINT_VERSION_V1
    );
    Ok(manifest)
}

fn write_seedseq_file(path: &Path, seeds: &[SeedSeq]) -> Result<()> {
    let file = File::create(path)
        .with_context(|| format!("failed to create checkpoint seed file {}", path.display()))?;
    let mut w = BufWriter::new(file);
    w.write_all(SEEDS_MAGIC)?;
    w.write_all(&SEEDS_VERSION.to_le_bytes())?;
    w.write_all(&(seeds.len() as u64).to_le_bytes())?;
    for s in seeds {
        w.write_all(&s.id.to_le_bytes())?;
        w.write_all(&(s.k_origin as u64).to_le_bytes())?;
        w.write_all(&s.c1_origin.to_le_bytes())?;
        w.write_all(&[s.is_circular as u8])?;
        w.write_all(&s.closure_support.to_le_bytes())?;
        w.write_all(&(s.seq.len() as u64).to_le_bytes())?;
        w.write_all(&s.seq)?;
    }
    w.flush()?;
    w.into_inner()
        .map_err(|e| anyhow::anyhow!("failed to finalize checkpoint seed file: {e}"))?
        .sync_all()
        .with_context(|| format!("failed to sync checkpoint seed file {}", path.display()))?;
    Ok(())
}

fn read_seedseq_file(path: &Path) -> Result<Vec<SeedSeq>> {
    let file = File::open(path)
        .with_context(|| format!("failed to open checkpoint seed file {}", path.display()))?;
    let mut r = BufReader::new(file);
    let mut magic = [0u8; 8];
    r.read_exact(&mut magic)
        .with_context(|| format!("truncated checkpoint seed file {}", path.display()))?;
    ensure!(
        &magic == SEEDS_MAGIC,
        "invalid checkpoint seed file magic in {}: expected {:?}",
        path.display(),
        SEEDS_MAGIC
    );
    let mut u32b = [0u8; 4];
    r.read_exact(&mut u32b)?;
    let version = u32::from_le_bytes(u32b);
    ensure!(
        version == SEEDS_VERSION,
        "unsupported checkpoint seed file version {} (expected {})",
        version,
        SEEDS_VERSION
    );
    let mut u64b = [0u8; 8];
    r.read_exact(&mut u64b)?;
    let count = u64b_u64(u64b);
    let mut out = Vec::new();
    out.try_reserve_exact(count as usize)
        .map_err(|e| anyhow::anyhow!("checkpoint seed allocation failed: {e}"))?;
    for idx in 0..count {
        r.read_exact(&mut u32b)?;
        let id = u32::from_le_bytes(u32b);
        r.read_exact(&mut u64b)?;
        let k_origin = usize::try_from(u64b_u64(u64b))
            .with_context(|| format!("checkpoint seed {} k_origin overflows usize", idx))?;
        r.read_exact(&mut u32b)?;
        let c1_origin = u32::from_le_bytes(u32b);
        let mut flag = [0u8; 1];
        r.read_exact(&mut flag)?;
        ensure!(
            flag[0] <= 1,
            "checkpoint seed {} has invalid bool flag {}",
            idx,
            flag[0]
        );
        let is_circular = flag[0] != 0;
        r.read_exact(&mut u32b)?;
        let closure_support = u32::from_le_bytes(u32b);
        r.read_exact(&mut u64b)?;
        let seq_len = usize::try_from(u64b_u64(u64b))
            .with_context(|| format!("checkpoint seed {} seq_len overflows usize", idx))?;
        let mut seq = Vec::new();
        seq.try_reserve_exact(seq_len).map_err(|e| {
            anyhow::anyhow!(
                "checkpoint seed {} sequence allocation failed (seq_len={}): {e}",
                idx,
                seq_len
            )
        })?;
        seq.resize(seq_len, 0);
        r.read_exact(&mut seq)
            .with_context(|| format!("truncated checkpoint seed {} sequence", idx))?;
        out.push(SeedSeq::new(
            id,
            seq,
            is_circular,
            closure_support,
            k_origin,
            c1_origin,
        ));
    }
    let mut trailing = [0u8; 1];
    ensure!(
        r.read(&mut trailing)? == 0,
        "trailing bytes in checkpoint seed file {}",
        path.display()
    );
    Ok(out)
}

fn u64b_u64(bytes: [u8; 8]) -> u64 {
    u64::from_le_bytes(bytes)
}

fn copy_file_to_spill(src: &Path, spill: &mut TempSpillFile, label: &str) -> Result<u64> {
    let mut input = BufReader::new(
        File::open(src)
            .with_context(|| format!("failed to open checkpoint {} {:?}", label, src))?,
    );
    spill.rewind()?;
    let out = spill.file_mut();
    out.seek(SeekFrom::Start(0))?;
    out.set_len(0)?;
    let copied = std::io::copy(&mut input, out)
        .with_context(|| format!("failed to copy checkpoint {} into spill", label))?;
    out.flush()?;
    out.sync_all()
        .with_context(|| format!("failed to sync restored {} spill", label))?;
    spill.refresh_len()?;
    spill.rewind()?;
    Ok(copied)
}

fn crc32_file(path: &Path, label: &str) -> Result<u32> {
    let mut file = BufReader::new(
        File::open(path)
            .with_context(|| format!("failed to open checkpoint {} {:?}", label, path))?,
    );
    let mut crc = Crc::new();
    let mut buf = [0u8; 64 * 1024];
    loop {
        let n = file
            .read(&mut buf)
            .with_context(|| format!("failed reading checkpoint {} payload", label))?;
        if n == 0 {
            break;
        }
        crc.update(&buf[..n]);
    }
    Ok(crc.sum())
}

fn verify_spill_crc(path: &Path, expected_crc: u32, label: &str) -> Result<u64> {
    let mut file = File::open(path)
        .with_context(|| format!("failed to open checkpoint {} {:?}", label, path))?;
    let len = file
        .metadata()
        .with_context(|| format!("failed to stat checkpoint {} {:?}", label, path))?
        .len();
    ensure!(
        len >= 4,
        "truncated checkpoint {} file {:?}: length {} below CRC trailer",
        label,
        path,
        len
    );
    let body_len = len - 4;
    let mut buf = vec![0u8; 64 * 1024];
    let mut crc = Crc::new();
    let mut remaining = body_len;
    file.seek(SeekFrom::Start(0))?;
    while remaining > 0 {
        let take = remaining.min(buf.len() as u64) as usize;
        file.read_exact(&mut buf[..take])
            .with_context(|| format!("failed reading checkpoint {} payload", label))?;
        crc.update(&buf[..take]);
        remaining -= take as u64;
    }
    let computed = crc.sum();
    let mut trailer = [0u8; 4];
    file.read_exact(&mut trailer)
        .with_context(|| format!("failed reading checkpoint {} CRC trailer", label))?;
    let stored = u32::from_le_bytes(trailer);
    ensure!(
        stored == computed,
        "checkpoint {} {:?} CRC-32 trailer mismatch: stored={:#010x} computed={:#010x}",
        label,
        path,
        stored,
        computed
    );
    ensure!(
        computed == expected_crc,
        "checkpoint {} {:?} CRC-32 manifest mismatch: manifest={:#010x} computed={:#010x}",
        label,
        path,
        expected_crc,
        computed
    );
    Ok(len)
}

/// Saves all S1 checkpoint artifacts. Spill handles are rewound before and after
/// the byte-for-byte copy so the live pipeline can continue unchanged.
pub fn save_s1_checkpoint(
    dir: &Path,
    manifest: &S1CheckpointManifest,
    pe_spill: &mut TempSpillFile,
    sr_spill: &mut TempSpillFile,
    seeds: &[SeedSeq],
    islands: &[SeedSeq],
) -> Result<()> {
    std::fs::create_dir_all(dir)
        .with_context(|| format!("failed to create S1 checkpoint dir {}", dir.display()))?;

    pe_spill.rewind()?;
    let pe_dst = dir.join("pe.bin");
    {
        let out_file = File::create(&pe_dst)
            .with_context(|| format!("failed to create {}", pe_dst.display()))?;
        let mut out = BufWriter::new(out_file);
        let copied = std::io::copy(pe_spill.file_mut(), &mut out)
            .context("failed to copy PE spill into checkpoint pe.bin")?;
        out.flush()?;
        out.into_inner()
            .map_err(|e| anyhow::anyhow!("failed to finalize {}: {e}", pe_dst.display()))?
            .sync_all()
            .with_context(|| format!("failed to sync {}", pe_dst.display()))?;
        ensure!(
            copied == pe_spill.len(),
            "PE checkpoint copy size mismatch: copied={} spill_len={}",
            copied,
            pe_spill.len()
        );
    }
    pe_spill.rewind()?;

    sr_spill.rewind()?;
    let sr_dst = dir.join("sr.bin");
    {
        let out_file = File::create(&sr_dst)
            .with_context(|| format!("failed to create {}", sr_dst.display()))?;
        let mut out = BufWriter::new(out_file);
        let copied = std::io::copy(sr_spill.file_mut(), &mut out)
            .context("failed to copy SR spill into checkpoint sr.bin")?;
        out.flush()?;
        out.into_inner()
            .map_err(|e| anyhow::anyhow!("failed to finalize {}: {e}", sr_dst.display()))?
            .sync_all()
            .with_context(|| format!("failed to sync {}", sr_dst.display()))?;
        ensure!(
            copied == sr_spill.len(),
            "SR checkpoint copy size mismatch: copied={} spill_len={}",
            copied,
            sr_spill.len()
        );
    }
    sr_spill.rewind()?;

    let seeds_dst = dir.join("seeds.bin");
    write_seedseq_file(&seeds_dst, seeds)?;
    let seeds_crc32 = crc32_file(&seeds_dst, "seeds.bin")?;
    let islands_dst = dir.join("islands.bin");
    write_seedseq_file(&islands_dst, islands)?;
    let islands_crc32 = crc32_file(&islands_dst, "islands.bin")?;

    let mut manifest = manifest.clone();
    manifest.version = S1_CHECKPOINT_VERSION;
    manifest.seeds_count = seeds.len();
    manifest.islands_count = islands.len();
    manifest.seeds_crc32 = Some(seeds_crc32);
    manifest.islands_crc32 = Some(islands_crc32);
    write_manifest(&dir.join("manifest.json"), &manifest)?;
    Ok(())
}

/// Loads and verifies a checkpoint, materializing restored anonymous spill
/// handles inside `outdir` (which must be disk-backed).
pub fn load_s1_checkpoint(dir: &Path, outdir: &Path) -> Result<LoadedS1Checkpoint> {
    let manifest_path = dir.join("manifest.json");
    let manifest_text = std::fs::read_to_string(&manifest_path).with_context(|| {
        format!(
            "failed to read checkpoint manifest {}",
            manifest_path.display()
        )
    })?;
    let manifest = parse_manifest(&manifest_text)?;

    let pe_path = dir.join("pe.bin");
    let sr_path = dir.join("sr.bin");
    verify_spill_crc(&pe_path, manifest.pe_crc32, "pe.bin")?;
    verify_spill_crc(&sr_path, manifest.sr_crc32, "sr.bin")?;

    let pe_spill = {
        let mut spill = TempSpillFile::create(outdir)?;
        copy_file_to_spill(&pe_path, &mut spill, "pe.bin")?;
        spill
    };
    let sr_spill = {
        let mut spill = TempSpillFile::create(outdir)?;
        copy_file_to_spill(&sr_path, &mut spill, "sr.bin")?;
        spill
    };

    let mut pe_spill = pe_spill;
    let pe_reader = SpillReader::open(pe_spill.file_mut())
        .context("restored PE checkpoint failed spill validation")?;
    ensure!(
        pe_reader.info().header.pair_count == manifest.pe_pairs,
        "PE checkpoint pair_count mismatch: manifest={} spill={}",
        manifest.pe_pairs,
        pe_reader.info().header.pair_count
    );
    ensure!(
        pe_reader.info().header.total_bases == manifest.pe_total_bases,
        "PE checkpoint total_bases mismatch: manifest={} spill={}",
        manifest.pe_total_bases,
        pe_reader.info().header.total_bases
    );
    ensure!(
        pe_reader.info().crc32 == manifest.pe_crc32,
        "PE checkpoint CRC mismatch: manifest={:#010x} spill={:#010x}",
        manifest.pe_crc32,
        pe_reader.info().crc32
    );
    drop(pe_reader);
    pe_spill.rewind()?;

    let mut sr_spill = sr_spill;
    let sr_reader = SrSpillReader::open(sr_spill.file_mut(), manifest.pe_pairs)
        .context("restored SR checkpoint failed spill validation")?;
    ensure!(
        sr_reader.info().header.sr_count == manifest.sr_count,
        "SR checkpoint sr_count mismatch: manifest={} spill={}",
        manifest.sr_count,
        sr_reader.info().header.sr_count
    );
    ensure!(
        sr_reader.info().header.total_bases == manifest.sr_total_bases,
        "SR checkpoint total_bases mismatch: manifest={} spill={}",
        manifest.sr_total_bases,
        sr_reader.info().header.total_bases
    );
    ensure!(
        sr_reader.info().crc32 == manifest.sr_crc32,
        "SR checkpoint CRC mismatch: manifest={:#010x} spill={:#010x}",
        manifest.sr_crc32,
        sr_reader.info().crc32
    );
    drop(sr_reader);
    sr_spill.rewind()?;

    let seeds_path = dir.join("seeds.bin");
    let islands_path = dir.join("islands.bin");
    if manifest.version == S1_CHECKPOINT_VERSION_V1 {
        tracing::info!(
            "[FASTBACT_V2_S1_CHECKPOINT] manifest_version=v1_compat dir={:?}",
            dir
        );
    } else {
        let expected_seeds_crc = manifest
            .seeds_crc32
            .ok_or_else(|| anyhow::anyhow!("v2 checkpoint manifest missing seeds_crc32 field"))?;
        let expected_islands_crc = manifest
            .islands_crc32
            .ok_or_else(|| anyhow::anyhow!("v2 checkpoint manifest missing islands_crc32 field"))?;
        let computed_seeds_crc = crc32_file(&seeds_path, "seeds.bin")?;
        ensure!(
            computed_seeds_crc == expected_seeds_crc,
            "checkpoint seeds.bin CRC-32 manifest mismatch: manifest={:#010x} computed={:#010x}",
            expected_seeds_crc,
            computed_seeds_crc
        );
        let computed_islands_crc = crc32_file(&islands_path, "islands.bin")?;
        ensure!(
            computed_islands_crc == expected_islands_crc,
            "checkpoint islands.bin CRC-32 manifest mismatch: manifest={:#010x} computed={:#010x}",
            expected_islands_crc,
            computed_islands_crc
        );
    }

    let seeds = read_seedseq_file(&seeds_path)?;
    ensure!(
        seeds.len() == manifest.seeds_count,
        "checkpoint seeds_count mismatch: manifest={} file={}",
        manifest.seeds_count,
        seeds.len()
    );
    let islands = read_seedseq_file(&islands_path)?;
    ensure!(
        islands.len() == manifest.islands_count,
        "checkpoint islands_count mismatch: manifest={} file={}",
        manifest.islands_count,
        islands.len()
    );

    Ok(LoadedS1Checkpoint {
        manifest,
        seeds,
        islands,
        pe_spill,
        sr_spill,
    })
}
