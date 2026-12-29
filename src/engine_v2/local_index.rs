//! Phase S2 immutable packed evidence and local indexes (`FASTBACT_V2_SPEC_V1_1` §3).
//!
//! This module owns:
//! - streaming exact-header-sized 2-bit packed `PackedPePool` and
//!   `PackedSuperReadPool` reconstructions from validated anonymous spills;
//! - `SeedSeq` core-seed records;
//! - deterministic `(k=21, w=15)` minimizer CSR recruitment index;
//! - whole-seed canonical 31-mer uniqueness (`SeedUniqIndex`) with exact
//!   full-read placement verification;
//! - terminal-window globally unique 31-mer docking index (`SeedDockIndex`);
//! - complete exact canonical 31-mer validation CSR (`ValidationIndex`).
//!
//! No file in this module imports or calls any legacy graph/resolver module.
//! Shared posting lists encode PE mate ordinals directly and tag SR record
//! ordinals with bit 31 [`SR_TAG`].

use crate::common::bitseq::{is_acgt_ascii, ASCII_TO_2BIT, TWO_BIT_TO_ASCII};
use crate::common::sketch::splitmix64;
use crate::engine_v2::spill::{SpillReader, SrSpillReader, TempSpillFile};
use anyhow::{anyhow, bail, ensure, Context, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::mem::size_of;

// ---------------------------------------------------------------------------
// Shared constants and ordinal tagging
// ---------------------------------------------------------------------------

/// Bit 31 used to tag SR record ordinals inside shared PE/SR posting lists.
pub const SR_TAG: u32 = 1u32 << 31;
/// Mask selecting the untagged ordinal bits (`0..SR_TAG`).
pub const SR_ORD_MASK: u32 = SR_TAG - 1;

/// Minimizer seed k-mer length.
pub const MINIMIZER_K: usize = 21;
/// Minimizer window size in consecutive valid 21-mers.
pub const MINIMIZER_W: usize = 15;
/// Hard resident cap for a constructed [`MinimizerIndex`].
pub const MINIMIZER_INDEX_BUDGET_BYTES: usize = 512 * 1024 * 1024;
/// Recruitment frequency ceiling for minimizer keys (§3.2).
pub const MINIMIZER_MAX_FREQUENCY: usize = 8_192;
/// Terminal minimizer window before insert calibration (§3.3).
pub const PRE_CALIBRATION_TERMINAL_WINDOW_BASES: usize = 1_500;
/// Margin added to `ceil(mu + 4*sigma)` for calibrated terminal windows.
pub const TERMINAL_WINDOW_MARGIN_BASES: usize = 300;

/// Canonical k-mer length used for uniqueness, docking and validation anchors.
pub const SEED_KMER_LEN: usize = 31;
/// Minimum trusted core-seed / island threshold for S2 indexing.
pub const MIN_TRUSTED_SEED_LEN: usize = 1_000;
/// Maximum docking terminal window length (`max(600, 275 + 250)`).
pub const DOCK_WINDOW_BASES: usize = 600;
/// Alias emphasizing the calibrated distance interpretation of the window.
pub const DOCK_DISTANCE_BASES: usize = DOCK_WINDOW_BASES;

/// Sentinel location used by [`SeedUniqIndex`] for multiplicity `>= 2`.
pub const SEED_LOC_NON_UNIQUE: u64 = u64::MAX;
const SEED_POS_MAX: usize = (1usize << 31) - 1;

#[inline]
pub fn tag_sr_ord(sr_ord: u32) -> u32 {
    debug_assert!(sr_ord < SR_TAG);
    SR_TAG | (sr_ord & SR_ORD_MASK)
}

#[inline]
pub fn is_sr_posting(posting: u32) -> bool {
    (posting & SR_TAG) != 0
}

#[inline]
pub fn untag_sr_ord(posting: u32) -> u32 {
    posting & SR_ORD_MASK
}

#[inline]
pub fn pe_ord_pair_id(ord: u32) -> u32 {
    ord / 2
}

#[inline]
pub fn pe_ord_mate(ord: u32) -> u8 {
    (ord & 1) as u8
}

#[inline]
fn ascii_code(base: u8) -> Option<u8> {
    if is_acgt_ascii(base) {
        Some(ASCII_TO_2BIT[base as usize])
    } else {
        None
    }
}

fn ensure_posting_ordinal_spaces(
    pe_pool: &PackedPePool,
    sr_pool: &PackedSuperReadPool,
) -> Result<()> {
    ensure!(
        pe_pool.mate_count() <= SR_TAG as usize,
        "PackedPePool mate count {} cannot be represented below SR_TAG bit 31",
        pe_pool.mate_count()
    );
    ensure!(
        sr_pool.sr_count() <= SR_TAG as usize,
        "PackedSuperReadPool SR count {} cannot be represented below SR_TAG bit 31",
        sr_pool.sr_count()
    );
    ensure!(
        sr_pool.pair_ids.len() == sr_pool.sr_count(),
        "PackedSuperReadPool pair_ids length {} does not match SR count {}",
        sr_pool.pair_ids.len(),
        sr_pool.sr_count()
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// 2-bit packed pool primitives
// ---------------------------------------------------------------------------

#[inline]
fn packed_base_global(bases: &[u8], nmask: Option<&[u8]>, g: u64) -> Option<u8> {
    let byte_idx = (g >> 2) as usize;
    let shift = ((g & 3) * 2) as u32;
    let byte = *bases.get(byte_idx)?;
    if let Some(mask) = nmask {
        let mask_byte = (g >> 3) as usize;
        let mask_val = *mask.get(mask_byte)?;
        if ((mask_val >> ((g & 7) as u32)) & 1) != 0 {
            return None;
        }
    }
    Some((byte >> shift) & 0b11)
}

#[inline]
fn record_span(offsets: &[u64], ord: u32) -> Option<(u64, usize)> {
    let o = usize::try_from(ord).ok()?;
    let start = *offsets.get(o)?;
    let end = *offsets.get(o.checked_add(1)?)?;
    if end < start {
        return None;
    }
    let len = usize::try_from(end - start).ok()?;
    Some((start, len))
}

struct PackedBasesBuilder {
    bases: Vec<u8>,
    offsets: Vec<u64>,
    nmask: Option<Vec<u8>>,
    base_count: u64,
    expected_total_bases: u64,
    record_count: usize,
    records_pushed: usize,
}

impl PackedBasesBuilder {
    fn new(record_count: usize, total_bases: u64, has_masks: bool) -> Result<Self> {
        let total_bases_usize =
            usize::try_from(total_bases).context("packed pool total_bases does not fit usize")?;
        let packed_bytes = total_bases_usize.div_ceil(4);
        let mask_bytes = total_bases_usize.div_ceil(8);
        let offsets_len = record_count
            .checked_add(1)
            .context("packed pool offsets length overflow")?;

        let mut bases: Vec<u8> = Vec::new();
        bases.try_reserve_exact(packed_bytes).map_err(|e| {
            anyhow!(
                "packed pool bases reservation of {} bytes failed: {e}",
                packed_bytes
            )
        })?;
        bases.resize(packed_bytes, 0);

        let mut offsets: Vec<u64> = Vec::new();
        offsets.try_reserve_exact(offsets_len).map_err(|e| {
            anyhow!(
                "packed pool offsets reservation of {} entries failed: {e}",
                offsets_len
            )
        })?;
        offsets.resize(offsets_len, 0);

        let nmask = if has_masks {
            let mut mask: Vec<u8> = Vec::new();
            mask.try_reserve_exact(mask_bytes).map_err(|e| {
                anyhow!(
                    "packed pool nmask reservation of {} bytes failed: {e}",
                    mask_bytes
                )
            })?;
            mask.resize(mask_bytes, 0);
            Some(mask)
        } else {
            None
        };

        Ok(Self {
            bases,
            offsets,
            nmask,
            base_count: 0,
            expected_total_bases: total_bases,
            record_count,
            records_pushed: 0,
        })
    }

    fn push_record(&mut self, seq: &[u8]) -> Result<()> {
        ensure!(
            self.records_pushed < self.record_count,
            "packed pool received more records than the declared {}",
            self.record_count
        );
        let add = u64::try_from(seq.len()).context("record length does not fit u64")?;
        let next = self
            .base_count
            .checked_add(add)
            .context("packed pool base count overflow")?;
        ensure!(
            next <= self.expected_total_bases,
            "packed pool record bases exceed declared total {}",
            self.expected_total_bases
        );
        let start = self.base_count;
        {
            let bases = &mut self.bases;
            let mut nmask_opt = self.nmask.as_deref_mut();
            for (i, &b) in seq.iter().enumerate() {
                let g = start + i as u64;
                let byte_idx = (g >> 2) as usize;
                let shift = ((g & 3) * 2) as u32;
                let code = if is_acgt_ascii(b) {
                    ASCII_TO_2BIT[b as usize]
                } else {
                    if let Some(mask) = nmask_opt.as_deref_mut() {
                        let mask_byte = (g >> 3) as usize;
                        mask[mask_byte] |= 1u8 << ((g & 7) as u32);
                    }
                    0u8
                };
                bases[byte_idx] |= (code & 0b11) << shift;
            }
        }
        self.base_count = next;
        self.records_pushed += 1;
        self.offsets[self.records_pushed] = next;
        Ok(())
    }

    fn finish(self) -> Result<(Vec<u8>, Vec<u64>, Option<Vec<u8>>)> {
        ensure!(
            self.records_pushed == self.record_count,
            "packed pool record count mismatch: got {}, expected {}",
            self.records_pushed,
            self.record_count
        );
        ensure!(
            self.base_count == self.expected_total_bases,
            "packed pool base total mismatch: got {}, expected {}",
            self.base_count,
            self.expected_total_bases
        );
        Ok((self.bases, self.offsets, self.nmask))
    }
}

fn decode_record_into(
    bases: &[u8],
    offsets: &[u64],
    nmask: Option<&[u8]>,
    ord: u32,
    out: &mut Vec<u8>,
) {
    out.clear();
    let Some((start, len)) = record_span(offsets, ord) else {
        return;
    };
    if out.capacity() < len {
        out.reserve_exact(len);
    }
    out.resize(len, 0);
    for pos in 0..len {
        let g = start + pos as u64;
        out[pos] = match packed_base_global(bases, nmask, g) {
            Some(code) => TWO_BIT_TO_ASCII[code as usize],
            None => b'N',
        };
    }
}

#[inline]
fn base_fwd_from(
    bases: &[u8],
    offsets: &[u64],
    nmask: Option<&[u8]>,
    ord: u32,
    pos: usize,
) -> Option<u8> {
    let (start, len) = record_span(offsets, ord)?;
    if pos >= len {
        return None;
    }
    packed_base_global(bases, nmask, start + pos as u64)
}

#[inline]
fn base_rc_from(
    bases: &[u8],
    offsets: &[u64],
    nmask: Option<&[u8]>,
    ord: u32,
    pos: usize,
) -> Option<u8> {
    let (start, len) = record_span(offsets, ord)?;
    if pos >= len {
        return None;
    }
    let g = start + (len - 1 - pos) as u64;
    packed_base_global(bases, nmask, g).map(|code| code ^ 0b11)
}

#[inline]
fn is_masked_from(
    bases: &[u8],
    offsets: &[u64],
    nmask: Option<&[u8]>,
    ord: u32,
    pos: usize,
) -> bool {
    let Some((start, len)) = record_span(offsets, ord) else {
        return true;
    };
    if pos >= len {
        return true;
    }
    let g = start + pos as u64;
    match nmask {
        Some(mask) => {
            let mask_byte = (g >> 3) as usize;
            mask.get(mask_byte)
                .map_or(true, |&b| ((b >> ((g & 7) as u32)) & 1) != 0)
        }
        None => {
            let byte_idx = (g >> 2) as usize;
            byte_idx >= bases.len()
        }
    }
}

/// Globally packed corrected paired-end evidence pool.
///
/// Mate ordinal is `2 * pair_id + mate` (`mate` in `{0, 1}`). Bases of all
/// mates are concatenated in ordinal order and packed two bits per base
/// (`A/C/G/T = 0/1/2/3`, earliest base in the least significant bits).
/// Ambiguous bases are represented by a parallel LSB-first mask and return
/// `None` from the base accessors and `N` from decode helpers.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PackedPePool {
    pub bases: Vec<u8>,
    pub offsets: Vec<u64>,
    pub nmask: Option<Vec<u8>>,
}

impl PackedPePool {
    /// Opens and fully validates `file` via [`SpillReader`], then streams
    /// records directly into exact header-sized packed capacities.
    pub fn from_spill_file(file: &mut File) -> Result<Self> {
        let mut reader = SpillReader::open(file)
            .map_err(|e| anyhow!("PackedPePool spill open/validation failed: {e}"))?;
        Self::from_spill_reader(&mut reader)
    }

    /// Convenience wrapper over an anonymous corrected-PE spill handle.
    pub fn from_temp_spill(spill: &mut TempSpillFile) -> Result<Self> {
        Self::from_spill_file(spill.file_mut())
    }

    /// Streams an already validated [`SpillReader`] into a packed pool with
    /// `try_reserve_exact` allocations sized directly from the spill header.
    pub fn from_spill_reader(reader: &mut SpillReader<'_>) -> Result<Self> {
        let info = *reader.info();
        let pair_count = usize::try_from(info.header.pair_count)
            .context("PackedPePool pair_count does not fit usize")?;
        let ord_count = pair_count
            .checked_mul(2)
            .context("PackedPePool mate count overflow")?;
        ensure!(
            ord_count <= SR_TAG as usize,
            "PackedPePool mate count {} collides with SR_TAG bit 31",
            ord_count
        );
        let mut builder =
            PackedBasesBuilder::new(ord_count, info.header.total_bases, info.header.has_masks())?;
        let mut r1 = Vec::new();
        let mut r2 = Vec::new();
        for pair_idx in 0..pair_count {
            let got = reader
                .next_pair_into(&mut r1, &mut r2)
                .with_context(|| format!("spill decode failed at pair {}", pair_idx))?;
            ensure!(
                got,
                "spill ended early at pair {} (header declared {} pairs)",
                pair_idx,
                pair_count
            );
            builder
                .push_record(&r1)
                .with_context(|| format!("R1 pack failed at pair {}", pair_idx))?;
            builder
                .push_record(&r2)
                .with_context(|| format!("R2 pack failed at pair {}", pair_idx))?;
        }
        ensure!(
            !reader
                .next_pair_into(&mut r1, &mut r2)
                .context("spill decode failed while checking exact pair count")?,
            "spill contains more than the {} pairs declared in header",
            pair_count
        );
        let (bases, offsets, nmask) = builder.finish()?;
        Ok(Self {
            bases,
            offsets,
            nmask,
        })
    }

    /// Test/small-input helper constructing an identical packed pool directly
    /// from ASCII `(R1, R2)` pairs. Non-ACGT bases are masked exactly like the
    /// spill wire format. Zero-length mates are rejected to mirror spill rules.
    pub fn from_pairs_for_test(pairs: &[(&[u8], &[u8])]) -> Result<Self> {
        let mut total_bases: u64 = 0;
        let mut has_masks = false;
        for (idx, (r1, r2)) in pairs.iter().enumerate() {
            ensure!(
                !r1.is_empty() && !r2.is_empty(),
                "test PE pair {} has a zero-length mate",
                idx
            );
            let l1 = u64::try_from(r1.len()).context("R1 length does not fit u64")?;
            let l2 = u64::try_from(r2.len()).context("R2 length does not fit u64")?;
            total_bases = total_bases
                .checked_add(l1)
                .and_then(|v| v.checked_add(l2))
                .context("test PE total base count overflow")?;
            if !has_masks {
                has_masks =
                    !r1.iter().all(|&b| is_acgt_ascii(b)) || !r2.iter().all(|&b| is_acgt_ascii(b));
            }
        }
        let ord_count = pairs
            .len()
            .checked_mul(2)
            .context("test PE mate count overflow")?;
        ensure!(
            ord_count <= SR_TAG as usize,
            "test PE mate count {} collides with SR_TAG bit 31",
            ord_count
        );
        let mut builder = PackedBasesBuilder::new(ord_count, total_bases, has_masks)?;
        for (r1, r2) in pairs {
            builder.push_record(r1)?;
            builder.push_record(r2)?;
        }
        let (bases, offsets, nmask) = builder.finish()?;
        Ok(Self {
            bases,
            offsets,
            nmask,
        })
    }

    #[inline]
    pub fn pair_count(&self) -> usize {
        self.mate_count() / 2
    }

    #[inline]
    pub fn mate_count(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.mate_count() == 0
    }

    #[inline]
    pub fn total_bases(&self) -> u64 {
        self.offsets.last().copied().unwrap_or(0)
    }

    #[inline]
    pub fn bases(&self) -> &[u8] {
        &self.bases
    }

    #[inline]
    pub fn offsets(&self) -> &[u64] {
        &self.offsets
    }

    #[inline]
    pub fn nmask(&self) -> Option<&[u8]> {
        self.nmask.as_deref()
    }

    #[inline]
    pub fn mate_ord(pair_id: u32, mate: u8) -> u32 {
        debug_assert!(mate < 2);
        pair_id
            .saturating_mul(2)
            .saturating_add(u32::from(mate & 1))
    }

    #[inline]
    pub fn ord_pair_id(ord: u32) -> u32 {
        pe_ord_pair_id(ord)
    }

    #[inline]
    pub fn ord_mate(ord: u32) -> u8 {
        pe_ord_mate(ord)
    }

    #[inline]
    pub fn mate_len(&self, ord: u32) -> usize {
        record_span(&self.offsets, ord).map_or(0, |(_, len)| len)
    }

    /// Forward 2-bit base code (`0..=3`) or `None` for masked/out-of-range.
    #[inline]
    pub fn base_fwd(&self, ord: u32, pos: usize) -> Option<u8> {
        base_fwd_from(&self.bases, &self.offsets, self.nmask.as_deref(), ord, pos)
    }

    /// Reverse-complement 2-bit base code or `None` for masked/out-of-range.
    #[inline]
    pub fn base_rc(&self, ord: u32, pos: usize) -> Option<u8> {
        base_rc_from(&self.bases, &self.offsets, self.nmask.as_deref(), ord, pos)
    }

    #[inline]
    pub fn base_fwd_ascii(&self, ord: u32, pos: usize) -> Option<u8> {
        self.base_fwd(ord, pos)
            .map(|code| TWO_BIT_TO_ASCII[code as usize])
    }

    #[inline]
    pub fn base_rc_ascii(&self, ord: u32, pos: usize) -> Option<u8> {
        self.base_rc(ord, pos)
            .map(|code| TWO_BIT_TO_ASCII[code as usize])
    }

    #[inline]
    pub fn is_masked(&self, ord: u32, pos: usize) -> bool {
        is_masked_from(&self.bases, &self.offsets, self.nmask.as_deref(), ord, pos)
    }

    /// Decodes mate `ord` into reusable `out` without per-call allocation once
    /// `out` is warm. Masked positions decode as `N`.
    pub fn decode_mate_into(&self, ord: u32, out: &mut Vec<u8>) {
        decode_record_into(&self.bases, &self.offsets, self.nmask.as_deref(), ord, out);
    }

    /// Alias for [`PackedPePool::decode_mate_into`].
    pub fn decode_mate(&self, ord: u32, out: &mut Vec<u8>) {
        self.decode_mate_into(ord, out);
    }

    /// Allocated bytes for raw pool arrays (excluding allocator slack).
    pub fn accounted_bytes(&self) -> usize {
        self.bases.capacity()
            + self.offsets.capacity().saturating_mul(size_of::<u64>())
            + self.nmask.as_ref().map_or(0, |m| m.capacity())
    }
}

/// Globally packed Super-Read evidence pool with ascending source `pair_id`
/// provenance. SR record ordinal `i` is tagged `SR_TAG | i` in shared posting
/// lists and maps to its original pair in O(1) through `pair_ids[i]`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PackedSuperReadPool {
    pub bases: Vec<u8>,
    pub offsets: Vec<u64>,
    pub nmask: Option<Vec<u8>>,
    pub pair_ids: Vec<u32>,
}

impl PackedSuperReadPool {
    /// Opens and fully validates a Super-Read spill (`FBCBSR01`) and streams
    /// records directly into exact header-sized packed capacities.
    pub fn from_spill_file(file: &mut File, pe_pair_count: u64) -> Result<Self> {
        let mut reader = SrSpillReader::open(file, pe_pair_count)
            .map_err(|e| anyhow!("PackedSuperReadPool spill open/validation failed: {e}"))?;
        Self::from_spill_reader(&mut reader)
    }

    /// Convenience wrapper over an anonymous Super-Read spill handle.
    pub fn from_temp_spill(spill: &mut TempSpillFile, pe_pair_count: u64) -> Result<Self> {
        Self::from_spill_file(spill.file_mut(), pe_pair_count)
    }

    /// Alias for [`PackedSuperReadPool::from_spill_file`].
    pub fn from_sr_spill_file(file: &mut File, pe_pair_count: u64) -> Result<Self> {
        Self::from_spill_file(file, pe_pair_count)
    }

    /// Alias for [`PackedSuperReadPool::from_temp_spill`].
    pub fn from_temp_sr_spill(spill: &mut TempSpillFile, pe_pair_count: u64) -> Result<Self> {
        Self::from_temp_spill(spill, pe_pair_count)
    }

    /// Streams an already validated [`SrSpillReader`] into a packed pool.
    pub fn from_spill_reader(reader: &mut SrSpillReader<'_>) -> Result<Self> {
        let info = *reader.info();
        let sr_count = usize::try_from(info.header.sr_count)
            .context("PackedSuperReadPool sr_count does not fit usize")?;
        ensure!(
            sr_count <= SR_TAG as usize,
            "PackedSuperReadPool SR count {} collides with SR_TAG bit 31",
            sr_count
        );
        let mut builder =
            PackedBasesBuilder::new(sr_count, info.header.total_bases, info.header.has_masks())?;
        let mut pair_ids: Vec<u32> = Vec::new();
        pair_ids
            .try_reserve_exact(sr_count)
            .map_err(|e| anyhow!("PackedSuperReadPool pair_ids reservation failed: {e}"))?;
        let mut seq = Vec::new();
        let mut last_pair_id: Option<u32> = None;
        for sr_idx in 0..sr_count {
            let mut pair_id = 0u32;
            let got = reader
                .next_sr_into(&mut pair_id, &mut seq)
                .with_context(|| format!("SR spill decode failed at SR {}", sr_idx))?;
            ensure!(
                got,
                "SR spill ended early at SR {} (header declared {} SRs)",
                sr_idx,
                sr_count
            );
            if let Some(prev) = last_pair_id {
                ensure!(
                    pair_id > prev,
                    "SR spill pair_id {} is not strictly greater than previous {}",
                    pair_id,
                    prev
                );
            }
            ensure!(
                !seq.is_empty(),
                "SR spill record {} (pair_id {}) has zero length",
                sr_idx,
                pair_id
            );
            builder
                .push_record(&seq)
                .with_context(|| format!("SR pack failed at SR {} pair_id {}", sr_idx, pair_id))?;
            pair_ids.push(pair_id);
            last_pair_id = Some(pair_id);
        }
        let mut extra_pair_id = 0u32;
        ensure!(
            !reader
                .next_sr_into(&mut extra_pair_id, &mut seq)
                .context("SR spill decode failed while checking exact SR count")?,
            "SR spill contains more than the {} SRs declared in header",
            sr_count
        );
        let (bases, offsets, nmask) = builder.finish()?;
        Ok(Self {
            bases,
            offsets,
            nmask,
            pair_ids,
        })
    }

    /// Alias for [`PackedSuperReadPool::from_spill_reader`].
    pub fn from_sr_spill_reader(reader: &mut SrSpillReader<'_>) -> Result<Self> {
        Self::from_spill_reader(reader)
    }

    /// Test/small-input helper from `(pair_id, seq)` records in ascending
    /// strictly increasing `pair_id` order. Non-ACGT bases are masked.
    pub fn from_srs_for_test(srs: &[(u32, &[u8])]) -> Result<Self> {
        let mut total_bases: u64 = 0;
        let mut has_masks = false;
        for (idx, &(pair_id, seq)) in srs.iter().enumerate() {
            ensure!(!seq.is_empty(), "test SR record {} has zero length", idx);
            if idx > 0 {
                let prev = srs[idx - 1].0;
                ensure!(
                    pair_id > prev,
                    "test SR pair_id {} is not strictly greater than previous {}",
                    pair_id,
                    prev
                );
            }
            let len = u64::try_from(seq.len()).context("SR length does not fit u64")?;
            total_bases = total_bases
                .checked_add(len)
                .context("test SR total base count overflow")?;
            if !has_masks && !seq.iter().all(|&b| is_acgt_ascii(b)) {
                has_masks = true;
            }
        }
        ensure!(
            srs.len() <= SR_TAG as usize,
            "test SR count {} collides with SR_TAG bit 31",
            srs.len()
        );
        let mut builder = PackedBasesBuilder::new(srs.len(), total_bases, has_masks)?;
        let mut pair_ids: Vec<u32> = Vec::new();
        pair_ids
            .try_reserve_exact(srs.len())
            .map_err(|e| anyhow!("test SR pair_ids reservation failed: {e}"))?;
        for &(pair_id, seq) in srs {
            builder.push_record(seq)?;
            pair_ids.push(pair_id);
        }
        let (bases, offsets, nmask) = builder.finish()?;
        Ok(Self {
            bases,
            offsets,
            nmask,
            pair_ids,
        })
    }

    #[inline]
    pub fn sr_count(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.sr_count() == 0
    }

    #[inline]
    pub fn total_bases(&self) -> u64 {
        self.offsets.last().copied().unwrap_or(0)
    }

    #[inline]
    pub fn bases(&self) -> &[u8] {
        &self.bases
    }

    #[inline]
    pub fn offsets(&self) -> &[u64] {
        &self.offsets
    }

    #[inline]
    pub fn nmask(&self) -> Option<&[u8]> {
        self.nmask.as_deref()
    }

    #[inline]
    pub fn pair_ids(&self) -> &[u32] {
        &self.pair_ids
    }

    #[inline]
    pub fn pair_id(&self, sr_ord: u32) -> Option<u32> {
        self.pair_ids.get(sr_ord as usize).copied()
    }

    #[inline]
    pub fn pair_id_for_ord(&self, sr_ord: u32) -> Option<u32> {
        self.pair_id(sr_ord)
    }

    /// Binary search over ascending source `pair_id`s for the SR record
    /// ordinal carrying `pair_id`.
    #[inline]
    pub fn sr_ord_for_pair(&self, pair_id: u32) -> Option<u32> {
        self.pair_ids
            .binary_search(&pair_id)
            .ok()
            .map(|idx| idx as u32)
    }

    /// Decodes the shared posting's source `pair_id` in O(1): PE postings use
    /// `posting / 2`; tagged SR postings index `pair_ids` directly.
    #[inline]
    pub fn source_pair_id(&self, posting: u32) -> Option<u32> {
        if is_sr_posting(posting) {
            self.pair_id(untag_sr_ord(posting))
        } else {
            Some(pe_ord_pair_id(posting))
        }
    }

    #[inline]
    pub fn sr_len(&self, ord: u32) -> usize {
        record_span(&self.offsets, ord).map_or(0, |(_, len)| len)
    }

    #[inline]
    pub fn base_fwd(&self, ord: u32, pos: usize) -> Option<u8> {
        base_fwd_from(&self.bases, &self.offsets, self.nmask.as_deref(), ord, pos)
    }

    #[inline]
    pub fn base_rc(&self, ord: u32, pos: usize) -> Option<u8> {
        base_rc_from(&self.bases, &self.offsets, self.nmask.as_deref(), ord, pos)
    }

    #[inline]
    pub fn base_fwd_ascii(&self, ord: u32, pos: usize) -> Option<u8> {
        self.base_fwd(ord, pos)
            .map(|code| TWO_BIT_TO_ASCII[code as usize])
    }

    #[inline]
    pub fn base_rc_ascii(&self, ord: u32, pos: usize) -> Option<u8> {
        self.base_rc(ord, pos)
            .map(|code| TWO_BIT_TO_ASCII[code as usize])
    }

    #[inline]
    pub fn is_masked(&self, ord: u32, pos: usize) -> bool {
        is_masked_from(&self.bases, &self.offsets, self.nmask.as_deref(), ord, pos)
    }

    /// Decodes SR record `ord` into reusable `out` without per-call allocation
    /// once `out` is warm. Masked positions decode as `N`.
    pub fn decode_sr_into(&self, ord: u32, out: &mut Vec<u8>) {
        decode_record_into(&self.bases, &self.offsets, self.nmask.as_deref(), ord, out);
    }

    /// Alias for [`PackedSuperReadPool::decode_sr_into`].
    pub fn decode_sr(&self, ord: u32, out: &mut Vec<u8>) {
        self.decode_sr_into(ord, out);
    }

    /// Allocated bytes for raw pool arrays plus SR provenance.
    pub fn accounted_bytes(&self) -> usize {
        self.bases.capacity()
            + self.offsets.capacity().saturating_mul(size_of::<u64>())
            + self.nmask.as_ref().map_or(0, |m| m.capacity())
            + self.pair_ids.capacity().saturating_mul(size_of::<u32>())
    }
}

// ---------------------------------------------------------------------------
// SeedSeq
// ---------------------------------------------------------------------------

/// Accepted Phase-S1 core seed (`>= 1,000 bp` linear) or verified circle.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SeedSeq {
    pub id: u32,
    pub seq: Vec<u8>,
    pub is_circular: bool,
    pub closure_support: u32,
    pub k_origin: usize,
    pub c1_origin: u32,
}

impl SeedSeq {
    pub fn new(
        id: u32,
        seq: Vec<u8>,
        is_circular: bool,
        closure_support: u32,
        k_origin: usize,
        c1_origin: u32,
    ) -> Self {
        Self {
            id,
            seq,
            is_circular,
            closure_support,
            k_origin,
            c1_origin,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.seq.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }
}

// ---------------------------------------------------------------------------
// Canonical k-mer and minimizer scanners
// ---------------------------------------------------------------------------

/// Scans canonical `k`-mers through a base-code closure. Masked/missing bases
/// reset the rolling window. Callback arguments: `(start, canonical_key, is_rc)`.
fn scan_canonical_kmers_codes<B, F>(len: usize, k: usize, mut base_at: B, mut emit: F)
where
    B: FnMut(usize) -> Option<u8>,
    F: FnMut(usize, u64, bool),
{
    if k == 0 || k > 31 || len < k {
        return;
    }
    let bits = 2 * k;
    let mask = if bits >= 64 {
        u64::MAX
    } else {
        (1u64 << bits) - 1
    };
    let rc_shift = (bits - 2) as u32;
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid_run: usize = 0;
    for pos in 0..len {
        match base_at(pos) {
            Some(code) => {
                let c = code as u64;
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((c ^ 3) << rc_shift);
                valid_run += 1;
                if valid_run >= k {
                    let start = pos + 1 - k;
                    let is_rc = rev < fwd;
                    let key = if is_rc { rev } else { fwd };
                    emit(start, key, is_rc);
                }
            }
            None => {
                fwd = 0;
                rev = 0;
                valid_run = 0;
            }
        }
    }
}

/// Fixed-size monotonic deque for `(splitmix64(key), key, position)` minimum
/// over each window of 15 consecutive canonical 21-mers.
struct MinimizerDeque {
    pos: [u64; MINIMIZER_W],
    keys: [u64; MINIMIZER_W],
    hashes: [u64; MINIMIZER_W],
    head: usize,
    len: usize,
    run_len: usize,
}

impl MinimizerDeque {
    fn new() -> Self {
        Self {
            pos: [0; MINIMIZER_W],
            keys: [0; MINIMIZER_W],
            hashes: [0; MINIMIZER_W],
            head: 0,
            len: 0,
            run_len: 0,
        }
    }

    #[inline]
    fn reset(&mut self) {
        self.head = 0;
        self.len = 0;
        self.run_len = 0;
    }

    #[inline]
    fn push(&mut self, pos: u64, key: u64) -> Option<u64> {
        let hash = splitmix64(key);

        // Expire entries that left the current W-kmer window.
        while self.len > 0 {
            let front = self.head;
            if self.pos[front] + MINIMIZER_W as u64 <= pos {
                self.head = (self.head + 1) % MINIMIZER_W;
                self.len -= 1;
            } else {
                break;
            }
        }
        // Maintain ascending tuple order (hash, key, position). Earlier
        // entries always have smaller positions, so comparing (hash, key)
        // preserves the leftmost occurrence on exact tuple ties.
        while self.len > 0 {
            let back = (self.head + self.len - 1) % MINIMIZER_W;
            let back_hash = self.hashes[back];
            let back_key = self.keys[back];
            if back_hash > hash || (back_hash == hash && back_key > key) {
                self.len -= 1;
            } else {
                break;
            }
        }
        let slot = (self.head + self.len) % MINIMIZER_W;
        self.pos[slot] = pos;
        self.keys[slot] = key;
        self.hashes[slot] = hash;
        self.len += 1;
        self.run_len += 1;
        if self.run_len >= MINIMIZER_W {
            Some(self.keys[self.head])
        } else {
            None
        }
    }
}

/// Emits the selected `(k=21, w=15)` canonical minimizer key for every complete
/// window of 15 consecutive valid 21-mers; masked bases reset the windows.
fn scan_minimizer_keys_codes<B, F>(len: usize, mut base_at: B, mut emit: F)
where
    B: FnMut(usize) -> Option<u8>,
    F: FnMut(u64),
{
    if len < MINIMIZER_K {
        return;
    }
    let mask = (1u64 << (2 * MINIMIZER_K)) - 1;
    let rc_shift = (2 * (MINIMIZER_K - 1)) as u32;
    let mut fwd: u64 = 0;
    let mut rev: u64 = 0;
    let mut valid_run: usize = 0;
    let mut deque = MinimizerDeque::new();
    for pos in 0..len {
        match base_at(pos) {
            Some(code) => {
                let c = code as u64;
                fwd = ((fwd << 2) | c) & mask;
                rev = (rev >> 2) | ((c ^ 3) << rc_shift);
                valid_run += 1;
                if valid_run >= MINIMIZER_K {
                    let start = pos + 1 - MINIMIZER_K;
                    let key = fwd.min(rev);
                    if let Some(min_key) = deque.push(start as u64, key) {
                        emit(min_key);
                    }
                }
            }
            None => {
                fwd = 0;
                rev = 0;
                valid_run = 0;
                deque.reset();
            }
        }
    }
}

/// Sorted unique canonical `(k=21, w=15)` minimizer keys of an ASCII sequence.
pub fn extract_minimizer_keys_k21_w15(seq: &[u8]) -> Vec<u64> {
    let cap = seq.len().saturating_sub(MINIMIZER_K + MINIMIZER_W - 2);
    let mut keys: Vec<u64> = Vec::with_capacity(cap);
    scan_minimizer_keys_codes(seq.len(), |i| ascii_code(seq[i]), |key| keys.push(key));
    keys.sort_unstable();
    keys.dedup();
    keys
}

/// Terminal bases scanned at each end of an active linear seed before
/// calibration (`W = min(L, 1,500)`).
#[inline]
pub fn terminal_window_w_uncalibrated(seed_len: usize) -> usize {
    seed_len.min(PRE_CALIBRATION_TERMINAL_WINDOW_BASES)
}

/// Terminal bases scanned at each end of an active linear seed after insert
/// calibration: `W = min(L, ceil(mu + 4*sigma) + 300)`.
#[inline]
pub fn terminal_window_w(seed_len: usize, mu: f64, sigma: f64) -> usize {
    let raw = mu + 4.0 * sigma;
    let extra = if raw.is_finite() && raw > 0.0 {
        let ceil = raw.ceil();
        if ceil >= usize::MAX as f64 {
            usize::MAX
        } else {
            ceil as usize
        }
    } else {
        0
    };
    seed_len.min(extra.saturating_add(TERMINAL_WINDOW_MARGIN_BASES))
}

fn collect_terminal_minimizer_keys<W>(seeds: &[SeedSeq], window_for: W) -> Vec<u64>
where
    W: Fn(usize) -> usize,
{
    let mut keys: Vec<u64> = Vec::new();
    for seed in seeds {
        if seed.is_circular || seed.seq.len() < MIN_TRUSTED_SEED_LEN {
            continue;
        }
        let len = seed.seq.len();
        let window = len.min(window_for(len));
        if window < MINIMIZER_K + MINIMIZER_W - 1 {
            continue;
        }
        scan_minimizer_keys_codes(window, |i| ascii_code(seed.seq[i]), |key| keys.push(key));
        if window < len {
            let offset = len - window;
            scan_minimizer_keys_codes(
                window,
                |i| ascii_code(seed.seq[offset + i]),
                |key| keys.push(key),
            );
        }
    }
    keys.sort_unstable();
    keys.dedup();
    keys
}

/// Sorted unique minimizer keys from the first and last `window_bases` bases
/// (clamped per seed) of every active linear seed.
pub fn terminal_minimizer_keys_with_window(seeds: &[SeedSeq], window_bases: usize) -> Vec<u64> {
    collect_terminal_minimizer_keys(seeds, |_| window_bases)
}

/// Sorted unique minimizer keys from the first and last
/// `W = min(L, ceil(mu + 4*sigma) + 300)` bases of every active linear seed.
pub fn terminal_minimizer_keys_calibrated(seeds: &[SeedSeq], mu: f64, sigma: f64) -> Vec<u64> {
    collect_terminal_minimizer_keys(seeds, |len| terminal_window_w(len, mu, sigma))
}

/// Sorted unique minimizer keys from the first and last
/// `W = min(L, 1,500)` bases of every active linear seed.
pub fn terminal_minimizer_keys_uncalibrated(seeds: &[SeedSeq]) -> Vec<u64> {
    collect_terminal_minimizer_keys(seeds, terminal_window_w_uncalibrated)
}

// ---------------------------------------------------------------------------
// Shared CSR construction
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
enum CsrScanMode {
    Minimizer,
    Exact31,
}

fn prepare_query_keys(keys: &[u64]) -> Result<Vec<u64>> {
    let mut query_keys: Vec<u64> = Vec::new();
    query_keys.try_reserve_exact(keys.len()).map_err(|e| {
        anyhow!(
            "query-key reservation of {} entries failed: {e}",
            keys.len()
        )
    })?;
    query_keys.extend_from_slice(keys);
    query_keys.sort_unstable();
    query_keys.dedup();
    ensure!(
        query_keys.len() <= u32::MAX as usize,
        "query key count {} exceeds u32 index space",
        query_keys.len()
    );
    Ok(query_keys)
}

fn scan_packed_record_keys<F>(
    mode: CsrScanMode,
    bases: &[u8],
    offsets: &[u64],
    nmask: Option<&[u8]>,
    ord: u32,
    mut emit: F,
) where
    F: FnMut(u64),
{
    let Some((start, len)) = record_span(offsets, ord) else {
        return;
    };
    match mode {
        CsrScanMode::Minimizer => {
            scan_minimizer_keys_codes(
                len,
                |pos| packed_base_global(bases, nmask, start + pos as u64),
                emit,
            );
        }
        CsrScanMode::Exact31 => {
            scan_canonical_kmers_codes(
                len,
                SEED_KMER_LEN,
                |pos| packed_base_global(bases, nmask, start + pos as u64),
                |_start, key, _is_rc| emit(key),
            );
        }
    }
}

#[inline]
fn collect_record_matching_rows(
    mode: CsrScanMode,
    bases: &[u8],
    offsets: &[u64],
    nmask: Option<&[u8]>,
    ord: u32,
    key_to_idx: &FxHashMap<u64, u32>,
    prefilter: &[u64],
    row_of: Option<&[u32]>,
    rows: &mut Vec<u32>,
) {
    rows.clear();
    scan_packed_record_keys(mode, bases, offsets, nmask, ord, |key| {
        let h = (splitmix64(key) as usize) & ((1usize << 24) - 1);
        if (prefilter[h >> 6] & (1u64 << (h & 63))) == 0 {
            return;
        }
        if let Some(&idx) = key_to_idx.get(&key) {
            match row_of {
                Some(map) => {
                    let row = map[idx as usize];
                    if row != u32::MAX {
                        rows.push(row);
                    }
                }
                None => rows.push(idx),
            }
        }
    });
    if rows.len() > 1 {
        rows.sort_unstable();
        rows.dedup();
    }
}

struct CsrCountFold {
    counts: Vec<u32>,
    chunk_hits: Vec<u64>,
    rows: Vec<u32>,
    rows_capacity: usize,
}

#[inline]
fn max_record_len_from_offsets(offsets: &[u64]) -> usize {
    offsets
        .windows(2)
        .map(|w| usize::try_from(w[1].saturating_sub(w[0])).unwrap_or(usize::MAX))
        .max()
        .unwrap_or(0)
}

const CSR_FILL_CHUNK_RECORDS: usize = 16_384;
/// Number of deterministic ordinal chunks grouped into one packed wave
/// during CSR Pass 2 fill (`16 * 16_384 = 262_144` records per wave).
pub const CSR_FILL_WAVE_CHUNKS: usize = 16;
const CSR_PREFILTER_BITS: usize = 1 << 24;
const CSR_PREFILTER_WORDS: usize = CSR_PREFILTER_BITS / 64;
const CSR_PREFILTER_BYTES: usize = CSR_PREFILTER_WORDS * size_of::<u64>();

/// Deterministic two-pass count-and-fill CSR builder over both packed pools.
/// Each posting is deduplicated per record ordinal, sorted ascending, and
/// tagged with `SR_TAG` for SR records. `freq_cap` discards whole keys whose
/// distinct-record frequency exceeds it (`usize::MAX` retains all keys).
///
/// Both passes run over deterministic ordinal chunks with `rayon`; the
/// merged counts and postings are bit-identical to the serial ordinal scan
/// (keys ascending, postings ascending and deduplicated per record).
fn build_csr_tables(
    pe_pool: &PackedPePool,
    sr_pool: &PackedSuperReadPool,
    query_keys_in: &[u64],
    mode: CsrScanMode,
    freq_cap: usize,
    budget_bytes: Option<usize>,
) -> Result<(Vec<u64>, Vec<u32>, Vec<u32>)> {
    build_csr_tables_with_wave_chunks(
        pe_pool,
        sr_pool,
        query_keys_in,
        mode,
        freq_cap,
        budget_bytes,
        CSR_FILL_WAVE_CHUNKS,
    )
}

fn build_csr_tables_with_wave_chunks(
    pe_pool: &PackedPePool,
    sr_pool: &PackedSuperReadPool,
    query_keys_in: &[u64],
    mode: CsrScanMode,
    freq_cap: usize,
    budget_bytes: Option<usize>,
    wave_chunks: usize,
) -> Result<(Vec<u64>, Vec<u32>, Vec<u32>)> {
    ensure_posting_ordinal_spaces(pe_pool, sr_pool)?;
    let query_keys = prepare_query_keys(query_keys_in)?;
    if query_keys.is_empty() {
        let mut offsets = Vec::new();
        offsets.push(0u32);
        return Ok((Vec::new(), offsets, Vec::new()));
    }
    let query_count = query_keys.len();
    let work_threads = rayon::current_num_threads().max(1);
    let fold_piece_bound = work_threads.saturating_mul(2);

    let mut key_to_idx: FxHashMap<u64, u32> = FxHashMap::default();
    key_to_idx
        .try_reserve(query_count)
        .map_err(|e| anyhow!("query key map reservation failed: {e}"))?;
    let mut prefilter: Vec<u64> = vec![0u64; CSR_PREFILTER_WORDS];
    for (idx, &key) in query_keys.iter().enumerate() {
        key_to_idx.insert(key, idx as u32);
        let h = (splitmix64(key) as usize) & (CSR_PREFILTER_BITS - 1);
        prefilter[h >> 6] |= 1u64 << (h & 63);
    }

    let pe_count = pe_pool.mate_count();
    let sr_count = sr_pool.sr_count();
    let pe_chunks = pe_count.div_ceil(CSR_FILL_CHUNK_RECORDS);
    let sr_chunks = sr_count.div_ceil(CSR_FILL_CHUNK_RECORDS);
    let total_chunks = pe_chunks.saturating_add(sr_chunks);

    // Single-pass fast path for bounded query key sets (`<= 4096` keys).
    // Parallel deterministic chunk scan emits per-record-deduped
    // `(idx << 32) | posting` entries sorted ascending per chunk, with a hard
    // bounded-memory cap across all chunks; any chunk/cumulative overflow
    // falls back cleanly to the two-pass path below.
    if query_count <= 4096 {
        let entry_cap = match budget_bytes {
            Some(b) => (b / 16).min(8_000_000),
            None => 8_000_000,
        };
        let remaining_entries = std::sync::atomic::AtomicUsize::new(entry_cap);
        let overflow = std::sync::atomic::AtomicBool::new(false);
        let key_to_idx_ref = &key_to_idx;
        let prefilter_ref = &prefilter;
        let chunk_lists: Vec<Option<Vec<u64>>> = (0..total_chunks)
            .into_par_iter()
            .map(|chunk_idx| -> Result<Option<Vec<u64>>> {
                use std::sync::atomic::Ordering;
                if overflow.load(Ordering::Relaxed) {
                    return Ok(None);
                }
                let mut out: Vec<u64> = Vec::new();
                let mut rows: Vec<u32> = Vec::new();
                let reserve_push = |out: &mut Vec<u64>, rows: &[u32], posting: u32| -> bool {
                    if rows.is_empty() {
                        return true;
                    }
                    let need = rows.len();
                    let mut cur = remaining_entries.load(Ordering::Relaxed);
                    loop {
                        if cur < need {
                            overflow.store(true, Ordering::Relaxed);
                            return false;
                        }
                        match remaining_entries.compare_exchange_weak(
                            cur,
                            cur - need,
                            Ordering::Relaxed,
                            Ordering::Relaxed,
                        ) {
                            Ok(_) => break,
                            Err(v) => cur = v,
                        }
                    }
                    if out.try_reserve(need).is_err() {
                        overflow.store(true, Ordering::Relaxed);
                        return false;
                    }
                    for &idx in rows {
                        out.push(((idx as u64) << 32) | posting as u64);
                    }
                    true
                };
                if chunk_idx < pe_chunks {
                    let start = chunk_idx * CSR_FILL_CHUNK_RECORDS;
                    let end = (start + CSR_FILL_CHUNK_RECORDS).min(pe_count);
                    for ord_idx in start..end {
                        let ord = ord_idx as u32;
                        collect_record_matching_rows(
                            mode,
                            &pe_pool.bases,
                            &pe_pool.offsets,
                            pe_pool.nmask.as_deref(),
                            ord,
                            key_to_idx_ref,
                            prefilter_ref,
                            None,
                            &mut rows,
                        );
                        if !reserve_push(&mut out, &rows, ord) {
                            return Ok(None);
                        }
                    }
                } else {
                    let sr_chunk = chunk_idx - pe_chunks;
                    let start = sr_chunk * CSR_FILL_CHUNK_RECORDS;
                    let end = (start + CSR_FILL_CHUNK_RECORDS).min(sr_count);
                    for ord_idx in start..end {
                        let ord = ord_idx as u32;
                        ensure!(
                            ord < SR_TAG,
                            "SR ordinal {} collides with SR_TAG bit 31",
                            ord
                        );
                        let posting = tag_sr_ord(ord);
                        collect_record_matching_rows(
                            mode,
                            &sr_pool.bases,
                            &sr_pool.offsets,
                            sr_pool.nmask.as_deref(),
                            ord,
                            key_to_idx_ref,
                            prefilter_ref,
                            None,
                            &mut rows,
                        );
                        if !reserve_push(&mut out, &rows, posting) {
                            return Ok(None);
                        }
                    }
                }
                out.sort_unstable();
                Ok(Some(out))
            })
            .collect::<Result<Vec<_>>>()?;
        if !overflow.load(std::sync::atomic::Ordering::Relaxed) {
            // The key map and 2 MiB prefilter are dead once per-record rows have
            // been emitted into `chunk_lists`; release them before allocating
            // the final CSR tables on the fast path, and retain their workspace
            // cost for the optional budget accounting below.
            let map_workspace_bytes = key_to_idx.capacity().saturating_mul(24);
            let mut counts: Vec<u32> = vec![0u32; query_count];
            let mut total_entries: usize = 0;
            for chunk in &chunk_lists {
                let Some(chunk) = chunk else {
                    continue;
                };
                for &packed in chunk {
                    let idx = (packed >> 32) as usize;
                    let slot = &mut counts[idx];
                    *slot = slot
                        .checked_add(1)
                        .ok_or_else(|| anyhow!("CSR record frequency overflow"))?;
                    total_entries = total_entries
                        .checked_add(1)
                        .ok_or_else(|| anyhow!("CSR posting count overflow"))?;
                }
            }
            let mut row_of: Vec<u32> = Vec::new();
            row_of
                .try_reserve_exact(query_count)
                .map_err(|e| anyhow!("CSR row-map reservation failed: {e}"))?;
            row_of.resize(query_count, u32::MAX);
            let mut unique_keys: usize = 0;
            let mut total_postings: usize = 0;
            for (idx, &count) in counts.iter().enumerate() {
                let freq = count as usize;
                if freq > 0 && freq <= freq_cap {
                    let row = u32::try_from(unique_keys)
                        .context("CSR unique key count exceeds u32 index space")?;
                    row_of[idx] = row;
                    unique_keys = unique_keys
                        .checked_add(1)
                        .context("CSR unique key count overflow")?;
                    total_postings = total_postings
                        .checked_add(freq)
                        .context("CSR posting count overflow")?;
                }
            }
            ensure!(
                unique_keys <= u32::MAX as usize,
                "CSR unique key count {} exceeds u32",
                unique_keys
            );
            ensure!(
                total_postings <= u32::MAX as usize,
                "CSR posting count {} exceeds u32 offset space",
                total_postings
            );
            let single_pass_fits = match budget_bytes {
                Some(budget) => {
                    let final_bytes = minimizer_index_bytes(unique_keys, total_postings);
                    let map_workspace = map_workspace_bytes;
                    let concurrent_rows_scratch = work_threads.saturating_mul(
                        query_count
                            .saturating_mul(size_of::<u32>())
                            .saturating_mul(2),
                    );
                    let workspace = query_keys
                        .capacity()
                        .saturating_mul(size_of::<u64>())
                        .saturating_add(counts.capacity().saturating_mul(size_of::<u32>()))
                        .saturating_add(row_of.capacity().saturating_mul(size_of::<u32>()))
                        .saturating_add(map_workspace)
                        .saturating_add(CSR_PREFILTER_BYTES)
                        .saturating_add(
                            total_entries
                                .saturating_mul(size_of::<u64>())
                                .saturating_mul(2),
                        )
                        .saturating_add(concurrent_rows_scratch)
                        .saturating_add(64 * 1024);
                    let required = final_bytes
                        .checked_add(workspace)
                        .ok_or_else(|| anyhow!("minimizer index budget arithmetic overflow"))?;
                    required <= budget
                }
                None => true,
            };
            if !single_pass_fits {
                // Drop the all-chunks fast-path buffers and fall through to the
                // wave-scattered Pass 2 path below, which holds only one wave
                // of chunks in memory at a time.
                drop(chunk_lists);
                drop(counts);
                drop(row_of);
            } else {
                drop(key_to_idx);
                drop(prefilter);
                let mut keys: Vec<u64> = Vec::new();
                keys.try_reserve_exact(unique_keys)
                    .map_err(|e| anyhow!("CSR keys reservation failed: {e}"))?;
                let offsets_len = unique_keys
                    .checked_add(1)
                    .context("CSR offset count overflow")?;
                let mut offsets: Vec<u32> = Vec::new();
                offsets
                    .try_reserve_exact(offsets_len)
                    .map_err(|e| anyhow!("CSR offsets reservation failed: {e}"))?;
                offsets.push(0);
                let mut running: u32 = 0;
                for (idx, &count) in counts.iter().enumerate() {
                    if row_of[idx] != u32::MAX {
                        keys.push(query_keys[idx]);
                        running = running
                            .checked_add(count)
                            .ok_or_else(|| anyhow!("CSR offset accumulation overflow"))?;
                        offsets.push(running);
                    }
                }
                ensure!(
                    keys.len() == unique_keys && running as usize == total_postings,
                    "CSR built totals mismatch: keys {} vs {}, postings {} vs {}",
                    keys.len(),
                    unique_keys,
                    running,
                    total_postings
                );
                drop(counts);
                drop(query_keys);
                let mut postings: Vec<u32> = Vec::new();
                postings
                    .try_reserve_exact(total_postings)
                    .map_err(|e| anyhow!("CSR postings reservation failed: {e}"))?;
                postings.resize(total_postings, 0u32);
                let mut cursor: Vec<u32> = Vec::new();
                cursor
                    .try_reserve_exact(unique_keys)
                    .map_err(|e| anyhow!("CSR fill cursor reservation failed: {e}"))?;
                cursor.extend_from_slice(&offsets[..unique_keys]);
                for chunk in &chunk_lists {
                    let Some(chunk) = chunk else {
                        continue;
                    };
                    for &packed in chunk {
                        let idx = (packed >> 32) as usize;
                        let row = row_of[idx];
                        if row == u32::MAX {
                            continue;
                        }
                        let posting_val = packed as u32;
                        let row_idx = row as usize;
                        let slot = cursor[row_idx] as usize;
                        ensure!(
                            slot < offsets[row_idx + 1] as usize,
                            "CSR fill overflow for row {}",
                            row_idx
                        );
                        postings[slot] = posting_val;
                        cursor[row_idx] = cursor[row_idx]
                            .checked_add(1)
                            .ok_or_else(|| anyhow!("CSR fill cursor overflow"))?;
                    }
                }
                drop(chunk_lists);
                drop(row_of);
                for row in 0..unique_keys {
                    ensure!(
                        cursor[row] == offsets[row + 1],
                        "CSR fill count mismatch for row {}: filled {}, expected {}",
                        row,
                        cursor[row],
                        offsets[row + 1]
                    );
                }
                return Ok((keys, offsets, postings));
            }
        }
    }

    // Conservative pre-Pass-1 guard: each Rayon fold accumulator owns a
    // query-sized count vector, per-chunk hit histogram and pre-dedup row
    // scratch bounded by the longest record; the merged accumulators are also
    // accounted because they coexist with the fold pieces.
    let max_record_len = max_record_len_from_offsets(&pe_pool.offsets)
        .max(max_record_len_from_offsets(&sr_pool.offsets));
    let pre_rows_scratch = max_record_len
        .saturating_mul(size_of::<u32>())
        .saturating_mul(2);
    let chunk_hits_bytes = total_chunks.saturating_mul(size_of::<u64>());
    if let Some(budget) = budget_bytes {
        let per_fold_piece = query_count
            .saturating_mul(size_of::<u32>())
            .saturating_add(chunk_hits_bytes)
            .saturating_add(pre_rows_scratch);
        let merged_accumulators = query_count
            .saturating_mul(size_of::<u32>())
            .saturating_add(chunk_hits_bytes);
        let pre_pass1_workspace = query_keys
            .capacity()
            .saturating_mul(size_of::<u64>())
            .saturating_add(key_to_idx.capacity().saturating_mul(24))
            .saturating_add(CSR_PREFILTER_BYTES)
            .saturating_add(fold_piece_bound.saturating_mul(per_fold_piece))
            .saturating_add(merged_accumulators)
            .saturating_add(64 * 1024);
        if pre_pass1_workspace > budget {
            bail!(
                "minimizer index budget exceeded before CSR count pass: workspace={} budget={}",
                pre_pass1_workspace,
                budget
            );
        }
    }

    // Pass 1: exact distinct-record counts over PE mates then SR records,
    // parallelized over contiguous deterministic ordinal ranges.
    let total_records = pe_count.saturating_add(sr_count);
    let fold_pieces = rayon::current_num_threads().max(1);
    let fold_min_len = total_records.div_ceil(fold_pieces).max(1);
    let folded_pieces: Vec<Result<CsrCountFold>> = (0..total_records)
        .into_par_iter()
        .with_min_len(fold_min_len)
        .try_fold(
            || CsrCountFold {
                counts: vec![0u32; query_count],
                chunk_hits: vec![0u64; total_chunks],
                rows: Vec::new(),
                rows_capacity: 0,
            },
            |mut acc, record_idx| -> Result<CsrCountFold> {
                if record_idx < pe_count {
                    let ord = record_idx as u32;
                    collect_record_matching_rows(
                        mode,
                        &pe_pool.bases,
                        &pe_pool.offsets,
                        pe_pool.nmask.as_deref(),
                        ord,
                        &key_to_idx,
                        &prefilter,
                        None,
                        &mut acc.rows,
                    );
                } else {
                    let ord = (record_idx - pe_count) as u32;
                    ensure!(
                        ord < SR_TAG,
                        "SR ordinal {} collides with SR_TAG bit 31",
                        ord
                    );
                    collect_record_matching_rows(
                        mode,
                        &sr_pool.bases,
                        &sr_pool.offsets,
                        sr_pool.nmask.as_deref(),
                        ord,
                        &key_to_idx,
                        &prefilter,
                        None,
                        &mut acc.rows,
                    );
                }
                let chunk_idx = if record_idx < pe_count {
                    record_idx / CSR_FILL_CHUNK_RECORDS
                } else {
                    pe_chunks + (record_idx - pe_count) / CSR_FILL_CHUNK_RECORDS
                };
                let slot = acc
                    .chunk_hits
                    .get_mut(chunk_idx)
                    .ok_or_else(|| anyhow!("CSR chunk hit index {} out of bounds", chunk_idx))?;
                *slot = slot
                    .checked_add(acc.rows.len() as u64)
                    .ok_or_else(|| anyhow!("CSR chunk hit count overflow"))?;
                acc.rows_capacity = acc.rows_capacity.max(acc.rows.capacity());
                for &idx in &acc.rows {
                    let slot = &mut acc.counts[idx as usize];
                    *slot = slot
                        .checked_add(1)
                        .ok_or_else(|| anyhow!("CSR record frequency overflow"))?;
                }
                Ok(acc)
            },
        )
        .collect();
    let mut counts: Vec<u32> = vec![0u32; query_count];
    let mut chunk_hits: Vec<u64> = vec![0u64; total_chunks];
    let mut rows_capacity: usize = 0;
    for piece in folded_pieces {
        let piece = piece?;
        for (left, right) in counts.iter_mut().zip(piece.counts.iter()) {
            *left = left
                .checked_add(*right)
                .ok_or_else(|| anyhow!("CSR record frequency overflow"))?;
        }
        for (left, right) in chunk_hits.iter_mut().zip(piece.chunk_hits.iter()) {
            *left = left
                .checked_add(*right)
                .ok_or_else(|| anyhow!("CSR chunk hit count overflow"))?;
        }
        rows_capacity = rows_capacity.max(piece.rows_capacity);
    }

    let mut row_of: Vec<u32> = Vec::new();
    row_of
        .try_reserve_exact(query_count)
        .map_err(|e| anyhow!("CSR row-map reservation failed: {e}"))?;
    row_of.resize(query_count, u32::MAX);

    let mut unique_keys: usize = 0;
    let mut total_postings: usize = 0;
    for (idx, &count) in counts.iter().enumerate() {
        let freq = count as usize;
        if freq > 0 && freq <= freq_cap {
            let row = u32::try_from(unique_keys)
                .context("CSR unique key count exceeds u32 index space")?;
            row_of[idx] = row;
            unique_keys = unique_keys
                .checked_add(1)
                .context("CSR unique key count overflow")?;
            total_postings = total_postings
                .checked_add(freq)
                .context("CSR posting count overflow")?;
        }
    }
    ensure!(
        unique_keys <= u32::MAX as usize,
        "CSR unique key count {} exceeds u32",
        unique_keys
    );
    ensure!(
        total_postings <= u32::MAX as usize,
        "CSR posting count {} exceeds u32 offset space",
        total_postings
    );

    if let Some(budget) = budget_bytes {
        let final_bytes = minimizer_index_bytes(unique_keys, total_postings);
        let map_workspace = key_to_idx.capacity().saturating_mul(24);
        let per_fold_piece = query_count
            .saturating_mul(size_of::<u32>())
            .saturating_add(chunk_hits_bytes)
            .saturating_add(rows_capacity.saturating_mul(size_of::<u32>()));
        let count_workspace = query_keys
            .capacity()
            .saturating_mul(size_of::<u64>())
            .saturating_add(counts.capacity().saturating_mul(size_of::<u32>()))
            .saturating_add(chunk_hits.capacity().saturating_mul(size_of::<u64>()))
            .saturating_add(row_of.capacity().saturating_mul(size_of::<u32>()))
            .saturating_add(map_workspace)
            .saturating_add(CSR_PREFILTER_BYTES)
            .saturating_add(fold_piece_bound.saturating_mul(per_fold_piece))
            .saturating_add(rows_capacity.saturating_mul(size_of::<u32>()))
            .saturating_add(64 * 1024);
        let wave_step = wave_chunks.max(1);
        let mut max_wave_vectors_bytes: usize = 0;
        let mut ws = 0usize;
        while ws < total_chunks {
            let we = ws.saturating_add(wave_step).min(total_chunks);
            let wave_len = we - ws;
            let wave_raw_sum = chunk_hits[ws..we]
                .iter()
                .fold(0u64, |a, &b| a.saturating_add(b));
            let wave_entry_bound = usize::try_from(wave_raw_sum)
                .unwrap_or(usize::MAX)
                .min(total_postings);
            let wave_bytes = wave_entry_bound
                .saturating_mul(size_of::<u64>())
                .saturating_mul(2)
                .saturating_add(
                    wave_len.saturating_mul(4 * size_of::<u64>() + size_of::<Vec<u64>>()),
                );
            max_wave_vectors_bytes = max_wave_vectors_bytes.max(wave_bytes);
            ws = we;
        }
        let pass2_scratch = work_threads.saturating_mul(
            query_count
                .max(rows_capacity)
                .saturating_mul(size_of::<u32>())
                .saturating_mul(2),
        );
        let fill_workspace = unique_keys
            .saturating_mul(size_of::<u32>())
            .saturating_add(map_workspace)
            .saturating_add(CSR_PREFILTER_BYTES)
            .saturating_add(row_of.capacity().saturating_mul(size_of::<u32>()))
            .saturating_add(max_wave_vectors_bytes)
            .saturating_add(pass2_scratch)
            .saturating_add(64 * 1024);
        let required = final_bytes
            .checked_add(count_workspace.max(fill_workspace))
            .ok_or_else(|| anyhow!("minimizer index budget arithmetic overflow"))?;
        if required > budget {
            bail!(
                "minimizer index budget exceeded: U={} M={} final={} workspace={} required={} budget={} (split seed set into ordered key ranges / frontier batches)",
                unique_keys,
                total_postings,
                final_bytes,
                count_workspace.max(fill_workspace),
                required,
                budget
            );
        }
    }
    drop(chunk_hits);

    let mut keys: Vec<u64> = Vec::new();
    keys.try_reserve_exact(unique_keys)
        .map_err(|e| anyhow!("CSR keys reservation failed: {e}"))?;
    let offsets_len = unique_keys
        .checked_add(1)
        .context("CSR offset count overflow")?;
    let mut offsets: Vec<u32> = Vec::new();
    offsets
        .try_reserve_exact(offsets_len)
        .map_err(|e| anyhow!("CSR offsets reservation failed: {e}"))?;
    offsets.push(0);
    let mut running: u32 = 0;
    for (idx, &count) in counts.iter().enumerate() {
        if row_of[idx] != u32::MAX {
            keys.push(query_keys[idx]);
            running = running
                .checked_add(count)
                .ok_or_else(|| anyhow!("CSR offset accumulation overflow"))?;
            offsets.push(running);
        }
    }
    ensure!(
        keys.len() == unique_keys && running as usize == total_postings,
        "CSR built totals mismatch: keys {} vs {}, postings {} vs {}",
        keys.len(),
        unique_keys,
        running,
        total_postings
    );

    drop(counts);
    drop(query_keys);

    // Pass 2: pre-allocate the final postings/cursor tables, then fill in
    // deterministic waves of contiguous ordinal chunks. Each chunk emits
    // packed `(row << 32) | posting` entries sorted by (row, posting);
    // scattering chunks in ascending PE-then-SR order yields ascending
    // postings per row with per-record deduplication preserved.
    let mut postings: Vec<u32> = Vec::new();
    postings
        .try_reserve_exact(total_postings)
        .map_err(|e| anyhow!("CSR postings reservation failed: {e}"))?;
    postings.resize(total_postings, 0u32);
    let mut cursor: Vec<u32> = Vec::new();
    cursor
        .try_reserve_exact(unique_keys)
        .map_err(|e| anyhow!("CSR fill cursor reservation failed: {e}"))?;
    cursor.extend_from_slice(&offsets[..unique_keys]);

    let wave_step = wave_chunks.max(1);
    let mut wave_start = 0usize;
    while wave_start < total_chunks {
        let wave_end = wave_start.saturating_add(wave_step).min(total_chunks);
        let row_of_ref = &row_of;
        let key_to_idx_ref = &key_to_idx;
        let wave_lists: Vec<Vec<u64>> = (wave_start..wave_end)
            .into_par_iter()
            .map(|chunk_idx| -> Result<Vec<u64>> {
                let mut out: Vec<u64> = Vec::new();
                let mut rows: Vec<u32> = Vec::new();
                if chunk_idx < pe_chunks {
                    let start = chunk_idx * CSR_FILL_CHUNK_RECORDS;
                    let end = (start + CSR_FILL_CHUNK_RECORDS).min(pe_count);
                    for ord_idx in start..end {
                        let ord = ord_idx as u32;
                        collect_record_matching_rows(
                            mode,
                            &pe_pool.bases,
                            &pe_pool.offsets,
                            pe_pool.nmask.as_deref(),
                            ord,
                            key_to_idx_ref,
                            &prefilter,
                            Some(row_of_ref),
                            &mut rows,
                        );
                        for &row in &rows {
                            out.push(((row as u64) << 32) | ord as u64);
                        }
                    }
                } else {
                    let sr_chunk = chunk_idx - pe_chunks;
                    let start = sr_chunk * CSR_FILL_CHUNK_RECORDS;
                    let end = (start + CSR_FILL_CHUNK_RECORDS).min(sr_count);
                    for ord_idx in start..end {
                        let ord = ord_idx as u32;
                        ensure!(
                            ord < SR_TAG,
                            "SR ordinal {} collides with SR_TAG bit 31",
                            ord
                        );
                        let posting = tag_sr_ord(ord);
                        collect_record_matching_rows(
                            mode,
                            &sr_pool.bases,
                            &sr_pool.offsets,
                            sr_pool.nmask.as_deref(),
                            ord,
                            key_to_idx_ref,
                            &prefilter,
                            Some(row_of_ref),
                            &mut rows,
                        );
                        for &row in &rows {
                            out.push(((row as u64) << 32) | posting as u64);
                        }
                    }
                }
                out.sort_unstable();
                Ok(out)
            })
            .collect::<Result<Vec<_>>>()?;
        for chunk in wave_lists {
            for packed in chunk {
                let row_idx = (packed >> 32) as usize;
                ensure!(
                    row_idx < unique_keys,
                    "CSR fill row {} out of bounds (unique_keys={})",
                    row_idx,
                    unique_keys
                );
                let posting = packed as u32;
                let slot = cursor[row_idx] as usize;
                ensure!(
                    slot < offsets[row_idx + 1] as usize,
                    "CSR fill overflow for row {}",
                    row_idx
                );
                ensure!(
                    slot < postings.len(),
                    "CSR fill slot {} out of bounds (postings={})",
                    slot,
                    postings.len()
                );
                postings[slot] = posting;
                cursor[row_idx] = cursor[row_idx]
                    .checked_add(1)
                    .ok_or_else(|| anyhow!("CSR fill cursor overflow"))?;
            }
        }
        wave_start = wave_end;
    }
    // Dead temporaries after all waves: release the key map, 2 MiB prefilter
    // and row map once wave fill is complete.
    drop(key_to_idx);
    drop(prefilter);
    drop(row_of);
    for row in 0..unique_keys {
        ensure!(
            cursor[row] == offsets[row + 1],
            "CSR fill count mismatch for row {}: filled {}, expected {}",
            row,
            cursor[row],
            offsets[row + 1]
        );
    }

    Ok((keys, offsets, postings))
}

#[inline]
fn csr_query<'a>(keys: &[u64], offsets: &[u32], postings: &'a [u32], key: u64) -> &'a [u32] {
    match keys.binary_search(&key) {
        Ok(row) => {
            let start = offsets[row] as usize;
            let end = offsets[row + 1] as usize;
            &postings[start..end]
        }
        Err(_) => &[],
    }
}

#[inline]
fn csr_accounted_bytes(keys_cap: usize, offsets_cap: usize, postings_cap: usize) -> usize {
    keys_cap
        .saturating_mul(size_of::<u64>())
        .saturating_add(offsets_cap.saturating_mul(size_of::<u32>()))
        .saturating_add(postings_cap.saturating_mul(size_of::<u32>()))
}

// ---------------------------------------------------------------------------
// MinimizerIndex
// ---------------------------------------------------------------------------

/// Formula bytes for a CSR with `unique_keys = U` and `postings = M`:
/// `12U + 4M + 4` (saturating).
#[inline]
pub fn minimizer_index_bytes(unique_keys: usize, postings: usize) -> usize {
    8usize
        .saturating_mul(unique_keys)
        .saturating_add(4usize.saturating_mul(unique_keys.saturating_add(1)))
        .saturating_add(4usize.saturating_mul(postings))
}

/// Terminal-seeded canonical `(k=21, w=15)` minimizer CSR.
///
/// Postings contain untagged PE mate ordinals (`0..2P`) and bit-31-tagged SR
/// record ordinals (`SR_TAG | sr_ord`), deduplicated per record and sorted
/// ascending. Recruitment keys with frequency greater than `freq_cap` are
/// omitted completely.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MinimizerIndex {
    pub keys: Vec<u64>,
    pub offsets: Vec<u32>,
    pub postings: Vec<u32>,
}

impl MinimizerIndex {
    pub fn empty() -> Self {
        let mut offsets = Vec::new();
        offsets.push(0u32);
        Self {
            keys: Vec::new(),
            offsets,
            postings: Vec::new(),
        }
    }

    /// Deterministic count-and-fill CSR construction for `seeds` query keys
    /// over both packed pools. Enforces [`MINIMIZER_INDEX_BUDGET_BYTES`].
    pub fn build_for_seed_set(
        pe_pool: &PackedPePool,
        sr_pool: &PackedSuperReadPool,
        seeds: &[u64],
        freq_cap: usize,
    ) -> Result<Self> {
        let (keys, offsets, postings) = build_csr_tables(
            pe_pool,
            sr_pool,
            seeds,
            CsrScanMode::Minimizer,
            freq_cap,
            Some(MINIMIZER_INDEX_BUDGET_BYTES),
        )?;
        Ok(Self {
            keys,
            offsets,
            postings,
        })
    }

    /// Same as [`MinimizerIndex::build_for_seed_set`] with an explicit byte
    /// budget and Pass 2 wave width (chunks grouped per fill wave).
    pub fn build_for_seed_set_with_budget_and_wave(
        pe_pool: &PackedPePool,
        sr_pool: &PackedSuperReadPool,
        seeds: &[u64],
        freq_cap: usize,
        budget_bytes: usize,
        wave_chunks: usize,
    ) -> Result<Self> {
        let (keys, offsets, postings) = build_csr_tables_with_wave_chunks(
            pe_pool,
            sr_pool,
            seeds,
            CsrScanMode::Minimizer,
            freq_cap,
            Some(budget_bytes),
            wave_chunks,
        )?;
        Ok(Self {
            keys,
            offsets,
            postings,
        })
    }

    /// Sorted ascending matching postings for `key`.
    #[inline]
    pub fn query(&self, key: u64) -> &[u32] {
        csr_query(&self.keys, &self.offsets, &self.postings, key)
    }

    #[inline]
    pub fn has_key(&self, key: u64) -> bool {
        self.keys.binary_search(&key).is_ok()
    }

    #[inline]
    pub fn num_keys(&self) -> usize {
        self.keys.len()
    }

    #[inline]
    pub fn num_postings(&self) -> usize {
        self.postings.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }

    #[inline]
    pub fn keys(&self) -> &[u64] {
        &self.keys
    }

    #[inline]
    pub fn offsets(&self) -> &[u32] {
        &self.offsets
    }

    #[inline]
    pub fn postings(&self) -> &[u32] {
        &self.postings
    }

    /// Allocated CSR bytes (keys + offsets + postings capacities).
    pub fn accounted_bytes(&self) -> usize {
        csr_accounted_bytes(
            self.keys.capacity(),
            self.offsets.capacity(),
            self.postings.capacity(),
        )
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct PoolCapIdentity {
    pe_ref: usize,
    pe_bases_ptr: usize,
    pe_bases_len: usize,
    pe_offsets_ptr: usize,
    pe_mates: usize,
    sr_ref: usize,
    sr_bases_ptr: usize,
    sr_bases_len: usize,
    sr_offsets_ptr: usize,
    sr_count: usize,
    freq_cap: usize,
}

impl PoolCapIdentity {
    fn new(pe: &PackedPePool, sr: &PackedSuperReadPool, freq_cap: usize) -> Self {
        Self {
            pe_ref: pe as *const _ as usize,
            pe_bases_ptr: pe.bases.as_ptr() as usize,
            pe_bases_len: pe.bases.len(),
            pe_offsets_ptr: pe.offsets.as_ptr() as usize,
            pe_mates: pe.mate_count(),
            sr_ref: sr as *const _ as usize,
            sr_bases_ptr: sr.bases.as_ptr() as usize,
            sr_bases_len: sr.bases.len(),
            sr_offsets_ptr: sr.offsets.as_ptr() as usize,
            sr_count: sr.sr_count(),
            freq_cap,
        }
    }
}

/// Cross-round persistent minimizer CSR cache with bounded projected
/// resident storage (`<= MINIMIZER_INDEX_BUDGET_BYTES`).
///
/// `covered_keys` tracks every queried key that has been handled, including
/// zero-hit and over-`freq_cap` keys, so repeated rounds/passes build only
/// genuinely new delta keys.  Pool/cap identity changes invalidate the cache.
#[derive(Clone, Debug, Default)]
pub struct PersistentMinimizerCache {
    pub indices: Vec<MinimizerIndex>,
    pub covered_keys: FxHashSet<u64>,
    pub total_bytes: usize,
    pub delta_builds: usize,
    pub total_missing_keys: usize,
    identity: Option<PoolCapIdentity>,
}

impl PersistentMinimizerCache {
    pub fn new() -> Self {
        Self::default()
    }

    fn covered_keys_bytes_for(capacity_len: usize, is_empty: bool) -> usize {
        if is_empty {
            0
        } else {
            capacity_len.saturating_mul(16).saturating_add(64)
        }
    }

    fn recompute_total_bytes(&mut self) {
        let index_bytes: usize = self
            .indices
            .iter()
            .map(|idx| idx.accounted_bytes())
            .fold(0usize, |a, b| a.saturating_add(b));
        let covered_bytes = Self::covered_keys_bytes_for(
            self.covered_keys.capacity(),
            self.covered_keys.is_empty() && index_bytes == 0,
        );
        self.total_bytes = index_bytes.saturating_add(covered_bytes);
    }

    fn reset_storage(&mut self, identity: Option<PoolCapIdentity>) {
        self.indices.clear();
        self.indices.shrink_to_fit();
        self.covered_keys.clear();
        self.covered_keys.shrink_to_fit();
        self.total_bytes = 0;
        self.identity = identity;
    }

    fn estimate_delta_bytes(&self, missing: usize) -> usize {
        if missing == 0 {
            return 0;
        }
        let (total_keys, total_postings) =
            self.indices.iter().fold((0usize, 0usize), |(k, p), idx| {
                (
                    k.saturating_add(idx.num_keys()),
                    p.saturating_add(idx.num_postings()),
                )
            });
        let avg_postings = if total_keys > 0 {
            total_postings.div_ceil(total_keys).max(1)
        } else {
            2
        };
        let est_postings = missing.saturating_mul(avg_postings);
        minimizer_index_bytes(missing, est_postings)
    }

    fn build_and_push(
        &mut self,
        pe: &PackedPePool,
        sr: &PackedSuperReadPool,
        build_keys: &[u64],
        freq_cap: usize,
        budget: Option<usize>,
    ) -> Result<()> {
        let (keys, offsets, postings) =
            build_csr_tables(pe, sr, build_keys, CsrScanMode::Minimizer, freq_cap, budget)?;
        self.indices.push(MinimizerIndex {
            keys,
            offsets,
            postings,
        });
        self.delta_builds = self.delta_builds.saturating_add(1);
        Ok(())
    }

    /// Full clean rebuild under an explicit resident byte budget. The
    /// projected `covered_keys` allocation is reserved and subtracted from the
    /// CSR build budget before constructing the index; a hard post-check
    /// resets the cache and errors if the accounted total still exceeds the
    /// budget.
    fn rebuild_all_with_budget(
        &mut self,
        pe: &PackedPePool,
        sr: &PackedSuperReadPool,
        build_keys: &[u64],
        freq_cap: usize,
        budget_bytes: usize,
        identity: PoolCapIdentity,
    ) -> Result<usize> {
        let all_len = build_keys.len();
        self.covered_keys.reserve(all_len);
        let covered_bytes =
            Self::covered_keys_bytes_for(self.covered_keys.capacity(), all_len == 0);
        let index_budget = budget_bytes.saturating_sub(covered_bytes);
        if let Err(err) = self.build_and_push(pe, sr, build_keys, freq_cap, Some(index_budget)) {
            self.reset_storage(Some(identity));
            return Err(err);
        }
        for &k in build_keys {
            self.covered_keys.insert(k);
        }
        self.total_missing_keys = self.total_missing_keys.saturating_add(all_len);
        self.recompute_total_bytes();
        if self.total_bytes > budget_bytes {
            let over = self.total_bytes;
            self.reset_storage(Some(identity));
            bail!(
                "PersistentMinimizerCache resident bytes {} exceed budget {}",
                over,
                budget_bytes
            );
        }
        Ok(all_len)
    }

    /// Ensures every key in `keys` is covered by the cached delta indices
    /// under an explicit resident byte budget.
    pub fn ensure_keys_with_budget(
        &mut self,
        pe: &PackedPePool,
        sr: &PackedSuperReadPool,
        keys: &[u64],
        freq_cap: usize,
        budget_bytes: usize,
    ) -> Result<usize> {
        let identity = PoolCapIdentity::new(pe, sr, freq_cap);
        if self.identity != Some(identity) || self.total_bytes >= budget_bytes.saturating_mul(3) / 4
        {
            self.reset_storage(Some(identity));
        }

        let mut unique_keys: Vec<u64> = keys.to_vec();
        unique_keys.sort_unstable();
        unique_keys.dedup();
        if unique_keys.is_empty() {
            return Ok(0);
        }

        let missing: Vec<u64> = unique_keys
            .iter()
            .copied()
            .filter(|k| !self.covered_keys.contains(k))
            .collect();

        if missing.is_empty() {
            return Ok(0);
        }

        let projected_covered_len = self
            .covered_keys
            .len()
            .saturating_add(missing.len())
            .saturating_mul(2);
        let covered_extra = Self::covered_keys_bytes_for(projected_covered_len, false);
        let est_delta = self.estimate_delta_bytes(missing.len());
        let projected = self
            .total_bytes
            .saturating_add(covered_extra)
            .saturating_add(est_delta);
        if projected > budget_bytes {
            self.reset_storage(Some(identity));
            return self.rebuild_all_with_budget(
                pe,
                sr,
                &unique_keys,
                freq_cap,
                budget_bytes,
                identity,
            );
        }

        let remaining_budget = budget_bytes
            .saturating_sub(self.total_bytes.saturating_add(covered_extra))
            .max(1);
        match self.build_and_push(pe, sr, &missing, freq_cap, Some(remaining_budget)) {
            Ok(()) => {
                for &k in &missing {
                    self.covered_keys.insert(k);
                }
                self.recompute_total_bytes();
                if self.total_bytes <= budget_bytes {
                    self.total_missing_keys = self.total_missing_keys.saturating_add(missing.len());
                    return Ok(missing.len());
                }
                // Delta accounting over-estimated less than actual insert:
                // fall through to a clean full rebuild with the hard check.
            }
            Err(_) => {
                // Projection under-estimated (or budget was too tight for a
                // delta): reset cleanly and recompute ALL currently pending
                // keys, not only the previously-missing subset.
            }
        }
        self.reset_storage(Some(identity));
        self.rebuild_all_with_budget(pe, sr, &unique_keys, freq_cap, budget_bytes, identity)
    }

    /// Ensures every key in `keys` is covered by the cached delta indices.
    ///
    /// Returns the number of missing keys that required building.  All queried
    /// missing keys (including zero-hit / over-cap ones) are recorded in
    /// `covered_keys`.  Pool/cap identity changes and projected-budget
    /// overflows reset the cache cleanly and recompute **all** pending keys.
    pub fn ensure_keys(
        &mut self,
        pe: &PackedPePool,
        sr: &PackedSuperReadPool,
        keys: &[u64],
        freq_cap: usize,
    ) -> Result<usize> {
        self.ensure_keys_with_budget(pe, sr, keys, freq_cap, MINIMIZER_INDEX_BUDGET_BYTES)
    }

    /// Sorted unique indices held by this cache.
    pub fn indices(&self) -> &[MinimizerIndex] {
        &self.indices
    }
}

// ---------------------------------------------------------------------------
// SeedUniqIndex
// ---------------------------------------------------------------------------

/// Packed seed-uniqueness location:
/// `seed_id:u32` (bits 63..32), `pos:31 bits` (bits 31..1), `strand:1 bit`
/// (bit 0). Returns `None` for positions that overflow 31 bits or collide with
/// the [`SEED_LOC_NON_UNIQUE`] sentinel (`u64::MAX`).
#[inline]
pub fn pack_seed_loc(seed_id: u32, pos: usize, is_rc: bool) -> Option<u64> {
    if pos > SEED_POS_MAX {
        return None;
    }
    let packed = ((seed_id as u64) << 32) | ((pos as u64) << 1) | u64::from(is_rc);
    if packed == SEED_LOC_NON_UNIQUE {
        None
    } else {
        Some(packed)
    }
}

#[inline]
pub fn unpack_seed_loc(loc: u64) -> (u32, usize, bool) {
    let seed_id = (loc >> 32) as u32;
    let pos = ((loc >> 1) & (SEED_POS_MAX as u64)) as usize;
    let is_rc = (loc & 1) != 0;
    (seed_id, pos, is_rc)
}

/// One exact ungapped read placement on a [`SeedSeq`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Placement {
    pub seed_id: u32,
    pub start: usize,
    pub is_rc: bool,
}

impl Placement {
    #[inline]
    pub fn pos(&self) -> usize {
        self.start
    }
}

#[inline]
fn swap_parallel(keys: &mut [u64], locs: &mut [u64], i: usize, j: usize) {
    if i != j {
        keys.swap(i, j);
        locs.swap(i, j);
    }
}

fn insertion_sort_parallel(keys: &mut [u64], locs: &mut [u64], lo: usize, hi: usize) {
    if hi <= lo + 1 {
        return;
    }
    for i in (lo + 1)..hi {
        let key = keys[i];
        let loc = locs[i];
        let mut j = i;
        while j > lo && keys[j - 1] > key {
            keys[j] = keys[j - 1];
            locs[j] = locs[j - 1];
            j -= 1;
        }
        keys[j] = key;
        locs[j] = loc;
    }
}

fn heapsort_parallel(keys: &mut [u64], locs: &mut [u64], lo: usize, hi: usize) {
    let n = hi.saturating_sub(lo);
    if n <= 1 {
        return;
    }
    let sift = |keys: &mut [u64], locs: &mut [u64], mut root: usize, end: usize| loop {
        let left = root * 2 + 1;
        if left >= end {
            break;
        }
        let mut child = left;
        let right = left + 1;
        if right < end && keys[lo + right] > keys[lo + child] {
            child = right;
        }
        if keys[lo + root] < keys[lo + child] {
            swap_parallel(keys, locs, lo + root, lo + child);
            root = child;
        } else {
            break;
        }
    };
    for start in (0..(n / 2)).rev() {
        sift(keys, locs, start, n);
    }
    for end in (1..n).rev() {
        swap_parallel(keys, locs, lo, lo + end);
        sift(keys, locs, 0, end);
    }
}

fn median3(a: u64, b: u64, c: u64) -> u64 {
    if a < b {
        if b < c {
            b
        } else if a < c {
            c
        } else {
            a
        }
    } else if a < c {
        a
    } else if b < c {
        c
    } else {
        b
    }
}

fn partition_parallel(
    keys: &mut [u64],
    locs: &mut [u64],
    lo: usize,
    hi: usize,
    pivot: u64,
) -> (usize, usize) {
    let mut lt = lo;
    let mut i = lo;
    let mut gt = hi;
    while i < gt {
        if keys[i] < pivot {
            swap_parallel(keys, locs, lt, i);
            lt += 1;
            i += 1;
        } else if keys[i] > pivot {
            gt -= 1;
            swap_parallel(keys, locs, i, gt);
        } else {
            i += 1;
        }
    }
    (lt, gt)
}

fn introsort_parallel(keys: &mut [u64], locs: &mut [u64], lo: usize, hi: usize, depth: usize) {
    let len = hi.saturating_sub(lo);
    if len <= 16 {
        insertion_sort_parallel(keys, locs, lo, hi);
        return;
    }
    if depth == 0 {
        heapsort_parallel(keys, locs, lo, hi);
        return;
    }
    let mid = lo + len / 2;
    let pivot = median3(keys[lo], keys[mid], keys[hi - 1]);
    let (lt, gt) = partition_parallel(keys, locs, lo, hi, pivot);
    if lt > lo {
        introsort_parallel(keys, locs, lo, lt, depth - 1);
    }
    if gt < hi {
        introsort_parallel(keys, locs, gt, hi, depth - 1);
    }
}

/// Deterministic in-place introsort by key in O(1) extra memory.
fn sort_parallel_by_key(keys: &mut [u64], locs: &mut [u64]) {
    debug_assert_eq!(keys.len(), locs.len());
    let n = keys.len();
    if n < 2 {
        return;
    }
    let log_n = (usize::BITS - n.leading_zeros()) as usize;
    let depth = log_n.saturating_mul(2).saturating_add(4);
    introsort_parallel(keys, locs, 0, n, depth);
}

/// Whole-seed canonical 31-mer uniqueness index.
///
/// `keys` is sorted and unique. `locs[i]` holds the packed unique occurrence
/// location, or [`SEED_LOC_NON_UNIQUE`] when that canonical key occurs `>= 2`
/// times across accepted seeds and verified circles (including circular
/// wraparound occurrences).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SeedUniqIndex {
    pub keys: Vec<u64>,
    pub locs: Vec<u64>,
}

impl SeedUniqIndex {
    fn validate_position_range(seed: &SeedSeq, circular: bool) -> Result<()> {
        let len = seed.seq.len();
        if len == 0 {
            return Ok(());
        }
        let max_pos = if circular {
            len - 1
        } else {
            len - SEED_KMER_LEN
        };
        ensure!(
            max_pos <= SEED_POS_MAX,
            "seed {} position {} cannot be represented in 31 bits",
            seed.id,
            max_pos
        );
        Ok(())
    }

    /// Builds the exact canonical 31-mer uniqueness table over all accepted
    /// `>= 1,000 bp` linear seeds and every verified circle.
    pub fn build(seeds: &[SeedSeq]) -> Result<Self> {
        let mut occ_cap: usize = 0;
        for seed in seeds {
            let count = if seed.is_circular {
                seed.seq.len()
            } else if seed.seq.len() >= MIN_TRUSTED_SEED_LEN && seed.seq.len() >= SEED_KMER_LEN {
                seed.seq.len() - (SEED_KMER_LEN - 1)
            } else {
                0
            };
            occ_cap = occ_cap
                .checked_add(count)
                .context("SeedUniqIndex occurrence capacity overflow")?;
        }

        let mut keys: Vec<u64> = Vec::new();
        keys.try_reserve_exact(occ_cap)
            .map_err(|e| anyhow!("SeedUniqIndex keys reservation failed: {e}"))?;
        let mut locs: Vec<u64> = Vec::new();
        locs.try_reserve_exact(occ_cap)
            .map_err(|e| anyhow!("SeedUniqIndex locs reservation failed: {e}"))?;

        for seed in seeds {
            if seed.is_circular {
                let len = seed.seq.len();
                if len == 0 {
                    continue;
                }
                Self::validate_position_range(seed, true)?;
                let ext_len = len
                    .checked_add(SEED_KMER_LEN - 1)
                    .context("circular seed extended length overflow")?;
                let mut pack_err: Option<anyhow::Error> = None;
                scan_canonical_kmers_codes(
                    ext_len,
                    SEED_KMER_LEN,
                    |i| ascii_code(seed.seq[i % len]),
                    |start, key, is_rc| {
                        if pack_err.is_some() || start >= len {
                            return;
                        }
                        match pack_seed_loc(seed.id, start, is_rc) {
                            Some(loc) => {
                                keys.push(key);
                                locs.push(loc);
                            }
                            None => {
                                pack_err = Some(anyhow!(
                                    "SeedUniqIndex sentinel collision for seed {} pos {} strand {}",
                                    seed.id,
                                    start,
                                    is_rc
                                ));
                            }
                        }
                    },
                );
                if let Some(e) = pack_err {
                    return Err(e);
                }
            } else {
                let len = seed.seq.len();
                if len < MIN_TRUSTED_SEED_LEN || len < SEED_KMER_LEN {
                    continue;
                }
                Self::validate_position_range(seed, false)?;
                let mut pack_err: Option<anyhow::Error> = None;
                scan_canonical_kmers_codes(
                    len,
                    SEED_KMER_LEN,
                    |i| ascii_code(seed.seq[i]),
                    |start, key, is_rc| {
                        if pack_err.is_some() {
                            return;
                        }
                        match pack_seed_loc(seed.id, start, is_rc) {
                            Some(loc) => {
                                keys.push(key);
                                locs.push(loc);
                            }
                            None => {
                                pack_err = Some(anyhow!(
                                    "SeedUniqIndex sentinel collision for seed {} pos {} strand {}",
                                    seed.id,
                                    start,
                                    is_rc
                                ));
                            }
                        }
                    },
                );
                if let Some(e) = pack_err {
                    return Err(e);
                }
            }
        }

        sort_parallel_by_key(&mut keys, &mut locs);
        let n = keys.len();
        let mut write = 0usize;
        let mut i = 0usize;
        while i < n {
            let key = keys[i];
            let mut j = i + 1;
            while j < n && keys[j] == key {
                j += 1;
            }
            let loc = if j == i + 1 {
                locs[i]
            } else {
                SEED_LOC_NON_UNIQUE
            };
            keys[write] = key;
            locs[write] = loc;
            write += 1;
            i = j;
        }
        keys.truncate(write);
        locs.truncate(write);
        Ok(Self { keys, locs })
    }

    /// Alias for [`SeedUniqIndex::build`].
    pub fn new(seeds: &[SeedSeq]) -> Result<Self> {
        Self::build(seeds)
    }

    #[inline]
    pub fn unique_kmer(&self, key: u64) -> Option<(u32, usize, bool)> {
        match self.keys.binary_search(&key) {
            Ok(idx) => {
                let loc = self.locs[idx];
                if loc == SEED_LOC_NON_UNIQUE {
                    None
                } else {
                    Some(unpack_seed_loc(loc))
                }
            }
            Err(_) => None,
        }
    }

    #[inline]
    pub fn keys(&self) -> &[u64] {
        &self.keys
    }

    #[inline]
    pub fn locs(&self) -> &[u64] {
        &self.locs
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.keys.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }

    pub fn accounted_bytes(&self) -> usize {
        self.keys
            .capacity()
            .saturating_mul(size_of::<u64>())
            .saturating_add(self.locs.capacity().saturating_mul(size_of::<u64>()))
    }

    /// Returns the unique exact ungapped placement of `read` on `seeds`.
    ///
    /// Requires at least two nonoverlapping globally unique 31-mer anchors
    /// agreeing on `(seed_id, orientation, offset)` plus exact full-read
    /// sequence verification (modulo period for circles). Ambiguous or
    /// unverifiable placements return `None`.
    pub fn unique_placement(&self, seeds: &[SeedSeq], read: &[u8]) -> Option<Placement> {
        let read_len = read.len();
        if read_len < 2 * SEED_KMER_LEN || !read.iter().all(|&b| is_acgt_ascii(b)) {
            return None;
        }

        // Candidate key: (seed_id, is_rc, start). Value tracks min/max read
        // anchor start positions to test non-overlap.
        let mut candidates: FxHashMap<(u32, bool, usize), (usize, usize)> = FxHashMap::default();
        scan_canonical_kmers_codes(
            read_len,
            SEED_KMER_LEN,
            |i| ascii_code(read[i]),
            |rpos, key, read_rc| {
                let Some((seed_id, spos, seed_rc)) = self.unique_kmer(key) else {
                    return;
                };
                let Some(seed) = find_seed_by_id(seeds, seed_id) else {
                    return;
                };
                let period = seed.seq.len();
                if period == 0 {
                    return;
                }
                let is_rc = read_rc ^ seed_rc;
                let offset_in_read = if is_rc {
                    read_len - SEED_KMER_LEN - rpos
                } else {
                    rpos
                };
                let start_i = spos as i64 - offset_in_read as i64;
                let start = if seed.is_circular {
                    start_i.rem_euclid(period as i64) as usize
                } else {
                    if start_i < 0 {
                        return;
                    }
                    let start = start_i as usize;
                    if start.checked_add(read_len).map_or(true, |end| end > period) {
                        return;
                    }
                    start
                };
                let entry = candidates
                    .entry((seed_id, is_rc, start))
                    .or_insert((rpos, rpos));
                if rpos < entry.0 {
                    entry.0 = rpos;
                }
                if rpos > entry.1 {
                    entry.1 = rpos;
                }
            },
        );

        let mut verified: Vec<Placement> = Vec::new();
        for ((seed_id, is_rc, start), (min_rpos, max_rpos)) in candidates {
            if max_rpos.saturating_sub(min_rpos) < SEED_KMER_LEN {
                continue;
            }
            let Some(seed) = find_seed_by_id(seeds, seed_id) else {
                continue;
            };
            if verify_read_on_seed(seed, start, read, is_rc) {
                verified.push(Placement {
                    seed_id,
                    start,
                    is_rc,
                });
            }
        }
        verified.sort_unstable();
        verified.dedup();
        if verified.len() == 1 {
            verified.into_iter().next()
        } else {
            None
        }
    }
}

#[inline]
fn find_seed_by_id<'a>(seeds: &'a [SeedSeq], seed_id: u32) -> Option<&'a SeedSeq> {
    if let Some(seed) = seeds.get(seed_id as usize) {
        if seed.id == seed_id {
            return Some(seed);
        }
    }
    if let Ok(idx) = seeds.binary_search_by_key(&seed_id, |s| s.id) {
        if let Some(seed) = seeds.get(idx) {
            if seed.id == seed_id {
                return Some(seed);
            }
        }
    }
    seeds.iter().find(|s| s.id == seed_id)
}

fn verify_read_on_seed(seed: &SeedSeq, start: usize, read: &[u8], is_rc: bool) -> bool {
    let period = seed.seq.len();
    if period == 0 {
        return false;
    }
    let read_len = read.len();
    if !seed.is_circular {
        let Some(end) = start.checked_add(read_len) else {
            return false;
        };
        if end > period {
            return false;
        }
    }
    for (i, &rb) in read.iter().enumerate() {
        let Some(rcode) = ascii_code(rb) else {
            return false;
        };
        let coord = if is_rc {
            let raw = start as u64 + (read_len - 1 - i) as u64;
            if seed.is_circular {
                (raw % period as u64) as usize
            } else {
                raw as usize
            }
        } else {
            let raw = start as u64 + i as u64;
            if seed.is_circular {
                (raw % period as u64) as usize
            } else {
                raw as usize
            }
        };
        let Some(&sb) = seed.seq.get(coord) else {
            return false;
        };
        let Some(scode) = ascii_code(sb) else {
            return false;
        };
        let expected = if is_rc { rcode ^ 0b11 } else { rcode };
        if scode != expected {
            return false;
        }
    }
    true
}

// ---------------------------------------------------------------------------
// SeedDockIndex
// ---------------------------------------------------------------------------

/// Which terminal window of an active linear seed a docking anchor came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum DockSide {
    Left = 0,
    Right = 1,
}

/// Compatibility alias matching older endpoint terminology.
pub type EndSide = DockSide;

/// Globally unique canonical 31-mer anchor from a linear seed terminal window.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct DockAnchor {
    pub key: u64,
    pub seed_id: u32,
    pub side: DockSide,
    /// Absolute zero-based forward coordinate of the anchor start in the seed.
    pub pos: usize,
    pub is_rc: bool,
}

/// Terminal docking index over active linear seeds `>= 1,000 bp`.
///
/// Indexes globally unique 31-mers wholly inside the first or last
/// `min(600, L)` bases. Sealed circles and short islands are excluded.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SeedDockIndex {
    pub anchors: Vec<DockAnchor>,
}

impl SeedDockIndex {
    /// Builds the docking index from `seeds` and an already-constructed
    /// whole-seed uniqueness snapshot.
    pub fn build_from_uniq(seeds: &[SeedSeq], uniq: &SeedUniqIndex) -> Result<Self> {
        let mut capacity: usize = 0;
        for seed in seeds {
            if seed.is_circular || seed.seq.len() < MIN_TRUSTED_SEED_LEN {
                continue;
            }
            let window = seed.seq.len().min(DOCK_WINDOW_BASES);
            if window < SEED_KMER_LEN {
                continue;
            }
            let occ = window - (SEED_KMER_LEN - 1);
            capacity = capacity
                .checked_add(occ.saturating_mul(2))
                .context("SeedDockIndex anchor capacity overflow")?;
        }
        let mut anchors: Vec<DockAnchor> = Vec::new();
        anchors
            .try_reserve_exact(capacity)
            .map_err(|e| anyhow!("SeedDockIndex anchors reservation failed: {e}"))?;

        for seed in seeds {
            if seed.is_circular || seed.seq.len() < MIN_TRUSTED_SEED_LEN {
                continue;
            }
            let len = seed.seq.len();
            let window = len.min(DOCK_WINDOW_BASES);
            if window < SEED_KMER_LEN {
                continue;
            }
            let sides = [(DockSide::Left, 0usize), (DockSide::Right, len - window)];
            for (side, offset) in sides {
                let slice = &seed.seq[offset..offset + window];
                scan_canonical_kmers_codes(
                    window,
                    SEED_KMER_LEN,
                    |i| ascii_code(slice[i]),
                    |local_start, key, is_rc| {
                        let pos = offset + local_start;
                        let Some((uid, upos, urc)) = uniq.unique_kmer(key) else {
                            return;
                        };
                        if uid == seed.id && upos == pos && urc == is_rc {
                            anchors.push(DockAnchor {
                                key,
                                seed_id: seed.id,
                                side,
                                pos,
                                is_rc,
                            });
                        }
                    },
                );
            }
        }
        anchors.sort_unstable();
        anchors.dedup();
        Ok(Self { anchors })
    }

    /// Builds the self-contained docking index over `seeds`.
    pub fn build(seeds: &[SeedSeq]) -> Result<Self> {
        let uniq = SeedUniqIndex::build(seeds)?;
        Self::build_from_uniq(seeds, &uniq)
    }

    /// Alias for [`SeedDockIndex::build`].
    pub fn new(seeds: &[SeedSeq]) -> Result<Self> {
        Self::build(seeds)
    }

    /// Alias for [`SeedDockIndex::build`].
    pub fn from_seeds(seeds: &[SeedSeq]) -> Result<Self> {
        Self::build(seeds)
    }

    /// Alias for [`SeedDockIndex::build`].
    pub fn build_from_seeds(seeds: &[SeedSeq]) -> Result<Self> {
        Self::build(seeds)
    }

    /// Alias for [`SeedDockIndex::build_from_uniq`].
    pub fn build_with_uniq(seeds: &[SeedSeq], uniq: &SeedUniqIndex) -> Result<Self> {
        Self::build_from_uniq(seeds, uniq)
    }

    /// Alias for [`SeedDockIndex::build_from_uniq`].
    pub fn from_uniq(seeds: &[SeedSeq], uniq: &SeedUniqIndex) -> Result<Self> {
        Self::build_from_uniq(seeds, uniq)
    }

    /// All anchors for canonical key `key`, sorted by
    /// `(key, seed_id, side, pos, is_rc)`.
    #[inline]
    pub fn query(&self, key: u64) -> &[DockAnchor] {
        let lo = self.anchors.partition_point(|a| a.key < key);
        let hi = self.anchors.partition_point(|a| a.key <= key);
        &self.anchors[lo..hi]
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.anchors.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.anchors.is_empty()
    }

    #[inline]
    pub fn anchors(&self) -> &[DockAnchor] {
        &self.anchors
    }

    pub fn accounted_bytes(&self) -> usize {
        self.anchors
            .capacity()
            .saturating_mul(size_of::<DockAnchor>())
    }
}

// ---------------------------------------------------------------------------
// ValidationIndex
// ---------------------------------------------------------------------------

/// Complete exact canonical 31-mer exact-anchor posting index over a
/// caller-provided validation query key set.
///
/// Unlike [`MinimizerIndex`], no frequency cutoff is applied: every matching
/// distinct record posting from both packed pools is retained. Postings use
/// the same untagged PE / bit-31-tagged SR ordinal encoding.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ValidationIndex {
    pub keys: Vec<u64>,
    pub offsets: Vec<u32>,
    pub postings: Vec<u32>,
}

impl ValidationIndex {
    pub fn empty() -> Self {
        let mut offsets = Vec::new();
        offsets.push(0u32);
        Self {
            keys: Vec::new(),
            offsets,
            postings: Vec::new(),
        }
    }

    /// Builds a complete exact 31-mer CSR over `keys` from both packed pools.
    pub fn build_for_keys(
        pe_pool: &PackedPePool,
        sr_pool: &PackedSuperReadPool,
        keys: &[u64],
    ) -> Result<Self> {
        Self::build_for_keys_with_wave_chunks(pe_pool, sr_pool, keys, CSR_FILL_WAVE_CHUNKS)
    }

    /// Same as [`ValidationIndex::build_for_keys`] with an explicit Pass 2
    /// wave width (chunks grouped per deterministic fill wave).
    pub fn build_for_keys_with_wave_chunks(
        pe_pool: &PackedPePool,
        sr_pool: &PackedSuperReadPool,
        keys: &[u64],
        wave_chunks: usize,
    ) -> Result<Self> {
        let (keys, offsets, postings) = build_csr_tables_with_wave_chunks(
            pe_pool,
            sr_pool,
            keys,
            CsrScanMode::Exact31,
            usize::MAX,
            None,
            wave_chunks,
        )?;
        Ok(Self {
            keys,
            offsets,
            postings,
        })
    }

    /// Alias for [`ValidationIndex::build_for_keys`].
    pub fn build(
        pe_pool: &PackedPePool,
        sr_pool: &PackedSuperReadPool,
        keys: &[u64],
    ) -> Result<Self> {
        Self::build_for_keys(pe_pool, sr_pool, keys)
    }

    /// Sorted ascending matching postings for `key`.
    #[inline]
    pub fn query(&self, key: u64) -> &[u32] {
        csr_query(&self.keys, &self.offsets, &self.postings, key)
    }

    #[inline]
    pub fn has_key(&self, key: u64) -> bool {
        self.keys.binary_search(&key).is_ok()
    }

    #[inline]
    pub fn num_keys(&self) -> usize {
        self.keys.len()
    }

    #[inline]
    pub fn num_postings(&self) -> usize {
        self.postings.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }

    #[inline]
    pub fn keys(&self) -> &[u64] {
        &self.keys
    }

    #[inline]
    pub fn offsets(&self) -> &[u32] {
        &self.offsets
    }

    #[inline]
    pub fn postings(&self) -> &[u32] {
        &self.postings
    }

    /// Allocated CSR bytes (keys + offsets + postings capacities).
    pub fn accounted_bytes(&self) -> usize {
        csr_accounted_bytes(
            self.keys.capacity(),
            self.offsets.capacity(),
            self.postings.capacity(),
        )
    }
}
