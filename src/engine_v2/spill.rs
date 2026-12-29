//! Anonymous corrected-PE 2-bit spill storage (HYBRID_CB_SPEC §2.3, Bug 3).
//!
//! The corrected paired-end pool is written to an anonymous, unlinked temporary
//! file created with `tempfile::tempfile_in(outdir)` on verified disk-backed
//! storage.  `tmpfs` and `ramfs` mount points are rejected via a pure-`std`
//! Linux `/proc/self/mountinfo` check.  No persistent spill path is ever
//! created and `NamedTempFile` is deliberately not used.
//!
//! Wire format V1 (all integers little-endian, no padding):
//!
//! ```text
//! Header   : magic b"FBCBPE01" (8), version u16 = 1 (2), flags u16 (2),
//!            pair_count u64 (8), total_bases u64 (8), payload_bytes u64 (8)
//! Records  : implicit ascending pair_id; for each pair:
//!            r1_len u32, r2_len u32, packed R1, packed R2,
//!            optional R1 mask, optional R2 mask
//! Trailer  : CRC-32/IEEE u32 over header + payload (flate2::Crc)
//! ```
//!
//! Two-bit packing uses `A/C/G/T = 0/1/2/3`, the earliest base in the least
//! significant bits, `ceil(len/4)` bytes per mate.  When ambiguity masks are
//! present (flags bit 0) each mate carries `ceil(len/8)` mask bytes, LSB-first,
//! with `1 = N`.  Unused padding bits are always zero and are verified by the
//! reader.

use crate::common::bitseq::{is_acgt_ascii, ASCII_TO_2BIT, TWO_BIT_TO_ASCII};
use anyhow::{bail, ensure, Context, Result};
use flate2::Crc;
use std::fs::File;
use std::io::{ErrorKind, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

/// Wire magic for spill format V1.
pub const SPILL_MAGIC: &[u8; 8] = b"FBCBPE01";
/// Wire format version.
pub const SPILL_VERSION: u16 = 1;
/// Flags bit 0: per-mate ambiguity masks are present.
pub const SPILL_FLAG_MASKS: u16 = 1;
/// Fixed header size in bytes.
pub const SPILL_HEADER_LEN_U64: u64 = 8 + 2 + 2 + 8 + 8 + 8;
/// Fixed header size in bytes as `usize`.
pub const SPILL_HEADER_LEN: usize = SPILL_HEADER_LEN_U64 as usize;
/// Fixed CRC-32 trailer size in bytes.
pub const SPILL_TRAILER_LEN: u64 = 4;
/// Streaming I/O buffer size (64 KiB).
pub const SPILL_BUFFER_BYTES: usize = 64 * 1024;

/// Header fields of a spill file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SpillHeader {
    pub version: u16,
    pub flags: u16,
    pub pair_count: u64,
    pub total_bases: u64,
    pub payload_bytes: u64,
}

impl SpillHeader {
    #[inline]
    pub fn has_masks(&self) -> bool {
        self.flags & SPILL_FLAG_MASKS != 0
    }
}

/// Validated summary/metadata of a spill file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SpillInfo {
    pub header: SpillHeader,
    pub r1_bases: u64,
    pub r2_bases: u64,
    pub crc32: u32,
}

/// Precomputed totals written into the spill header.  All arithmetic is
/// checked so malformed or oversized input returns an explicit error instead
/// of wrapping.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SpillTotals {
    pub pair_count: u64,
    pub total_bases: u64,
    pub r1_bases: u64,
    pub r2_bases: u64,
    pub payload_bytes: u64,
    pub has_masks: bool,
}

impl SpillTotals {
    pub fn new(has_masks: bool) -> Self {
        Self {
            pair_count: 0,
            total_bases: 0,
            r1_bases: 0,
            r2_bases: 0,
            payload_bytes: 0,
            has_masks,
        }
    }

    /// Adds one pair's lengths, updating every checked total.
    pub fn add_lengths(&mut self, r1_len: usize, r2_len: usize) -> Result<()> {
        let r1 = u64::try_from(r1_len).context("R1 length does not fit u64")?;
        let r2 = u64::try_from(r2_len).context("R2 length does not fit u64")?;
        ensure!(
            r1 <= u32::MAX as u64,
            "R1 length {} exceeds u32 wire field",
            r1
        );
        ensure!(
            r2 <= u32::MAX as u64,
            "R2 length {} exceeds u32 wire field",
            r2
        );
        ensure!(
            r1 > 0 && r2 > 0,
            "spill totals reject zero-length mate records"
        );
        let rec = record_payload_bytes(r1, r2, self.has_masks)?;
        self.pair_count = self
            .pair_count
            .checked_add(1)
            .context("spill pair_count overflow")?;
        self.r1_bases = self
            .r1_bases
            .checked_add(r1)
            .context("spill r1_bases overflow")?;
        self.r2_bases = self
            .r2_bases
            .checked_add(r2)
            .context("spill r2_bases overflow")?;
        let pair_bases = r1.checked_add(r2).context("spill pair base overflow")?;
        self.total_bases = self
            .total_bases
            .checked_add(pair_bases)
            .context("spill total_bases overflow")?;
        self.payload_bytes = self
            .payload_bytes
            .checked_add(rec)
            .context("spill payload_bytes overflow")?;
        Ok(())
    }

    /// Convenience constructor for tests/small callers: determines whether
    /// masks are needed by scanning the pairs, then precomputes header totals.
    pub fn from_pairs(pairs: &[(&[u8], &[u8])]) -> Result<Self> {
        let has_masks = pairs.iter().any(|(r1, r2)| pair_has_ambiguity(r1, r2));
        let mut totals = Self::new(has_masks);
        for (r1, r2) in pairs {
            totals.add_lengths(r1.len(), r2.len())?;
        }
        Ok(totals)
    }
}

/// True when either mate contains any non-ACGT byte.
#[inline]
pub fn pair_has_ambiguity(r1: &[u8], r2: &[u8]) -> bool {
    !r1.iter().all(|&b| is_acgt_ascii(b)) || !r2.iter().all(|&b| is_acgt_ascii(b))
}

#[inline]
fn ceil_div_u64(value: u64, divisor: u64) -> Result<u64> {
    value
        .checked_add(divisor - 1)
        .map(|v| v / divisor)
        .context("spill size overflow while rounding up")
}

/// Bytes occupied by one record's sequence payload (including the 8-byte
/// length prefix, excluding masks when `has_masks` is false).
pub fn record_payload_bytes(r1_len: u64, r2_len: u64, has_masks: bool) -> Result<u64> {
    let mut total = 8u64;
    total = total
        .checked_add(ceil_div_u64(r1_len, 4)?)
        .context("spill record overflow")?;
    total = total
        .checked_add(ceil_div_u64(r2_len, 4)?)
        .context("spill record overflow")?;
    if has_masks {
        total = total
            .checked_add(ceil_div_u64(r1_len, 8)?)
            .context("spill record overflow")?;
        total = total
            .checked_add(ceil_div_u64(r2_len, 8)?)
            .context("spill record overflow")?;
    }
    Ok(total)
}

fn encode_header(header: &SpillHeader) -> [u8; SPILL_HEADER_LEN] {
    let mut out = [0u8; SPILL_HEADER_LEN];
    out[0..8].copy_from_slice(SPILL_MAGIC);
    out[8..10].copy_from_slice(&header.version.to_le_bytes());
    out[10..12].copy_from_slice(&header.flags.to_le_bytes());
    out[12..20].copy_from_slice(&header.pair_count.to_le_bytes());
    out[20..28].copy_from_slice(&header.total_bases.to_le_bytes());
    out[28..36].copy_from_slice(&header.payload_bytes.to_le_bytes());
    out
}

/// Packs one mate: earliest base in the LSB of each byte (four bases/byte),
/// unused high bits zero.  If `mask` is `Some`, a LSB-first ambiguity mask is
/// produced with `1 = non-ACGT`; non-ACGT bases are stored as `A` (0) in the
/// packed bases but are faithfully masked on decode.  Preserving ambiguity
/// before the two-bit conversion is achieved by emitting these mask bytes.
fn pack_mate(seq: &[u8], packed: &mut Vec<u8>, mask: Option<&mut Vec<u8>>) {
    let len = seq.len();
    packed.clear();
    packed.resize(len.div_ceil(4), 0);
    let mut mask = mask;
    if let Some(m) = mask.as_deref_mut() {
        m.clear();
        m.resize(len.div_ceil(8), 0);
    }
    for (i, &b) in seq.iter().enumerate() {
        let acgt = is_acgt_ascii(b);
        let code = if acgt { ASCII_TO_2BIT[b as usize] } else { 0u8 };
        packed[i / 4] |= code << ((i % 4) * 2);
        if !acgt {
            if let Some(m) = mask.as_deref_mut() {
                m[i / 8] |= 1u8 << (i % 8);
            }
        }
    }
}

/// Unpacks one mate into ASCII; masked positions decode as `N`.
fn unpack_mate(packed: &[u8], mask: Option<&[u8]>, len: usize, out: &mut Vec<u8>) {
    out.clear();
    out.reserve(len);
    for i in 0..len {
        let code = (packed[i / 4] >> ((i % 4) * 2)) & 0b11;
        let is_n = mask
            .map(|m| (m[i / 8] >> (i % 8)) & 1 != 0)
            .unwrap_or(false);
        out.push(if is_n {
            b'N'
        } else {
            TWO_BIT_TO_ASCII[code as usize]
        });
    }
}

/// Unescapes octal escapes (e.g. `\040`) used by `/proc/self/mountinfo`.
fn unescape_mountinfo(raw: &str) -> String {
    let bytes = raw.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == b'\\'
            && i + 3 < bytes.len()
            && bytes[i + 1..i + 4]
                .iter()
                .all(|b| (b'0'..=b'7').contains(b))
        {
            let v =
                ((bytes[i + 1] - b'0') << 6) | ((bytes[i + 2] - b'0') << 3) | (bytes[i + 3] - b'0');
            out.push(v);
            i += 4;
        } else {
            out.push(bytes[i]);
            i += 1;
        }
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// Pure-`std` mountinfo validation: reject `tmpfs` and `ramfs` for `canon_path`.
///
/// The parser selects the longest matching mount point (so nested mounts win)
/// and validates the filesystem type field after the ` - ` separator.  It is
/// exposed separately from the `/proc/self/mountinfo` read so unit tests can
/// exercise synthetic mount tables without requiring special mounts.
pub fn ensure_disk_backed_from_mountinfo(canon_path: &Path, mountinfo: &str) -> Result<()> {
    let mut best: Option<(usize, String, String)> = None;
    for line in mountinfo.lines() {
        let Some((left, right)) = line.split_once(" - ") else {
            continue;
        };
        let left_fields: Vec<&str> = left.split_whitespace().collect();
        if left_fields.len() < 5 {
            continue;
        }
        let mp = unescape_mountinfo(left_fields[4]);
        let fstype = right
            .split_whitespace()
            .next()
            .unwrap_or_default()
            .to_string();
        let mp_path = Path::new(&mp);
        if canon_path.starts_with(mp_path) {
            let better = match &best {
                None => true,
                Some((best_len, _, _)) => mp.len() > *best_len,
            };
            if better {
                best = Some((mp.len(), mp, fstype));
            }
        }
    }
    let Some((_, mount_point, fstype)) = best else {
        bail!(
            "could not determine filesystem for spill outdir {} from /proc/self/mountinfo",
            canon_path.display()
        );
    };
    if fstype == "tmpfs" || fstype == "ramfs" {
        bail!(
            "spill outdir {} is on rejected {} filesystem (mount point {}); \
             corrected-PE spill requires disk-backed storage",
            canon_path.display(),
            fstype,
            mount_point
        );
    }
    Ok(())
}

/// Ensures `outdir` exists, resolves it to a canonical path, and verifies on
/// Linux that it is not backed by `tmpfs` or `ramfs`.
pub fn ensure_disk_backed_outdir(outdir: &Path) -> Result<()> {
    std::fs::create_dir_all(outdir).with_context(|| {
        format!(
            "failed to create spill outdir directory {}",
            outdir.display()
        )
    })?;
    let canon = std::fs::canonicalize(outdir)
        .with_context(|| format!("failed to canonicalize spill outdir {}", outdir.display()))?;
    #[cfg(target_os = "linux")]
    {
        let mountinfo = std::fs::read_to_string("/proc/self/mountinfo")
            .context("failed to read /proc/self/mountinfo for spill outdir validation")?;
        ensure_disk_backed_from_mountinfo(&canon, &mountinfo)?;
    }
    Ok(())
}

/// Anonymous, unlinked corrected-PE spill file.
///
/// Backed by `tempfile::tempfile_in(outdir)`.  The file has no persistent
/// directory entry and is closed automatically on normal return or error; the
/// unlink survives release-profile `panic = "abort"`.
pub struct TempSpillFile {
    file: File,
    outdir: PathBuf,
    len: u64,
}

impl TempSpillFile {
    /// Validates `outdir` is disk-backed and creates an anonymous unlinked FD
    /// inside it.  Never creates a named temp file.
    pub fn create(outdir: &Path) -> Result<Self> {
        ensure_disk_backed_outdir(outdir)?;
        let canon_outdir = std::fs::canonicalize(outdir)
            .with_context(|| format!("failed to canonicalize spill outdir {}", outdir.display()))?;
        let file = tempfile::tempfile_in(&canon_outdir).with_context(|| {
            format!(
                "failed to create anonymous spill file in {}",
                outdir.display()
            )
        })?;
        let meta = file
            .metadata()
            .context("failed to stat anonymous spill file")?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            ensure!(
                meta.nlink() == 0,
                "anonymous spill file has nlink={} (expected 0 unlinked descriptor)",
                meta.nlink()
            );
        }
        #[cfg(target_os = "linux")]
        {
            use std::os::unix::io::AsRawFd;
            let fd_link = format!("/proc/self/fd/{}", file.as_raw_fd());
            let target = std::fs::read_link(&fd_link)
                .with_context(|| format!("failed to resolve {}", fd_link))?;
            let target_str = target.to_string_lossy();
            let base = target_str.strip_suffix(" (deleted)").unwrap_or(&target_str);
            let parent = Path::new(base)
                .parent()
                .and_then(|p| std::fs::canonicalize(p).ok());
            ensure!(
                parent.as_deref() == Some(canon_outdir.as_path()),
                "anonymous spill descriptor target {:?} does not belong to validated outdir {}",
                target,
                canon_outdir.display()
            );
        }
        let len = meta.len();
        Ok(Self {
            file,
            outdir: outdir.to_path_buf(),
            len,
        })
    }

    #[inline]
    pub fn file(&self) -> &File {
        &self.file
    }

    #[inline]
    pub fn file_mut(&mut self) -> &mut File {
        &mut self.file
    }

    #[inline]
    pub fn outdir(&self) -> &Path {
        &self.outdir
    }

    #[inline]
    pub fn len(&self) -> u64 {
        self.len
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Refreshes the cached length from the OS metadata.
    pub fn refresh_len(&mut self) -> Result<u64> {
        self.len = self
            .file
            .metadata()
            .context("failed to stat anonymous spill file")?
            .len();
        Ok(self.len)
    }

    /// Rewinds the shared file cursor to offset zero.
    pub fn rewind(&mut self) -> Result<()> {
        self.file
            .seek(SeekFrom::Start(0))
            .context("failed to rewind anonymous spill file")?;
        Ok(())
    }
}

fn buffered_write(file: &mut File, buf: &mut Vec<u8>, crc: &mut Crc, data: &[u8]) -> Result<()> {
    crc.update(data);
    if buf.len() + data.len() > SPILL_BUFFER_BYTES {
        if !buf.is_empty() {
            file.write_all(buf)
                .context("failed to flush spill output buffer")?;
            buf.clear();
        }
    }
    if data.len() >= SPILL_BUFFER_BYTES {
        file.write_all(data)
            .context("failed to write spill payload directly")?;
    } else {
        buf.extend_from_slice(data);
    }
    Ok(())
}

/// Streaming wire-format-V1 spill writer.  Only one record's packed buffers and
/// one 64 KiB output buffer are held in memory; the complete spill is never
/// buffered.
pub struct SpillWriter<'a> {
    file: &'a mut File,
    crc: Crc,
    buf: Vec<u8>,
    has_masks: bool,
    expected_pair_count: u64,
    expected_total_bases: u64,
    expected_payload_bytes: u64,
    pair_count: u64,
    total_bases: u64,
    r1_bases: u64,
    r2_bases: u64,
    written_payload_bytes: u64,
    packed_r1: Vec<u8>,
    packed_r2: Vec<u8>,
    mask_r1: Vec<u8>,
    mask_r2: Vec<u8>,
}

impl<'a> SpillWriter<'a> {
    /// Begins a spill file with precomputed header totals.  The header is
    /// written immediately and folded into the streaming CRC-32 state.
    pub fn new(file: &'a mut File, totals: SpillTotals) -> Result<Self> {
        file.seek(SeekFrom::Start(0))
            .context("failed to seek spill file to start")?;
        file.set_len(0)
            .context("failed to truncate fresh spill file")?;
        let flags = if totals.has_masks {
            SPILL_FLAG_MASKS
        } else {
            0
        };
        let header = SpillHeader {
            version: SPILL_VERSION,
            flags,
            pair_count: totals.pair_count,
            total_bases: totals.total_bases,
            payload_bytes: totals.payload_bytes,
        };
        let header_bytes = encode_header(&header);
        let mut crc = Crc::new();
        crc.update(&header_bytes);
        file.write_all(&header_bytes)
            .context("failed to write spill header")?;
        Ok(Self {
            file,
            crc,
            buf: Vec::with_capacity(SPILL_BUFFER_BYTES),
            has_masks: totals.has_masks,
            expected_pair_count: totals.pair_count,
            expected_total_bases: totals.total_bases,
            expected_payload_bytes: totals.payload_bytes,
            pair_count: 0,
            total_bases: 0,
            r1_bases: 0,
            r2_bases: 0,
            written_payload_bytes: 0,
            packed_r1: Vec::new(),
            packed_r2: Vec::new(),
            mask_r1: Vec::new(),
            mask_r2: Vec::new(),
        })
    }

    /// Encodes and writes one pair in ascending implicit pair-ID order.
    pub fn write_pair(&mut self, r1: &[u8], r2: &[u8]) -> Result<()> {
        ensure!(
            self.pair_count < self.expected_pair_count,
            "spill writer received more than the {} pairs declared in header",
            self.expected_pair_count
        );
        ensure!(
            !r1.is_empty() && !r2.is_empty(),
            "spill writer rejects zero-length mate records at pair {}",
            self.pair_count
        );
        let r1_len = u32::try_from(r1.len())
            .with_context(|| format!("R1 length {} exceeds u32 wire field", r1.len()))?;
        let r2_len = u32::try_from(r2.len())
            .with_context(|| format!("R2 length {} exceeds u32 wire field", r2.len()))?;
        if !self.has_masks {
            ensure!(
                r1.iter().all(|&b| is_acgt_ascii(b)) && r2.iter().all(|&b| is_acgt_ascii(b)),
                "spill header mask flag is clear but pair {} contains ambiguity",
                self.pair_count
            );
        }
        let r1_len_u64 = u64::from(r1_len);
        let r2_len_u64 = u64::from(r2_len);
        let rec_len = record_payload_bytes(r1_len_u64, r2_len_u64, self.has_masks)?;

        let mut rec_hdr = [0u8; 8];
        rec_hdr[0..4].copy_from_slice(&r1_len.to_le_bytes());
        rec_hdr[4..8].copy_from_slice(&r2_len.to_le_bytes());
        {
            let file = &mut *self.file;
            buffered_write(file, &mut self.buf, &mut self.crc, &rec_hdr)?;
        }

        pack_mate(
            r1,
            &mut self.packed_r1,
            if self.has_masks {
                Some(&mut self.mask_r1)
            } else {
                None
            },
        );
        pack_mate(
            r2,
            &mut self.packed_r2,
            if self.has_masks {
                Some(&mut self.mask_r2)
            } else {
                None
            },
        );
        {
            let file = &mut *self.file;
            buffered_write(file, &mut self.buf, &mut self.crc, &self.packed_r1)?;
            buffered_write(file, &mut self.buf, &mut self.crc, &self.packed_r2)?;
            if self.has_masks {
                buffered_write(file, &mut self.buf, &mut self.crc, &self.mask_r1)?;
                buffered_write(file, &mut self.buf, &mut self.crc, &self.mask_r2)?;
            }
        }

        self.pair_count = self
            .pair_count
            .checked_add(1)
            .context("spill pair_count overflow")?;
        self.r1_bases = self
            .r1_bases
            .checked_add(r1_len_u64)
            .context("spill r1_bases overflow")?;
        self.r2_bases = self
            .r2_bases
            .checked_add(r2_len_u64)
            .context("spill r2_bases overflow")?;
        self.total_bases = self
            .total_bases
            .checked_add(
                r1_len_u64
                    .checked_add(r2_len_u64)
                    .context("spill pair base overflow")?,
            )
            .context("spill total_bases overflow")?;
        self.written_payload_bytes = self
            .written_payload_bytes
            .checked_add(rec_len)
            .context("spill payload_bytes overflow")?;
        Ok(())
    }

    /// Flushes the output buffer, appends the CRC-32/IEEE trailer, synchronizes
    /// to storage, and rewinds the shared file cursor to offset zero.
    pub fn finish(mut self) -> Result<SpillInfo> {
        ensure!(
            self.pair_count == self.expected_pair_count,
            "spill writer wrote {} pairs but header declared {}",
            self.pair_count,
            self.expected_pair_count
        );
        ensure!(
            self.total_bases == self.expected_total_bases,
            "spill writer wrote {} bases but header declared {}",
            self.total_bases,
            self.expected_total_bases
        );
        ensure!(
            self.written_payload_bytes == self.expected_payload_bytes,
            "spill writer wrote {} payload bytes but header declared {}",
            self.written_payload_bytes,
            self.expected_payload_bytes
        );
        {
            let file = &mut *self.file;
            if !self.buf.is_empty() {
                file.write_all(&self.buf)
                    .context("failed to flush spill output buffer")?;
                self.buf.clear();
            }
        }
        let crc32 = self.crc.sum();
        self.file
            .write_all(&crc32.to_le_bytes())
            .context("failed to write spill CRC trailer")?;
        self.file
            .flush()
            .context("failed to flush spill file before sync")?;
        self.file
            .sync_all()
            .context("failed to synchronize spill file")?;
        self.file
            .seek(SeekFrom::Start(0))
            .context("failed to rewind spill file after finish")?;
        let flags = if self.has_masks { SPILL_FLAG_MASKS } else { 0 };
        Ok(SpillInfo {
            header: SpillHeader {
                version: SPILL_VERSION,
                flags,
                pair_count: self.expected_pair_count,
                total_bases: self.expected_total_bases,
                payload_bytes: self.expected_payload_bytes,
            },
            r1_bases: self.r1_bases,
            r2_bases: self.r2_bases,
            crc32,
        })
    }
}

/// 64 KiB buffered streaming input used for validation and decoding.
struct BufferedInput<'a> {
    file: &'a mut File,
    buf: Vec<u8>,
    pos: usize,
    len: usize,
    eof: bool,
}

impl<'a> BufferedInput<'a> {
    fn new(file: &'a mut File) -> Self {
        Self {
            file,
            buf: vec![0u8; SPILL_BUFFER_BYTES],
            pos: 0,
            len: 0,
            eof: false,
        }
    }

    fn refill(&mut self) -> Result<bool> {
        if self.eof {
            return Ok(false);
        }
        self.pos = 0;
        self.len = 0;
        loop {
            match self.file.read(&mut self.buf) {
                Ok(0) => {
                    self.eof = true;
                    return Ok(false);
                }
                Ok(n) => {
                    self.len = n;
                    return Ok(true);
                }
                Err(e) if e.kind() == ErrorKind::Interrupted => continue,
                Err(e) => return Err(e).context("failed to read spill file"),
            }
        }
    }

    fn read_exact_into(&mut self, dst: &mut [u8]) -> Result<()> {
        let mut filled = 0usize;
        while filled < dst.len() {
            if self.pos >= self.len && !self.refill()? {
                bail!(
                    "unexpected EOF in spill file while reading {} bytes (got {})",
                    dst.len(),
                    filled
                );
            }
            let avail = self.len - self.pos;
            let take = avail.min(dst.len() - filled);
            dst[filled..filled + take].copy_from_slice(&self.buf[self.pos..self.pos + take]);
            self.pos += take;
            filled += take;
        }
        Ok(())
    }

    fn read_exact_with_crc(&mut self, dst: &mut [u8], crc: &mut Crc) -> Result<()> {
        let mut filled = 0usize;
        while filled < dst.len() {
            if self.pos >= self.len && !self.refill()? {
                bail!(
                    "unexpected EOF in spill file while reading {} bytes (got {})",
                    dst.len(),
                    filled
                );
            }
            let avail = self.len - self.pos;
            let take = avail.min(dst.len() - filled);
            let slice = &self.buf[self.pos..self.pos + take];
            crc.update(slice);
            dst[filled..filled + take].copy_from_slice(slice);
            self.pos += take;
            filled += take;
        }
        Ok(())
    }

    fn read_u32_le(&mut self) -> Result<u32> {
        let mut b = [0u8; 4];
        self.read_exact_into(&mut b)?;
        Ok(u32::from_le_bytes(b))
    }

    fn try_read_byte(&mut self) -> Result<Option<u8>> {
        if self.pos >= self.len && !self.refill()? {
            return Ok(None);
        }
        let b = self.buf[self.pos];
        self.pos += 1;
        Ok(Some(b))
    }

    fn skip_bytes_with_crc(
        &mut self,
        count: u64,
        crc: &mut Crc,
        mut last: Option<&mut u8>,
    ) -> Result<()> {
        let mut remaining = count;
        while remaining > 0 {
            if self.pos >= self.len && !self.refill()? {
                bail!(
                    "unexpected EOF in spill file while skipping {} payload bytes ({} remaining)",
                    count,
                    remaining
                );
            }
            let avail = (self.len - self.pos) as u64;
            let take = avail.min(remaining) as usize;
            let slice = &self.buf[self.pos..self.pos + take];
            crc.update(slice);
            if let Some(l) = last.as_deref_mut() {
                *l = slice[take - 1];
            }
            self.pos += take;
            remaining -= take as u64;
        }
        Ok(())
    }
}

fn validate_packed_padding(
    input: &mut BufferedInput<'_>,
    crc: &mut Crc,
    base_len: u64,
    packed_bytes: u64,
    label: &str,
) -> Result<()> {
    if packed_bytes == 0 {
        return Ok(());
    }
    let mut last = 0u8;
    input.skip_bytes_with_crc(packed_bytes, crc, Some(&mut last))?;
    let rem = (base_len % 4) as u32;
    if rem != 0 {
        let valid_bits = (1u8 << (rem * 2)) - 1;
        ensure!(
            last & !valid_bits == 0,
            "non-zero padding bits in spill {} packed byte (len={}, last={:#04x})",
            label,
            base_len,
            last
        );
    }
    Ok(())
}

fn validate_mask_padding(
    input: &mut BufferedInput<'_>,
    crc: &mut Crc,
    base_len: u64,
    mask_bytes: u64,
    label: &str,
) -> Result<()> {
    if mask_bytes == 0 {
        return Ok(());
    }
    let mut last = 0u8;
    input.skip_bytes_with_crc(mask_bytes, crc, Some(&mut last))?;
    let rem = (base_len % 8) as u32;
    if rem != 0 {
        let valid_bits = (1u8 << rem) - 1;
        ensure!(
            last & !valid_bits == 0,
            "non-zero padding bits in spill {} ambiguity mask byte (len={}, last={:#04x})",
            label,
            base_len,
            last
        );
    }
    Ok(())
}

/// Full streaming validation of a spill file: magic, version, flags, checked
/// totals, every record length, padding bits, CRC-32/IEEE, and exact EOF.
/// Uses only a 64 KiB read buffer; the complete spill is never buffered.
fn validate_file(file: &mut File) -> Result<SpillInfo> {
    file.seek(SeekFrom::Start(0))
        .context("failed to rewind spill file before validation")?;
    let file_len = file
        .metadata()
        .context("failed to stat spill file for validation")?
        .len();
    let mut input = BufferedInput::new(file);

    let mut header_bytes = [0u8; SPILL_HEADER_LEN];
    input
        .read_exact_into(&mut header_bytes)
        .context("failed to read spill header")?;
    ensure!(
        &header_bytes[0..8] == &SPILL_MAGIC[..],
        "invalid spill magic: expected {:?}, found {:?}",
        SPILL_MAGIC,
        &header_bytes[0..8]
    );
    let version = u16::from_le_bytes([header_bytes[8], header_bytes[9]]);
    ensure!(
        version == SPILL_VERSION,
        "unsupported spill wire version {} (expected {})",
        version,
        SPILL_VERSION
    );
    let flags = u16::from_le_bytes([header_bytes[10], header_bytes[11]]);
    ensure!(
        flags & !SPILL_FLAG_MASKS == 0,
        "unsupported spill flags {:#06x} (only bit 0 ambiguity masks is defined)",
        flags
    );
    let pair_count = u64::from_le_bytes(header_bytes[12..20].try_into().unwrap());
    let total_bases = u64::from_le_bytes(header_bytes[20..28].try_into().unwrap());
    let payload_bytes = u64::from_le_bytes(header_bytes[28..36].try_into().unwrap());
    let has_masks = flags & SPILL_FLAG_MASKS != 0;

    let expected_len = SPILL_HEADER_LEN_U64
        .checked_add(payload_bytes)
        .and_then(|v| v.checked_add(SPILL_TRAILER_LEN))
        .context("spill header length arithmetic overflow")?;
    if file_len < expected_len {
        bail!(
            "truncated spill file: length {} bytes, header requires {} bytes",
            file_len,
            expected_len
        );
    }
    if file_len > expected_len {
        bail!(
            "trailing bytes after spill trailer: length {} bytes, header requires {} bytes",
            file_len,
            expected_len
        );
    }

    let mut crc = Crc::new();
    crc.update(&header_bytes);

    let mut payload_accum: u64 = 0;
    let mut total_bases_accum: u64 = 0;
    let mut r1_bases: u64 = 0;
    let mut r2_bases: u64 = 0;
    for pair_idx in 0..pair_count {
        let mut rec_hdr = [0u8; 8];
        input
            .read_exact_with_crc(&mut rec_hdr, &mut crc)
            .with_context(|| format!("truncated spill record header at pair {}", pair_idx))?;
        payload_accum = payload_accum
            .checked_add(8)
            .context("spill payload_bytes overflow")?;
        let r1_len = u64::from(u32::from_le_bytes(rec_hdr[0..4].try_into().unwrap()));
        let r2_len = u64::from(u32::from_le_bytes(rec_hdr[4..8].try_into().unwrap()));
        ensure!(
            r1_len > 0 && r2_len > 0,
            "spill record {} has zero mate length",
            pair_idx
        );

        let packed_r1 = ceil_div_u64(r1_len, 4)?;
        let packed_r2 = ceil_div_u64(r2_len, 4)?;
        let mask_r1 = if has_masks {
            ceil_div_u64(r1_len, 8)?
        } else {
            0
        };
        let mask_r2 = if has_masks {
            ceil_div_u64(r2_len, 8)?
        } else {
            0
        };

        aggregate_payload(&mut payload_accum, packed_r1)?;
        validate_packed_padding(&mut input, &mut crc, r1_len, packed_r1, "R1")
            .with_context(|| format!("pair {}", pair_idx))?;

        aggregate_payload(&mut payload_accum, packed_r2)?;
        validate_packed_padding(&mut input, &mut crc, r2_len, packed_r2, "R2")
            .with_context(|| format!("pair {}", pair_idx))?;

        if has_masks {
            aggregate_payload(&mut payload_accum, mask_r1)?;
            validate_mask_padding(&mut input, &mut crc, r1_len, mask_r1, "R1")
                .with_context(|| format!("pair {}", pair_idx))?;
            aggregate_payload(&mut payload_accum, mask_r2)?;
            validate_mask_padding(&mut input, &mut crc, r2_len, mask_r2, "R2")
                .with_context(|| format!("pair {}", pair_idx))?;
        }

        r1_bases = r1_bases
            .checked_add(r1_len)
            .context("spill r1_bases overflow")?;
        r2_bases = r2_bases
            .checked_add(r2_len)
            .context("spill r2_bases overflow")?;
        total_bases_accum = total_bases_accum
            .checked_add(r1_len)
            .and_then(|v| v.checked_add(r2_len))
            .context("spill total_bases overflow")?;
    }

    ensure!(
        payload_accum == payload_bytes,
        "spill payload byte total mismatch: records={} header={}",
        payload_accum,
        payload_bytes
    );
    ensure!(
        total_bases_accum == total_bases,
        "spill base total mismatch: records={} header={}",
        total_bases_accum,
        total_bases
    );

    let stored_crc = input.read_u32_le().context("truncated spill CRC trailer")?;
    let actual_crc = crc.sum();
    ensure!(
        stored_crc == actual_crc,
        "spill CRC-32 mismatch: stored={:#010x} computed={:#010x}",
        stored_crc,
        actual_crc
    );
    ensure!(
        input.try_read_byte()?.is_none(),
        "trailing bytes after spill CRC trailer"
    );

    Ok(SpillInfo {
        header: SpillHeader {
            version,
            flags,
            pair_count,
            total_bases,
            payload_bytes,
        },
        r1_bases,
        r2_bases,
        crc32: actual_crc,
    })
}

#[inline]
fn aggregate_payload(acc: &mut u64, add: u64) -> Result<()> {
    *acc = acc
        .checked_add(add)
        .context("spill payload_bytes overflow")?;
    Ok(())
}

/// Streaming 64 KiB wire-format-V1 reader/validator.  `open` fully validates
/// the file before any pair is decoded; `next_pair_into` then streams records
/// in ascending implicit pair-ID order without buffering the complete spill.
pub struct SpillReader<'a> {
    input: BufferedInput<'a>,
    info: SpillInfo,
    pairs_read: u64,
    packed_r1: Vec<u8>,
    packed_r2: Vec<u8>,
    mask_r1: Vec<u8>,
    mask_r2: Vec<u8>,
}

impl<'a> SpillReader<'a> {
    /// Validates the complete spill (header, records, padding, totals, CRC and
    /// exact EOF) and positions the decoding cursor at the first record.
    pub fn open(file: &'a mut File) -> Result<Self> {
        let info = validate_file(&mut *file)?;
        file.seek(SeekFrom::Start(SPILL_HEADER_LEN_U64))
            .context("failed to seek spill file to first record")?;
        let input = BufferedInput::new(file);
        Ok(Self {
            input,
            info,
            pairs_read: 0,
            packed_r1: Vec::new(),
            packed_r2: Vec::new(),
            mask_r1: Vec::new(),
            mask_r2: Vec::new(),
        })
    }

    #[inline]
    pub fn info(&self) -> &SpillInfo {
        &self.info
    }

    #[inline]
    pub fn header(&self) -> SpillHeader {
        self.info.header
    }

    #[inline]
    pub fn pair_count(&self) -> u64 {
        self.info.header.pair_count
    }

    #[inline]
    pub fn pairs_read(&self) -> u64 {
        self.pairs_read
    }

    /// Decodes the next pair into `r1`/`r2` ASCII buffers.  Returns `false` at
    /// end of the declared pair stream.
    pub fn next_pair_into(&mut self, r1: &mut Vec<u8>, r2: &mut Vec<u8>) -> Result<bool> {
        if self.pairs_read >= self.info.header.pair_count {
            return Ok(false);
        }
        let mut rec_hdr = [0u8; 8];
        self.input
            .read_exact_into(&mut rec_hdr)
            .with_context(|| format!("truncated spill decode at pair {}", self.pairs_read))?;
        let r1_len = u32::from_le_bytes(rec_hdr[0..4].try_into().unwrap()) as usize;
        let r2_len = u32::from_le_bytes(rec_hdr[4..8].try_into().unwrap()) as usize;

        let packed_r1_bytes = r1_len.div_ceil(4);
        let packed_r2_bytes = r2_len.div_ceil(4);
        let mask_r1_bytes = r1_len.div_ceil(8);
        let mask_r2_bytes = r2_len.div_ceil(8);

        self.packed_r1.resize(packed_r1_bytes, 0);
        self.input.read_exact_into(&mut self.packed_r1)?;
        self.packed_r2.resize(packed_r2_bytes, 0);
        self.input.read_exact_into(&mut self.packed_r2)?;

        let has_masks = self.info.header.has_masks();
        if has_masks {
            self.mask_r1.resize(mask_r1_bytes, 0);
            self.input.read_exact_into(&mut self.mask_r1)?;
            self.mask_r2.resize(mask_r2_bytes, 0);
            self.input.read_exact_into(&mut self.mask_r2)?;
        }

        unpack_mate(
            &self.packed_r1,
            if has_masks {
                Some(&self.mask_r1[..])
            } else {
                None
            },
            r1_len,
            r1,
        );
        unpack_mate(
            &self.packed_r2,
            if has_masks {
                Some(&self.mask_r2[..])
            } else {
                None
            },
            r2_len,
            r2,
        );
        self.pairs_read += 1;
        Ok(true)
    }

    /// Convenience allocating wrapper around `next_pair_into` (per-pair only;
    /// does not buffer the whole spill).
    pub fn next_pair(&mut self) -> Result<Option<(Vec<u8>, Vec<u8>)>> {
        let mut r1 = Vec::new();
        let mut r2 = Vec::new();
        if self.next_pair_into(&mut r1, &mut r2)? {
            Ok(Some((r1, r2)))
        } else {
            Ok(None)
        }
    }
}

// ---------------------------------------------------------------------------
// FBCBSR01 — anonymous Super-Read spill (pair provenance preserving)
// ---------------------------------------------------------------------------

/// Wire magic for Super-Read spill format V1.
pub const SR_SPILL_MAGIC: &[u8; 8] = b"FBCBSR01";
/// Wire format version.
pub const SR_SPILL_VERSION: u16 = 1;
/// Flags bit 0: per-SR ambiguity masks are present.
pub const SR_SPILL_FLAG_MASKS: u16 = 1;
/// Fixed 36-byte header size.
pub const SR_SPILL_HEADER_LEN: usize = 36;
/// Header size as u64.
pub const SR_SPILL_HEADER_LEN_U64: u64 = 36;

/// Header fields of an `FBCBSR01` spill.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SrSpillHeader {
    pub version: u16,
    pub flags: u16,
    pub sr_count: u64,
    pub total_bases: u64,
    pub payload_bytes: u64,
}

impl SrSpillHeader {
    #[inline]
    pub fn has_masks(&self) -> bool {
        self.flags & SR_SPILL_FLAG_MASKS != 0
    }
}

/// Validated metadata of an `FBCBSR01` spill.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SrSpillInfo {
    pub header: SrSpillHeader,
    pub crc32: u32,
}

fn encode_sr_header(header: &SrSpillHeader, out: &mut [u8; SR_SPILL_HEADER_LEN]) {
    out[0..8].copy_from_slice(SR_SPILL_MAGIC);
    out[8..10].copy_from_slice(&header.version.to_le_bytes());
    out[10..12].copy_from_slice(&header.flags.to_le_bytes());
    out[12..20].copy_from_slice(&header.sr_count.to_le_bytes());
    out[20..28].copy_from_slice(&header.total_bases.to_le_bytes());
    out[28..36].copy_from_slice(&header.payload_bytes.to_le_bytes());
}

fn flush_sr_buf(file: &mut File, buf: &mut Vec<u8>) -> Result<()> {
    if !buf.is_empty() {
        file.write_all(buf)
            .context("failed to flush SR spill output buffer")?;
        buf.clear();
    }
    Ok(())
}

fn write_sr_buffered(file: &mut File, buf: &mut Vec<u8>, data: &[u8]) -> Result<()> {
    if buf.len().saturating_add(data.len()) > SPILL_BUFFER_BYTES {
        flush_sr_buf(file, buf)?;
    }
    if data.len() >= SPILL_BUFFER_BYTES {
        file.write_all(data)
            .context("failed to write SR spill payload directly")?;
    } else {
        buf.extend_from_slice(data);
    }
    Ok(())
}

/// Streaming writer for anonymous `FBCBSR01` Super-Read spills.
///
/// Totals are finalized after writing; `finish` rewrites the fixed 36-byte
/// header in place, computes CRC-32/IEEE over the complete final header and
/// payload with one bounded sequential read pass, and appends the trailer.
pub struct SrSpillWriter<'a> {
    file: &'a mut File,
    pe_pair_count: u64,
    has_masks: bool,
    sr_count: u64,
    total_bases: u64,
    payload_bytes: u64,
    last_pair_id: Option<u32>,
    buf: Vec<u8>,
    packed: Vec<u8>,
    mask: Vec<u8>,
}

impl<'a> SrSpillWriter<'a> {
    /// Begins a fresh SR spill for source pairs `0..pe_pair_count`.
    pub fn new(file: &'a mut File, pe_pair_count: u64, has_masks: bool) -> Result<Self> {
        ensure!(
            pe_pair_count <= (u32::MAX as u64) + 1,
            "PE pair_count {} cannot be represented with u32 pair_id provenance",
            pe_pair_count
        );
        file.seek(SeekFrom::Start(0))
            .context("failed to seek SR spill file to start")?;
        file.set_len(0)
            .context("failed to truncate fresh SR spill file")?;
        let flags = if has_masks { SR_SPILL_FLAG_MASKS } else { 0 };
        let placeholder = SrSpillHeader {
            version: SR_SPILL_VERSION,
            flags,
            sr_count: 0,
            total_bases: 0,
            payload_bytes: 0,
        };
        let mut hdr = [0u8; SR_SPILL_HEADER_LEN];
        encode_sr_header(&placeholder, &mut hdr);
        file.write_all(&hdr)
            .context("failed to write SR spill header placeholder")?;
        Ok(Self {
            file,
            pe_pair_count,
            has_masks,
            sr_count: 0,
            total_bases: 0,
            payload_bytes: 0,
            last_pair_id: None,
            buf: Vec::with_capacity(SPILL_BUFFER_BYTES),
            packed: Vec::new(),
            mask: Vec::new(),
        })
    }

    /// Appends one Super-Read in strictly increasing `pair_id` order.
    pub fn write_sr(&mut self, pair_id: u32, seq: &[u8]) -> Result<()> {
        ensure!(
            (pair_id as u64) < self.pe_pair_count,
            "SR spill pair_id {} is not less than PE pair_count {}",
            pair_id,
            self.pe_pair_count
        );
        if let Some(prev) = self.last_pair_id {
            ensure!(
                pair_id > prev,
                "SR spill pair_id {} is not strictly greater than previous {}",
                pair_id,
                prev
            );
        }
        ensure!(
            !seq.is_empty(),
            "SR spill rejects zero-length SR record at pair_id {}",
            pair_id
        );
        let sr_len = u32::try_from(seq.len())
            .with_context(|| format!("SR length {} exceeds u32 wire field", seq.len()))?;
        if !self.has_masks {
            ensure!(
                seq.iter().all(|&b| is_acgt_ascii(b)),
                "SR spill header mask flag is clear but SR at pair_id {} contains ambiguity",
                pair_id
            );
        }
        let has_masks = self.has_masks;
        pack_mate(
            seq,
            &mut self.packed,
            if has_masks {
                Some(&mut self.mask)
            } else {
                None
            },
        );
        let sr_len_u64 = u64::from(sr_len);
        let packed_bytes = ceil_div_u64(sr_len_u64, 4)?;
        let mask_bytes = if has_masks {
            ceil_div_u64(sr_len_u64, 8)?
        } else {
            0
        };
        let rec_len = 8u64
            .checked_add(packed_bytes)
            .and_then(|v| v.checked_add(mask_bytes))
            .context("SR spill record payload overflow")?;

        let mut rec_hdr = [0u8; 8];
        rec_hdr[0..4].copy_from_slice(&pair_id.to_le_bytes());
        rec_hdr[4..8].copy_from_slice(&sr_len.to_le_bytes());
        write_sr_buffered(&mut *self.file, &mut self.buf, &rec_hdr)?;
        write_sr_buffered(&mut *self.file, &mut self.buf, &self.packed)?;
        if self.has_masks {
            write_sr_buffered(&mut *self.file, &mut self.buf, &self.mask)?;
        }

        self.sr_count = self
            .sr_count
            .checked_add(1)
            .context("SR spill sr_count overflow")?;
        self.total_bases = self
            .total_bases
            .checked_add(sr_len_u64)
            .context("SR spill total_bases overflow")?;
        self.payload_bytes = self
            .payload_bytes
            .checked_add(rec_len)
            .context("SR spill payload_bytes overflow")?;
        self.last_pair_id = Some(pair_id);
        Ok(())
    }

    /// Finalizes header totals, recomputes CRC-32/IEEE over header + payload,
    /// appends the trailer, syncs, and rewinds to offset zero.
    pub fn finish(mut self) -> Result<SrSpillInfo> {
        flush_sr_buf(&mut *self.file, &mut self.buf)?;
        let flags = if self.has_masks {
            SR_SPILL_FLAG_MASKS
        } else {
            0
        };
        let header = SrSpillHeader {
            version: SR_SPILL_VERSION,
            flags,
            sr_count: self.sr_count,
            total_bases: self.total_bases,
            payload_bytes: self.payload_bytes,
        };
        let mut hdr = [0u8; SR_SPILL_HEADER_LEN];
        encode_sr_header(&header, &mut hdr);
        self.file
            .seek(SeekFrom::Start(0))
            .context("failed to seek SR spill for header finalization")?;
        self.file
            .write_all(&hdr)
            .context("failed to write finalized SR spill header")?;
        self.file
            .flush()
            .context("failed to flush SR spill before checksum pass")?;

        let total_len = SR_SPILL_HEADER_LEN_U64
            .checked_add(self.payload_bytes)
            .context("SR spill total length overflow")?;
        let actual_len = self
            .file
            .metadata()
            .context("failed to stat SR spill during finalization")?
            .len();
        ensure!(
            actual_len == total_len,
            "SR spill finalization length mismatch: actual={} expected={}",
            actual_len,
            total_len
        );

        let mut crc = Crc::new();
        self.file
            .seek(SeekFrom::Start(0))
            .context("failed to rewind SR spill for checksum pass")?;
        let mut read_buf = vec![0u8; SPILL_BUFFER_BYTES];
        let mut remaining = total_len;
        while remaining > 0 {
            let take = remaining.min(read_buf.len() as u64) as usize;
            let mut filled = 0usize;
            while filled < take {
                match self.file.read(&mut read_buf[filled..take]) {
                    Ok(0) => bail!(
                        "unexpected EOF during SR spill checksum pass ({} bytes remaining)",
                        remaining
                    ),
                    Ok(n) => filled += n,
                    Err(e) if e.kind() == ErrorKind::Interrupted => continue,
                    Err(e) => return Err(e).context("failed to read SR spill checksum pass"),
                }
            }
            crc.update(&read_buf[..take]);
            remaining -= take as u64;
        }
        let crc32 = crc.sum();
        self.file
            .seek(SeekFrom::Start(total_len))
            .context("failed to seek SR spill trailer offset")?;
        self.file
            .write_all(&crc32.to_le_bytes())
            .context("failed to write SR spill CRC trailer")?;
        self.file
            .flush()
            .context("failed to flush SR spill after trailer")?;
        self.file.sync_all().context("failed to sync SR spill")?;
        self.file
            .seek(SeekFrom::Start(0))
            .context("failed to rewind finalized SR spill")?;
        Ok(SrSpillInfo { header, crc32 })
    }
}

/// Streams and fully validates an `FBCBSR01` spill before any record decode.
pub struct SrSpillReader<'a> {
    input: BufferedInput<'a>,
    info: SrSpillInfo,
    sr_read: u64,
    packed: Vec<u8>,
    mask: Vec<u8>,
}

impl<'a> SrSpillReader<'a> {
    /// Validates header, flags, sizes, strictly increasing `pair_id`
    /// provenance (`pair_id < pe_pair_count`), nonzero SR lengths, padding
    /// bits, totals, CRC and exact EOF, then positions at the first record.
    pub fn open(file: &'a mut File, pe_pair_count: u64) -> Result<Self> {
        ensure!(
            pe_pair_count <= (u32::MAX as u64) + 1,
            "PE pair_count {} cannot be represented with u32 pair_id provenance",
            pe_pair_count
        );
        file.seek(SeekFrom::Start(0))
            .context("failed to rewind SR spill before validation")?;
        let file_len = file
            .metadata()
            .context("failed to stat SR spill for validation")?
            .len();
        ensure!(
            file_len >= (SR_SPILL_HEADER_LEN_U64 + SPILL_TRAILER_LEN),
            "truncated SR spill: length {} bytes below minimum header+trailer",
            file_len
        );
        let mut header_bytes = [0u8; SR_SPILL_HEADER_LEN];
        file.read_exact(&mut header_bytes)
            .context("failed to read SR spill header")?;
        ensure!(
            &header_bytes[0..8] == SR_SPILL_MAGIC,
            "invalid SR spill magic: expected {:?}, found {:?}",
            SR_SPILL_MAGIC,
            &header_bytes[0..8]
        );
        let version = u16::from_le_bytes([header_bytes[8], header_bytes[9]]);
        ensure!(
            version == SR_SPILL_VERSION,
            "unsupported SR spill version {} (expected {})",
            version,
            SR_SPILL_VERSION
        );
        let flags = u16::from_le_bytes([header_bytes[10], header_bytes[11]]);
        ensure!(
            flags & !SR_SPILL_FLAG_MASKS == 0,
            "unsupported SR spill flags {:#06x} (only bit 0 ambiguity masks is defined)",
            flags
        );
        let sr_count = u64::from_le_bytes(header_bytes[12..20].try_into().unwrap());
        let total_bases = u64::from_le_bytes(header_bytes[20..28].try_into().unwrap());
        let payload_bytes = u64::from_le_bytes(header_bytes[28..36].try_into().unwrap());
        let has_masks = flags & SR_SPILL_FLAG_MASKS != 0;
        let expected_len = SR_SPILL_HEADER_LEN_U64
            .checked_add(payload_bytes)
            .and_then(|v| v.checked_add(SPILL_TRAILER_LEN))
            .context("SR spill header length arithmetic overflow")?;
        if file_len < expected_len {
            bail!(
                "truncated SR spill file: length {} bytes, header requires {} bytes",
                file_len,
                expected_len
            );
        }
        if file_len > expected_len {
            bail!(
                "trailing bytes after SR spill trailer: length {} bytes, header requires {} bytes",
                file_len,
                expected_len
            );
        }

        let actual_crc: u32;
        {
            file.seek(SeekFrom::Start(0))
                .context("failed to rewind SR spill for validation pass")?;
            let mut input = BufferedInput::new(&mut *file);
            input
                .read_exact_into(&mut header_bytes)
                .context("failed to read SR spill header for checksum")?;
            let mut crc = Crc::new();
            crc.update(&header_bytes);

            let mut payload_accum: u64 = 0;
            let mut total_accum: u64 = 0;
            let mut last_pair_id: Option<u32> = None;
            for rec_idx in 0..sr_count {
                let mut rec_hdr = [0u8; 8];
                input
                    .read_exact_with_crc(&mut rec_hdr, &mut crc)
                    .with_context(|| {
                        format!("truncated SR spill record header at SR {}", rec_idx)
                    })?;
                aggregate_payload(&mut payload_accum, 8)?;
                let pair_id = u32::from_le_bytes(rec_hdr[0..4].try_into().unwrap());
                let sr_len = u64::from(u32::from_le_bytes(rec_hdr[4..8].try_into().unwrap()));
                ensure!(
                    sr_len > 0,
                    "SR spill record {} (pair_id {}) has zero SR length",
                    rec_idx,
                    pair_id
                );
                ensure!(
                    (pair_id as u64) < pe_pair_count,
                    "SR provenance violation at SR {}: pair_id {} is not less than PE pair_count {}",
                    rec_idx,
                    pair_id,
                    pe_pair_count
                );
                if let Some(prev) = last_pair_id {
                    ensure!(
                        pair_id > prev,
                        "SR provenance violation at SR {}: pair_id {} is not strictly greater than previous {}",
                        rec_idx,
                        pair_id,
                        prev
                    );
                }
                last_pair_id = Some(pair_id);

                let packed_bytes = ceil_div_u64(sr_len, 4)?;
                let mask_bytes = if has_masks {
                    ceil_div_u64(sr_len, 8)?
                } else {
                    0
                };
                aggregate_payload(&mut payload_accum, packed_bytes)?;
                validate_packed_padding(&mut input, &mut crc, sr_len, packed_bytes, "SR")
                    .with_context(|| format!("SR record {} (pair_id {})", rec_idx, pair_id))?;
                if has_masks {
                    aggregate_payload(&mut payload_accum, mask_bytes)?;
                    validate_mask_padding(&mut input, &mut crc, sr_len, mask_bytes, "SR")
                        .with_context(|| format!("SR record {} (pair_id {})", rec_idx, pair_id))?;
                }
                total_accum = total_accum
                    .checked_add(sr_len)
                    .context("SR spill total_bases overflow")?;
            }
            ensure!(
                payload_accum == payload_bytes,
                "SR spill payload byte total mismatch: records={} header={}",
                payload_accum,
                payload_bytes
            );
            ensure!(
                total_accum == total_bases,
                "SR spill base total mismatch: records={} header={}",
                total_accum,
                total_bases
            );
            let stored_crc = input
                .read_u32_le()
                .context("truncated SR spill CRC trailer")?;
            actual_crc = crc.sum();
            ensure!(
                stored_crc == actual_crc,
                "SR spill CRC-32 mismatch: stored={:#010x} computed={:#010x}",
                stored_crc,
                actual_crc
            );
            ensure!(
                input.try_read_byte()?.is_none(),
                "trailing bytes after SR spill CRC trailer"
            );
        }

        file.seek(SeekFrom::Start(SR_SPILL_HEADER_LEN_U64))
            .context("failed to seek SR spill to first record")?;
        let input = BufferedInput::new(file);
        Ok(Self {
            input,
            info: SrSpillInfo {
                header: SrSpillHeader {
                    version,
                    flags,
                    sr_count,
                    total_bases,
                    payload_bytes,
                },
                crc32: actual_crc,
            },
            sr_read: 0,
            packed: Vec::new(),
            mask: Vec::new(),
        })
    }

    #[inline]
    pub fn info(&self) -> &SrSpillInfo {
        &self.info
    }

    #[inline]
    pub fn header(&self) -> SrSpillHeader {
        self.info.header
    }

    #[inline]
    pub fn sr_count(&self) -> u64 {
        self.info.header.sr_count
    }

    #[inline]
    pub fn sr_read(&self) -> u64 {
        self.sr_read
    }

    /// Decodes the next SR in ascending `pair_id` order into `pair_id` and
    /// ASCII `seq`. Returns `false` at the declared end of stream.
    pub fn next_sr_into(&mut self, pair_id: &mut u32, seq: &mut Vec<u8>) -> Result<bool> {
        if self.sr_read >= self.info.header.sr_count {
            return Ok(false);
        }
        let mut rec_hdr = [0u8; 8];
        self.input
            .read_exact_into(&mut rec_hdr)
            .with_context(|| format!("truncated SR spill decode at SR {}", self.sr_read))?;
        *pair_id = u32::from_le_bytes(rec_hdr[0..4].try_into().unwrap());
        let sr_len = u32::from_le_bytes(rec_hdr[4..8].try_into().unwrap()) as usize;
        let packed_bytes = sr_len.div_ceil(4);
        let mask_bytes = sr_len.div_ceil(8);
        self.packed.resize(packed_bytes, 0);
        self.input.read_exact_into(&mut self.packed)?;
        let has_masks = self.info.header.has_masks();
        if has_masks {
            self.mask.resize(mask_bytes, 0);
            self.input.read_exact_into(&mut self.mask)?;
        }
        unpack_mate(
            &self.packed,
            if has_masks {
                Some(&self.mask[..])
            } else {
                None
            },
            sr_len,
            seq,
        );
        self.sr_read += 1;
        Ok(true)
    }

    /// Convenience allocating wrapper around `next_sr_into`.
    pub fn next_sr(&mut self) -> Result<Option<(u32, Vec<u8>)>> {
        let mut pair_id = 0u32;
        let mut seq = Vec::new();
        if self.next_sr_into(&mut pair_id, &mut seq)? {
            Ok(Some((pair_id, seq)))
        } else {
            Ok(None)
        }
    }
}
