//! Quality trimming, adapter clipping, and FLASH-style paired-end overlap merging.
//!
//! Merges overlapping paired-end reads (insert size < 2 * read_len) into long single-end reads
//! in `ReadBank::merged_reads`, while retaining unmerged pairs in `pe_forward` / `pe_reverse`.

use crate::common::bitseq::{is_acgt_ascii, reverse_complement_ascii, ReadBank};
use crate::common::sketch::splitmix64;
use crate::ingest::estimator::{
    ensure_distinct_mate_files, extract_read_id_prefix, validate_mate_orientation,
};
use anyhow::{Context, Result};
use std::io::BufRead;
use std::path::Path;

/// Full Illumina TruSeq universal 3' adapter (33 bp). The A3-era constant
/// carried only the 13 bp `AGATCGGAAGAGC` prefix; the full adapter prefix is
/// required so the M1B-02 anchored match rule can demand `>= 15 bp`.
pub const ADAPTER_TRUSEQ: &[u8] = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCA";
pub const ADAPTER_NEXTERA: &[u8] = b"AGATGTGTATAAGAGACAG";
pub const ADAPTER_NEXTERA_RC: &[u8] = b"CTGTCTCTTATACACATCT";

/// Minimum anchored adapter match accepted without pair corroboration
/// (M1B-02, `FB-AUD-007.1`). A `>= 15 bp` match with `<= 1` mismatch kept
/// 3'-anchored to the read end has a random-genome false-positive rate of
/// ~6e-8 per read (vs ~1.5e-3 for the retired unanchored 10 bp rule).
pub const MIN_ANCHORED_ADAPTER_MATCH: usize = 15;
/// Minimum per-mate anchored match when the mate pair corroborates the
/// adapter read-through (both mates show the adapter at the same implied
/// insert offset).
pub const MIN_CORROBORATED_ADAPTER_MATCH: usize = 10;
const MAX_ADAPTER_MISMATCHES: usize = 1;
/// Tolerance between the two mates' corroborated adapter start offsets.
const CORROBORATION_OFFSET_TOLERANCE: usize = 2;
/// 3' search window for fully-contained adapter matches.
const ADAPTER_SEARCH_WINDOW: usize = 100;

/// Best verified adapter match inside a single read (M1B-02, `FB-AUD-007.1`).
///
/// Two rules are accepted:
/// - **Anchored:** the read suffix `read[pos..]` is a prefix of the adapter
///   (`read.len() - pos <= adapter.len()`), with at least `min_match`
///   matching bases and at most [`MAX_ADAPTER_MISMATCHES`] mismatches.
///   Read-through adapters physically run into the read end.
/// - **Contained:** the full adapter appears inside the read with at most
///   [`MAX_ADAPTER_MISMATCHES`] mismatches (covers reads fully inside the
///   adapter plus adapter + trailing index sequence).
///
/// Ranking: fewest mismatches, then leftmost position.
#[derive(Clone, Copy, Debug)]
struct AnchoredAdapterMatch {
    pos: usize,
    mismatches: usize,
}

/// Counts mismatches between `a` and `b`, returning early as soon as
/// mismatches exceed `max_mm` (exact for `<= max_mm`).
#[inline]
fn count_mismatches_bounded(a: &[u8], b: &[u8], max_mm: usize) -> usize {
    let mut mm = 0usize;
    for (&x, &y) in a.iter().zip(b.iter()) {
        if !x.eq_ignore_ascii_case(&y) {
            mm += 1;
            if mm > max_mm {
                return mm;
            }
        }
    }
    mm
}

#[inline]
fn consider_adapter_match(pos: usize, mismatches: usize, best: &mut Option<AnchoredAdapterMatch>) {
    let candidate = AnchoredAdapterMatch { pos, mismatches };
    match *best {
        Some(prev) if (prev.mismatches, prev.pos) <= (mismatches, pos) => {}
        _ => *best = Some(candidate),
    }
}

/// Anchored 3'-suffix adapter match of length `>= min_match` (`<= 1` mismatch).
fn best_anchored_adapter_match(seq: &[u8], min_match: usize) -> Option<AnchoredAdapterMatch> {
    let mut best: Option<AnchoredAdapterMatch> = None;
    for adapter in [ADAPTER_TRUSEQ, ADAPTER_NEXTERA, ADAPTER_NEXTERA_RC] {
        if seq.len() >= min_match {
            let lo = seq.len().saturating_sub(adapter.len());
            let hi = seq.len() - min_match;
            for pos in lo..=hi {
                let matched = seq.len() - pos;
                let mm = count_mismatches_bounded(
                    &seq[pos..],
                    &adapter[..matched],
                    MAX_ADAPTER_MISMATCHES,
                );
                if mm <= MAX_ADAPTER_MISMATCHES {
                    consider_adapter_match(pos, mm, &mut best);
                }
            }
        }
    }
    best
}

fn best_adapter_match(seq: &[u8], min_match: usize) -> Option<AnchoredAdapterMatch> {
    let mut best = best_anchored_adapter_match(seq, min_match);

    // (b) Full adapter contained inside the 3' search window.
    for adapter in [ADAPTER_TRUSEQ, ADAPTER_NEXTERA, ADAPTER_NEXTERA_RC] {
        if seq.len() >= adapter.len() {
            let lo = seq.len().saturating_sub(ADAPTER_SEARCH_WINDOW);
            let hi = seq.len() - adapter.len();
            for pos in lo..=hi {
                let mm = count_mismatches_bounded(
                    &seq[pos..pos + adapter.len()],
                    adapter,
                    MAX_ADAPTER_MISMATCHES,
                );
                if mm <= MAX_ADAPTER_MISMATCHES {
                    consider_adapter_match(pos, mm, &mut best);
                }
            }
        }
    }
    best
}

fn trim_with_qual<'a>(seq: &'a [u8], qual: &'a [u8], cut_pos: usize) -> (&'a [u8], &'a [u8]) {
    // M1A-01 (FB-AUD-007.2) guard: FASTA records carry no quality line, so
    // slicing `&qual[..cut_pos]` would panic. When the quality track is
    // shorter than the cut position, return it unchanged. FASTQ trimming
    // (qual.len() == seq.len()) is byte-identical.
    let trimmed_qual = if qual.len() >= cut_pos {
        &qual[..cut_pos]
    } else {
        qual
    };
    (&seq[..cut_pos], trimmed_qual)
}

/// Trims 3' adapter sequences if detected with high confidence near the read
/// end (M1B-02, `FB-AUD-007.1`).
///
/// A cut requires a verified `>= 15 bp` (`<= 1` mismatch) anchored adapter
/// match or a full-length adapter containment; uncorroborated 10 bp prefix
/// hits are no longer accepted (they produced ~887 false cuts per 5 Mb of
/// random genome). Shorter 10-14 bp tails are trimmed only when the mate
/// pair corroborates the read-through (see [`trim_adapter_pe`]).
pub fn trim_adapter<'a>(seq: &'a [u8], qual: &'a [u8]) -> (&'a [u8], &'a [u8]) {
    let cut = best_adapter_match(seq, MIN_ANCHORED_ADAPTER_MATCH)
        .map(|m| m.pos)
        .unwrap_or(seq.len());
    trim_with_qual(seq, qual, cut)
}

/// Trimmed `(sequence, quality)` slice pair returned by adapter trimmers.
pub type TrimmedRead<'a> = (&'a [u8], &'a [u8]);

/// Trims adapters from a mate pair, adding PE read-through corroboration
/// (M1B-02, `FB-AUD-007.1`).
///
/// For an insert shorter than the read length both mates read through into
/// the same adapter at the same insert offset. A `>= 10 bp` anchored match
/// in the mate that has no single-end match is trimmed when the other mate
/// independently matches an adapter within
/// [`CORROBORATION_OFFSET_TOLERANCE`] of the same offset.
pub fn trim_adapter_pe<'a>(
    s1: &'a [u8],
    q1: &'a [u8],
    s2: &'a [u8],
    q2: &'a [u8],
) -> (TrimmedRead<'a>, TrimmedRead<'a>) {
    let se1 = best_adapter_match(s1, MIN_ANCHORED_ADAPTER_MATCH);
    let se2 = best_adapter_match(s2, MIN_ANCHORED_ADAPTER_MATCH);
    let mut cut1 = se1.map(|m| m.pos).unwrap_or(s1.len());
    let mut cut2 = se2.map(|m| m.pos).unwrap_or(s2.len());

    if se1.is_none() || se2.is_none() {
        let c1 = se1.or_else(|| best_anchored_adapter_match(s1, MIN_CORROBORATED_ADAPTER_MATCH));
        if let Some(a) = c1 {
            let c2 =
                se2.or_else(|| best_anchored_adapter_match(s2, MIN_CORROBORATED_ADAPTER_MATCH));
            if let Some(b) = c2 {
                if a.pos.abs_diff(b.pos) <= CORROBORATION_OFFSET_TOLERANCE {
                    if se1.is_none() {
                        cut1 = a.pos;
                    }
                    if se2.is_none() {
                        cut2 = b.pos;
                    }
                }
            }
        }
    }

    (trim_with_qual(s1, q1, cut1), trim_with_qual(s2, q2, cut2))
}

/// Trims trailing low-quality bases using a sliding window of size 4 with average Phred < min_qual.
pub fn trim_quality<'a>(
    seq: &'a [u8],
    qual: &'a [u8],
    min_qual: u8,
    min_len: usize,
) -> Option<(&'a [u8], &'a [u8])> {
    if seq.len() < min_len || qual.len() != seq.len() {
        return None;
    }

    let mut cut = seq.len();
    let window_size = 4;

    if qual.len() >= window_size {
        // Fast path: if the tail window already meets min_qual, keep entire read
        let win = &qual[cut - window_size..cut];
        let sum_q: usize = win.iter().map(|&q| q.saturating_sub(33) as usize).sum();
        if sum_q >= (min_qual as usize) * window_size {
            return Some((seq, qual));
        }

        while cut >= window_size {
            let win = &qual[cut - window_size..cut];
            let sum_q: usize = win.iter().map(|&q| q.saturating_sub(33) as usize).sum();
            if sum_q / window_size >= min_qual as usize {
                break;
            }
            cut -= 1;
        }
    }

    if cut < min_len {
        None
    } else {
        Some((&seq[..cut], &qual[..cut]))
    }
}

/// Result of paired-end overlap attempt.
#[derive(Debug, PartialEq, Eq)]
pub enum MergeResult {
    /// Read pair successfully merged into a single consensus read
    Merged {
        seq: Vec<u8>,
        overlap_len: usize,
        mismatches: usize,
    },
    /// No high-confidence overlap found; remains paired
    Unmerged,
}

/// Attempts to merge a pair of reads (R1, R2) with Phred qualities (Q1, Q2)
/// by evaluating overlaps between 3' suffix of R1 and 5' prefix of RC(R2).
///
/// Overlap length `d` ranges from `min_overlap` (default 15) up to `min(L1, L2)`.
/// Maximum allowed mismatch density is 10% (`m / d <= 0.10`).
pub fn merge_read_pair(
    r1: &[u8],
    q1: &[u8],
    r2: &[u8],
    q2: &[u8],
    min_overlap: usize,
    max_mismatch_ratio: f64,
) -> MergeResult {
    let l1 = r1.len();
    let l2 = r2.len();

    if l1 < min_overlap || l2 < min_overlap {
        return MergeResult::Unmerged;
    }

    // RC of R2: stack buffer for typical reads <= 512bp to avoid heap allocation.
    // M1B-01 (FB-AUD-003.2): non-ACGT bases propagate the `b'N'` sentinel
    // (matching `reverse_complement_ascii`) and never alias to `b'A'`.
    let mut stack_rc = [0u8; 512];
    let heap_rc;
    let rc2: &[u8] = if l2 <= 512 {
        for i in 0..l2 {
            stack_rc[i] = match r2[l2 - 1 - i] {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' => b'A',
                _ => b'N',
            };
        }
        &stack_rc[..l2]
    } else {
        heap_rc = reverse_complement_ascii(r2);
        &heap_rc
    };

    let max_d = l1.min(l2);
    let mut best_d = 0usize;
    let mut best_mismatches = 0usize;
    let mut best_score = f64::NEG_INFINITY;

    for d in (min_overlap..=max_d).rev() {
        let s1 = &r1[l1 - d..l1];
        let s2 = &rc2[..d];

        let max_allowed = ((d as f64) * max_mismatch_ratio) as usize;
        let mut mismatches = 0usize;
        for i in 0..d {
            if !is_acgt_ascii(s1[i]) || !is_acgt_ascii(s2[i]) || !s1[i].eq_ignore_ascii_case(&s2[i])
            {
                mismatches += 1;
                if mismatches > max_allowed {
                    break;
                }
            }
        }

        if mismatches <= max_allowed {
            let score = (d as f64) - 2.5 * (mismatches as f64);
            if score > best_score {
                best_score = score;
                best_d = d;
                best_mismatches = mismatches;
            }
        }

        if (d as f64) <= best_score {
            break;
        }
    }

    if best_d >= min_overlap {
        // Construct merged consensus
        let merged_len = l1 + l2 - best_d;
        let mut merged_seq = Vec::with_capacity(merged_len);

        // 1. Prefix from R1 (before overlap)
        merged_seq.extend_from_slice(&r1[..l1 - best_d]);

        // 2. Overlap region: consensus by Phred score (never let an ambiguous
        //    base override an unambiguous ACGT base; N vs N stays `b'N'`).
        for i in 0..best_d {
            let b1 = r1[l1 - best_d + i];
            let b2 = rc2[i];
            let qual1 = q1.get(l1 - best_d + i).copied().unwrap_or(b'I');
            let qual2 = if i < l2 {
                q2.get(l2 - 1 - i).copied().unwrap_or(b'I')
            } else {
                b'I'
            };

            let base = match (is_acgt_ascii(b1), is_acgt_ascii(b2)) {
                (true, true) => {
                    if b1.eq_ignore_ascii_case(&b2) || qual1 >= qual2 {
                        b1.to_ascii_uppercase()
                    } else {
                        b2.to_ascii_uppercase()
                    }
                }
                (true, false) => b1.to_ascii_uppercase(),
                (false, true) => b2.to_ascii_uppercase(),
                (false, false) => b'N',
            };
            merged_seq.push(base);
        }

        // 3. Suffix from RC(R2) (after overlap)
        merged_seq.extend_from_slice(&rc2[best_d..]);

        MergeResult::Merged {
            seq: merged_seq,
            overlap_len: best_d,
            mismatches: best_mismatches,
        }
    } else {
        MergeResult::Unmerged
    }
}

/// Returns the longest contiguous ACGT-only subslice of `seq`
/// (M1B-01, `FB-AUD-003.1`).
///
/// Fast path returns `seq` unchanged when every base is already ACGT.
/// When ambiguous (`N`/non-ACGT) bases are present, this trims/splits them
/// out before 2-bit packing so no ambiguous base can ever alias to `A`.
#[inline]
fn longest_clean_acgt_segment(seq: &[u8]) -> &[u8] {
    if seq.iter().all(|&b| is_acgt_ascii(b)) {
        return seq;
    }
    seq.split(|&b| !is_acgt_ascii(b))
        .max_by_key(|seg| seg.len())
        .unwrap_or(&[])
}

/// RFC 1952 gzip magic bytes.
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Returns `true` when a peeked file header begins with the RFC 1952 gzip
/// magic bytes `0x1f 0x8b` (M1A-04, FB-AUD-019.3).
///
/// This is the shared, content-based gzip sniffer used by `open_fastx` for
/// both read ingest (`trim_merge.rs`) and genome-size estimation
/// (`estimator.rs`). Compression is detected strictly by magic bytes; the
/// file extension is never consulted.
pub fn is_gzip_magic(peeked: &[u8]) -> bool {
    peeked.len() >= 2 && peeked[0] == GZIP_MAGIC[0] && peeked[1] == GZIP_MAGIC[1]
}

/// Opens a FASTX file, transparently handling gzip decompression when the
/// stream begins with the RFC 1952 magic bytes `0x1f 0x8b` (M1A-04,
/// FB-AUD-019.3).
///
/// Detection is content-based: a gzip stream named `sample.fq` is
/// decompressed, and a plain FASTQ named `sample.fastq.gz` is parsed as
/// plain text. Empty and 1-byte files fall through to the plain parser and
/// yield a clean EOF/parse error without panicking.
pub fn open_fastx<P: AsRef<Path>>(path: P) -> Result<Box<dyn needletail::FastxReader>> {
    let path_ref = path.as_ref();
    let file = std::fs::File::open(path_ref)
        .with_context(|| format!("Failed to open file {:?}", path_ref))?;
    let mut buf_reader = std::io::BufReader::with_capacity(256 * 1024, file);

    // Sniff the gzip magic bytes without consuming the stream.
    let is_gz = {
        let peek = buf_reader
            .fill_buf()
            .with_context(|| format!("Failed to read file {:?}", path_ref))?;
        is_gzip_magic(peek)
    };

    if is_gz {
        let gz = flate2::read::MultiGzDecoder::new(buf_reader);
        let reader = needletail::parse_fastx_reader(gz)
            .map_err(|e| anyhow::anyhow!("Failed to parse gzip FASTX: {}", e))?;
        Ok(reader)
    } else {
        let reader = needletail::parse_fastx_reader(buf_reader)
            .map_err(|e| anyhow::anyhow!("Failed to parse FASTX: {}", e))?;
        Ok(reader)
    }
}

/// Ingest statistics collected during read preprocessing.
#[derive(Default, Clone, Debug)]
pub struct IngestStats {
    pub input_read_pairs: usize,
    pub retained_read_pairs: usize,
    pub bases_before_trim: usize,
    pub bases_after_trim: usize,
    pub merged_pairs_count: usize,
    pub merged_bases: usize,
    pub unmerged_pairs_count: usize,
}

// ---------------------------------------------------------------------------
// Q-aware companion channel (SKESA-v2 Stage 1 low-Q mask)
// ---------------------------------------------------------------------------

/// Phred threshold below which a base carries the `low_q` bit (`Q < 20`).
pub const LOW_Q_PHRED_THRESHOLD: u8 = 20;
/// Minimum fraction of high-quality (`Q >= 20`) retained bases required to
/// activate the Q-aware correction channel.
pub const MIN_HQ_BASE_FRAC: f64 = 0.50;

/// Compact 1-bit-per-base low-quality channel mirroring one `BitSeqArena`.
///
/// Bit index `i` corresponds to base `i` of the mirrored arena in packing
/// order (`arena.offsets[read_id] + pos`). Bit `1` iff
/// `q.saturating_sub(33) < LOW_Q_PHRED_THRESHOLD`. RAM footprint is
/// `ceil(total_bases / 64) * 8` bytes (~74 MB for 593 Mb).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ArenaLowQBits {
    words: Vec<u64>,
    num_bits: usize,
}

impl ArenaLowQBits {
    /// Creates an empty bit channel.
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of bits (== mirrored bases) pushed so far.
    #[inline]
    pub fn len(&self) -> usize {
        self.num_bits
    }

    /// Returns true when no bits have been pushed.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.num_bits == 0
    }

    /// Appends the low-Q bits for one retained read's quality scores.
    ///
    /// The caller must push quality slices for retained reads in exactly the
    /// same order the sequences were packed into the mirrored `BitSeqArena`.
    pub fn push_qual_slice(&mut self, qual: &[u8]) {
        for &q in qual {
            let word = self.num_bits / 64;
            if word >= self.words.len() {
                self.words.push(0);
            }
            if q.saturating_sub(33) < LOW_Q_PHRED_THRESHOLD {
                self.words[word] |= 1u64 << (self.num_bits % 64);
            }
            self.num_bits += 1;
        }
    }

    /// Returns true when base `idx` carries the `low_q` bit.
    ///
    /// Out-of-range indices report `false` (never low quality).
    #[inline]
    pub fn is_low_q(&self, idx: usize) -> bool {
        self.words
            .get(idx / 64)
            .map_or(false, |w| (w >> (idx % 64)) & 1 == 1)
    }

    /// Clears all bits (used by the immediate-invalidate rule when any
    /// retained read lacks a length-aligned quality track).
    pub fn clear(&mut self) {
        self.words.clear();
        self.num_bits = 0;
    }
}

/// Low-quality bit channels mirroring `ReadBank`'s three `BitSeqArena`s 1:1.
///
/// `merged_reads` / `pe_forward` / `pe_reverse` map base `pos` of read `id` to
/// bit index `offsets[id] + pos` of the same-named channel.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ReadBankLowQMask {
    pub merged_reads: ArenaLowQBits,
    pub pe_forward: ArenaLowQBits,
    pub pe_reverse: ArenaLowQBits,
}

/// Counts high-quality (`Q >= LOW_Q_PHRED_THRESHOLD`) bases in a quality slice.
#[inline]
fn count_hq_bases(qual: &[u8]) -> usize {
    qual.iter()
        .filter(|&&q| q.saturating_sub(33) >= LOW_Q_PHRED_THRESHOLD)
        .count()
}

/// Byte range of the longest contiguous ACGT-only subslice of `seq`.
///
/// Tie-breaking uses `>=` (last maximal run wins), matching the
/// `Iterator::max_by_key` last-max semantics of [`longest_clean_acgt_segment`],
/// so slicing `seq` with the returned range yields exactly the same bytes that
/// the legacy segment helper selects. Slicing the read's quality track with the
/// same range keeps seq/qual base-for-base aligned with zero off-by-one.
fn longest_clean_acgt_range(seq: &[u8]) -> std::ops::Range<usize> {
    if seq.iter().all(|&b| is_acgt_ascii(b)) {
        return 0..seq.len();
    }
    let mut best = 0..0usize;
    let mut start: Option<usize> = None;
    for (i, &b) in seq.iter().enumerate() {
        if is_acgt_ascii(b) {
            if start.is_none() {
                start = Some(i);
            }
        } else if let Some(s) = start.take() {
            if i - s >= best.end - best.start {
                best = s..i;
            }
        }
    }
    if let Some(s) = start {
        if seq.len() - s >= best.end - best.start {
            best = s..seq.len();
        }
    }
    best
}

/// Byte ranges of all maximal contiguous ACGT-only runs of `seq`, in order.
///
/// Equivalent to the non-empty segments produced by
/// `seq.split(|&b| !is_acgt_ascii(b))`, expressed as `(start..end)` ranges so
/// the aligned quality slice can be cut with the identical bounds.
fn acgt_run_ranges(seq: &[u8]) -> Vec<std::ops::Range<usize>> {
    let mut ranges = Vec::new();
    let mut start: Option<usize> = None;
    for (i, &b) in seq.iter().enumerate() {
        if is_acgt_ascii(b) {
            if start.is_none() {
                start = Some(i);
            }
        } else if let Some(s) = start.take() {
            ranges.push(s..i);
        }
    }
    if let Some(s) = start {
        ranges.push(s..seq.len());
    }
    ranges
}

/// FLASH-style paired-end overlap merge that also emits the quality track
/// aligned base-for-base with the merged consensus sequence.
///
/// The overlap selection and merged sequence are produced by the legacy
/// [`merge_read_pair`] (guaranteeing byte-identical consensus), and the merged
/// quality is derived position-by-position with the same consensus decision
/// inputs:
/// - ACGT match (case-insensitive equal bases): `max(q1, q2)`;
/// - ACGT mismatch with unequal qualities: the winning base's quality;
/// - ACGT mismatch with an equal-quality tie: the consensus keeps R1's base at
///   Phred 0 (`33`) because the conflict is unresolved;
/// - exactly one side ACGT: the non-ambiguous side's quality;
/// - both sides ambiguous: `max(q1, q2)` (the base is split out later anyway).
///
/// Returns `None` when [`merge_read_pair`] reports [`MergeResult::Unmerged`].
fn merge_read_pair_with_qual(
    r1: &[u8],
    q1: &[u8],
    r2: &[u8],
    q2: &[u8],
    min_overlap: usize,
    max_mismatch_ratio: f64,
) -> Option<(Vec<u8>, Vec<u8>)> {
    let l1 = r1.len();
    let l2 = r2.len();
    match merge_read_pair(r1, q1, r2, q2, min_overlap, max_mismatch_ratio) {
        MergeResult::Unmerged => None,
        MergeResult::Merged {
            seq,
            overlap_len: best_d,
            ..
        } => {
            // Same RC construction as `merge_read_pair` so the overlap quality
            // indices map 1:1 onto the consensus bases.
            let rc2 = reverse_complement_ascii(r2);
            let mut merged_qual = Vec::with_capacity(seq.len());

            // 1. Prefix from R1 (before overlap)
            for i in 0..(l1 - best_d) {
                merged_qual.push(q1.get(i).copied().unwrap_or(b'I'));
            }

            // 2. Overlap region: quality follows the legacy consensus decision.
            for i in 0..best_d {
                let b1 = r1[l1 - best_d + i];
                let b2 = rc2[i];
                let qual1 = q1.get(l1 - best_d + i).copied().unwrap_or(b'I');
                let qual2 = if i < l2 {
                    q2.get(l2 - 1 - i).copied().unwrap_or(b'I')
                } else {
                    b'I'
                };
                let q_out = match (is_acgt_ascii(b1), is_acgt_ascii(b2)) {
                    (true, true) => {
                        if b1.eq_ignore_ascii_case(&b2) {
                            qual1.max(qual2)
                        } else if qual1 > qual2 {
                            qual1
                        } else if qual2 > qual1 {
                            qual2
                        } else {
                            // Equal-Q mismatch tie: consensus keeps R1's base,
                            // quality is Phred 0 (unresolved conflict).
                            33
                        }
                    }
                    (true, false) => qual1,
                    (false, true) => qual2,
                    (false, false) => qual1.max(qual2),
                };
                merged_qual.push(q_out);
            }

            // 3. Suffix from RC(R2) (after overlap); position i of the merged
            //    suffix corresponds to R2 index `l2 - 1 - i`.
            for i in best_d..l2 {
                merged_qual.push(q2.get(l2 - 1 - i).copied().unwrap_or(b'I'));
            }

            debug_assert_eq!(merged_qual.len(), seq.len());
            Some((seq, merged_qual))
        }
    }
}

/// Streams paired-end FASTQ files, applies adapter & quality trimming,
/// subsampling, and overlap merging, storing all retained reads directly in `ReadBank`.
pub fn ingest_reads<P: AsRef<Path>>(
    r1_path: P,
    r2_path: P,
    subsample_factor: f64,
    min_len: usize,
    min_qual: u8,
) -> Result<ReadBank> {
    ingest_reads_ext(
        r1_path,
        r2_path,
        subsample_factor,
        min_len,
        min_qual,
        true,
        true,
    )
    .map(|(bank, _)| bank)
}

/// Configurable read ingest with optional trimming, merging, and detailed statistics tracking (seed = 0).
pub fn ingest_reads_ext<P: AsRef<Path>>(
    r1_path: P,
    r2_path: P,
    subsample_factor: f64,
    min_len: usize,
    min_qual: u8,
    enable_trim: bool,
    enable_merge: bool,
) -> Result<(ReadBank, IngestStats)> {
    ingest_reads_ext_with_seed(
        r1_path,
        r2_path,
        subsample_factor,
        min_len,
        min_qual,
        enable_trim,
        enable_merge,
        0,
    )
}

/// Configurable read ingest with optional trimming, merging, detailed statistics tracking, and custom PRNG seed.
///
/// FB-V020-07 (M9B): every record pair is additionally validated for mate-ID
/// consistency before trimming/merging. IDs are compared after normalization
/// (trailing whitespace comment stripped, `/1` / `/2` mate suffix removed),
/// which accepts identical IDs, the `/1`-`/2` suffix convention, Illumina
/// CASAVA 1.8+ headers (`@INST:RUN:FC:LANE:TILE:X:Y 1:N:0:ACT` vs
/// `2:N:0:ACT`), and SRA/ENA headers (`@SRR123.1 ...` or `.1/1` vs `.1/2`),
/// for plain and gzip-compressed inputs alike. Reordered R2, wrong-sample
/// FASTQs, unequal record counts, missing mates, and corrupt records fail
/// fast with a non-zero error carrying the 1-based record index and the raw
/// R1/R2 IDs. The validation runs before the subsampling skip so that even
/// discarded pairs are checked.
// Pre-existing A3 public API (8 parameters); M1A keeps the signature stable
// for existing callers instead of refactoring the ingest entry points.
#[allow(clippy::too_many_arguments)]
pub fn ingest_reads_ext_with_seed<P: AsRef<Path>>(
    r1_path: P,
    r2_path: P,
    subsample_factor: f64,
    min_len: usize,
    min_qual: u8,
    enable_trim: bool,
    enable_merge: bool,
    seed: u64,
) -> Result<(ReadBank, IngestStats)> {
    ingest_reads_core(
        &r1_path,
        &r2_path,
        subsample_factor,
        min_len,
        min_qual,
        enable_trim,
        enable_merge,
        seed,
        false,
    )
    .map(|(bank, stats, _, _)| (bank, stats))
}

/// Configurable read ingest that additionally collects the 1-bit low-quality
/// companion channel aligned with the packed `ReadBank` arenas.
///
/// Same parameters and trimming/merging behavior as
/// [`ingest_reads_ext_with_seed`]. Returns `(bank, stats, low_q_mask,
/// hq_base_frac)` where `low_q_mask` is `None` when any retained read has a
/// quality track not aligned with its sequence (e.g. FASTA input with
/// `enable_trim = false`) or when the global high-quality base fraction
/// (`Q >= LOW_Q_PHRED_THRESHOLD`) is below [`MIN_HQ_BASE_FRAC`]; `hq_base_frac`
/// is `0.0` in the former case and the measured fraction in the latter.
#[allow(clippy::too_many_arguments)]
pub fn ingest_reads_ext_with_seed_and_qual<P: AsRef<Path>>(
    r1_path: P,
    r2_path: P,
    subsample_factor: f64,
    min_len: usize,
    min_qual: u8,
    enable_trim: bool,
    enable_merge: bool,
    seed: u64,
) -> Result<(ReadBank, IngestStats, Option<ReadBankLowQMask>, f64)> {
    ingest_reads_core(
        &r1_path,
        &r2_path,
        subsample_factor,
        min_len,
        min_qual,
        enable_trim,
        enable_merge,
        seed,
        true,
    )
}

/// Shared ingest core: `collect_qual == false` reproduces the legacy
/// `v0.2.3` behavior byte-for-byte; `collect_qual == true` additionally
/// packs the 1-bit low-Q mask aligned with every base pushed into `ReadBank`.
#[allow(clippy::too_many_arguments)]
fn ingest_reads_core<P: AsRef<Path>>(
    r1_path: &P,
    r2_path: &P,
    subsample_factor: f64,
    min_len: usize,
    min_qual: u8,
    enable_trim: bool,
    enable_merge: bool,
    seed: u64,
    collect_qual: bool,
) -> Result<(ReadBank, IngestStats, Option<ReadBankLowQMask>, f64)> {
    // M9C-02 Layer 1: reject the same physical file passed as both -1 and -2.
    ensure_distinct_mate_files(r1_path, r2_path)?;

    let mut r1_reader = open_fastx(r1_path)?;
    let mut r2_reader = open_fastx(r2_path)?;

    let mut bank = ReadBank::with_capacity(500_000, 150);
    let mut pair_idx: u64 = 0;
    let mut stats = IngestStats::default();

    let should_subsample = subsample_factor < 0.999;
    let keep_threshold = (subsample_factor * (u64::MAX as f64)) as u64;

    let mut low_q_mask = ReadBankLowQMask::default();
    let mut has_qual = collect_qual;
    let mut total_retained_bases = 0usize;
    let mut hq_retained_bases = 0usize;

    loop {
        let rec1_opt = r1_reader.next();
        let rec2_opt = r2_reader.next();

        match (rec1_opt, rec2_opt) {
            (Some(Ok(rec1)), Some(Ok(rec2))) => {
                pair_idx += 1;
                stats.input_read_pairs += 1;

                // FB-V020-07 (M9B): normalized mate-ID consistency check.
                // Must run before the subsampling skip so every record pair
                // is validated, not only the retained subset.
                let id1 = extract_read_id_prefix(rec1.id());
                let id2 = extract_read_id_prefix(rec2.id());
                if id1 != id2 {
                    anyhow::bail!(
                        "Paired-end FASTQ mate ID mismatch at record #{}: R1 ID '{}' does not match R2 ID '{}' (R1 and R2 must originate from the same library in the same order)",
                        pair_idx,
                        String::from_utf8_lossy(rec1.id()),
                        String::from_utf8_lossy(rec2.id())
                    );
                }
                if let Err(reason) =
                    validate_mate_orientation(rec1.id(), rec2.id())
                {
                    anyhow::bail!(
                        "Paired-end FASTQ mate orientation mismatch at record #{}: R1 ID '{}' / R2 ID '{}' rejected: {}",
                        pair_idx,
                        String::from_utf8_lossy(rec1.id()),
                        String::from_utf8_lossy(rec2.id()),
                        reason
                    );
                }

                let s1 = rec1.seq();
                let q1 = rec1.qual().unwrap_or(&[]);
                let s2 = rec2.seq();
                let q2 = rec2.qual().unwrap_or(&[]);

                stats.bases_before_trim += s1.len() + s2.len();

                if should_subsample {
                    let rand_val = splitmix64(pair_idx ^ seed);
                    if rand_val > keep_threshold {
                        continue;
                    }
                }

                let (t1_seq, t1_q, t2_seq, t2_q) = if enable_trim {
                    // 1. 3' Adapter Trimming with PE read-through corroboration (M1B-02)
                    let ((s1_ad, q1_ad), (s2_ad, q2_ad)) = trim_adapter_pe(&s1, q1, &s2, q2);

                    // 2. Sliding window quality trimming
                    let trimmed1 = trim_quality(s1_ad, q1_ad, min_qual, min_len);
                    let trimmed2 = trim_quality(s2_ad, q2_ad, min_qual, min_len);

                    match (trimmed1, trimmed2) {
                        (Some((a, b)), Some((c, d))) => (Some(a), Some(b), Some(c), Some(d)),
                        _ => (None, None, None, None),
                    }
                } else if s1.len() >= min_len && s2.len() >= min_len {
                    (Some(&s1[..]), Some(q1), Some(&s2[..]), Some(q2))
                } else {
                    (None, None, None, None)
                };

                if let (Some(t1_s), Some(t1_q_val), Some(t2_s), Some(t2_q_val)) =
                    (t1_seq, t1_q, t2_seq, t2_q)
                {
                    // Immediate-invalidate rule: a retained read without a
                    // length-aligned quality track (e.g. FASTA with
                    // `enable_trim = false`) disables the whole mask channel.
                    if has_qual
                        && (t1_q_val.len() != t1_s.len() || t2_q_val.len() != t2_s.len())
                    {
                        has_qual = false;
                        low_q_mask.merged_reads.clear();
                        low_q_mask.pe_forward.clear();
                        low_q_mask.pe_reverse.clear();
                        total_retained_bases = 0;
                        hq_retained_bases = 0;
                    }

                    let mut merged_handled = false;
                    if enable_merge {
                        if collect_qual {
                            // Q-aware path: legacy-identical merged consensus
                            // plus a base-for-base aligned quality track.
                            if let Some((seq, merged_qual)) = merge_read_pair_with_qual(
                                t1_s, t1_q_val, t2_s, t2_q_val, 15, 0.10,
                            ) {
                                merged_handled = true;
                                if seq.iter().all(|&b| is_acgt_ascii(b)) {
                                    if seq.len() >= min_len {
                                        stats.retained_read_pairs += 1;
                                        stats.bases_after_trim += t1_s.len() + t2_s.len();
                                        stats.merged_pairs_count += 1;
                                        stats.merged_bases += seq.len();
                                        bank.merged_reads
                                            .push_seq_checked(&seq)
                                            .expect("validated ACGT merged read");
                                        if has_qual {
                                            low_q_mask
                                                .merged_reads
                                                .push_qual_slice(&merged_qual);
                                            total_retained_bases += merged_qual.len();
                                            hq_retained_bases +=
                                                count_hq_bases(&merged_qual);
                                        }
                                    }
                                } else {
                                    // M1B-01: split on ambiguous bases before 2-bit packing
                                    let mut pushed_bases = 0usize;
                                    for range in acgt_run_ranges(&seq) {
                                        let (s, e) = (range.start, range.end);
                                        if e - s >= min_len {
                                            bank.merged_reads
                                                .push_seq_checked(&seq[s..e])
                                                .expect("validated ACGT merged segment");
                                            pushed_bases += e - s;
                                            if has_qual {
                                                low_q_mask
                                                    .merged_reads
                                                    .push_qual_slice(&merged_qual[s..e]);
                                                total_retained_bases += e - s;
                                                hq_retained_bases +=
                                                    count_hq_bases(&merged_qual[s..e]);
                                            }
                                        }
                                    }
                                    if pushed_bases > 0 {
                                        stats.retained_read_pairs += 1;
                                        stats.bases_after_trim += pushed_bases;
                                        stats.merged_pairs_count += 1;
                                        stats.merged_bases += pushed_bases;
                                    }
                                }
                            }
                        } else if let MergeResult::Merged { seq, .. } =
                            merge_read_pair(t1_s, t1_q_val, t2_s, t2_q_val, 15, 0.10)
                        {
                            merged_handled = true;
                            if seq.iter().all(|&b| is_acgt_ascii(b)) {
                                if seq.len() >= min_len {
                                    stats.retained_read_pairs += 1;
                                    stats.bases_after_trim += t1_s.len() + t2_s.len();
                                    stats.merged_pairs_count += 1;
                                    stats.merged_bases += seq.len();
                                    bank.merged_reads
                                        .push_seq_checked(&seq)
                                        .expect("validated ACGT merged read");
                                }
                            } else {
                                // M1B-01: split on ambiguous bases before 2-bit packing
                                let mut pushed_bases = 0usize;
                                for seg in seq.split(|&b| !is_acgt_ascii(b)) {
                                    if seg.len() >= min_len {
                                        bank.merged_reads
                                            .push_seq_checked(seg)
                                            .expect("validated ACGT merged segment");
                                        pushed_bases += seg.len();
                                    }
                                }
                                if pushed_bases > 0 {
                                    stats.retained_read_pairs += 1;
                                    stats.bases_after_trim += pushed_bases;
                                    stats.merged_pairs_count += 1;
                                    stats.merged_bases += pushed_bases;
                                }
                            }
                        }
                    }

                    if !merged_handled {
                        // M1B-01: strip/split ambiguous bases before 2-bit packing while
                        // preserving strict 1:1 PE mate lockstep (`pe_forward.len() == pe_reverse.len()`).
                        // If either mate has no clean ACGT segment >= `min_len`, drop the pair together.
                        if collect_qual {
                            // Q-aware path: cut seq and qual with the identical
                            // longest-clean range (last-max tie-break matches
                            // `longest_clean_acgt_segment` exactly).
                            let r1_range = longest_clean_acgt_range(t1_s);
                            let r2_range = longest_clean_acgt_range(t2_s);
                            let c1 = &t1_s[r1_range.clone()];
                            let c2 = &t2_s[r2_range.clone()];
                            if c1.len() >= min_len && c2.len() >= min_len {
                                stats.retained_read_pairs += 1;
                                stats.bases_after_trim += c1.len() + c2.len();
                                stats.unmerged_pairs_count += 1;
                                bank.pe_forward
                                    .push_seq_checked(c1)
                                    .expect("validated ACGT R1 segment");
                                bank.pe_reverse
                                    .push_seq_checked(c2)
                                    .expect("validated ACGT R2 segment");
                                if has_qual {
                                    let q1_seg = &t1_q_val[r1_range];
                                    let q2_seg = &t2_q_val[r2_range];
                                    low_q_mask.pe_forward.push_qual_slice(q1_seg);
                                    low_q_mask.pe_reverse.push_qual_slice(q2_seg);
                                    total_retained_bases += q1_seg.len() + q2_seg.len();
                                    hq_retained_bases +=
                                        count_hq_bases(q1_seg) + count_hq_bases(q2_seg);
                                }
                            }
                        } else {
                            let c1 = longest_clean_acgt_segment(t1_s);
                            let c2 = longest_clean_acgt_segment(t2_s);
                            if c1.len() >= min_len && c2.len() >= min_len {
                                stats.retained_read_pairs += 1;
                                stats.bases_after_trim += c1.len() + c2.len();
                                stats.unmerged_pairs_count += 1;
                                bank.pe_forward
                                    .push_seq_checked(c1)
                                    .expect("validated ACGT R1 segment");
                                bank.pe_reverse
                                    .push_seq_checked(c2)
                                    .expect("validated ACGT R2 segment");
                            }
                        }
                    }
                }
            }
            // FB-V020-07 (M9B): corrupt records report the 1-based record
            // index and, when the mate record parsed, its raw ID for triage.
            (Some(Err(e)), Some(Ok(rec2))) => anyhow::bail!(
                "Corrupted record in R1 FASTQ at record #{}: {} (paired R2 record ID '{}')",
                pair_idx + 1,
                e,
                String::from_utf8_lossy(rec2.id())
            ),
            (Some(Ok(rec1)), Some(Err(e))) => anyhow::bail!(
                "Corrupted record in R2 FASTQ at record #{}: {} (paired R1 record ID '{}')",
                pair_idx + 1,
                e,
                String::from_utf8_lossy(rec1.id())
            ),
            (Some(Err(e)), _) => anyhow::bail!(
                "Corrupted record in R1 FASTQ at record #{}: {}",
                pair_idx + 1,
                e
            ),
            (_, Some(Err(e))) => anyhow::bail!(
                "Corrupted record in R2 FASTQ at record #{}: {}",
                pair_idx + 1,
                e
            ),
            (Some(Ok(_)), None) | (None, Some(Ok(_))) => anyhow::bail!(
                "Mismatched paired-end FASTQ mate counts between R1 and R2 (orphan record #{} after {} complete pair records; the missing mate ends the run)",
                pair_idx + 1,
                pair_idx
            ),
            (None, None) => break,
        }
    }

    if r1_reader.next().is_some() || r2_reader.next().is_some() {
        anyhow::bail!(
            "Mismatched paired-end FASTQ mate counts between R1 and R2 (trailing unparsed records after {} complete pair records)",
            pair_idx
        );
    }

    if bank.total_reads() == 0 {
        anyhow::bail!(
            "No valid reads survived trimming and quality filtering (check input FASTQ files)"
        );
    }

    let hq_base_frac = if has_qual && total_retained_bases > 0 {
        hq_retained_bases as f64 / total_retained_bases as f64
    } else {
        0.0
    };
    let low_q_mask_out = if has_qual && hq_base_frac >= MIN_HQ_BASE_FRAC {
        Some(low_q_mask)
    } else {
        None
    };

    Ok((bank, stats, low_q_mask_out, hq_base_frac))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_verification_gate_short_fragment_merge_with_errors() {
        // Verification Gate item 1:
        // Synthetic 2 x 150 bp read pairs simulated from a 230 bp fragment
        // with 2 sequencing errors are accurately merged into a single 230 bp consensus read.
        let mut frag = Vec::with_capacity(230);
        let alphabet = [b'A', b'C', b'G', b'T'];
        for i in 0..230 {
            let r = splitmix64(0x5EED_CAFE_1234_5678 + i as u64);
            frag.push(alphabet[(r % 4) as usize]);
        }

        // R1: first 150 bp of fragment [0..150]
        let mut r1 = frag[..150].to_vec();
        let mut q1 = vec![b'I'; 150]; // High Phred 40 (73 - 33 = 40)

        // Introduce 1 error in R1 overlap region (e.g. at pos 130)
        let orig_b1 = r1[130];
        let err_b1 = if orig_b1 == b'A' { b'C' } else { b'A' };
        r1[130] = err_b1;
        q1[130] = b'!'; // Low Phred score 0 (33 - 33 = 0) so consensus favors R2

        // R2: reverse complement of last 150 bp of fragment [80..230]
        let frag_suffix = &frag[80..230];
        let mut r2 = reverse_complement_ascii(frag_suffix);
        let mut q2 = vec![b'I'; 150];

        // Introduce 1 error in R2 overlap region (corresponding to frag pos 100)
        // In frag_suffix (80..230), frag pos 100 is offset 20.
        // In RC(frag_suffix), offset 20 from 5' end corresponds to pos 150 - 1 - 20 = 129 in R2.
        let orig_b2 = r2[129];
        let err_b2 = if orig_b2 == b'A' { b'T' } else { b'A' };
        r2[129] = err_b2;
        q2[129] = b'!'; // Low Phred score 0

        // Overlap should be 150 + 150 - 230 = 70 bp
        let result = merge_read_pair(&r1, &q1, &r2, &q2, 15, 0.10);
        match result {
            MergeResult::Merged {
                seq,
                overlap_len,
                mismatches,
            } => {
                assert_eq!(seq.len(), 230, "Merged length should be exactly 230 bp");
                assert_eq!(overlap_len, 70, "Overlap should be 70 bp");
                assert_eq!(mismatches, 2, "Should identify 2 mismatches");
                assert_eq!(
                    seq, frag,
                    "Merged consensus must match the ground-truth 230 bp fragment!"
                );
            }
            MergeResult::Unmerged => {
                panic!("Expected 230 bp read pair to be merged!");
            }
        }
    }

    #[test]
    fn test_verification_gate_long_fragment_unmerged() {
        // Verification Gate item 2:
        // Read pairs from a 450 bp fragment remain unmerged in pe_forward / pe_reverse.
        let mut frag = Vec::with_capacity(450);
        let alphabet = [b'A', b'C', b'G', b'T'];
        for i in 0..450 {
            let r = splitmix64(0xABCD_EF01_2345_6789 + i as u64);
            frag.push(alphabet[(r % 4) as usize]);
        }

        let r1 = &frag[..150];
        let q1 = vec![b'I'; 150];

        let frag_suffix = &frag[300..450];
        let r2 = reverse_complement_ascii(frag_suffix);
        let q2 = vec![b'I'; 150];

        let result = merge_read_pair(r1, &q1, &r2, &q2, 15, 0.10);
        assert_eq!(
            result,
            MergeResult::Unmerged,
            "450 bp fragment read pair should NOT merge!"
        );
    }

    #[test]
    fn test_adapter_trimming() {
        let mut seq = b"ACGTACGTACGTACGT".to_vec();
        seq.extend_from_slice(b"AGATCGGAAGAGCACACGTCT");
        let qual = vec![b'I'; seq.len()];

        let (trimmed_s, trimmed_q) = trim_adapter(&seq, &qual);
        assert_eq!(trimmed_s, b"ACGTACGTACGTACGT");
        assert_eq!(trimmed_q.len(), trimmed_s.len());
    }

    #[test]
    fn test_adapter_trimming_rejects_uncorroborated_short_prefix() {
        // M1B-02 (FB-AUD-007.1): uncorroborated < 15 bp adapter prefixes must
        // not trigger single-end trimming (guards against genomic false cuts).
        let mut short_anchored = b"ACGTACGTACGTACGT".to_vec();
        short_anchored.extend_from_slice(b"AGATCGGAAGAGC"); // 13 bp anchored suffix
        let q_short = vec![b'I'; short_anchored.len()];
        let (ts, tq) = trim_adapter(&short_anchored, &q_short);
        assert_eq!(ts, short_anchored.as_slice());
        assert_eq!(tq, q_short.as_slice());

        let mut short_unanchored = b"ACGTACGTACGTACGT".to_vec();
        short_unanchored.extend_from_slice(b"AGATCGGAAGAGCextra");
        let q_unanchored = vec![b'I'; short_unanchored.len()];
        let (tu, tqu) = trim_adapter(&short_unanchored, &q_unanchored);
        assert_eq!(tu, short_unanchored.as_slice());
        assert_eq!(tqu, q_unanchored.as_slice());

        // When both mates independently corroborate a 13 bp anchored adapter
        // tail at the same insert offset, PE trimming cuts both mates.
        let mut mate2 = b"TGCATGCATGCATGCA".to_vec();
        mate2.extend_from_slice(b"AGATCGGAAGAGC");
        let q2 = vec![b'I'; mate2.len()];
        let ((c1, cq1), (c2, cq2)) = trim_adapter_pe(&short_anchored, &q_short, &mate2, &q2);
        assert_eq!(c1, b"ACGTACGTACGTACGT");
        assert_eq!(cq1.len(), c1.len());
        assert_eq!(c2, b"TGCATGCATGCATGCA");
        assert_eq!(cq2.len(), c2.len());
    }

    // ------------------------------------------------------------------
    // M1A-01 (FB-AUD-007.2): FASTA empty-quality slice guard
    // ------------------------------------------------------------------

    #[test]
    fn test_trim_adapter_empty_qual_no_adapter_match() {
        // FASTA records carry no quality (`qual = &[]`). No adapter match
        // means cut_pos == seq.len(); the quality slice must stay empty
        // instead of panicking on `&qual[..cut_pos]`.
        let seq = b"ACGTACGTACGTACGTACGTACGTTTGCAACCGGTT";
        assert!(seq.len() >= 10);
        let (trimmed_s, trimmed_q) = trim_adapter(seq, &[]);
        assert_eq!(trimmed_s, &seq[..]);
        assert!(trimmed_q.is_empty(), "empty quality must stay empty");
    }

    #[test]
    fn test_trim_adapter_empty_qual_with_adapter_match() {
        // Adapter detected (cut_pos < seq.len()) with an empty quality track:
        // must return `&[]` for the quality slice without panicking.
        let mut seq = b"ACGTACGTACGT".to_vec();
        seq.extend_from_slice(b"AGATCGGAAGAGCACAC");
        let (trimmed_s, trimmed_q) = trim_adapter(&seq, &[]);
        assert_eq!(trimmed_s, b"ACGTACGTACGT");
        assert!(trimmed_q.is_empty(), "empty quality must stay empty");
    }

    #[test]
    fn test_trim_adapter_fastq_quality_byte_identical() {
        // Rollback guard for M1A-01: FASTQ trimming output must be
        // byte-identical when qual.len() == seq.len().
        let mut seq = b"ACGTACGTACGT".to_vec();
        seq.extend_from_slice(b"AGATCGGAAGAGCACAC");
        let qual: Vec<u8> = (0..seq.len()).map(|i| b'!' + (i % 40) as u8).collect();
        let (trimmed_s, trimmed_q) = trim_adapter(&seq, &qual);
        assert_eq!(trimmed_s, &seq[..12]);
        assert_eq!(trimmed_q, &qual[..12]);
        assert_eq!(trimmed_q.len(), trimmed_s.len());
    }

    #[test]
    fn test_fasta_ingest_no_panic_on_empty_quality() {
        // End-to-end FASTA ingest (M1A-01): needletail returns `None` quality
        // for FASTA records, which becomes `&[]` in the ingest loop. With
        // trimming enabled this previously panicked in `trim_adapter`; it
        // must now fail cleanly via the quality-length guard in
        // `trim_quality` (pairs discarded -> "No valid reads" error).
        let tmp = tempfile::tempdir().unwrap();
        let r1_path = tmp.path().join("reads1.fa");
        let r2_path = tmp.path().join("reads2.fa");
        write_fasta(&r1_path, 4, 200);
        write_fasta(&r2_path, 4, 200);

        let trimmed = ingest_reads_ext_with_seed(&r1_path, &r2_path, 1.0, 30, 20, true, true, 0);
        match trimmed {
            Ok(_) => panic!("FASTA pairs must be discarded when trimming requires qualities"),
            Err(e) => assert!(
                format!("{e:#}").contains("No valid reads survived"),
                "unexpected FASTA ingest error: {e:#}"
            ),
        }

        // With trimming and merging disabled, the same FASTA pairs ingest
        // cleanly (empty qualities flow through `merge_read_pair`'s
        // quality fallback) — no panic anywhere on the FASTA path.
        let (bank, stats) =
            ingest_reads_ext_with_seed(&r1_path, &r2_path, 1.0, 30, 20, false, false, 0).unwrap();
        assert_eq!(bank.pe_forward.len(), 4);
        assert_eq!(bank.pe_reverse.len(), 4);
        assert_eq!(stats.retained_read_pairs, 4);
    }

    fn write_fasta(path: &std::path::Path, n_reads: usize, len: usize) {
        let mut buf = String::new();
        for i in 0..n_reads {
            let seq: String = (0..len)
                .map(|j| {
                    let alphabet = [b'A', b'C', b'G', b'T'];
                    alphabet[(splitmix64(0xFA57_0000 + i as u64 * 131 + j as u64) % 4) as usize]
                        as char
                })
                .collect();
            buf.push_str(&format!(">read_{}\n{}\n", i, seq));
        }
        std::fs::write(path, buf).unwrap();
    }

    // ------------------------------------------------------------------
    // M1A-04 (FB-AUD-019.3): magic-byte gzip stream detection
    // ------------------------------------------------------------------

    fn fastq_records() -> Vec<(String, String)> {
        (0..4)
            .map(|i| {
                let seq: String = (0..150)
                    .map(|j| {
                        let alphabet = [b'A', b'C', b'G', b'T'];
                        alphabet[(splitmix64(0x6204_0000 + i as u64 * 977 + j as u64) % 4) as usize]
                            as char
                    })
                    .collect();
                (format!("read_{}", i), seq)
            })
            .collect()
    }

    fn write_fastq_plain(path: &std::path::Path) {
        let mut buf = String::new();
        for (name, seq) in fastq_records() {
            let qual = "I".repeat(seq.len());
            buf.push_str(&format!("@{}\n{}\n+\n{}\n", name, seq, qual));
        }
        std::fs::write(path, buf).unwrap();
    }

    fn write_fastq_gzip(path: &std::path::Path) {
        let mut plain = Vec::new();
        for (name, seq) in fastq_records() {
            let qual = "I".repeat(seq.len());
            plain.extend_from_slice(format!("@{}\n{}\n+\n{}\n", name, seq, qual).as_bytes());
        }
        let f = std::fs::File::create(path).unwrap();
        let mut gz = flate2::write::GzEncoder::new(f, flate2::Compression::fast());
        use std::io::Write as _;
        gz.write_all(&plain).unwrap();
        gz.finish().unwrap();
    }

    fn collect_read_seqs(reader: &mut dyn needletail::FastxReader) -> Vec<Vec<u8>> {
        let mut seqs = Vec::new();
        while let Some(rec) = reader.next() {
            seqs.push(rec.unwrap().seq().to_vec());
        }
        seqs
    }

    #[test]
    fn test_open_fastx_gzip_content_named_fq() {
        // (a) gzip stream named `sample.fq`: the extension does NOT say gzip,
        // the magic bytes do. Must decode the gzip stream transparently.
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join("sample.fq");
        write_fastq_gzip(&path);
        let mut reader = open_fastx(&path).unwrap();
        let seqs = collect_read_seqs(reader.as_mut());
        let expected: Vec<Vec<u8>> = fastq_records()
            .into_iter()
            .map(|(_, s)| s.into_bytes())
            .collect();
        assert_eq!(seqs, expected);
    }

    #[test]
    fn test_open_fastx_plain_content_named_fastq_gz() {
        // (b) plain FASTQ named `sample.fastq.gz`: the extension lies; the
        // content wins. Must be parsed as plain text, not gunzipped.
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join("sample.fastq.gz");
        write_fastq_plain(&path);
        let mut reader = open_fastx(&path).unwrap();
        let seqs = collect_read_seqs(reader.as_mut());
        let expected: Vec<Vec<u8>> = fastq_records()
            .into_iter()
            .map(|(_, s)| s.into_bytes())
            .collect();
        assert_eq!(seqs, expected);
    }

    #[test]
    fn test_open_fastx_standard_fastq_and_fastq_gz() {
        // (c) standard `.fastq` and `.fastq.gz` both decode the same reads.
        let tmp = tempfile::tempdir().unwrap();
        let plain_path = tmp.path().join("standard.fastq");
        let gz_path = tmp.path().join("standard.fastq.gz");
        write_fastq_plain(&plain_path);
        write_fastq_gzip(&gz_path);

        let mut plain_reader = open_fastx(&plain_path).unwrap();
        let plain_seqs = collect_read_seqs(plain_reader.as_mut());
        let mut gz_reader = open_fastx(&gz_path).unwrap();
        let gz_seqs = collect_read_seqs(gz_reader.as_mut());

        let expected: Vec<Vec<u8>> = fastq_records()
            .into_iter()
            .map(|(_, s)| s.into_bytes())
            .collect();
        assert_eq!(plain_seqs, expected);
        assert_eq!(gz_seqs, expected);
        assert_eq!(plain_seqs, gz_seqs);
    }

    #[test]
    fn test_open_fastx_empty_and_one_byte_files() {
        // (d) empty / 1-byte files: clean EOF or parse error, never a panic.
        let tmp = tempfile::tempdir().unwrap();

        let empty_path = tmp.path().join("empty.fastq");
        std::fs::write(&empty_path, b"").unwrap();
        match open_fastx(&empty_path) {
            Ok(mut reader) => {
                assert!(
                    reader.next().is_none(),
                    "empty file must yield zero records"
                );
            }
            Err(e) => {
                // Clean parse error is acceptable; a panic is not.
                assert!(!format!("{e:#}").is_empty());
            }
        }

        let one_byte_path = tmp.path().join("one.fastq");
        std::fs::write(&one_byte_path, b"@").unwrap();
        match open_fastx(&one_byte_path) {
            Ok(mut reader) => {
                // Either zero records or a record-level error on next();
                // both are clean. Consume to force any deferred error out.
                while let Some(rec) = reader.next() {
                    let _ = rec;
                }
            }
            Err(e) => {
                assert!(!format!("{e:#}").is_empty());
            }
        }
    }

    #[test]
    fn test_is_gzip_magic_helper() {
        assert!(is_gzip_magic(&[0x1f, 0x8b]));
        assert!(is_gzip_magic(&[0x1f, 0x8b, 0x08, 0x00]));
        assert!(!is_gzip_magic(&[0x1f]));
        assert!(!is_gzip_magic(&[]));
        assert!(!is_gzip_magic(&[0x1f, 0x8a]));
        assert!(!is_gzip_magic(b"@read_1\n"));
    }

    // ------------------------------------------------------------------
    // M1B-01 (FB-AUD-003.1 / 003.2): ambiguous-base merge & ingest guards
    // ------------------------------------------------------------------

    #[test]
    fn test_m1b01_merge_short_read_preserves_n_sentinel() {
        // Short reads (<= 512 bp) use the stack RC buffer in `merge_read_pair`.
        // (a) R1 ends with 30 'A's while R2 begins (in RC) with 30 'N's.
        //     Under the pre-fix `_ => b'A'` bug, RC(R2) became 'A'*30 and
        //     falsely merged with 0 mismatches! Now R2's 'N' stays `b'N'`
        //     and must NOT match 'A' (returns Unmerged).
        let mut r1 = b"CGTACGTACGTACGTACGTA".to_vec();
        r1.extend_from_slice(&[b'A'; 30]);
        let r2 = vec![b'N'; 50];
        let q1 = vec![b'I'; r1.len()];
        let q2 = vec![b'I'; r2.len()];
        assert_eq!(
            merge_read_pair(&r1, &q1, &r2, &q2, 15, 0.10),
            MergeResult::Unmerged,
            "ambiguous N in short R2 must never alias to A and trigger a false overlap merge"
        );

        // (b) Valid 40 bp overlap where R2 has an ambiguous 'N' in its
        //     non-overlapping suffix (i.e. 5' prefix of R2, which lands at the
        //     3' tail of RC(R2)): the merged sequence must preserve `b'N'`
        //     instead of fabricating `b'A'`.
        let alphabet = [b'A', b'C', b'G', b'T'];
        let frag: Vec<u8> = (0..120)
            .map(|i| alphabet[(splitmix64(0xB101_0001 + i as u64) % 4) as usize])
            .collect();
        let r1_ov = &frag[..80];
        let mut r2_ov = reverse_complement_ascii(&frag[40..120]);
        // Position 2 of R2 maps to position 77 of RC(R2) (outside the 40 bp overlap).
        r2_ov[2] = b'N';
        let q1_ov = vec![b'I'; r1_ov.len()];
        let q2_ov = vec![b'I'; r2_ov.len()];
        match merge_read_pair(r1_ov, &q1_ov, &r2_ov, &q2_ov, 15, 0.10) {
            MergeResult::Merged { seq, .. } => {
                assert_eq!(seq.len(), 120);
                assert_eq!(
                    seq[117], b'N',
                    "ambiguous R2 base in short-read stack RC buffer must stay 'N', never 'A'"
                );
            }
            MergeResult::Unmerged => panic!("valid 40 bp overlap should merge"),
        }
    }

    #[test]
    fn test_m1b01_ambiguous_mate_ingest_no_n_to_a_and_pe_lockstep() {
        // Production ingest must clean/split/drop ambiguous bases BEFORE 2-bit
        // packing (zero `N -> A` fabrication) while strictly maintaining
        // `pe_forward.len() == pe_reverse.len()` and exact mate alignment.
        let tmp = tempfile::tempdir().unwrap();
        let r1_path = tmp.path().join("ambig_1.fastq");
        let r2_path = tmp.path().join("ambig_2.fastq");

        // Pair 0: clean unmerged pair (no A's at all so any fabricated A stands out).
        let p0_r1 = "CGT".repeat(40); // 120 bp, zero 'A's
        let p0_r2 = "GCT".repeat(40); // 120 bp, zero 'A's

        // Pair 1: R1 has G(45) + N(20) + C(55) (zero 'A's, longest clean = C(55) >= 30);
        //         R2 is clean TGC(40). Must retain clean segment C(55) paired with R2,
        //         with ZERO 'A's fabricated from N(20).
        let p1_r1 = format!("{}{}{}", "G".repeat(45), "N".repeat(20), "C".repeat(55));
        let p1_r2 = "TGC".repeat(40);

        // Pair 2: R1 is heavily N-fragmented (no clean segment >= 30 bp),
        //         while R2 is clean 120 bp. The ENTIRE pair must be dropped
        //         together so pe_forward / pe_reverse indices never shift!
        let p2_r1 = "ACGTNNNNACGTNNNN".repeat(7); // max clean segment = 4 bp < 30
        let p2_r2 = "CTG".repeat(40);

        // Pair 3: overlapping pair with an ambiguous 'N' tail on R1 (pos 1)
        //         that merges and splits cleanly without N->A fabrication.
        let frag_chars: String = (0..180)
            .map(|i| match splitmix64(0xB101_0009 + i as u64) % 3 {
                0 => 'C',
                1 => 'G',
                _ => 'T',
            })
            .collect(); // zero 'A's in entire fragment!
        let mut p3_r1_bytes = frag_chars.as_bytes()[..120].to_vec();
        p3_r1_bytes[1] = b'N'; // classic cycle-2 N (not in overlap)
        let p3_r1 = String::from_utf8(p3_r1_bytes).unwrap();
        // RC of C/G/T contains C/G/A; construct p3_r2 cleanly from frag[60..180]
        let p3_r2_bytes = reverse_complement_ascii(&frag_chars.as_bytes()[60..180]);
        let p3_r2 = String::from_utf8(p3_r2_bytes).unwrap();

        // Pair 4: trailing clean unmerged pair — verifies mate indices did not
        //         shift after Pair 2 was dropped. (Uses non-complementary C/G/T
        //         motifs so R1 and RC(R2) do not accidentally overlap-merge.)
        let p4_r1 = "CCGTT".repeat(24);
        let p4_r2 = "CGGTT".repeat(24);

        let pairs = [
            ("pair0", p0_r1.as_str(), p0_r2.as_str()),
            ("pair1", p1_r1.as_str(), p1_r2.as_str()),
            ("pair2", p2_r1.as_str(), p2_r2.as_str()),
            ("pair3", p3_r1.as_str(), p3_r2.as_str()),
            ("pair4", p4_r1.as_str(), p4_r2.as_str()),
        ];

        let mut fq1 = String::new();
        let mut fq2 = String::new();
        for (name, s1, s2) in pairs {
            fq1.push_str(&format!("@{name}\n{s1}\n+\n{}\n", "I".repeat(s1.len())));
            fq2.push_str(&format!("@{name}\n{s2}\n+\n{}\n", "I".repeat(s2.len())));
        }
        std::fs::write(&r1_path, fq1).unwrap();
        std::fs::write(&r2_path, fq2).unwrap();

        let (bank, stats) =
            ingest_reads_ext_with_seed(&r1_path, &r2_path, 1.0, 30, 20, true, true, 0).unwrap();

        // Strict PE mate lockstep invariant
        assert_eq!(
            bank.pe_forward.len(),
            bank.pe_reverse.len(),
            "PE mate arenas must stay in strict lockstep"
        );
        // Pairs 0, 1, 4 survive as unmerged PE (Pair 2 dropped, Pair 3 merged).
        assert_eq!(bank.pe_forward.len(), 3);
        assert_eq!(bank.merged_reads.len(), 1);
        assert_eq!(stats.input_read_pairs, 5);
        assert_eq!(stats.retained_read_pairs, 4);

        // Verify exact mate pairing and ZERO N->A fabrications across all retained reads.
        assert_eq!(bank.pe_forward.extract_ascii(0), p0_r1.as_bytes());
        assert_eq!(bank.pe_reverse.extract_ascii(0), p0_r2.as_bytes());

        let retained_p1_r1 = bank.pe_forward.extract_ascii(1);
        assert_eq!(retained_p1_r1, "C".repeat(55).as_bytes());
        assert!(
            !retained_p1_r1.contains(&b'A'),
            "N(20) in pair1 R1 must never fabricate 'A' bases"
        );
        assert_eq!(bank.pe_reverse.extract_ascii(1), p1_r2.as_bytes());

        // Pair 4 must remain aligned at index 2 after Pair 2 was dropped.
        assert_eq!(bank.pe_forward.extract_ascii(2), p4_r1.as_bytes());
        assert_eq!(bank.pe_reverse.extract_ascii(2), p4_r2.as_bytes());

        // Merged Pair 3 must split off the cycle-2 'N' and contain zero 'A's.
        let merged_p3 = bank.merged_reads.extract_ascii(0);
        assert_eq!(merged_p3, &frag_chars.as_bytes()[2..]);
        assert!(
            !merged_p3.contains(&b'A'),
            "cycle-2 'N' in merged pair3 must never fabricate an 'A'"
        );
    }

    // ------------------------------------------------------------------
    // M1B-02 (FB-AUD-007.1): 5 Mb random-genome FP rate & PE ingest wiring
    // ------------------------------------------------------------------

    #[test]
    fn test_m1b02_5mb_random_genome_fp_rate_below_1e_6() {
        // Generate a 5 Mb random uniform synthetic genome and tile 150 bp reads
        // across it. Assert measured false-positive adapter trim rate < 1e-6
        // per read (retiring the pre-M1B ~887 false cuts / 5 Mb defect).
        const GENOME_LEN: usize = 5_000_000;
        const READ_LEN: usize = 150;
        const STEP: usize = 5; // 999,971 tiled 150 bp reads across 5 Mb

        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut genome = Vec::with_capacity(GENOME_LEN);
        let mut state: u64 = 0x5A0B_0002_CAFE_BEEF;
        for _ in 0..GENOME_LEN {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            genome.push(alphabet[((state >> 62) & 0b11) as usize]);
        }

        let qual = [b'I'; READ_LEN];
        let mut total_reads = 0usize;
        let mut false_cuts = 0usize;
        let mut pos = 0usize;
        while pos + READ_LEN <= GENOME_LEN {
            let read = &genome[pos..pos + READ_LEN];
            let (trimmed, _) = trim_adapter(read, &qual);
            if trimmed.len() < READ_LEN {
                false_cuts += 1;
            }
            total_reads += 1;
            pos += STEP;
        }

        // Also check PE trimming FP rate on 200,000 random uncorroborated pairs
        // drawn from the same 5 Mb genome (300 bp insert spacing).
        let mut pe_reads = 0usize;
        let mut pe_false_cuts = 0usize;
        let mut p = 0usize;
        while p + 450 <= GENOME_LEN && pe_reads < 200_000 {
            let r1 = &genome[p..p + READ_LEN];
            let r2 = &genome[p + 300..p + 300 + READ_LEN];
            let ((t1, _), (t2, _)) = trim_adapter_pe(r1, &qual, r2, &qual);
            if t1.len() < READ_LEN {
                pe_false_cuts += 1;
            }
            if t2.len() < READ_LEN {
                pe_false_cuts += 1;
            }
            pe_reads += 2;
            p += 50;
        }

        let se_fp_rate = false_cuts as f64 / total_reads as f64;
        let pe_fp_rate = pe_false_cuts as f64 / pe_reads as f64;
        assert!(
            total_reads >= 999_000,
            "expected ~1M tiled reads across 5 Mb genome, got {total_reads}"
        );
        assert!(
            se_fp_rate < 1e-6,
            "single-end adapter FP rate {se_fp_rate:.3e} ({false_cuts}/{total_reads}) >= 1e-6"
        );
        assert!(
            pe_fp_rate < 1e-6,
            "paired-end adapter FP rate {pe_fp_rate:.3e} ({pe_false_cuts}/{pe_reads}) >= 1e-6"
        );
    }

    #[test]
    fn test_m1b02_production_ingest_pe_readthrough_corroboration() {
        // Positive control for production ingest PE wiring (M1B-02):
        // A 137 bp insert sequenced with 150 bp reads carries a 13 bp TruSeq
        // read-through tail (`AGATCGGAAGAGC`) on BOTH mates. Single-end
        // `trim_adapter` rejects 13 bp (< 15 bp), so ONLY live `trim_adapter_pe`
        // wiring in `ingest_reads_ext_with_seed` trims both mates to 137 bp.
        let alphabet = [b'A', b'C', b'G', b'T'];
        let insert: Vec<u8> = (0..137)
            .map(|i| alphabet[(splitmix64(0xAD02_1234 + i as u64) % 4) as usize])
            .collect();
        let insert_rc = reverse_complement_ascii(&insert);
        let tail13 = b"AGATCGGAAGAGC";

        let mut r1 = insert.clone();
        r1.extend_from_slice(tail13);
        let mut r2 = insert_rc.clone();
        r2.extend_from_slice(tail13);
        let q = vec![b'I'; r1.len()];

        // Control: single-end `trim_adapter` leaves both 13 bp tails untouched.
        assert_eq!(trim_adapter(&r1, &q).0.len(), 150);
        assert_eq!(trim_adapter(&r2, &q).0.len(), 150);

        let tmp = tempfile::tempdir().unwrap();
        let r1_path = tmp.path().join("pe_rt_1.fastq");
        let r2_path = tmp.path().join("pe_rt_2.fastq");
        let q_str = "I".repeat(r1.len());
        std::fs::write(
            &r1_path,
            format!("@rt_pair\n{}\n+\n{}\n", String::from_utf8_lossy(&r1), q_str),
        )
        .unwrap();
        std::fs::write(
            &r2_path,
            format!("@rt_pair\n{}\n+\n{}\n", String::from_utf8_lossy(&r2), q_str),
        )
        .unwrap();

        // 1. With merge disabled, both retained mates must be trimmed to 137 bp.
        let (bank_unmerged, _) =
            ingest_reads_ext_with_seed(&r1_path, &r2_path, 1.0, 30, 20, true, false, 0).unwrap();
        assert_eq!(bank_unmerged.pe_forward.len(), 1);
        assert_eq!(bank_unmerged.pe_reverse.len(), 1);
        assert_eq!(
            bank_unmerged.pe_forward.extract_ascii(0),
            insert,
            "production ingest must trim corroborated 13 bp adapter tail from R1"
        );
        assert_eq!(
            bank_unmerged.pe_reverse.extract_ascii(0),
            insert_rc,
            "production ingest must trim corroborated 13 bp adapter tail from R2"
        );

        // 2. With merge enabled, the trimmed mates merge cleanly into the exact 137 bp insert.
        let (bank_merged, _) =
            ingest_reads_ext_with_seed(&r1_path, &r2_path, 1.0, 30, 20, true, true, 0).unwrap();
        assert_eq!(bank_merged.merged_reads.len(), 1);
        assert_eq!(
            bank_merged.merged_reads.extract_ascii(0),
            insert,
            "trimmed read-through pair must merge to the exact 137 bp insert"
        );
    }
}
