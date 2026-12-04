//! M3 Stage 2.5: end-to-end read error correction integration tests.
//!
//! These drive the production Stage 2.5 entry point
//! [`fastbact::ingest::corrector::maybe_correct_read_bank`] — the exact call
//! `main.rs` makes for `--read-correction` — on synthetic `ReadBank`s that
//! carry per-read ground truth, plus the `--read-correction` CLI surface:
//!
//! 1. Mode gates — `Off` never touches the bank; `Auto` bypasses at 30x
//!    (`LOW_COVERAGE_GATE`) and applies at 50x; `On` applies at 30x.
//! 2. Thread determinism — `-t 4` vs `-t 8` produce bit-identical `ReadBank`s
//!    and identical `CorrectionStats`.
//! 3. Multi-replicon retention — a 100x chromosome + 5x plasmid + 5x minority
//!    SNP: low-copy signal is retained verbatim while chromosome errors are
//!    repaired, under the production spectrum floor (10,000 trusted k-mers).
//! 4. CLI — `--read-correction off|auto|on` through the library parser and
//!    the real `fastBact` binary.
//!
//! Fixture model (every fixture is a pure function of its splitmix64 seeds,
//! so all quantitative assertions are pinned deterministically):
//! - Replicons are circular and reads are tiled at a fixed stride, so base
//!   coverage is exactly `READ_LEN / stride * replicates` x everywhere — no
//!   coverage taper at the molecule ends to explain away an unrepaired error.
//! - Injected substitution errors are *independent*: no two reads carry an
//!   error at the same genomic site, so every erroneous k-mer is a singleton
//!   and can never reach `t_solid`. (Three reads sharing one substitution
//!   would form a "solid" erroneous k-mer at the `t_solid = 3` floor — a
//!   systematic-error regime that the allele guard, not these tests, is about.)

use clap::Parser;
use fastbact::cli::{Cli, CorrectionModeArg};
use fastbact::common::bitseq::{reverse_complement_ascii, BitSeqArena, ReadBank};
use fastbact::common::kmer::RollingKmer;
use fastbact::common::sketch::splitmix64;
use fastbact::ingest::corrector::{
    build_exact_kmer_table, maybe_correct_read_bank, BypassReason, CorrectionConfig,
    CorrectionMode, CorrectionStats, ShardedKmerTable, DEFAULT_MAX_INCREMENTAL_BYTES,
};
use fastbact::ingest::estimator::{EstimatorConfidence, GenomeEstimate};
use sha2::{Digest, Sha256};
use std::collections::HashSet;
use std::ops::Range;
use std::process::Command;
use tempfile::tempdir;

/// Length of every synthetic read (bp).
const READ_LEN: usize = 150;
/// Correction k-mer used throughout (the `CorrectionConfig` default).
const K_CORR: usize = 23;
/// Floor on the fraction of injected errors an *applied* run must repair.
const MIN_RECALL: f64 = 0.95;

// ---------------------------------------------------------------------------
// Deterministic fixtures
// ---------------------------------------------------------------------------

/// Non-periodic random DNA; a pure function of `(len, seed)`. The seed is
/// mixed into every base rather than added to the base index, so neighbouring
/// seeds never yield shifted-identical sequences (which would silently make
/// two "distinct" replicons share every k-mer).
fn gen_dna(len: usize, seed: u64) -> Vec<u8> {
    const ALPHABET: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let key = splitmix64(seed);
    (0..len)
        .map(|i| ALPHABET[(splitmix64(key ^ i as u64) % 4) as usize])
        .collect()
}

/// Circular `len` bp slice of `genome` starting at `start` (wraps past the origin).
fn circular_slice(genome: &[u8], start: usize, len: usize) -> Vec<u8> {
    (0..len)
        .map(|j| genome[(start + j) % genome.len()])
        .collect()
}

/// Deterministic substitution to a *different* base: A -> C -> G -> T -> A.
fn alt_base(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// A `High`-confidence estimate, as the production estimator reports for a
/// clean, amply sequenced bacterial sample. Coverage fields are consistent
/// with the synthetic bank so nothing downstream is misled.
fn high_confidence_estimate(genome_size: u64, total_bases: u64) -> GenomeEstimate {
    let cov = total_bases as f64 / genome_size as f64;
    GenomeEstimate {
        genome_size,
        exact_read_pairs: (total_bases / (2 * READ_LEN as u64)) as usize,
        total_bases,
        median_read_len: READ_LEN,
        max_read_len: READ_LEN,
        estimated_cov: cov,
        subsample_factor: 1.0,
        kmers: vec![31, 51, 71, 91, 111],
        confidence: EstimatorConfidence::High,
        u_ge_1: genome_size,
        u_ge_2: genome_size,
        sample_kmer_depth: cov,
        raw_genome_size: genome_size,
        guard_triggered: false,
    }
}

/// Production configuration for `mode` — exactly what `main.rs` builds.
fn config(mode: CorrectionMode) -> CorrectionConfig {
    CorrectionConfig {
        mode,
        ..CorrectionConfig::default()
    }
}

/// `ReadBank` pool a synthetic read was pushed into.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Pool {
    Merged,
    Forward,
    Reverse,
}

fn arena_of(bank: &ReadBank, pool: Pool) -> &BitSeqArena {
    match pool {
        Pool::Merged => &bank.merged_reads,
        Pool::Forward => &bank.pe_forward,
        Pool::Reverse => &bank.pe_reverse,
    }
}

/// Where a synthetic read was sequenced from, used to map read positions to
/// genomic sites (modulo the molecule length) so injected errors can be kept
/// unique per site.
#[derive(Clone, Copy, Debug)]
struct Origin {
    /// Forward reads: coordinate of read position 0. Reverse reads: the
    /// coordinate just past the read's last base (position `p` is site
    /// `start - 1 - p`).
    start: usize,
    /// Length of the source molecule.
    len: usize,
    reverse: bool,
}

impl Origin {
    fn site(&self, p: usize) -> usize {
        let raw = if self.reverse {
            self.start + self.len - 1 - p
        } else {
            self.start + p
        };
        raw % self.len
    }
}

/// Deterministic substitution-error pattern injected into a synthetic read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ErrorPattern {
    /// Error-free read.
    None,
    /// One isolated interior substitution (>= 10 bp from either end).
    Interior,
    /// One substitution within the first 5 bases of the read.
    Start,
    /// One substitution within the last 5 bases of the read.
    End,
    /// Two interior substitutions 6 bp apart (no error-free k-mer spans both).
    Pair,
}

impl ErrorPattern {
    /// Cycles through the patterns by read index: one read in five is error-free.
    fn for_read(idx: usize) -> Self {
        match idx % 5 {
            0 => ErrorPattern::None,
            1 => ErrorPattern::Interior,
            2 => ErrorPattern::Start,
            3 => ErrorPattern::End,
            _ => ErrorPattern::Pair,
        }
    }
}

/// A synthetic read set: the input `ReadBank` plus, per read, the error-free
/// ground truth and the injected error positions.
struct SyntheticReads {
    bank: ReadBank,
    locations: Vec<(Pool, u32)>,
    truths: Vec<Vec<u8>>,
    injected: Vec<Vec<usize>>,
    /// Genomic sites of the error-carrying molecule that already carry an
    /// injected error in some other read.
    used_sites: HashSet<usize>,
}

impl SyntheticReads {
    fn new() -> Self {
        Self {
            bank: ReadBank::new(),
            locations: Vec::new(),
            truths: Vec::new(),
            injected: Vec::new(),
            used_sites: HashSet::new(),
        }
    }

    fn len(&self) -> usize {
        self.truths.len()
    }

    fn arena_mut(&mut self, pool: Pool) -> &mut BitSeqArena {
        match pool {
            Pool::Merged => &mut self.bank.merged_reads,
            Pool::Forward => &mut self.bank.pe_forward,
            Pool::Reverse => &mut self.bank.pe_reverse,
        }
    }

    /// Forbids errors on every site in `range` (e.g. around a locus whose
    /// k-mer depth must stay exact).
    fn reserve_sites(&mut self, range: Range<usize>) {
        self.used_sites.extend(range);
    }

    /// Claims the genomic site of read position `p`; `false` if another read
    /// already carries an error there.
    fn claim(&mut self, origin: Origin, p: usize) -> bool {
        self.used_sites.insert(origin.site(p))
    }

    /// Deterministically claims a free read position in `range`: starts at a
    /// hashed offset and advances until the site is unmutated.
    fn take_free_site(&mut self, origin: Origin, range: Range<usize>, salt: u64) -> Option<usize> {
        let width = range.end - range.start;
        let base = (splitmix64(0xE11A_0000 + self.len() as u64 + salt) as usize) % width;
        (0..width)
            .map(|d| range.start + (base + d) % width)
            .find(|&p| self.claim(origin, p))
    }

    /// Picks the read positions to corrupt with `pattern`, never reusing a
    /// genomic site across reads. Returns an empty list if the pattern's
    /// range is exhausted.
    fn allocate_sites(&mut self, pattern: ErrorPattern, origin: Origin) -> Vec<usize> {
        match pattern {
            ErrorPattern::None => Vec::new(),
            ErrorPattern::Start => self.take_free_site(origin, 0..5, 0).into_iter().collect(),
            ErrorPattern::End => self
                .take_free_site(origin, READ_LEN - 5..READ_LEN, 1)
                .into_iter()
                .collect(),
            ErrorPattern::Interior => self
                .take_free_site(origin, 10..READ_LEN - 10, 2)
                .into_iter()
                .collect(),
            ErrorPattern::Pair => {
                // Both errors must land on free sites, so the first position
                // drives the search and the second (6 bp on) is claimed with it.
                let range = 15..100;
                let width = range.end - range.start;
                let base = (splitmix64(0xE11A_0000 + self.len() as u64) as usize) % width;
                let mut positions = Vec::new();
                for d in 0..width {
                    let p = range.start + (base + d) % width;
                    if self.used_sites.contains(&origin.site(p))
                        || self.used_sites.contains(&origin.site(p + 6))
                    {
                        continue;
                    }
                    self.claim(origin, p);
                    self.claim(origin, p + 6);
                    positions = vec![p, p + 6];
                    break;
                }
                positions
            }
        }
    }

    /// Pushes a read whose error-free sequence is `truth`, sequenced from
    /// `origin`, after injecting `pattern`.
    fn push(&mut self, pool: Pool, truth: &[u8], pattern: ErrorPattern, origin: Origin) {
        let positions = self.allocate_sites(pattern, origin);
        let mut observed = truth.to_vec();
        for &p in &positions {
            observed[p] = alt_base(observed[p]);
        }
        let id = self.arena_mut(pool).push_seq(&observed);
        self.locations.push((pool, id));
        self.truths.push(truth.to_vec());
        self.injected.push(positions);
    }

    /// Tiles the circular `genome` with `READ_LEN` bp reads every `stride` bp,
    /// `replicates` times (base coverage = `READ_LEN / stride * replicates` x).
    /// With `errors`, reads cycle through the [`ErrorPattern`]s; otherwise
    /// they are error-free.
    fn tile(&mut self, pool: Pool, genome: &[u8], stride: usize, replicates: usize, errors: bool) {
        for _ in 0..replicates {
            for offset in (0..genome.len()).step_by(stride) {
                let truth = circular_slice(genome, offset, READ_LEN);
                let pattern = if errors {
                    ErrorPattern::for_read(self.len())
                } else {
                    ErrorPattern::None
                };
                self.push(
                    pool,
                    &truth,
                    pattern,
                    Origin {
                        start: offset,
                        len: genome.len(),
                        reverse: false,
                    },
                );
            }
        }
    }

    /// Tiles the circular `genome` with unmerged PE pairs (350 bp inserts,
    /// every `stride` bp): R1 forward into `pe_forward`, R2 reverse-complemented
    /// into `pe_reverse`. Both mates carry errors.
    fn tile_pe(&mut self, genome: &[u8], stride: usize) {
        const INSERT: usize = 350;
        for offset in (0..genome.len()).step_by(stride) {
            let r1 = circular_slice(genome, offset, READ_LEN);
            let r2 = reverse_complement_ascii(&circular_slice(
                genome,
                offset + INSERT - READ_LEN,
                READ_LEN,
            ));
            self.push(
                Pool::Forward,
                &r1,
                ErrorPattern::for_read(self.len()),
                Origin {
                    start: offset,
                    len: genome.len(),
                    reverse: false,
                },
            );
            self.push(
                Pool::Reverse,
                &r2,
                ErrorPattern::for_read(self.len()),
                Origin {
                    start: offset + INSERT,
                    len: genome.len(),
                    reverse: true,
                },
            );
        }
    }

    /// Extracts read `idx` from `bank` (the input bank or a corrected copy).
    fn read_in(&self, bank: &ReadBank, idx: usize) -> Vec<u8> {
        let (pool, id) = self.locations[idx];
        arena_of(bank, pool).extract_ascii(id)
    }
}

// ---------------------------------------------------------------------------
// Stage 2.5 driver and assertions
// ---------------------------------------------------------------------------

/// Runs Stage 2.5 exactly as `main.rs` does, inside a private rayon pool of
/// `threads` threads (the `-t` setting).
fn stage_2_5(
    bank: ReadBank,
    mode: CorrectionMode,
    estimate: &GenomeEstimate,
    effective_g: u64,
    threads: usize,
) -> (ReadBank, CorrectionStats) {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("rayon thread pool must build");
    pool.install(|| maybe_correct_read_bank(bank, mode, estimate, effective_g, &config(mode)))
}

/// Per-base reconciliation of a corrected bank against ground truth.
#[derive(Debug, Default)]
struct Reconciliation {
    /// Substitutions injected into the input bank.
    injected: usize,
    /// Injected errors restored to the truth.
    repaired: usize,
    /// Error-free bases changed by the corrector (false edits).
    spurious: usize,
    /// Bases that differ between input and output.
    changed: usize,
    /// Reads that carry at least one injected error.
    reads_with_errors: usize,
    /// Reads that differ between input and output.
    reads_changed: usize,
}

fn reconcile(reads: &SyntheticReads, corrected: &ReadBank) -> Reconciliation {
    let mut r = Reconciliation::default();
    for idx in 0..reads.len() {
        let truth = &reads.truths[idx];
        let before = reads.read_in(&reads.bank, idx);
        let after = reads.read_in(corrected, idx);
        assert_eq!(
            after.len(),
            truth.len(),
            "read {} length must be preserved",
            idx
        );

        if !reads.injected[idx].is_empty() {
            r.reads_with_errors += 1;
        }
        let mut read_changed = false;
        for p in 0..truth.len() {
            let was_error = before[p] != truth[p];
            let is_error = after[p] != truth[p];
            if after[p] != before[p] {
                r.changed += 1;
                read_changed = true;
            }
            if was_error {
                r.injected += 1;
                if !is_error {
                    r.repaired += 1;
                }
            } else if is_error {
                r.spurious += 1;
                eprintln!(
                    "false edit: read {} position {} truth={} before={} after={} injected={:?}",
                    idx,
                    p,
                    truth[p] as char,
                    before[p] as char,
                    after[p] as char,
                    reads.injected[idx]
                );
            }
        }
        if read_changed {
            r.reads_changed += 1;
        }
    }
    r
}

/// Asserts the invariants of an *applied* correction run: the reported stats
/// match the actual bank mutation, no error-free base is ever edited, and at
/// least `MIN_RECALL` of the injected errors are repaired.
fn assert_applied(
    reads: &SyntheticReads,
    corrected: &ReadBank,
    stats: &CorrectionStats,
) -> Reconciliation {
    assert_eq!(stats.bypass_reason, None, "correction must be applied");
    assert_eq!(stats.reads_total, reads.bank.total_reads());
    let r = reconcile(reads, corrected);
    eprintln!(
        "[stage 2.5] applied: {} reads, {} modified, {} bases modified, t_solid={}, \
         trusted_kmers={}, injected={} errors in {} reads, repaired={} (recall {:.4}), \
         spurious={}, abstained(ambiguous/allele_guard/edit_budget)={}/{}/{}",
        stats.reads_total,
        stats.reads_modified,
        stats.bases_modified,
        stats.t_solid,
        stats.trusted_kmers,
        r.injected,
        r.reads_with_errors,
        r.repaired,
        r.repaired as f64 / r.injected.max(1) as f64,
        r.spurious,
        stats.abstained_ambiguous,
        stats.abstained_allele_guard,
        stats.abstained_edit_budget,
    );
    assert_eq!(
        stats.bases_modified, r.changed,
        "bases_modified must equal the bases actually changed"
    );
    assert_eq!(
        stats.reads_modified, r.reads_changed,
        "reads_modified must equal the reads actually changed"
    );
    assert_eq!(
        r.spurious, 0,
        "no error-free base may be edited ({} false edits)",
        r.spurious
    );
    assert!(
        r.reads_changed <= r.reads_with_errors,
        "only error-carrying reads may be modified"
    );
    assert!(
        r.repaired as f64 / r.injected.max(1) as f64 >= MIN_RECALL,
        "recall is below {MIN_RECALL} ({}/{} repaired)",
        r.repaired,
        r.injected
    );
    r
}

/// Asserts the invariants of a *bypassed* run: the reason is reported, nothing
/// is counted as modified, and the bank comes back 100% unmodified.
fn assert_bypassed(
    input: &ReadBank,
    output: &ReadBank,
    stats: &CorrectionStats,
    reason: BypassReason,
) {
    assert_eq!(stats.bypass_reason, Some(reason));
    assert_eq!(stats.reads_total, input.total_reads());
    assert_eq!(stats.reads_modified, 0);
    assert_eq!(stats.bases_modified, 0);
    assert_eq!(
        output, input,
        "a bypassed run must return the ReadBank 100% unmodified"
    );
}

/// SHA-256 over the raw 2-bit words, offsets and lengths of all three arenas:
/// a bit-level identity for a `ReadBank` (padding bits included).
fn fingerprint(bank: &ReadBank) -> String {
    fn absorb(h: &mut Sha256, arena: &BitSeqArena) {
        for word in &arena.data {
            h.update(word.to_le_bytes());
        }
        for offset in &arena.offsets {
            h.update(offset.to_le_bytes());
        }
        for len in &arena.lengths {
            h.update(len.to_le_bytes());
        }
    }
    let mut h = Sha256::new();
    absorb(&mut h, &bank.merged_reads);
    absorb(&mut h, &bank.pe_forward);
    absorb(&mut h, &bank.pe_reverse);
    h.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

/// Exact count of the canonical `K_CORR`-mer starting at `seq[0]`.
fn kmer_count(table: &ShardedKmerTable, seq: &[u8]) -> u16 {
    let (canon, _) = RollingKmer::<u64>::from_ascii(&seq[..K_CORR]).canonical();
    table.get(canon)
}

// ---------------------------------------------------------------------------
// 1. Mode gates: Off / Auto (30x bypass vs 50x apply) / On (30x apply)
// ---------------------------------------------------------------------------

#[test]
fn test_mode_gates_off_auto_30x_bypass_50x_apply_on_30x_apply() {
    let genome = gen_dna(20_000, 0x3000_0001);
    let g = genome.len() as u64;
    let gate = CorrectionConfig::default().min_cov_gate;

    // 30x = one read every 5 bp; 50x = one read every 3 bp. Both carry errors,
    // so an applied run has something to repair.
    let mut low = SyntheticReads::new();
    low.tile(Pool::Merged, &genome, 5, 1, true);
    let mut high = SyntheticReads::new();
    high.tile(Pool::Merged, &genome, 3, 1, true);
    let (cov_low, cov_high) = (
        low.bank.total_bases() as f64 / g as f64,
        high.bank.total_bases() as f64 / g as f64,
    );
    assert!(
        (29.0..31.0).contains(&cov_low),
        "30x fixture is {cov_low:.2}x"
    );
    assert!(
        (49.0..51.0).contains(&cov_high),
        "50x fixture is {cov_high:.2}x"
    );
    assert!(
        cov_low < gate && cov_high >= gate,
        "fixtures must straddle the Auto gate ({gate}x)"
    );
    let (est_low, est_high) = (
        high_confidence_estimate(g, low.bank.total_bases() as u64),
        high_confidence_estimate(g, high.bank.total_bases() as u64),
    );

    // Off: zero overhead, bank returned untouched — regardless of coverage.
    let (out, stats) = stage_2_5(high.bank.clone(), CorrectionMode::Off, &est_high, g, 4);
    assert_bypassed(&high.bank, &out, &stats, BypassReason::OffMode);

    // Auto at 30x: below min_cov_gate -> bypass, bank untouched.
    let (out, stats) = stage_2_5(low.bank.clone(), CorrectionMode::Auto, &est_low, g, 4);
    assert_bypassed(&low.bank, &out, &stats, BypassReason::LowCoverageGate);

    // Auto at 50x: gate passes -> correction applied and reported truthfully.
    let (out, stats) = stage_2_5(high.bank.clone(), CorrectionMode::Auto, &est_high, g, 4);
    let r = assert_applied(&high, &out, &stats);
    assert!(r.repaired > 0, "50x Auto run must repair injected errors");

    // On at 30x: the coverage gate is bypassed -> correction applied.
    let (out, stats) = stage_2_5(low.bank.clone(), CorrectionMode::On, &est_low, g, 4);
    let r_on = assert_applied(&low, &out, &stats);
    assert!(r_on.repaired > 0, "30x On run must repair injected errors");

    // On still honours a LowCoverageWarning estimate (that is its purpose) ...
    let mut est_warn = est_low.clone();
    est_warn.confidence = EstimatorConfidence::LowCoverageWarning;
    let (out, stats) = stage_2_5(low.bank.clone(), CorrectionMode::On, &est_warn, g, 4);
    assert_applied(&low, &out, &stats);

    // ... but never an Unreliable one.
    let mut est_unreliable = est_low.clone();
    est_unreliable.confidence = EstimatorConfidence::Unreliable;
    let (out, stats) = stage_2_5(low.bank.clone(), CorrectionMode::On, &est_unreliable, g, 4);
    assert_bypassed(&low.bank, &out, &stats, BypassReason::UnreliableConfidence);
}

// ---------------------------------------------------------------------------
// 2. -t 4 vs -t 8 bit-identical ReadBank determinism
// ---------------------------------------------------------------------------

#[test]
fn test_t4_vs_t8_bit_identical_readbank() {
    let genome = gen_dna(20_000, 0x3000_0002);
    let g = genome.len() as u64;

    // 25x merged + 25x unmerged PE = 50x: every arena carries reads, every
    // arena carries errors, and Auto passes the coverage gate.
    let mut reads = SyntheticReads::new();
    reads.tile(Pool::Merged, &genome, 6, 1, true);
    reads.tile_pe(&genome, 12);
    let cov = reads.bank.total_bases() as f64 / g as f64;
    assert!(
        (49.0..51.0).contains(&cov),
        "fixture is {cov:.2}x, expected 50x"
    );
    let estimate = high_confidence_estimate(g, reads.bank.total_bases() as u64);

    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("rayon thread pool must build");
        let bank = reads.bank.clone();
        pool.install(|| {
            let actual = rayon::current_num_threads();
            let (bank, stats) = maybe_correct_read_bank(
                bank,
                CorrectionMode::Auto,
                &estimate,
                g,
                &config(CorrectionMode::Auto),
            );
            (bank, stats, actual)
        })
    };

    let (bank_t4, stats_t4, threads_t4) = run(4);
    let (bank_t8, stats_t8, threads_t8) = run(8);
    assert_eq!(
        (threads_t4, threads_t8),
        (4, 8),
        "the pools must really be -t 4 and -t 8"
    );

    // Liveness: both runs applied, and each arena was actually corrected.
    let r_t4 = assert_applied(&reads, &bank_t4, &stats_t4);
    let r_t8 = assert_applied(&reads, &bank_t8, &stats_t8);
    assert!(stats_t4.reads_modified > 0);
    for pool in [Pool::Merged, Pool::Forward, Pool::Reverse] {
        assert_ne!(
            arena_of(&bank_t4, pool),
            arena_of(&reads.bank, pool),
            "{pool:?} arena must contain corrected reads"
        );
    }

    // Determinism: identical stats and a bit-identical ReadBank.
    assert_eq!(stats_t4, stats_t8, "-t 4 and -t 8 stats must be identical");
    assert_eq!(
        r_t4.changed, r_t8.changed,
        "-t 4 and -t 8 must change the same number of bases"
    );
    assert_eq!(
        bank_t4, bank_t8,
        "-t 4 and -t 8 ReadBanks must be bit-identical"
    );
    let (fp_t4, fp_t8) = (fingerprint(&bank_t4), fingerprint(&bank_t8));
    eprintln!(
        "[stage 2.5] ReadBank sha256: -t 4 = {fp_t4} | -t 8 = {fp_t8} | input = {}",
        fingerprint(&reads.bank)
    );
    assert_eq!(
        fp_t4, fp_t8,
        "-t 4 and -t 8 ReadBank fingerprints must match"
    );
    assert_ne!(
        fp_t4,
        fingerprint(&reads.bank),
        "correction must have changed the bank (otherwise the comparison is vacuous)"
    );

    // Repeatability: a second independent -t 8 run reproduces the same bank.
    let (bank_t8_again, stats_t8_again, _) = run(8);
    assert_eq!(stats_t8_again, stats_t8, "-t 8 must be repeatable");
    assert_eq!(bank_t8_again, bank_t8, "-t 8 must be repeatable");
}

// ---------------------------------------------------------------------------
// 3. Multi-replicon retention: 100x chromosome + 5x plasmid + 5x minority SNP
// ---------------------------------------------------------------------------

#[test]
fn test_multi_replicon_retention_100x_chrom_5x_plasmid_5x_minority_snp() {
    const HOMOLOG_START: usize = 10_000;
    const HOMOLOG_LEN: usize = 300;
    const SNP_OFFSET: usize = 100;
    const MINORITY_COPIES: usize = 5;

    let chrom = gen_dna(20_000, 0x3000_0003);
    let plasmid = gen_dna(5_000, 0x3000_0004);

    // A 300 bp homologous locus inside the chromosome; the minority haplotype
    // differs from the majority by a single SNP at offset 100.
    let mut minority = circular_slice(&chrom, HOMOLOG_START, HOMOLOG_LEN);
    assert_ne!(minority[SNP_OFFSET], alt_base(minority[SNP_OFFSET]));
    minority[SNP_OFFSET] = alt_base(minority[SNP_OFFSET]);

    let mut reads = SyntheticReads::new();
    // Keep every k-mer that spans the SNP free of sequencing noise, so the
    // minority allele sits at exactly MINORITY_COPIES in the k-mer spectrum.
    let snp_site = HOMOLOG_START + SNP_OFFSET;
    reads.reserve_sites(snp_site - (K_CORR - 1)..snp_site + K_CORR);

    // 100x chromosome (one read every 3 bp, two replicates), 80% of reads
    // carry substitution errors.
    let chrom_first = reads.len();
    reads.tile(Pool::Merged, &chrom, 3, 2, true);
    let chrom_last = reads.len();
    let chrom_cov = (chrom_last - chrom_first) as f64 * READ_LEN as f64 / chrom.len() as f64;
    assert!(
        (99.0..101.0).contains(&chrom_cov),
        "chromosome is {chrom_cov:.2}x, expected 100x"
    );

    // 5x plasmid (one read every 30 bp), error-free.
    let plasmid_first = reads.len();
    reads.tile(Pool::Merged, &plasmid, 30, 1, false);
    let plasmid_last = reads.len();
    let plasmid_cov =
        (plasmid_last - plasmid_first) as f64 * READ_LEN as f64 / plasmid.len() as f64;
    assert!(
        (4.5..5.5).contains(&plasmid_cov),
        "plasmid is {plasmid_cov:.2}x, expected 5x"
    );

    // 5x minority SNP: five error-free reads from the minority haplotype, all
    // spanning the SNP.
    let minority_first = reads.len();
    for i in 0..MINORITY_COPIES {
        let start = 25 + i * 5;
        reads.push(
            Pool::Merged,
            &minority[start..start + READ_LEN],
            ErrorPattern::None,
            Origin {
                start: HOMOLOG_START + start,
                len: chrom.len(),
                reverse: false,
            },
        );
    }
    let minority_last = reads.len();
    assert_eq!(minority_last - minority_first, MINORITY_COPIES);

    let effective_g = (chrom.len() + plasmid.len()) as u64;
    let estimate = high_confidence_estimate(effective_g, reads.bank.total_bases() as u64);
    let cfg = config(CorrectionMode::Auto);

    // Production defaults throughout (spectrum floor = 10,000 trusted k-mers).
    let (out, stats) = maybe_correct_read_bank(
        reads.bank.clone(),
        CorrectionMode::Auto,
        &estimate,
        effective_g,
        &cfg,
    );
    assert_applied(&reads, &out, &stats);
    assert!(
        stats.trusted_kmers >= cfg.min_trusted_kmers_gate,
        "fixture must clear the production spectrum floor without help"
    );

    // Retention: every 5x plasmid read and every 5x minority-SNP read comes
    // back bit-identical to its truth.
    for (label, first, last) in [
        ("5x plasmid", plasmid_first, plasmid_last),
        ("5x minority-SNP", minority_first, minority_last),
    ] {
        for idx in first..last {
            assert_eq!(
                reads.read_in(&out, idx),
                reads.truths[idx],
                "{label} read {} must be retained unmodified",
                idx
            );
        }
    }

    // Liveness of the retention check: the SNP position was examined and the
    // corrector *abstained* (allele guard) rather than collapsing it to the
    // majority base — once per minority read at minimum.
    assert!(
        stats.abstained_allele_guard >= MINORITY_COPIES,
        "each minority-SNP read must trigger the allele guard at the SNP (got {})",
        stats.abstained_allele_guard
    );

    // Non-vacuity: in the exact k-mer table over this very bank, chromosome
    // k-mers are trusted while the plasmid and the minority allele are
    // genuinely below t_solid — i.e. the corrector had every opportunity to
    // discard them and did not.
    let (table, ..) = build_exact_kmer_table(
        &reads.bank,
        cfg.k_corr,
        estimate.u_ge_1,
        DEFAULT_MAX_INCREMENTAL_BYTES,
    )
    .expect("exact k-mer table must build on the fixture");
    let t_solid = stats.t_solid;
    assert!(
        t_solid > 5,
        "t_solid={} leaves the 5x signal untested",
        t_solid
    );
    let snp_kmer_start = SNP_OFFSET + 1 - K_CORR; // first k-mer that spans the SNP
    let chrom_count = kmer_count(&table, &chrom[5_000..]);
    let plasmid_count = kmer_count(&table, &plasmid[1_000..]);
    let minority_count = kmer_count(&table, &minority[snp_kmer_start..]);
    let majority_count = kmer_count(&table, &chrom[HOMOLOG_START + snp_kmer_start..]);
    eprintln!(
        "[stage 2.5] k-mer counts at t_solid={t_solid}: chromosome={chrom_count}, \
         plasmid={plasmid_count}, minority SNP={minority_count}, majority={majority_count}"
    );
    assert!(chrom_count >= t_solid, "chromosome k-mers must be trusted");
    assert!(majority_count >= t_solid, "majority allele must be trusted");
    assert_eq!(
        minority_count, MINORITY_COPIES as u16,
        "minority-SNP k-mers must be exactly 5x"
    );
    assert!(
        plasmid_count < t_solid && minority_count < t_solid,
        "plasmid and minority k-mers must sit below t_solid"
    );
}

// ---------------------------------------------------------------------------
// 4. CLI: --read-correction off|auto|on
// ---------------------------------------------------------------------------

#[test]
fn test_cli_read_correction_parses_off_auto_on() {
    let required = ["fastBact", "-1", "r1.fq.gz", "-2", "r2.fq.gz"];
    let parse =
        |extra: &[&str]| Cli::try_parse_from(required.iter().copied().chain(extra.iter().copied()));

    // Omitting the flag keeps correction off (zero-overhead default).
    let cli = parse(&[]).expect("minimal invocation must parse");
    assert_eq!(cli.read_correction, CorrectionModeArg::Off);

    // All three values parse, in both the space-separated and `=` forms, and
    // convert to the `CorrectionMode` that `main.rs` feeds Stage 2.5.
    for (text, arg, mode) in [
        ("off", CorrectionModeArg::Off, CorrectionMode::Off),
        ("auto", CorrectionModeArg::Auto, CorrectionMode::Auto),
        ("on", CorrectionModeArg::On, CorrectionMode::On),
    ] {
        let cli = parse(&["--read-correction", text])
            .unwrap_or_else(|e| panic!("--read-correction {text} must parse: {e}"));
        assert_eq!(cli.read_correction, arg);
        assert_eq!(CorrectionMode::from(cli.read_correction), mode);

        let joined = format!("--read-correction={text}");
        let cli = parse(&[joined.as_str()]).unwrap_or_else(|e| panic!("{joined} must parse: {e}"));
        assert_eq!(cli.read_correction, arg);
    }

    // Nothing else is accepted.
    for bad in ["sometimes", "1", "true", "", "OFF "] {
        assert!(
            parse(&["--read-correction", bad]).is_err(),
            "--read-correction {bad:?} must be rejected"
        );
    }
}

/// Runs the real `fastBact` binary on dummy (nonexistent) read paths with the
/// given extra arguments, returning `(exit_code, stdout + stderr)`.
fn run_fastbact(extra: &[&str]) -> (i32, String) {
    let tmp = tempdir().unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_fastBact"))
        .arg("-1")
        .arg(tmp.path().join("dummy_R1.fastq"))
        .arg("-2")
        .arg(tmp.path().join("dummy_R2.fastq"))
        .arg("-o")
        .arg(tmp.path().join("out"))
        .args(extra)
        .env("RUST_LOG", "error")
        .output()
        .expect("failed to spawn fastBact binary");
    let combined = format!(
        "{}{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    (output.status.code().unwrap_or(-1), combined)
}

#[test]
fn test_cli_binary_accepts_off_auto_on_and_rejects_invalid() {
    // Valid modes pass argument parsing and proceed to Stage 1, which fails on
    // the dummy read paths with a *file* error — never a usage error.
    for mode in ["off", "auto", "on"] {
        let (code, output) = run_fastbact(&["--read-correction", mode]);
        assert_ne!(
            code, 0,
            "--read-correction {mode}: dummy paths must fail the run"
        );
        assert!(
            output.contains("Failed to open file") || output.contains("No such file"),
            "--read-correction {mode} must reach Stage 1 (file-open failure), got: {output}"
        );
        assert!(
            !output.contains("invalid value") && !output.contains("usage:"),
            "--read-correction {mode} must not be a CLI error, got: {output}"
        );
    }

    // An unknown mode is rejected by the parser before Stage 1 with a usage
    // error (exit code 2) that names the flag — no panic, no Stage 1 output.
    let (code, output) = run_fastbact(&["--read-correction", "sometimes"]);
    assert_eq!(
        code, 2,
        "invalid --read-correction must exit with clap's code 2"
    );
    assert!(
        output.contains("--read-correction") && output.contains("invalid value"),
        "rejection must name --read-correction and the problem, got: {output}"
    );
    assert!(
        output.contains("off") && output.contains("auto") && output.contains("on"),
        "rejection must list the possible values, got: {output}"
    );
    assert!(
        !output.contains("panicked") && !output.contains("Stage 1"),
        "rejection must happen cleanly before Stage 1, got: {output}"
    );
}
