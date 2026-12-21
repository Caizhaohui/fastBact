//! Post-assembly curation and FASTA/GFA writer.
//!
//! - Flags strictly isolated graph cycles (`node.is_circular` with zero
//!   external edges) as circular contigs; bare cycles are never truncated
//!   (M1B-05, `FB-AUD-002.1`/`002.2`/`002.3`), and formats FASTA headers.
//! - Filters contigs by minimum length and coverage, and discards homopolymer artifacts.
//! - Deduplicates circular contigs strictly by canonical rotated/RC sequence
//!   equivalence (M1B-03, `FB-AUD-001.1`), never by length proximity.
//! - Writes `contigs.fa` and GFA v1.0 `assembly_graph.gfa`.

use crate::graph::cdbg::{CdbgGraph, DirUnitigId, UnitigNode};
use anyhow::{bail, Context, Result};
use std::collections::BTreeSet;
use std::fs::{create_dir_all, File, OpenOptions};
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};

/// Minimum rotated-sequence identity for circular contig deduplication
/// (M1B-03, `FB-AUD-001.1`): distinct co-occurring plasmids of similar
/// length must survive; rotated/RC re-emissions of one replicon must not.
const CIRCULAR_DEDUP_IDENTITY: f64 = 0.99;

/// Final assembled and curated contig record.
#[derive(Clone, Debug, PartialEq)]
pub struct AssembledContig {
    pub id: usize,
    pub node_id: u32,
    pub name: String,
    pub seq: Vec<u8>,
    pub len: usize,
    pub cov: f32,
    pub is_circular: bool,
}

/// `true` when `node` is an isolated graph cycle: marked circular and every
/// incident edge (both strands) is a self-loop, i.e. the replicon has zero
/// external neighbors.
///
/// M1B-05 (`FB-AUD-002.1`): circularity derives strictly from this isolated
/// cycle topology. The former heuristic 25–130 bp terminal-overlap flag and
/// its truncation are removed — a terminal direct repeat (e.g. the
/// `NC_003923.1:434,819–435,991` 1,173 bp `R(53)+X(1,067)+R'(53)` contig)
/// is not a circle, and a bare periodic cycle (`10 × 100 bp`) must emit its
/// exact period with no double truncation.
fn is_isolated_cycle(node: &UnitigNode) -> bool {
    node.is_circular
        && node.edges_fwd.iter().all(|e| e.target.id() == node.id)
        && node.edges_rev.iter().all(|e| e.target.id() == node.id)
}

/// Curates contigs from the cDBG graph and returns filtered contigs.
pub fn curate_contigs(graph: &CdbgGraph, min_len: usize, min_cov: f32) -> Vec<AssembledContig> {
    let _k = graph.k;
    let mut contigs = Vec::new();

    for id in 0..graph.nodes.len() as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted {
            continue;
        }

        let seq = graph.get_unitig_seq(id);

        // 1. Circularity is the isolated graph cycle topology itself; the
        //    bare period is emitted verbatim (no terminal trimming).
        let is_circular = is_isolated_cycle(node);

        let len = seq.len();

        // 2. Length filter
        if len < min_len {
            continue;
        }

        // 3. Coverage filter
        if node.kmer_cov < min_cov {
            continue;
        }

        // 4. Homopolymer filter: discard contigs consisting of a single repeated nucleotide
        if len > 1 && seq.iter().all(|&b| b == seq[0]) {
            continue;
        }

        contigs.push(AssembledContig {
            id: contigs.len() + 1,
            node_id: id,
            name: format!("contig_{}", contigs.len() + 1),
            seq,
            len,
            cov: node.kmer_cov,
            is_circular,
        });
    }

    // Sort contigs by length descending
    contigs.sort_by_key(|c| std::cmp::Reverse(c.len));

    // Deduplicate: remove contigs that are exact substrings of longer contigs or duplicate circular plasmids
    let mut kept_contigs: Vec<AssembledContig> = Vec::new();
    for cand in contigs {
        let cand_rc = crate::common::bitseq::reverse_complement_ascii(&cand.seq);
        let mut is_sub = false;

        for kept in &kept_contigs {
            // Check if cand is a circular duplicate: verified canonical
            // rotated/RC sequence equivalence (exact canonical match, or
            // >= 99% rotated sequence identity over max(len_a, len_b) with
            // at most 1% length drift), never length proximity or raw
            // substring containment alone (M1B-03, FB-AUD-001.1).
            if cand.is_circular && kept.is_circular {
                if crate::common::circular::circular_equivalent_drift(
                    &kept.seq,
                    &cand.seq,
                    CIRCULAR_DEDUP_IDENTITY,
                ) {
                    is_sub = true;
                    break;
                }
                continue;
            }

            if kept.len >= cand.len {
                let haystack = if kept.is_circular {
                    let mut d = kept.seq.clone();
                    d.extend_from_slice(&kept.seq);
                    d
                } else {
                    kept.seq.clone()
                };

                let probe_len = 31.min(cand.len);
                let probe = &cand.seq[..probe_len];
                let probe_rc = &cand_rc[..probe_len];

                let probe_match = haystack
                    .windows(probe_len)
                    .any(|w| w == probe || w == probe_rc);
                if probe_match
                    && (haystack.windows(cand.len).any(|w| w == cand.seq)
                        || haystack.windows(cand.len).any(|w| w == cand_rc))
                {
                    is_sub = true;
                    break;
                }
            }
        }

        if !is_sub {
            kept_contigs.push(cand);
        }
    }

    // Re-index contig names by length rank
    for (idx, c) in kept_contigs.iter_mut().enumerate() {
        c.id = idx + 1;
        c.name = format!("contig_{}", idx + 1);
    }

    kept_contigs
}

/// Writes GFA v1.0 projection of the live named subgraph induced by `contigs`
/// (M1C-05 / `FB-AUD-011.1`).
///
/// Emits `S` records in `contigs` order with `LN:i:L`, `KC:i:round(cov * max(1, L - k + 1))`,
/// and exact round-trip `dp:f:cov`. Enumerates both `edges_fwd` and `edges_rev`,
/// validates reciprocal overlap and support equality in memory, and emits each
/// canonical representative `min((x, y, o), (~y, ~x, o))` once in deterministic
/// numeric-handle order covering all four orientation combinations (`++`, `+-`,
/// `-+`, `--`), self-reciprocal arcs, `0M` bare circular loops, and distinct
/// legal overlaps to the same target.
fn write_gfa<W: Write>(
    graph: &CdbgGraph,
    contigs: &[AssembledContig],
    writer: &mut W,
) -> Result<()> {
    writeln!(writer, "H\tVN:Z:1.0")?;

    let mut node_to_contig: hashbrown::HashMap<u32, (&str, usize)> =
        hashbrown::HashMap::with_capacity(contigs.len());
    let mut seen_names: hashbrown::HashSet<&str> = hashbrown::HashSet::with_capacity(contigs.len());

    for c in contigs {
        if !seen_names.insert(c.name.as_str()) {
            bail!("GFA export failed: duplicate contig name '{}'", c.name);
        }
        let nid = c.node_id as usize;
        if nid >= graph.nodes.len() {
            bail!(
                "GFA export failed: contig '{}' references out-of-range node_id {}",
                c.name,
                c.node_id
            );
        }
        let node = &graph.nodes[nid];
        if node.is_deleted {
            bail!(
                "GFA export failed: contig '{}' references deleted node_id {}",
                c.name,
                c.node_id
            );
        }
        let actual_len = c.seq.len();
        if actual_len != c.len {
            bail!(
                "GFA export failed: contig '{}' length mismatch (seq.len()={} != len={})",
                c.name,
                actual_len,
                c.len
            );
        }
        if !c.cov.is_finite() || c.cov < 0.0 {
            bail!(
                "GFA export failed: contig '{}' has invalid coverage {}",
                c.name,
                c.cov
            );
        }
        if !node.kmer_cov.is_finite() || node.kmer_cov < 0.0 || c.cov != node.kmer_cov {
            bail!(
                "GFA export failed: contig '{}' coverage {} disagrees with graph node {} coverage {}",
                c.name,
                c.cov,
                c.node_id,
                node.kmer_cov
            );
        }
        if node_to_contig
            .insert(c.node_id, (c.name.as_str(), actual_len))
            .is_some()
        {
            bail!(
                "GFA export failed: duplicate node_id {} in curated contigs",
                c.node_id
            );
        }

        let seq_str = std::str::from_utf8(&c.seq).with_context(|| {
            format!(
                "GFA export failed: contig '{}' sequence is not valid UTF-8",
                c.name
            )
        })?;
        let kmer_positions = ((actual_len as i128) - (graph.k as i128) + 1).max(1);
        let kc_f64 = (c.cov as f64) * (kmer_positions as f64);
        // M1C-05 (Finding 3): `i64::MAX as f64` rounds UP to 2^63, so a
        // rounded KC of exactly 2^63 passed the former `> i64::MAX as f64`
        // guard and then silently saturated to `i64::MAX` under `as i64`.
        // Reject every rounded value >= 2^63 — the smallest f64 at or above
        // the i64 range — so the boundary is an explicit Error.
        if !kc_f64.is_finite() || kc_f64 < 0.0 || kc_f64.round() >= (1u64 << 63) as f64 {
            bail!(
                "GFA export failed: contig '{}' KC value {} is not representable as GFA i64",
                c.name,
                kc_f64
            );
        }
        let kc: i64 = kc_f64.round() as i64;
        let dp: f32 = if c.cov == 0.0 { 0.0 } else { c.cov };

        writeln!(
            writer,
            "S\t{}\t{}\tLN:i:{}\tKC:i:{}\tdp:f:{}",
            c.name, seq_str, actual_len, kc, dp
        )?;
    }

    // Enumerate both oriented edge lists of every live named node and collect
    // canonical representatives `min((x, y, o), (~y, ~x, o))` in sorted order.
    let mut canonical_links: BTreeSet<(DirUnitigId, DirUnitigId, u8)> = BTreeSet::new();
    for id in 0..graph.nodes.len() as u32 {
        let node = &graph.nodes[id as usize];
        if node.is_deleted {
            continue;
        }
        let Some(&(_, src_len)) = node_to_contig.get(&id) else {
            continue;
        };

        for src_is_rc in [false, true] {
            let x = DirUnitigId::new(id, src_is_rc);
            for edge in node.edges(src_is_rc) {
                let y = edge.target;
                let tid = y.id();
                if (tid as usize) >= graph.nodes.len() || graph.nodes[tid as usize].is_deleted {
                    continue;
                }
                let Some(&(_, dst_len)) = node_to_contig.get(&tid) else {
                    continue;
                };

                let ov = edge.overlap_k as usize;
                if ov > src_len || ov > dst_len {
                    bail!(
                        "GFA export failed: overlap {} exceeds segment length for {:?} ({}) -> {:?} ({})",
                        ov,
                        x,
                        src_len,
                        y,
                        dst_len
                    );
                }

                // Validate reciprocal overlap and support equality in memory.
                let recip =
                    graph.nodes[tid as usize].find_edge(y.twin().is_rc(), x.twin(), edge.overlap_k);
                match recip {
                    Some(r) if r.support == edge.support => {}
                    Some(r) => {
                        bail!(
                            "GFA export failed: reciprocal support mismatch for {:?} -> {:?} (ov={}, fwd_sup={}, rev_sup={})",
                            x,
                            y,
                            edge.overlap_k,
                            edge.support,
                            r.support
                        );
                    }
                    None => {
                        bail!(
                            "GFA export failed: missing reciprocal arc for {:?} -> {:?} (ov={})",
                            x,
                            y,
                            edge.overlap_k
                        );
                    }
                }

                let fwd_id = (x, y, edge.overlap_k);
                let rev_id = (y.twin(), x.twin(), edge.overlap_k);
                canonical_links.insert(fwd_id.min(rev_id));
            }
        }
    }

    for (from, to, ov) in canonical_links {
        let from_name = node_to_contig[&from.id()].0;
        let from_sign = if from.is_rc() { "-" } else { "+" };
        let to_name = node_to_contig[&to.id()].0;
        let to_sign = if to.is_rc() { "-" } else { "+" };
        writeln!(
            writer,
            "L\t{}\t{}\t{}\t{}\t{}M",
            from_name, from_sign, to_name, to_sign, ov
        )?;
    }

    Ok(())
}

/// GFA v1.0 header bytes every emitted `assembly_graph.gfa` must start with.
const GFA_HEADER: &[u8] = b"H\tVN:Z:1.0";

/// Name of the exclusive output-directory lock file (M9C-01 / P1-01).
const OUTPUT_DIR_LOCK_FILE: &str = ".fastbact.output.lock";

/// RAII guard for the exclusive output-directory lock.
///
/// The lock file is created with `OpenOptions::create_new(true)`, which is
/// atomic on POSIX filesystems, and is removed when the guard is dropped.
struct OutputDirLock {
    path: PathBuf,
}

impl OutputDirLock {
    fn acquire(outdir: &Path) -> Result<Self> {
        let path = outdir.join(OUTPUT_DIR_LOCK_FILE);
        match OpenOptions::new().write(true).create_new(true).open(&path) {
            Ok(mut file) => {
                let _ = writeln!(file, "pid={}", std::process::id());
                Ok(Self { path })
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => bail!(
                "Output directory {:?} is locked by another fastBact writer (lock file {:?} already exists); refusing concurrent write",
                outdir,
                path
            ),
            Err(e) => Err(e).with_context(|| {
                format!("Failed to create output directory lock file {:?}", path)
            }),
        }
    }
}

impl Drop for OutputDirLock {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.path);
    }
}

/// Returns true when `path` names a pre-existing output file that must be
/// preserved via backup before this run commits new outputs.
///
/// Directories are deliberately excluded: a directory at `contigs.fa` or
/// `assembly_graph.gfa` is not a prior output file and must make the commit
/// rename fail without ever being moved or deleted.
fn is_backupable_output(path: &Path) -> bool {
    match std::fs::symlink_metadata(path) {
        Ok(meta) => !meta.file_type().is_dir(),
        Err(_) => false,
    }
}

/// Writes final contigs to `<outdir>/contigs.fa` and `<outdir>/assembly_graph.gfa`
/// under the M9B staged-output integrity contract (FB-V020-13) plus M9C output
/// safety (exclusive lock and backup/restore of pre-existing outputs, P1-01).
///
/// Both artifacts are first written into an isolated staging directory
/// `.fastbact.tmp.<pid>.<nonce>` created inside the target output directory
/// (same filesystem, so each commit is an atomic `rename`). Each staged file
/// is flushed, `sync_all()`-ed to stable storage, and verified for integrity
/// (the FASTA must carry exactly one `>` header per curated contig and is
/// empty exactly when zero contigs were written; the GFA must be non-empty
/// and start with the GFA v1.0 header) before either file is renamed into the
/// target directory.
///
/// An exclusive lock file `.fastbact.output.lock` prevents two writers from
/// targeting the same output directory concurrently. Any pre-existing
/// `contigs.fa` / `assembly_graph.gfa` regular files are atomically moved to
/// temporary backup names inside the output directory before the new files
/// are committed. If any commit step fails, pre-existing outputs are restored
/// in place; only when no prior output existed is a newly committed partial
/// file removed. On success the backups and staging tree are deleted.
pub fn write_outputs<P: AsRef<Path>>(
    graph: &CdbgGraph,
    contigs: &[AssembledContig],
    outdir: P,
) -> Result<()> {
    write_outputs_inner(graph, contigs, outdir.as_ref(), false)
}

/// Deterministic fault-injection seam for output commit rollback tests.
///
/// Never use in production code: `write_outputs` always passes `false`.
#[doc(hidden)]
pub fn write_outputs_with_fault_injection<P: AsRef<Path>>(
    graph: &CdbgGraph,
    contigs: &[AssembledContig],
    outdir: P,
    fail_second_rename: bool,
) -> Result<()> {
    write_outputs_inner(graph, contigs, outdir.as_ref(), fail_second_rename)
}

fn write_outputs_inner(
    graph: &CdbgGraph,
    contigs: &[AssembledContig],
    outdir: &Path,
    fail_second_rename: bool,
) -> Result<()> {
    create_dir_all(outdir)
        .with_context(|| format!("Failed to create output directory {:?}", outdir))?;

    // 1. Isolated staging directory inside the target directory. The pid
    //    plus an 8-byte random nonce keeps concurrent runs collision-free;
    //    the `TempDir` guard deletes the directory on drop as a final
    //    safety net. Created before the lock so permission failures keep the
    //    established "staging" diagnostic and any lock-conflict loser cleans
    //    its staging directory on drop.
    let staging = tempfile::Builder::new()
        .prefix(&format!(".fastbact.tmp.{}.", std::process::id()))
        .rand_bytes(8)
        .tempdir_in(outdir)
        .with_context(|| {
            format!(
                "Failed to create staging directory .fastbact.tmp.<pid>.<nonce> in {:?}",
                outdir
            )
        })?;
    let staging_path = staging.path().to_path_buf();

    // 2. Exclusive output-directory lock (create_new(true) + RAII Drop).
    let _lock = OutputDirLock::acquire(outdir)?;

    // 3. Stage both artifacts completely, fsync, and verify before anything
    //    becomes visible in the target directory.
    write_staged_outputs(graph, contigs, &staging_path)?;

    // 4. Commit with atomic per-file renames while preserving any prior user
    //    outputs on failure.
    commit_staged_outputs(outdir, &staging_path, fail_second_rename)
}

/// Commits staged `contigs.fa` / `assembly_graph.gfa` into `outdir`.
///
/// Pre-existing output files are first atomically renamed into a temporary
/// backup directory inside `outdir`. On any failure this function restores
/// those backups in place; a newly committed file is removed only when there
/// was no prior output at that path. The caller's staging `TempDir` removes
/// the staging tree on drop.
fn commit_staged_outputs(
    outdir: &Path,
    staging_path: &Path,
    fail_second_rename: bool,
) -> Result<()> {
    let fa_target = outdir.join("contigs.fa");
    let gfa_target = outdir.join("assembly_graph.gfa");
    let fa_staged = staging_path.join("contigs.fa");
    let gfa_staged = staging_path.join("assembly_graph.gfa");

    let prior_fa = is_backupable_output(&fa_target);
    let prior_gfa = is_backupable_output(&gfa_target);

    // Temporary backup directory for pre-existing outputs. TempDir's Drop
    // removes the directory and any backups left after a successful commit.
    let backup_dir = if prior_fa || prior_gfa {
        Some(
            tempfile::Builder::new()
                .prefix(&format!(".fastbact.bak.{}.", std::process::id()))
                .rand_bytes(8)
                .tempdir_in(outdir)
                .with_context(|| {
                    format!(
                        "Failed to create backup directory .fastbact.bak.<pid>.<nonce> in {:?}",
                        outdir
                    )
                })?,
        )
    } else {
        None
    };

    let mut backup_fa: Option<PathBuf> = None;
    let mut backup_gfa: Option<PathBuf> = None;
    let mut committed_fa = false;
    let mut committed_gfa = false;

    let commit_result: Result<()> = (|| {
        if let Some(dir) = &backup_dir {
            if prior_fa {
                let dst = dir.path().join("contigs.fa");
                std::fs::rename(&fa_target, &dst).with_context(|| {
                    format!(
                        "Failed to move pre-existing contigs.fa to backup in {:?}",
                        outdir
                    )
                })?;
                backup_fa = Some(dst);
            }
            if prior_gfa {
                let dst = dir.path().join("assembly_graph.gfa");
                std::fs::rename(&gfa_target, &dst).with_context(|| {
                    format!(
                        "Failed to move pre-existing assembly_graph.gfa to backup in {:?}",
                        outdir
                    )
                })?;
                backup_gfa = Some(dst);
            }
        }

        std::fs::rename(&fa_staged, &fa_target)
            .with_context(|| format!("Failed to commit contigs.fa into {:?}", outdir))?;
        committed_fa = true;

        if fail_second_rename {
            bail!(
                "Injected fault: simulated failure committing assembly_graph.gfa into {:?}",
                outdir
            );
        }

        std::fs::rename(&gfa_staged, &gfa_target)
            .with_context(|| format!("Failed to commit assembly_graph.gfa into {:?}", outdir))?;
        committed_gfa = true;

        Ok(())
    })();

    if let Err(err) = commit_result {
        // Restore pre-existing outputs first. A backup rename over the newly
        // committed file atomically replaces it; if the direct replace fails,
        // remove only our own newly committed file and retry the restore.
        if let Some(backup) = &backup_fa {
            if std::fs::rename(backup, &fa_target).is_err() {
                if committed_fa {
                    let _ = std::fs::remove_file(&fa_target);
                }
                let _ = std::fs::rename(backup, &fa_target);
            }
        } else if committed_fa {
            let _ = std::fs::remove_file(&fa_target);
        }

        if let Some(backup) = &backup_gfa {
            if std::fs::rename(backup, &gfa_target).is_err() {
                if committed_gfa {
                    let _ = std::fs::remove_file(&gfa_target);
                }
                let _ = std::fs::rename(backup, &gfa_target);
            }
        } else if committed_gfa {
            let _ = std::fs::remove_file(&gfa_target);
        }

        return Err(err);
    }

    Ok(())
}

/// Stages `contigs.fa` and `assembly_graph.gfa` inside `staging_path`, then
/// flushes, fsyncs, and verifies both (FB-V020-13). Nothing is renamed into
/// the target directory by this function.
fn write_staged_outputs(
    graph: &CdbgGraph,
    contigs: &[AssembledContig],
    staging_path: &Path,
) -> Result<()> {
    // (a) contigs.fa
    let fa_staged = staging_path.join("contigs.fa");
    let fa_file = File::create(&fa_staged)
        .with_context(|| format!("Failed to create staged FASTA {:?}", fa_staged))?;
    let mut fa_writer = BufWriter::new(fa_file);
    for c in contigs {
        writeln!(
            fa_writer,
            ">{} len={} cov={:.1} circular={}",
            c.name, c.len, c.cov, c.is_circular
        )?;
        // Write sequence wrapped at 80 bp
        for chunk in c.seq.chunks(80) {
            fa_writer.write_all(chunk)?;
            fa_writer.write_all(b"\n")?;
        }
    }
    fa_writer
        .flush()
        .with_context(|| format!("Failed to flush staged FASTA {:?}", fa_staged))?;
    let fa_file = fa_writer
        .into_inner()
        .map_err(|e| anyhow::anyhow!("Failed to finalize staged FASTA {:?}: {}", fa_staged, e))?;
    fa_file
        .sync_all()
        .with_context(|| format!("Failed to fsync staged FASTA {:?}", fa_staged))?;
    verify_staged_fasta(&fa_staged, contigs.len())?;

    // (b) assembly_graph.gfa
    let gfa_staged = staging_path.join("assembly_graph.gfa");
    let gfa_file = File::create(&gfa_staged)
        .with_context(|| format!("Failed to create staged GFA {:?}", gfa_staged))?;
    let mut gfa_writer = BufWriter::new(gfa_file);
    write_gfa(graph, contigs, &mut gfa_writer)?;
    gfa_writer
        .flush()
        .with_context(|| format!("Failed to flush staged GFA {:?}", gfa_staged))?;
    let gfa_file = gfa_writer
        .into_inner()
        .map_err(|e| anyhow::anyhow!("Failed to finalize staged GFA {:?}: {}", gfa_staged, e))?;
    gfa_file
        .sync_all()
        .with_context(|| format!("Failed to fsync staged GFA {:?}", gfa_staged))?;
    verify_staged_gfa(&gfa_staged)?;

    Ok(())
}

/// Integrity gate for the staged `contigs.fa` (FB-V020-13): the file must
/// exist, carry exactly one `>` FASTA header per curated contig, and be
/// empty exactly when zero contigs were written.
fn verify_staged_fasta(path: &Path, expected_contigs: usize) -> Result<()> {
    let meta = std::fs::metadata(path)
        .with_context(|| format!("Failed to stat staged FASTA {:?}", path))?;

    if expected_contigs == 0 {
        if meta.len() != 0 {
            bail!(
                "Staged FASTA {:?} integrity check failed: {} bytes written but zero contigs were curated",
                path,
                meta.len()
            );
        }
        return Ok(());
    }

    if meta.len() == 0 {
        bail!(
            "Staged FASTA {:?} integrity check failed: file is empty but {} contigs were curated",
            path,
            expected_contigs
        );
    }

    let bytes = std::fs::read(path)
        .with_context(|| format!("Failed to read back staged FASTA {:?}", path))?;
    let header_count = bytes
        .iter()
        .enumerate()
        .filter(|&(i, &b)| b == b'>' && (i == 0 || bytes[i - 1] == b'\n'))
        .count();
    if header_count != expected_contigs {
        bail!(
            "Staged FASTA {:?} integrity check failed: found {} '>' headers, expected {}",
            path,
            header_count,
            expected_contigs
        );
    }
    Ok(())
}

/// Integrity gate for the staged `assembly_graph.gfa` (FB-V020-13): the file
/// must be non-empty and start with the GFA v1.0 header.
fn verify_staged_gfa(path: &Path) -> Result<()> {
    let meta =
        std::fs::metadata(path).with_context(|| format!("Failed to stat staged GFA {:?}", path))?;
    if meta.len() < GFA_HEADER.len() as u64 {
        bail!(
            "Staged GFA {:?} integrity check failed: {} bytes written, expected at least the {}-byte GFA v1.0 header",
            path,
            meta.len(),
            GFA_HEADER.len()
        );
    }
    let mut header = [0u8; 10];
    File::open(path)
        .and_then(|mut f| f.read_exact(&mut header))
        .with_context(|| format!("Failed to read staged GFA header {:?}", path))?;
    if header != GFA_HEADER {
        bail!(
            "Staged GFA {:?} integrity check failed: does not start with the GFA v1.0 header",
            path
        );
    }
    Ok(())
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::common::sketch::splitmix64;
    use crate::graph::cdbg::{DirUnitigId, GraphEdge};

    fn gen_seq(seed: u64, len: usize) -> Vec<u8> {
        let alphabet = [b'A', b'C', b'G', b'T'];
        let mut buf = Vec::with_capacity(len);
        for i in 0..len {
            let r = splitmix64(seed.wrapping_add(i as u64));
            buf.push(alphabet[(r % 4) as usize]);
        }
        buf
    }

    fn rotate(seq: &[u8], by: usize) -> Vec<u8> {
        let n = seq.len();
        let by = by % n;
        let mut out = Vec::with_capacity(n);
        out.extend_from_slice(&seq[by..]);
        out.extend_from_slice(&seq[..by]);
        out
    }

    /// Pushes a plain linear unitig with no edges.
    fn push_linear(graph: &mut CdbgGraph, seq: &[u8]) -> u32 {
        let id = graph.nodes.len() as u32;
        let seq_id = graph.arena.push_seq(seq);
        graph
            .nodes
            .push(UnitigNode::new(id, seq_id, seq.len() as u32, 40.0));
        id
    }

    /// Pushes an isolated-cycle node (`is_circular = true`, symmetric `0M`
    /// same-strand self-loops), mirroring the M1C-02 bare-cycle invariant.
    fn push_circular(graph: &mut CdbgGraph, seq: &[u8]) -> u32 {
        let id = push_linear(graph, seq);
        let node = &mut graph.nodes[id as usize];
        node.is_circular = true;
        node.edges_fwd
            .push(GraphEdge::with_support(DirUnitigId::new(id, false), 0, 17));
        node.edges_rev
            .push(GraphEdge::with_support(DirUnitigId::new(id, true), 0, 17));
        id
    }

    #[test]
    fn test_circular_dedup_requires_sequence_equivalence() {
        // (a) M1B-03 (FB-AUD-001.1, P0): two DISTINCT circular contigs of
        // 4,000 bp and 4,080 bp (0% sequence identity) must BOTH survive —
        // length proximity alone must never deduplicate. The seeds are far
        // apart: adjacent splitmix64 seeds produce streams shifted by one
        // base (~99.98% identical), which the equivalence check would
        // legitimately accept as one replicon.
        let a = gen_seq(0x0001_1001, 4_000);
        let b = gen_seq(0x0AA2_2002, 4_080);
        let mut graph = CdbgGraph::new(31);
        push_circular(&mut graph, &a);
        push_circular(&mut graph, &b);
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(
            contigs.len(),
            2,
            "distinct similar-length circular contigs must both survive"
        );
        assert!(contigs.iter().all(|c| c.is_circular));
        assert!(contigs.iter().any(|c| c.seq == a));
        assert!(contigs.iter().any(|c| c.seq == b));

        // (b) A 4,000 bp circular contig plus an arbitrary cyclic rotation
        // of itself: exactly ONE survives.
        let mut graph = CdbgGraph::new(31);
        push_circular(&mut graph, &a);
        push_circular(&mut graph, &rotate(&a, 1_237));
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(contigs.len(), 1, "rotated duplicate must be deduplicated");
        assert!(contigs[0].is_circular);

        // (c) The same contig plus the reverse complement of a rotation:
        // exactly ONE survives.
        let rc_rot = rotate(&crate::common::bitseq::reverse_complement_ascii(&a), 991);
        let mut graph = CdbgGraph::new(31);
        push_circular(&mut graph, &a);
        push_circular(&mut graph, &rc_rot);
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(
            contigs.len(),
            1,
            "rotated RC duplicate must be deduplicated"
        );
    }

    #[test]
    fn test_m1b03_4000_and_5000_containing_circle_both_survive_curate_contigs() {
        // M1B-03 P0 regression: a 4,000 bp circular replicon and a 5,000 bp
        // circular replicon containing that exact 4,000 bp sequence plus a
        // 1,000 bp distinct internal segment share at most 80% identity over
        // max(len_a, len_b). BOTH circular replicons must survive curation
        // regardless of rotation (both contiguous and internal-split layouts).
        let c4k = gen_seq(0x0001_4000, 4_000);
        let distinct_1k = gen_seq(0x0AA9_1000, 1_000);

        // Layout 1: 1,000 bp distinct segment inserted internally into c4k.
        let mut c5k_internal = Vec::with_capacity(5_000);
        c5k_internal.extend_from_slice(&c4k[..2_000]);
        c5k_internal.extend_from_slice(&distinct_1k);
        c5k_internal.extend_from_slice(&c4k[2_000..]);
        assert_eq!(c5k_internal.len(), 5_000);

        let mut graph = CdbgGraph::new(31);
        push_circular(&mut graph, &c4k);
        push_circular(&mut graph, &c5k_internal);
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(
            contigs.len(),
            2,
            "both 4,000 bp and 5,000 bp (internal 1 kb insert) circles must survive curation"
        );
        assert!(contigs.iter().all(|c| c.is_circular));
        assert!(contigs.iter().any(|c| c.len == 4_000 && c.seq == c4k));
        assert!(contigs
            .iter()
            .any(|c| c.len == 5_000 && c.seq == c5k_internal));

        // Layout 2: c4k rotated so it appears as a contiguous 4,000 bp substring
        // of the doubled 5,000 bp circle (would also be dropped if circular vs
        // circular fell through to linear substring dedup).
        let c4k_rot = rotate(&c4k, 2_000);
        let mut graph_rot = CdbgGraph::new(31);
        push_circular(&mut graph_rot, &c4k_rot);
        push_circular(&mut graph_rot, &c5k_internal);
        let contigs_rot = curate_contigs(&graph_rot, 500, 2.0);
        assert_eq!(
            contigs_rot.len(),
            2,
            "rotated 4,000 bp circle contained in 5,000 bp circle must still survive curation"
        );
        assert!(contigs_rot.iter().all(|c| c.is_circular));
    }

    #[test]
    fn test_terminal_overlap_repeat_is_not_circularized() {
        // M1B-05 (FB-AUD-002.2) replay of the reconstructed
        // NC_003923.1:434,819–435,991 CS-SA01 `contig_189`:
        // R(53) + X(1,067) + R'(53), 1,173 bp pre-trim. The old heuristic
        // matched the 53 bp terminal direct repeat, flagged the contig
        // circular, and truncated 53 bp. It must stay linear at full
        // length: circular == false, len == 1,173.
        let r = gen_seq(0x0002_1001, 53);
        let x = gen_seq(0x0002_1002, 1_067);
        let mut seq = r.clone();
        seq.extend_from_slice(&x);
        seq.extend_from_slice(&r); // terminal direct repeat of R
        assert_eq!(seq.len(), 1_173);

        let mut graph = CdbgGraph::new(31);
        push_linear(&mut graph, &seq);
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(contigs.len(), 1);
        assert!(
            !contigs[0].is_circular,
            "terminal direct repeat is not a circle"
        );
        assert_eq!(contigs[0].len, 1_173, "0 bp deleted");
        assert_eq!(contigs[0].seq, seq);
    }

    #[test]
    fn test_periodic_bare_circle_is_never_truncated() {
        // M1B-05 (FB-AUD-002.3): a synthetic 10 x 100 bp periodic circle
        // (L = 1,000, k = 31, node.is_circular = true) must emit its exact
        // bare period. The old heuristic matched the 100 bp terminal
        // overlap and double-truncated to 900 bp.
        let unit = gen_seq(0x0003_1001, 100);
        let mut circle = Vec::with_capacity(1_000);
        for _ in 0..10 {
            circle.extend_from_slice(&unit);
        }
        assert_eq!(circle.len(), 1_000);

        let mut graph = CdbgGraph::new(31);
        push_circular(&mut graph, &circle);
        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(contigs.len(), 1);
        assert!(contigs[0].is_circular);
        assert_eq!(contigs[0].len, 1_000, "bare period must not be truncated");
        assert_eq!(contigs[0].seq, circle);
    }

    #[test]
    fn test_circular_flag_requires_isolated_cycle_topology() {
        // M1B-05 (FB-AUD-002.1): a circular-marked node with an external
        // edge is not an isolated replicon and must be emitted linear.
        let a = gen_seq(0x0004_1001, 2_000);
        let b = gen_seq(0x0AA5_0502, 1_000);
        let mut graph = CdbgGraph::new(31);
        let a_id = push_circular(&mut graph, &a);
        let b_id = push_linear(&mut graph, &b);

        let overlap = 30u8;
        graph.nodes[a_id as usize].add_edge(
            false,
            GraphEdge::new(DirUnitigId::new(b_id, false), overlap, 10),
        );
        graph.nodes[b_id as usize].add_edge(
            true,
            GraphEdge::new(DirUnitigId::new(a_id, true), overlap, 10),
        );

        let contigs = curate_contigs(&graph, 500, 2.0);
        let a_contig = contigs.iter().find(|c| c.node_id == a_id).unwrap();
        assert!(
            !a_contig.is_circular,
            "externally connected node is not an isolated cycle"
        );
        assert_eq!(a_contig.len, 2_000);
    }

    #[test]
    fn test_exact_nc_003923_1_434819_435991_replay_is_linear_and_untruncated() {
        // M1B-05 (FB-AUD-002.1 / FB-AUD-002.2) exact replay of the authentic
        // Staphylococcus aureus MW2 chromosomal interval
        // NC_003923.1:434,819-435,991 (1-based inclusive, 1,173 bp) that
        // formed CS-SA01 pre-trim `contig_189`. Its 53 bp terminal direct
        // repeat (prefix 434,819-434,871 vs suffix 435,939-435,991) matches
        // with 0 mismatches over 51 bp and 2 mismatches over 53 bp (3.77%),
        // which caused the legacy heuristic to flag it circular and silently
        // truncate the 53 bp tail to 1,120 bp.
        const NC_003923_1_434819_435991: &str = concat!(
            "ACAATGTGGAAAACATAATTAAATTGAGGGAAAGTGTGAATAGTTAAAAAAGCTGCGTTAAGTTTAAAAA",
            "ATAGATTAACGCTGTTAGGATTCTATTAATTAGCTTAACATTGGTTCAAAAATAGTTAAAAAGAGGTTAA",
            "TTCATAGCTTAGTATTCCGCTTATATAATGATAGTAGATTGTTCGTATTACGTAATTGAAATAATCATAT",
            "AAAAATATATTAAGACAAAATTTATAAATAGATTGGGAGAATAGTACTATGAAATTAAAAGCGTTAGCTA",
            "AAGCAACATTAGTATTGGGATTGTTAGCTACTGGTGTAATAACAACAGAAAGTCAAACAGTAAAAGCGGC",
            "AGAATCAACTCAAGGTCAACACAATTATAAATCATTAAAATACTACTATAGCAAGCCAAGTATAGAGTTA",
            "ATAAATGTAGATGGTCTGTATAGACAACATTTAACTGATAAAGGTGCATATGTATGGAAAAATCTTAAAG",
            "ATTATTATATTGGGCTACTAGGTGAAGATAGTAAGAAATTCAAATCAGATGTATACGGGGACCTAGATGC",
            "ATTTTTAGTCATAGAAGAAGAACCTGTTAAAGGAAGACAATATTCAATTGGCGGTATAAGTAAGACAAAT",
            "AGTAAAGAATTTAAAGAAAGAGAAGTCGATGTTAAAGTAACAAGAAAAGCAGACAGAGATACTACATCAA",
            "CTAAAGATAGTAAATTTAAAATTACAAAAGAAGAAATCTCGTTAAAAGAGTTAGATTTTAAATTAAGACA",
            "AAAATTGATGAAAGAAGAGAATTTATACGATGCAATTAACCATAGAAAAGGTAAAATTGTAGTTAAAATG",
            "GAAGATGATAAGTTTTATACTTTCGAACTTACAAAAAAATTACAACCGCATCGCATGGGTGACACGATAG",
            "ATGGTACCAAAATCAAAGAAATTAATGTTGAGCTAGAATATAAATAATCTTTGGACAAGCAGACTAGTAA",
            "TTGTAGGGAAGTTAAGCGATAACATATTGCTTAGCTTCTTTTTTGTTTTGTTATGATGAAAAAAGGAGCG",
            "GGTTTATGATCAAGTTTTTGGAAAAACGGTTGATACTTATAGTCGCGCGTTGTCCTTTTCGTGACATGAA",
            "ACAATGTGGAAAACATAATTAAATTGAGGGAAAGTGTGAATAGTTAAAAAATT",
        );

        let seq = NC_003923_1_434819_435991.as_bytes();
        assert_eq!(seq.len(), 1_173);
        let ov53_mm = seq[..53]
            .iter()
            .zip(&seq[seq.len() - 53..])
            .filter(|(a, b)| a != b)
            .count();
        assert_eq!(
            ov53_mm, 2,
            "fixture must carry the authentic 2-mismatch ov=53 terminal repeat"
        );

        let mut graph = CdbgGraph::new(31);
        push_linear(&mut graph, seq);

        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(contigs.len(), 1);
        assert!(
            !contigs[0].is_circular,
            "NC_003923.1:434,819-435,991 is linear chromosomal sequence, not a circle"
        );
        assert_eq!(
            contigs[0].len, 1_173,
            "53 bp terminal repeat tail 435,939-435,991 must not be truncated"
        );
        assert_eq!(
            contigs[0].seq.as_slice(),
            seq,
            "NC_003923.1:434,819-435,991 sequence must be preserved byte-for-byte"
        );
    }

    #[test]
    fn test_periodic_circle_through_build_cdbg_and_curate_contigs() {
        // M1B-05 (FB-AUD-002.3) end-to-end build_cdbg -> curate_contigs test.
        //
        // Part A: 10 x 100 bp quasi-periodic circle (L = 1,000, k = 31).
        // In a k=31 De Bruijn graph, 10 exact identical copies of a 100 bp
        // unit collapse to 100 distinct 31-mers (primitive period 100 bp;
        // exercised in Part B below). To preserve a full L = 1,000 bp isolated
        // cycle through `build_cdbg` while still exposing a <=2-mismatch
        // terminal direct overlap inside the legacy 25..=130 bp heuristic
        // window (ov = 90, 2 mismatches = 2.22% <= 10%), we build 10 x 100 bp
        // copies of a non-degenerate 100 bp motif:
        //   - copy 0 starts with the unique minimal anchor `AAAAAAAAC` so
        //     `canonicalize_circular_seq` keeps rotation 0;
        //   - copies 1..=8 carry minimal 2-bp copy-disambiguating tags every
        //     15 bp so every 31-mer around the circle is globally unique;
        //   - copy 9 ends with a 90 bp near-exact repeat of copy 0's prefix
        //     with 2 mismatches at offsets 29 and 59 (zero shared 31-mers,
        //     so `build_cdbg` emits a single 1,000 bp circular unitig whose
        //     ends would have triggered legacy double truncation to 910 bp).
        use crate::common::ReadBank;
        use crate::graph::build::build_cdbg;

        let alpha = [b'A', b'C', b'G', b'T'];
        let base_idx = |b: u8| -> usize {
            match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => unreachable!(),
            }
        };

        let mut c0 = gen_seq(0x0005_1001, 100);
        for b in &mut c0[..8] {
            *b = b'A';
        }
        c0[8] = b'C';
        c0[29] = b'A';
        c0[59] = b'A';
        c0[90] = b'C'; // differs from c0[0] == b'A' to avoid a wrap 31-mer collision

        let mut circle = Vec::with_capacity(1_000);
        circle.extend_from_slice(&c0);

        let tag_positions = [0usize, 15, 30, 45, 60, 75, 90];
        for copy_idx in 1..9usize {
            let mut c = c0.clone();
            c[4] = b'G';
            let s0 = (copy_idx >> 2) & 3;
            let s1 = copy_idx & 3;
            for &pos in &tag_positions {
                let shift0 = if pos > 0 { s0 } else { 1 + (copy_idx % 3) };
                c[pos] = alpha[(base_idx(c0[pos]) + shift0) % 4];
                c[pos + 1] = alpha[(base_idx(c0[pos + 1]) + s1) % 4];
            }
            circle.extend_from_slice(&c);
        }

        let mut c9 = Vec::with_capacity(100);
        c9.extend_from_slice(b"CGTCAGTCGT");
        c9.extend_from_slice(&c0[..90]);
        c9[10 + 29] = b'C';
        c9[10 + 59] = b'G';
        circle.extend_from_slice(&c9);
        assert_eq!(circle.len(), 1_000);

        // Tile 120 bp solid reads every 10 bp across the full circle junction
        // (12x uniform coverage everywhere around the loop).
        let mut doubled = Vec::with_capacity(2_000);
        doubled.extend_from_slice(&circle);
        doubled.extend_from_slice(&circle);

        let mut bank = ReadBank::new();
        for start in (0..circle.len()).step_by(10) {
            bank.merged_reads.push_seq(&doubled[start..start + 120]);
        }

        let graph = build_cdbg::<u64>(&bank, 31, Some(3));
        assert_eq!(
            graph.num_active_nodes(),
            1,
            "1,000 bp quasi-periodic circle must compact to one isolated circular unitig"
        );
        assert!(graph.nodes[0].is_circular);
        let built_seq = graph.get_unitig_seq(0);
        assert_eq!(built_seq.len(), 1_000);
        assert_eq!(built_seq, circle);
        let ov90_mm = built_seq[..90]
            .iter()
            .zip(&built_seq[built_seq.len() - 90..])
            .filter(|(a, b)| a != b)
            .count();
        assert_eq!(
            ov90_mm, 2,
            "built bare circle must expose a 2-mismatch ov=90 terminal overlap that legacy curation would double-truncate"
        );

        let contigs = curate_contigs(&graph, 500, 2.0);
        assert_eq!(contigs.len(), 1);
        assert!(
            contigs[0].is_circular,
            "isolated circular unitig from build_cdbg must remain circular=true after curation"
        );
        assert_eq!(
            contigs[0].len, 1_000,
            "emitted circular contig length must be exact bare period 1,000 bp (zero double truncation)"
        );
        assert_eq!(contigs[0].seq, circle);

        // Part B: exact 10 x 100 bp identical-copy periodic circle through
        // build_cdbg (k=31) -> curate_contigs. Every 31-mer repeats with
        // period 100, so the DBG compacts to the exact 100 bp primitive cycle
        // and curation preserves all 100 bp with is_circular == true.
        let unit = gen_seq(0x0003_1001, 100);
        let mut exact_periodic = Vec::with_capacity(1_000);
        for _ in 0..10 {
            exact_periodic.extend_from_slice(&unit);
        }
        let mut exact_doubled = Vec::with_capacity(2_000);
        exact_doubled.extend_from_slice(&exact_periodic);
        exact_doubled.extend_from_slice(&exact_periodic);

        let mut exact_bank = ReadBank::new();
        for start in (0..exact_periodic.len()).step_by(10) {
            exact_bank
                .merged_reads
                .push_seq(&exact_doubled[start..start + 120]);
        }

        let exact_graph = build_cdbg::<u64>(&exact_bank, 31, Some(3));
        assert_eq!(exact_graph.num_active_nodes(), 1);
        assert!(exact_graph.nodes[0].is_circular);
        assert_eq!(exact_graph.nodes[0].seq_len, 100);

        let exact_contigs = curate_contigs(&exact_graph, 50, 2.0);
        assert_eq!(exact_contigs.len(), 1);
        assert!(exact_contigs[0].is_circular);
        assert_eq!(
            exact_contigs[0].len, 100,
            "primitive 100 bp periodic cycle must not be truncated"
        );
        assert!(crate::common::circular::circular_equivalent(
            &exact_contigs[0].seq,
            &unit,
            1.0
        ));
    }

    // ------------------------------------------------------------------
    // M1C-05 (FB-AUD-011.1): Independent GFA v1 round-trip validator,
    // Fixture #5, independent corruption negatives, and FASTA isolation.
    // ------------------------------------------------------------------

    /// Independent GFA v1 parser and round-trip validator (`M1C_ARCH_SPEC.md` §6).
    ///
    /// Independently enumerates both oriented lists of `graph` over the live
    /// named `contigs` slice, checks in-memory reciprocal overlap and support
    /// equality, parses `H`, `S` (bytes, `LN:i:`, `KC:i:`, `dp:f:`), and `L`
    /// records from `gfa_bytes`, verifies oriented suffix/prefix overlap bytes
    /// (including `0M`), expands each `L` record to its reciprocal traversals,
    /// and requires exact set equality on `(src_name, sign, dst_name, sign, o)`.
    pub(crate) fn validate_gfa_round_trip(
        graph: &CdbgGraph,
        contigs: &[AssembledContig],
        gfa_bytes: &[u8],
    ) -> Result<()> {
        use std::collections::{BTreeMap, BTreeSet};

        let mut expected_segs: BTreeMap<String, &AssembledContig> = BTreeMap::new();
        let mut node_to_name: BTreeMap<u32, String> = BTreeMap::new();
        for c in contigs {
            if expected_segs.insert(c.name.clone(), c).is_some() {
                bail!("validator: duplicate contig name in input '{}'", c.name);
            }
            if node_to_name.insert(c.node_id, c.name.clone()).is_some() {
                bail!("validator: duplicate node_id in input {}", c.node_id);
            }
            let node = graph
                .nodes
                .get(c.node_id as usize)
                .ok_or_else(|| anyhow::anyhow!("validator: node_id {} out of range", c.node_id))?;
            if node.is_deleted {
                bail!(
                    "validator: curated contig '{}' references deleted node {}",
                    c.name,
                    c.node_id
                );
            }
        }

        // Independently enumerate expected directed arc set from both lists and
        // check in-memory reciprocal overlap and support equality.
        let mut expected_arcs: BTreeSet<(String, char, String, char, usize)> = BTreeSet::new();
        for (&id, src_name) in &node_to_name {
            let node = &graph.nodes[id as usize];
            for (src_rc, edges) in [(false, &node.edges_fwd), (true, &node.edges_rev)] {
                let x = DirUnitigId::new(id, src_rc);
                let src_sign = if src_rc { '-' } else { '+' };
                for e in edges {
                    let y = e.target;
                    let tid = y.id();
                    if (tid as usize) >= graph.nodes.len() || graph.nodes[tid as usize].is_deleted {
                        continue;
                    }
                    let Some(dst_name) = node_to_name.get(&tid) else {
                        continue;
                    };
                    let recip = graph.nodes[tid as usize]
                        .find_edge(y.twin().is_rc(), x.twin(), e.overlap_k)
                        .ok_or_else(|| {
                            anyhow::anyhow!(
                                "validator: missing in-memory reciprocal for {:?} -> {:?} (ov={})",
                                x,
                                y,
                                e.overlap_k
                            )
                        })?;
                    if recip.support != e.support {
                        bail!(
                            "validator: in-memory reciprocal support mismatch ({} != {})",
                            e.support,
                            recip.support
                        );
                    }
                    let dst_sign = if y.is_rc() { '-' } else { '+' };
                    expected_arcs.insert((
                        src_name.clone(),
                        src_sign,
                        dst_name.clone(),
                        dst_sign,
                        e.overlap_k as usize,
                    ));
                }
            }
        }

        let text = std::str::from_utf8(gfa_bytes).context("validator: GFA is not UTF-8")?;
        let mut saw_header = false;
        let mut parsed_segs: BTreeMap<String, Vec<u8>> = BTreeMap::new();
        let mut parsed_classes: BTreeSet<(String, char, String, char, usize)> = BTreeSet::new();
        let mut expanded_arcs: BTreeSet<(String, char, String, char, usize)> = BTreeSet::new();
        let mut raw_links: Vec<(String, char, String, char, usize)> = Vec::new();

        for (line_no, line) in text.lines().enumerate() {
            if line.is_empty() {
                continue;
            }
            let fields: Vec<&str> = line.split('\t').collect();
            match fields[0] {
                "H" => {
                    if saw_header {
                        bail!("validator: duplicate header at line {}", line_no + 1);
                    }
                    if !fields[1..].contains(&"VN:Z:1.0") {
                        bail!("validator: missing VN:Z:1.0 header tag");
                    }
                    saw_header = true;
                }
                "S" => {
                    if fields.len() < 3 {
                        bail!("validator: malformed S line {}", line_no + 1);
                    }
                    let name = fields[1].to_string();
                    let seq = fields[2].as_bytes().to_vec();
                    let exp = expected_segs
                        .get(&name)
                        .ok_or_else(|| anyhow::anyhow!("validator: unknown segment '{}'", name))?;
                    if parsed_segs.insert(name.clone(), seq.clone()).is_some() {
                        bail!("validator: duplicate segment name '{}'", name);
                    }
                    if seq != exp.seq {
                        bail!("validator: segment '{}' sequence bytes mismatch", name);
                    }
                    let mut ln_tag: Option<usize> = None;
                    let mut kc_tag: Option<i64> = None;
                    let mut dp_tag: Option<f32> = None;
                    for &tag in &fields[3..] {
                        if let Some(rest) = tag.strip_prefix("LN:i:") {
                            ln_tag = Some(rest.parse::<usize>().context("bad LN:i")?);
                        } else if let Some(rest) = tag.strip_prefix("KC:i:") {
                            kc_tag = Some(rest.parse::<i64>().context("bad KC:i")?);
                        } else if let Some(rest) = tag.strip_prefix("dp:f:") {
                            let val = rest.parse::<f32>().context("bad dp:f")?;
                            if !val.is_finite() || val < 0.0 {
                                bail!("validator: nonfinite or negative dp:f {}", rest);
                            }
                            dp_tag = Some(val);
                        } else {
                            bail!("validator: unexpected S tag '{}'", tag);
                        }
                    }
                    let ln = ln_tag.ok_or_else(|| anyhow::anyhow!("missing LN:i on {name}"))?;
                    let kc = kc_tag.ok_or_else(|| anyhow::anyhow!("missing KC:i on {name}"))?;
                    let dp = dp_tag.ok_or_else(|| anyhow::anyhow!("missing dp:f on {name}"))?;
                    if ln != seq.len() {
                        bail!("validator: LN:i:{ln} != seq.len() {} on {name}", seq.len());
                    }
                    let kmer_pos = ((seq.len() as i128) - (graph.k as i128) + 1).max(1);
                    let exp_kc_f64 = (exp.cov as f64) * (kmer_pos as f64);
                    // M1C-05 (Finding 3) parity with the writer: a rounded
                    // expected KC >= 2^63 is not representable as i64 (`as i64`
                    // would silently saturate it to `i64::MAX`), so reject the
                    // record instead of comparing against the saturated value.
                    if !exp_kc_f64.is_finite()
                        || exp_kc_f64 < 0.0
                        || exp_kc_f64.round() >= (1u64 << 63) as f64
                    {
                        bail!(
                            "validator: contig '{name}' expected KC {exp_kc_f64} is not representable as GFA i64"
                        );
                    }
                    let exp_kc = exp_kc_f64.round() as i64;
                    if kc != exp_kc {
                        bail!("validator: KC:i:{kc} != expected {exp_kc} on {name}");
                    }
                    let exp_dp = if exp.cov == 0.0 { 0.0f32 } else { exp.cov };
                    if dp.to_bits() != exp_dp.to_bits() {
                        bail!("validator: dp:f:{dp} != expected {exp_dp} on {name}");
                    }
                }
                "L" => {
                    if fields.len() != 6 {
                        bail!("validator: malformed L line {}", line_no + 1);
                    }
                    let from = fields[1].to_string();
                    let from_sign = match fields[2] {
                        "+" => '+',
                        "-" => '-',
                        other => bail!("validator: invalid from sign '{}'", other),
                    };
                    let to = fields[3].to_string();
                    let to_sign = match fields[4] {
                        "+" => '+',
                        "-" => '-',
                        other => bail!("validator: invalid to sign '{}'", other),
                    };
                    let cigar = fields[5];
                    let ov_str = cigar
                        .strip_suffix('M')
                        .ok_or_else(|| anyhow::anyhow!("validator: malformed CIGAR '{cigar}'"))?;
                    let ov: usize = ov_str
                        .parse()
                        .with_context(|| format!("validator: invalid CIGAR overlap '{cigar}'"))?;
                    raw_links.push((from, from_sign, to, to_sign, ov));
                }
                other => bail!("validator: unknown GFA record type '{}'", other),
            }
        }

        if !saw_header {
            bail!("validator: missing GFA header");
        }
        if parsed_segs.len() != expected_segs.len() {
            bail!(
                "validator: segment count mismatch ({} != {})",
                parsed_segs.len(),
                expected_segs.len()
            );
        }

        let flip_sign = |s: char| if s == '+' { '-' } else { '+' };
        let orient = |seq: &[u8], sign: char| -> Vec<u8> {
            if sign == '-' {
                crate::common::bitseq::reverse_complement_ascii(seq)
            } else {
                seq.to_vec()
            }
        };

        for (from, f_sign, to, t_sign, ov) in raw_links {
            let from_seq = parsed_segs
                .get(&from)
                .ok_or_else(|| anyhow::anyhow!("validator: link references unknown '{from}'"))?;
            let to_seq = parsed_segs
                .get(&to)
                .ok_or_else(|| anyhow::anyhow!("validator: link references unknown '{to}'"))?;
            if ov > from_seq.len() || ov > to_seq.len() {
                bail!("validator: overlap {ov} exceeds segment length ({from} -> {to})");
            }
            let s_from = orient(from_seq, f_sign);
            let s_to = orient(to_seq, t_sign);
            if s_from[s_from.len() - ov..] != s_to[..ov] {
                bail!("validator: overlap byte mismatch on {from}{f_sign} -> {to}{t_sign} ({ov}M)");
            }

            let fwd = (from.clone(), f_sign, to.clone(), t_sign, ov);
            let rev = (to, flip_sign(t_sign), from, flip_sign(f_sign), ov);
            let class = fwd.clone().min(rev.clone());
            if !parsed_classes.insert(class) {
                bail!("validator: duplicate reciprocal link class for {:?}", fwd);
            }
            expanded_arcs.insert(fwd);
            expanded_arcs.insert(rev);
        }

        if expanded_arcs != expected_arcs {
            bail!(
                "validator: expanded arc set mismatch (parsed={}, expected={})",
                expanded_arcs.len(),
                expected_arcs.len()
            );
        }
        Ok(())
    }

    #[test]
    fn test_m1c05_fixture5_canonical_gfa_projection_and_corruptions() {
        // (1) Parameterize oriented `AAAC -> ACGG` over all 4 sign combinations
        //     (`++`, `+-`, `-+`, `--`) by controlling stored orientation.
        let rc = crate::common::bitseq::reverse_complement_ascii;
        for (flip_u, flip_v) in [(false, false), (false, true), (true, false), (true, true)] {
            let mut g = CdbgGraph::new(3);
            let su = if flip_u {
                rc(b"AAAC")
            } else {
                b"AAAC".to_vec()
            };
            let sv = if flip_v {
                rc(b"ACGG")
            } else {
                b"ACGG".to_vec()
            };
            let u = push_linear(&mut g, &su);
            let v = push_linear(&mut g, &sv);
            g.nodes[u as usize].kmer_cov = 2.75;
            g.nodes[v as usize].kmer_cov = 10.5;
            let hu = DirUnitigId::new(u, flip_u);
            let hv = DirUnitigId::new(v, flip_v);
            g.nodes[u as usize]
                .edges_mut(hu.is_rc())
                .push(GraphEdge::with_support(hv, 2, 13));
            g.nodes[v as usize]
                .edges_mut(hv.twin().is_rc())
                .push(GraphEdge::with_support(hu.twin(), 2, 13));

            let contigs = vec![
                AssembledContig {
                    id: 1,
                    node_id: u,
                    name: "contig_1".to_string(),
                    seq: su.clone(),
                    len: su.len(),
                    cov: 2.75,
                    is_circular: false,
                },
                AssembledContig {
                    id: 2,
                    node_id: v,
                    name: "contig_2".to_string(),
                    seq: sv.clone(),
                    len: sv.len(),
                    cov: 10.5,
                    is_circular: false,
                },
            ];

            let mut buf = Vec::new();
            write_gfa(&g, &contigs, &mut buf).unwrap();
            let text = String::from_utf8(buf.clone()).unwrap();
            assert!(
                text.contains("S\tcontig_1\t") && text.contains("\tLN:i:4\tKC:i:6\tdp:f:2.75"),
                "expected KC:i:6 and dp:f:2.75 at k=3, L=4, cov=2.75; got:\n{text}"
            );
            let l_lines: Vec<&str> = text.lines().filter(|l| l.starts_with("L\t")).collect();
            assert_eq!(
                l_lines.len(),
                1,
                "one reciprocal pair must yield exactly one L line (flip_u={flip_u}, flip_v={flip_v}): {l_lines:?}"
            );
            validate_gfa_round_trip(&g, &contigs, &buf).unwrap();
        }

        // (2) Rich topology: dual overlaps (o=k-1 & o=k), self-reciprocal arc,
        //     bare 0M circular loop pair, curated-out neighbor, and deleted node.
        let mut g = CdbgGraph::new(3);
        let a = push_linear(&mut g, b"TAAC");
        let b = push_linear(&mut g, b"AACGG");
        let hp = push_linear(&mut g, b"AACG"); // hairpin hp+ -> hp- over CG (2M)
        let circ = push_circular(&mut g, b"ACGT");
        let curated_out = push_linear(&mut g, b"GGTT");
        let deleted = push_linear(&mut g, b"GGCC");
        g.nodes[a as usize].kmer_cov = 2.75;
        g.nodes[b as usize].kmer_cov = 8.0;
        g.nodes[hp as usize].kmer_cov = 5.0;
        g.nodes[circ as usize].kmer_cov = 12.0;

        // Dual overlaps a+ -> b+ (2M? Wait: TAAC suffix(2)=AC != AA; use TAAC -> ACGG?
        // For dual overlaps o=2 and o=3 at k=3: TAAC (suffix 2 = AC, suffix 3 = AAC) ->
        // need target prefix(2) = AC AND prefix(3) = AAC? Impossible since prefix(2) of AAC is AA!
        // Dual overlaps occur when a target's prefix(2) == prefix(3)[0..2] == suffix(2) == suffix(3)[1..3],
        // i.e., homopolymer suffix/prefix like `TAAA` -> `AAAG` (suffix 2 = AA, suffix 3 = AAA)!
        g.nodes[a as usize].seq_id = g.arena.push_seq(b"TAAA");
        g.nodes[b as usize].seq_id = g.arena.push_seq(b"AAAG");
        g.nodes[b as usize].seq_len = 4;
        // o = 2 (AA) and o = 3 (AAA) between a+ and b+!
        for (ov, sup) in [(2u8, 11u32), (3u8, 19u32)] {
            g.nodes[a as usize].edges_fwd.push(GraphEdge::with_support(
                DirUnitigId::new(b, false),
                ov,
                sup,
            ));
            g.nodes[b as usize].edges_rev.push(GraphEdge::with_support(
                DirUnitigId::new(a, true),
                ov,
                sup,
            ));
        }
        // Self-reciprocal hairpin hp+ -> hp- over CG (2M).
        g.nodes[hp as usize].edges_fwd.push(GraphEdge::with_support(
            DirUnitigId::new(hp, true),
            2,
            7,
        ));
        // Link from b+ to curated_out (over AG? make curated_out start with AG)
        g.nodes[curated_out as usize].seq_id = g.arena.push_seq(b"AGTT");
        g.nodes[b as usize].edges_fwd.push(GraphEdge::with_support(
            DirUnitigId::new(curated_out, false),
            2,
            9,
        ));
        g.nodes[curated_out as usize]
            .edges_rev
            .push(GraphEdge::with_support(DirUnitigId::new(b, true), 2, 9));
        // Deleted node.
        g.nodes[deleted as usize].is_deleted = true;

        let contigs = vec![
            AssembledContig {
                id: 1,
                node_id: a,
                name: "contig_1".to_string(),
                seq: b"TAAA".to_vec(),
                len: 4,
                cov: 2.75,
                is_circular: false,
            },
            AssembledContig {
                id: 2,
                node_id: b,
                name: "contig_2".to_string(),
                seq: b"AAAG".to_vec(),
                len: 4,
                cov: 8.0,
                is_circular: false,
            },
            AssembledContig {
                id: 3,
                node_id: hp,
                name: "contig_3".to_string(),
                seq: b"AACG".to_vec(),
                len: 4,
                cov: 5.0,
                is_circular: false,
            },
            AssembledContig {
                id: 4,
                node_id: circ,
                name: "contig_4".to_string(),
                seq: b"ACGT".to_vec(),
                len: 4,
                cov: 12.0,
                is_circular: true,
            },
        ];

        let mut gfa = Vec::new();
        write_gfa(&g, &contigs, &mut gfa).unwrap();
        validate_gfa_round_trip(&g, &contigs, &gfa).unwrap();
        let gfa_str = String::from_utf8(gfa.clone()).unwrap();
        // Expect 4 L lines: dual overlaps (2M, 3M) on contig_1->contig_2, hairpin (2M) on contig_3, 0M on contig_4.
        let l_lines: Vec<&str> = gfa_str.lines().filter(|l| l.starts_with("L\t")).collect();
        assert_eq!(
            l_lines.len(),
            4,
            "expected 4 canonical L lines, got:\n{gfa_str}"
        );
        assert!(l_lines
            .iter()
            .any(|l| *l == "L\tcontig_4\t+\tcontig_4\t+\t0M"));

        // (3) Independent corruptions must ALL fail validation!
        // (a) Corrupt a sign:
        let bad_sign = gfa_str.replacen(
            "L\tcontig_1\t+\tcontig_2\t+\t2M",
            "L\tcontig_1\t+\tcontig_2\t-\t2M",
            1,
        );
        assert!(validate_gfa_round_trip(&g, &contigs, bad_sign.as_bytes()).is_err());

        // (b) Duplicate a reciprocal class:
        let dup_class = format!("{gfa_str}L\tcontig_2\t-\tcontig_1\t-\t2M\n");
        assert!(validate_gfa_round_trip(&g, &contigs, dup_class.as_bytes()).is_err());

        // (c) Corrupt an overlap byte (change contig_1 sequence so overlap fails):
        let bad_ov = gfa_str.replacen(
            "L\tcontig_1\t+\tcontig_2\t+\t2M",
            "L\tcontig_1\t+\tcontig_2\t+\t1M",
            1,
        );
        assert!(validate_gfa_round_trip(&g, &contigs, bad_ov.as_bytes()).is_err());

        // (d) Corrupt KC:i:
        let bad_kc = gfa_str.replacen("KC:i:6", "KC:i:7", 1);
        assert!(validate_gfa_round_trip(&g, &contigs, bad_kc.as_bytes()).is_err());

        // (e) Corrupt dp:f:
        let bad_dp = gfa_str.replacen("dp:f:2.75", "dp:f:2.76", 1);
        assert!(validate_gfa_round_trip(&g, &contigs, bad_dp.as_bytes()).is_err());

        // (4) Writer rejects malformed one-way edge in memory.
        let mut bad_g = g.clone();
        bad_g.nodes[b as usize]
            .edges_rev
            .retain(|e| e.overlap_k != 3);
        let mut out_err = Vec::new();
        assert!(write_gfa(&bad_g, &contigs, &mut out_err).is_err());
    }

    #[test]
    fn test_m1c05_kc_rounded_to_2p63_is_error_not_silent_saturation() {
        // M1C-05 (Finding 3): `i64::MAX as f64` rounds UP to 2^63
        // (`9223372036854775808.0_f64`), so a rounded KC of exactly 2^63
        // passed the former `> i64::MAX as f64` guard, and `as i64` then
        // silently saturated it to `i64::MAX`, emitting
        // `KC:i:9223372036854775807`. A finite depth of 2^63 over exactly
        // one k-mer position (L == k == 31) reproduces that boundary; the
        // writer must reject it with an Error instead.
        let seq = gen_seq(0x5C0A_B163, 31);
        let mut g = CdbgGraph::new(31);
        let u = push_linear(&mut g, &seq);
        // 2^63 is a power of two: exactly representable in f32 and f64.
        let huge: f32 = 9_223_372_036_854_775_808.0;
        g.nodes[u as usize].kmer_cov = huge;
        let contigs = vec![AssembledContig {
            id: 1,
            node_id: u,
            name: "contig_1".to_string(),
            seq: seq.clone(),
            len: seq.len(),
            cov: huge,
            is_circular: false,
        }];

        // Exactly one k-mer position, and the product rounds to exactly 2^63.
        let kmer_positions = ((seq.len() as i128) - (g.k as i128) + 1).max(1);
        assert_eq!(kmer_positions, 1);
        let kc_f64 = (huge as f64) * (kmer_positions as f64);
        assert_eq!(kc_f64, 9_223_372_036_854_775_808.0_f64);

        let mut buf = Vec::new();
        let err = write_gfa(&g, &contigs, &mut buf).expect_err(
            "rounded KC of exactly 2^63 must be an Error, not silent i64::MAX saturation",
        );
        let msg = format!("{err:#}");
        assert!(
            msg.contains("KC value") && msg.contains("not representable"),
            "unexpected error: {msg}"
        );
        assert!(
            !String::from_utf8_lossy(&buf).contains("KC:i:"),
            "no S record may be emitted after rejection: {}",
            String::from_utf8_lossy(&buf)
        );

        // Independent validator parity: a forged S record carrying the old
        // silently saturated `KC:i:9223372036854775807` must be rejected,
        // because the expected KC (2^63) is itself not representable as i64.
        let seq_str = std::str::from_utf8(&seq).unwrap();
        let forged = format!(
            "H\tVN:Z:1.0\nS\tcontig_1\t{seq_str}\tLN:i:31\tKC:i:9223372036854775807\tdp:f:9223372036854775808\n"
        );
        let verr = validate_gfa_round_trip(&g, &contigs, forged.as_bytes())
            .expect_err("validator must reject a record whose expected KC is 2^63");
        let vmsg = format!("{verr:#}");
        assert!(
            vmsg.contains("not representable"),
            "unexpected validator error: {vmsg}"
        );
    }

    #[test]
    fn test_m1c05_writer_fasta_isolation_and_end_to_end_pipeline() {
        use crate::common::ReadBank;
        use crate::graph::build::build_cdbg;
        use crate::graph::simplify::{simplify_graph_with, SimplifyParams};
        use sha2::{Digest, Sha256};

        // End-to-end: build -> simplify -> curate -> write_outputs -> independent GFA validation.
        let k = 31;
        let rep = gen_seq(0x1111_AAAA, 120);
        let f1 = gen_seq(0x2222_BBBB, 800);
        let f2 = gen_seq(0x3333_CCCC, 800);
        let mut chrom = Vec::new();
        chrom.extend_from_slice(&rep);
        chrom.extend_from_slice(&f1);
        chrom.extend_from_slice(&rep);
        chrom.extend_from_slice(&f2);
        let mut doubled = chrom.clone();
        doubled.extend_from_slice(&chrom);

        let plasmid = gen_seq(0x4444_DDDD, 900);
        let mut p_doubled = plasmid.clone();
        p_doubled.extend_from_slice(&plasmid);

        let mut bank = ReadBank::new();
        for start in (0..chrom.len()).step_by(5) {
            bank.merged_reads.push_seq(&doubled[start..start + 100]);
        }
        for start in (0..plasmid.len()).step_by(5) {
            bank.merged_reads.push_seq(&p_doubled[start..start + 100]);
        }

        let mut graph = build_cdbg::<u64>(&bank, k, Some(3));
        simplify_graph_with(&mut graph, &SimplifyParams::isolate(100, 3.0));
        let contigs = curate_contigs(&graph, 50, 1.0);
        assert!(contigs.len() >= 4);

        let dir = tempfile::tempdir().unwrap();
        write_outputs(&graph, &contigs, dir.path()).unwrap();

        let gfa_bytes = std::fs::read(dir.path().join("assembly_graph.gfa")).unwrap();
        validate_gfa_round_trip(&graph, &contigs, &gfa_bytes).unwrap();

        // Writer isolation: compare `contigs.fa` SHA-256 against baseline FASTA formatter.
        let fa_bytes = std::fs::read(dir.path().join("contigs.fa")).unwrap();
        let mut expected_fa = Vec::new();
        for c in &contigs {
            writeln!(
                expected_fa,
                ">{} len={} cov={:.1} circular={}",
                c.name, c.len, c.cov, c.is_circular
            )
            .unwrap();
            for chunk in c.seq.chunks(80) {
                expected_fa.write_all(chunk).unwrap();
                expected_fa.write_all(b"\n").unwrap();
            }
        }
        assert_eq!(
            Sha256::digest(&fa_bytes),
            Sha256::digest(&expected_fa),
            "M1C-05 GFA repair must leave contigs.fa SHA-256 byte-identical"
        );
    }

    #[test]
    fn test_m1r_polish_preserves_linked_overlap_bytes_in_gfa_and_fasta() {
        // M1R regression (post-polish FASTA/GFA overlap-byte disagreement):
        // `PolisherState::apply_consensus` must freeze each node's incident
        // `overlap_k` prefix/suffix regions (max overlap over `edges_rev` on
        // the left, `edges_fwd` on the right), so after `polish_stage` every
        // L-edge emitted by `write_gfa` still has 100% byte-identical
        // `overlap_k` suffix/prefix bytes between the emitted contigs.fa
        // sequences and the GFA S-segments.
        use crate::common::bitseq::ReadBank;
        use crate::polish::consensus::polish_stage;
        use std::collections::BTreeMap;

        fn alt(x: u8) -> u8 {
            match x {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            }
        }

        let k = 31usize;
        let a = gen_seq(0x6D1A_0001, 200);
        // B repeats A's last k - 1 bases (o = k - 1 link A -> B).
        let mut b: Vec<u8> = a[200 - (k - 1)..].to_vec();
        b.extend_from_slice(&gen_seq(0x6D1B_0002, 200 - (k - 1)));
        // C repeats B's last k bases (o = k link B -> C).
        let mut c: Vec<u8> = b[200 - k..].to_vec();
        c.extend_from_slice(&gen_seq(0x6D1C_0003, 201 - k));
        assert_eq!(b.len(), 200);
        assert_eq!(c.len(), 201);
        assert_eq!(&b[..k - 1], &a[200 - (k - 1)..]);
        assert_eq!(&c[..k], &b[200 - k..]);

        let mut graph = CdbgGraph::new(k);
        let a_id = push_linear(&mut graph, &a);
        let b_id = push_linear(&mut graph, &b);
        let c_id = push_linear(&mut graph, &c);
        // Install reciprocal arcs exactly as `finalize_and_link_unitigs`
        // does: A -> B with o = k - 1 and B -> C with o = k.
        graph.nodes[a_id as usize]
            .edges_fwd
            .push(GraphEdge::with_support(
                DirUnitigId::new(b_id, false),
                (k - 1) as u8,
                9,
            ));
        graph.nodes[b_id as usize]
            .edges_rev
            .push(GraphEdge::with_support(
                DirUnitigId::new(a_id, true),
                (k - 1) as u8,
                9,
            ));
        graph.nodes[b_id as usize]
            .edges_fwd
            .push(GraphEdge::with_support(
                DirUnitigId::new(c_id, false),
                k as u8,
                7,
            ));
        graph.nodes[c_id as usize]
            .edges_rev
            .push(GraphEdge::with_support(
                DirUnitigId::new(b_id, true),
                k as u8,
                7,
            ));

        // Pile up 6x (>= MIN_POLISH_COV = 5) alt-allele votes at:
        // - B[10], strictly inside B's frozen left overlap (k - 1 = 30): the
        //   unfrozen consensus would rewrite it and break the A/B overlap
        //   bytes (the pre-M1R disagreement);
        // - B[120], strictly interior: the consensus edit must still apply.
        let mut bank = ReadBank::new();
        let mut left_read = b[..100].to_vec();
        left_read[10] = alt(b[10]);
        for _ in 0..6 {
            bank.merged_reads.push_seq(&left_read);
        }
        let mut mid_read = b[50..200].to_vec();
        mid_read[120 - 50] = alt(b[120]);
        for _ in 0..6 {
            bank.merged_reads.push_seq(&mid_read);
        }

        let stats = polish_stage(&mut graph, &bank, 100);
        assert_eq!(
            stats.bases_modified, 1,
            "the interior SNV at B[120] must still be consensus-corrected"
        );
        let polished_b = graph.get_unitig_seq(b_id);
        assert_eq!(
            &polished_b[..k - 1],
            &b[..k - 1],
            "B's left overlap prefix must stay frozen byte-for-byte"
        );
        assert_eq!(
            &polished_b[polished_b.len() - k..],
            &b[b.len() - k..],
            "B's right overlap suffix must stay frozen byte-for-byte"
        );
        assert_eq!(graph.get_unitig_seq(a_id), a, "A must be unchanged");
        assert_eq!(graph.get_unitig_seq(c_id), c, "C must be unchanged");
        assert_eq!(
            &polished_b[120..121],
            &[alt(b[120])],
            "the interior SNV at B[120] must be corrected to the read allele"
        );

        // Emit outputs and verify every L-edge's overlap bytes match 100%.
        let contigs = curate_contigs(&graph, 100, 1.0);
        assert_eq!(contigs.len(), 3, "all three linked contigs must survive");
        let dir = tempfile::tempdir().unwrap();
        write_outputs(&graph, &contigs, dir.path()).unwrap();

        // Parse contigs.fa into name -> sequence.
        let fasta = std::fs::read_to_string(dir.path().join("contigs.fa")).unwrap();
        let mut fa_seqs: BTreeMap<String, Vec<u8>> = BTreeMap::new();
        let mut current: Option<(String, Vec<u8>)> = None;
        for line in fasta.lines() {
            if let Some(header) = line.strip_prefix('>') {
                if let Some((name, seq)) = current.take() {
                    fa_seqs.insert(name, seq);
                }
                let name = header.split_whitespace().next().unwrap().to_string();
                current = Some((name, Vec::new()));
            } else if let Some((_, seq)) = current.as_mut() {
                seq.extend_from_slice(line.as_bytes());
            }
        }
        if let Some((name, seq)) = current.take() {
            fa_seqs.insert(name, seq);
        }
        assert_eq!(fa_seqs.len(), 3);

        // Parse assembly_graph.gfa: each S-segment must be byte-identical to
        // the contigs.fa sequence, and every L-edge's oriented suffix/prefix
        // overlap must match byte-for-byte.
        let rc = crate::common::bitseq::reverse_complement_ascii;
        let orient = |seq: &[u8], sign: &str| -> Vec<u8> {
            if sign == "-" {
                rc(seq)
            } else {
                seq.to_vec()
            }
        };
        let gfa = std::fs::read_to_string(dir.path().join("assembly_graph.gfa")).unwrap();
        let mut s_seqs: BTreeMap<String, Vec<u8>> = BTreeMap::new();
        let mut l_lines = 0usize;
        for line in gfa.lines() {
            let fields: Vec<&str> = line.split('\t').collect();
            match fields[0] {
                "S" => {
                    let name = fields[1];
                    let seq = fields[2].as_bytes();
                    assert_eq!(
                        seq,
                        fa_seqs[name].as_slice(),
                        "GFA S-segment '{name}' must be byte-identical to contigs.fa"
                    );
                    s_seqs.insert(name.to_string(), seq.to_vec());
                }
                "L" => {
                    l_lines += 1;
                    let (from, from_sign, to, to_sign) =
                        (fields[1], fields[2], fields[3], fields[4]);
                    let ov: usize = fields[5].strip_suffix('M').unwrap().parse().unwrap();
                    let from_seq = orient(&s_seqs[from], from_sign);
                    let to_seq = orient(&s_seqs[to], to_sign);
                    assert_eq!(
                        &from_seq[from_seq.len() - ov..],
                        &to_seq[..ov],
                        "L-edge {from}{from_sign} -> {to}{to_sign} ({ov}M) overlap bytes must be 100% identical"
                    );
                }
                _ => {}
            }
        }
        assert_eq!(
            l_lines, 2,
            "both installed links must be emitted as L-edges"
        );

        // Full independent round-trip validation (includes the oriented
        // suffix/prefix overlap-byte check over every L-edge).
        let gfa_bytes = std::fs::read(dir.path().join("assembly_graph.gfa")).unwrap();
        validate_gfa_round_trip(&graph, &contigs, &gfa_bytes).unwrap();
    }

    #[test]
    fn test_m2_2_default_min_cov_retains_unitigs_with_cov_in_one_to_two() {
        // M2.2 (coverage-aware output retention, `--min-cov 1.0`): with the
        // CLI default, `curate_contigs` must retain every otherwise eligible
        // unitig whose `kmer_cov` lies in [1.0, 2.0) — exactly the population
        // the former 2.0 default dropped — while still filtering every unitig
        // with `kmer_cov < 1.0` (the filter is a strict `<`).
        use crate::cli::Cli;
        use clap::Parser;
        use std::collections::BTreeSet;

        let cli = Cli::try_parse_from(["fastBact", "-1", "r1.fq.gz", "-2", "r2.fq.gz"])
            .expect("minimal invocation must parse");
        assert_eq!(cli.min_cov, 1.0, "`--min-cov` must default to 1.0");

        // (kmer_cov, retained at the 1.0 default)
        let population: [(f32, bool); 6] = [
            // Retained: inclusive 1.0 boundary up to 1.9.
            (1.0, true),
            (1.4, true),
            (1.9, true),
            // Filtered: strictly below the threshold, down to the largest
            // f32 below 1.0.
            (1.0 - f32::EPSILON, false),
            (0.5, false),
            (0.0, false),
        ];

        let mut graph = CdbgGraph::new(31);
        let mut expected = Vec::new();
        for (i, &(cov, retained)) in population.iter().enumerate() {
            // Far-apart seeds: adjacent splitmix64 seeds yield streams that
            // are shifts of one another (see the M1B-03 test above).
            let seq = gen_seq(0x7A2B_0000 + (i as u64) * 0x0100_0000, 1_000);
            let id = push_linear(&mut graph, &seq);
            graph.nodes[id as usize].kmer_cov = cov;
            expected.push((id, cov, retained, seq));
        }

        let contigs = curate_contigs(&graph, 500, cli.min_cov);

        // Exact set equality: every retained unitig is emitted and no
        // filtered one is.
        let kept: BTreeSet<u32> = contigs.iter().map(|c| c.node_id).collect();
        let want: BTreeSet<u32> = expected
            .iter()
            .filter(|(_, _, retained, _)| *retained)
            .map(|(id, _, _, _)| *id)
            .collect();
        assert_eq!(
            kept, want,
            "min_cov = 1.0 must retain exactly the kmer_cov >= 1.0 unitigs"
        );

        // Each emitted contig carries its true k-mer depth and a
        // byte-identical sequence.
        for c in &contigs {
            let (_, cov, _, seq) = expected.iter().find(|e| e.0 == c.node_id).unwrap();
            assert_eq!(c.cov, *cov, "contig must carry its true k-mer depth");
            assert_eq!(c.seq, *seq, "contig sequence must be byte-identical");
            assert_eq!(c.len, 1_000);
            assert!(!c.is_circular);
        }

        // Regression guard against the former 2.0 default: the same graph
        // curated at 2.0 must drop the whole [1.0, 2.0) population, which
        // is precisely what the new default restores.
        let legacy = curate_contigs(&graph, 500, 2.0);
        assert!(
            legacy.is_empty(),
            "the former 2.0 default must drop every kmer_cov in [1.0, 2.0)"
        );
    }
}
