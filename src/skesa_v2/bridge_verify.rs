//! Phase S2 physical bridge verification (`SKESA_V2_SPEC_V1_1` §5 + V1.2
//! amendment `RT-S0-10`).
//!
//! Implements:
//! - serial insert calibration (`mu`, `sigma`, `rho`, eligible domains);
//! - exact pure-`std` `f64` Gaussian tail `Q(z)` and length-biased crossing
//!   moments;
//! - Lock 1 reciprocal one-to-one docking;
//! - Lock 2 left-truncated conditional insert test with collapsed-coordinate
//!   effective span `G_eff`;
//! - Lock 3 two-sided 25% competition;
//! - Lock 4 full indexed physical validation (`ValidationIndex`, no 8,192
//!   cap), including Discordant clusters and `RT-S0-10` exact `k=31`
//!   distinct-pair copy-number provenance;
//! - three immutable-snapshot rounds, deterministic component commit and
//!   500..=999 bp island reclamation.
//!
//! Zero legacy graph/resolver imports or calls.

use crate::common::bitseq::{is_acgt_ascii, reverse_complement_ascii, ASCII_TO_2BIT};
use crate::skesa_v2::local_extend::{
    inward_seed_sequence, mix64, oriented_seed_sequence, run_local_extension_round_with_cache,
    DockProposal, Kmer9, LocalExtensionConfig, LocalExtensionOutcome, SeedEnd, StopReason,
    StopReasonCounts, TerminusSide,
};
pub use crate::skesa_v2::local_index::PersistentMinimizerCache;
use crate::skesa_v2::local_index::{
    is_sr_posting, pe_ord_pair_id, untag_sr_ord, PackedPePool, PackedSuperReadPool, SeedDockIndex,
    SeedSeq, SeedUniqIndex, ValidationIndex, MINIMIZER_MAX_FREQUENCY, MIN_TRUSTED_SEED_LEN,
};
use crate::skesa_v2::seed_extract::minimal_rotation;
use anyhow::{bail, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::collections::BTreeSet;
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};

// ---------------------------------------------------------------------------
// Constants
// ---------------------------------------------------------------------------

pub const DEFAULT_MIN_CALIB_PAIRS: usize = 1_000;
pub const LOCK2_MIN_ANCHOR_DEPTH: usize = 62;
pub const LOCK4_FLANK_BASES: usize = 300;
pub const LOCK4_JUNCTION_SIDE_BASES: usize = 20;
pub const LOCK4_MIN_JUNCTION_PAIRS: usize = 3;
pub const LOCK4_DISCORDANCE_WINDOW: usize = 100;
pub const LOCK4_DEPTH_WINDOW: usize = 50;
pub const LOCK4_CORE_BASELINE_BASES: usize = 100;
pub const LOCK4_DUP_LONG_MATCH_LEN: usize = 127;
pub const PRODUCTION_ROUNDS: usize = 3;
pub const ISLAND_RECLAIM_MIN_UNIQUE_FRAC_NUM: usize = 9;
pub const ISLAND_RECLAIM_MIN_UNIQUE_FRAC_DEN: usize = 10;

/// Deterministic cap on candidate PE/SR pairs entering Lock 2/Lock 4 loops.
pub const MAX_VERIFY_CANDIDATE_PAIRS: usize = 4_096;
/// Per-batch unique validation query-key ceiling for `ValidationIndex` builds.
pub const VALIDATION_BATCH_MAX_UNION_KEYS: usize = 400_000;
/// Global seed 31-mer anchor posting ceiling (ultra-high-frequency repeats skipped).
const GLOBAL_SEED_MAX_POSTINGS: usize = 64;
/// Per-read candidate seed placement caps (conservative ambiguity saturation).
const MAX_PLACEMENT_SEEDS_PER_READ: usize = 64;
const MAX_PLACEMENT_STARTS_PER_READ: usize = 512;
/// Floor posting cap for high-frequency repeat validation k=31 anchors.
/// Raised from 256 to 512 so Lock 4.3 remains sensitive to 4-7x repeats with
/// PE+SR posting load (2-3 postings per pair).
const VALIDATION_POSTING_CAP_FLOOR: usize = 512;
/// Lock 4 validation posting cap multiplier over estimated haploid depth C1:
/// `max(512, 24 * C1)`.
const VALIDATION_POSTING_CAP_MULTIPLIER: f64 = 24.0;

const SQRT_2PI: f64 = 2.5066282746310005024157652848110452530069867406099;

// ---------------------------------------------------------------------------
// Pure std numerical tail and length-biased crossing moments
// ---------------------------------------------------------------------------

fn q_series_0_2(z: f64) -> Result<f64> {
    // Q(z) = 1/2 - 1/sqrt(2*pi) * sum_{j>=0}
    //        (-1)^j z^(2j+1) / (2^j j! (2j+1)).
    let mut term = z; // a_0
    let mut sum = term;
    for j in 1..=128usize {
        let jf = j as f64;
        let numer_odd = 2.0 * jf - 1.0;
        let denom = 2.0 * jf * (2.0 * jf + 1.0);
        let next = -term * z * z * numer_odd / denom;
        if !next.is_finite() {
            bail!("Q(z) power series nonfinite term at j={j}");
        }
        if next.abs() / SQRT_2PI < 1.0e-15 {
            let q = 0.5 - sum / SQRT_2PI;
            return Ok(q);
        }
        sum += next;
        term = next;
    }
    bail!("Q(z) power series failed to converge within 128 terms at z={z}")
}

fn q_cf_positive(z: f64) -> Result<f64> {
    let phi = (-0.5 * z * z).exp() / SQRT_2PI;
    if !phi.is_finite() {
        bail!("nonfinite phi({z})");
    }
    let depths = [32usize, 64, 128, 256, 512];
    let mut prev: Option<f64> = None;
    let mut converged = false;
    for depth in depths {
        let mut tail = 0.0f64;
        for i in (1..=depth).rev() {
            let denom = z + tail;
            if !denom.is_finite() || denom == 0.0 {
                bail!("Laplace CF denominator failure at depth {depth}, z={z}");
            }
            tail = (i as f64) / denom;
        }
        let denom = z + tail;
        if !denom.is_finite() || denom == 0.0 {
            bail!("Laplace CF final denominator failure at z={z}");
        }
        let ratio = 1.0 / denom;
        if !ratio.is_finite() {
            bail!("Laplace CF nonfinite ratio at z={z}");
        }
        if let Some(p) = prev {
            let rel = (ratio - p).abs() / ratio.abs().max(1.0e-300);
            if !rel.is_finite() {
                bail!("Laplace CF nonfinite relative change at depth {depth}, z={z}");
            }
            if rel <= 1.0e-12 {
                prev = Some(ratio);
                converged = true;
                break;
            }
        }
        prev = Some(ratio);
    }
    if !converged {
        bail!("Laplace CF did not converge by depth 512, z={z}");
    }
    let q = prev.unwrap_or(0.0) * phi;
    if !q.is_finite() {
        bail!("nonfinite continued-fraction Q({z})");
    }
    Ok(q)
}

fn q_positive_unchecked(z: f64) -> Result<f64> {
    if z < 0.0 || !z.is_finite() {
        bail!("q_positive_unchecked requires finite z >= 0");
    }
    if z <= 2.0 {
        q_series_0_2(z)
    } else {
        q_cf_positive(z)
    }
}

/// Pure-`std` Gaussian upper tail `Q(z) = 1 - Phi(z)`.
///
/// Uses the power series for `0 <= z <= 2`, Laplace continued fraction for
/// `z > 2` (depths 32/64/128/256/512, successive relative change `<= 1e-12`)
/// and symmetry for `z < 0`.  Rejects nonconvergence and `Q(z) < 1e-12`.
pub fn q_function(z: f64) -> Result<f64> {
    if !z.is_finite() {
        bail!("nonfinite z in Q(z)");
    }
    if z < 0.0 {
        let reflected = q_positive_unchecked(-z)?;
        let q = 1.0 - reflected;
        if !q.is_finite() {
            bail!("nonfinite reflected Q({z})");
        }
        return Ok(q);
    }
    let q = q_positive_unchecked(z)?;
    if !q.is_finite() {
        bail!("nonfinite Q({z})");
    }
    if q < 1.0e-12 {
        bail!("Q({z}) = {q:e} is below 1e-12 rejection threshold");
    }
    Ok(q)
}

#[derive(Clone, Debug, PartialEq)]
pub struct CrossingMoments {
    pub mu: f64,
    pub sigma: f64,
    pub rho: f64,
    pub t: f64,
    pub z: f64,
    pub phi: f64,
    pub q: f64,
    pub lambda: f64,
    pub e_cross: f64,
    pub v_cross: f64,
    pub n_exp: f64,
    pub n_min: u64,
    pub median_tol: f64,
}

impl CrossingMoments {
    pub fn standardized_mean(&self) -> f64 {
        (self.e_cross - self.mu) / self.sigma
    }

    pub fn standardized_variance(&self) -> f64 {
        self.v_cross / (self.sigma * self.sigma)
    }

    /// Maximum allowed absolute median deviation: empirical moments use
    /// `max(20.0, 2.5 * sqrt(V_cross))`; Gaussian builders use
    /// `max(10.0, 2.0 * sqrt(V_cross))`.
    pub fn median_tolerance(&self) -> f64 {
        self.median_tol
    }
}

fn finish_crossing_moments(
    mu: f64,
    sigma: f64,
    rho: f64,
    t: f64,
    z: f64,
) -> Result<CrossingMoments> {
    if !mu.is_finite() || !sigma.is_finite() || !rho.is_finite() {
        bail!("nonfinite calibration parameters");
    }
    if sigma <= 0.0 || rho <= 0.0 || !t.is_finite() || !z.is_finite() {
        bail!("invalid calibration/effective-span geometry");
    }
    let phi = (-0.5 * z * z).exp() / SQRT_2PI;
    if !phi.is_finite() {
        bail!("nonfinite phi(z)");
    }
    let q = q_function(z)?;
    if !q.is_finite() || q < 1.0e-12 {
        bail!("Q(z) below rejection threshold");
    }
    let lambda = phi / q;
    if !lambda.is_finite() || lambda < 0.0 {
        bail!("invalid Mills ratio lambda");
    }
    if lambda - z <= 0.0 {
        bail!("lambda - z <= 0");
    }
    let e_cross = mu + sigma / (lambda - z);
    let denom = lambda - z;
    let v_raw = sigma * sigma * ((2.0 * lambda - z) / denom - 1.0 / (denom * denom));
    if !v_raw.is_finite() || v_raw < -1.0e-10 * sigma * sigma {
        bail!("invalid crossing variance {v_raw}");
    }
    let v_cross = if v_raw < 0.0 { 0.0 } else { v_raw };
    let n_exp = rho * sigma * q * (lambda - z);
    if !n_exp.is_finite() || n_exp <= 0.0 {
        bail!("nonpositive expected crossing count");
    }
    if !e_cross.is_finite() || !v_cross.is_finite() {
        bail!("nonfinite crossing moments");
    }
    let v_n = n_exp + (0.25 * n_exp) * (0.25 * n_exp);
    let n_min_f = (n_exp - 2.0 * v_n.sqrt()).ceil();
    let half_floor = (0.5 * n_exp).ceil();
    let n_min_f = 3.0f64.max(n_min_f).max(half_floor);
    if !n_min_f.is_finite() || n_min_f >= u64::MAX as f64 {
        bail!("unrepresentable crossing count threshold");
    }
    Ok(CrossingMoments {
        mu,
        sigma,
        rho,
        t,
        z,
        phi,
        q,
        lambda,
        e_cross,
        v_cross,
        n_exp,
        n_min: n_min_f as u64,
        median_tol: (2.0 * v_cross.max(0.0).sqrt()).max(10.0),
    })
}

/// Computes length-biased crossing moments from explicit `(mu, sigma, rho, z)`.
pub fn crossing_moments_for_z(mu: f64, sigma: f64, rho: f64, z: f64) -> Result<CrossingMoments> {
    let t = mu + sigma * z;
    finish_crossing_moments(mu, sigma, rho, t, z)
}

/// Computes exact length-biased crossing moments with
/// `t = G_eff + 2*a`, `a = 62 bp`.
pub fn crossing_moments(mu: f64, sigma: f64, rho: f64, g_eff: f64) -> Result<CrossingMoments> {
    let t = g_eff + 2.0 * LOCK2_MIN_ANCHOR_DEPTH as f64;
    let z = (t - mu) / sigma;
    finish_crossing_moments(mu, sigma, rho, t, z)
}

/// Computes crossing moments from the calibrated empirical insert-length
/// histogram (length-biased by `L - t`), falling back to the Gaussian
/// parametric moments only when no histogram is available.
pub fn crossing_moments_empirical(
    calib: &InsertCalibration,
    rho_local: f64,
    g_eff: f64,
) -> Result<CrossingMoments> {
    if calib.insert_hist.is_empty() {
        return crossing_moments(calib.mu, calib.sigma, rho_local, g_eff);
    }
    if !rho_local.is_finite() || rho_local <= 0.0 {
        bail!("invalid local effective rho {rho_local}");
    }
    if !g_eff.is_finite() {
        bail!("nonfinite effective span {g_eff}");
    }
    let t = g_eff + 2.0 * LOCK2_MIN_ANCHOR_DEPTH as f64;
    if !t.is_finite() {
        bail!("nonfinite crossing threshold t={t}");
    }
    let m = calib.m.min(calib.insert_hist.len().saturating_sub(1));
    let n_hist: u64 = calib
        .insert_hist
        .iter()
        .take(m + 1)
        .map(|&c| c as u64)
        .sum();
    if n_hist == 0 {
        bail!("empty empirical insert histogram");
    }
    let l_start = if t < 0.0 {
        0usize
    } else {
        (t.floor() as usize).saturating_add(1)
    };
    let mut w_tot = 0.0f64;
    let mut q_num: u64 = 0;
    let mut weighted_l_sum = 0.0f64;
    if l_start <= m {
        for l in l_start..=m {
            let h = calib.insert_hist[l];
            if h == 0 {
                continue;
            }
            let weight = h as f64 * (l as f64 - t);
            if weight <= 0.0 {
                continue;
            }
            q_num = q_num.saturating_add(h as u64);
            w_tot += weight;
            weighted_l_sum += weight * l as f64;
        }
    }
    if !w_tot.is_finite() || w_tot <= 0.0 {
        bail!("nonpositive empirical crossing weight total {w_tot}");
    }
    let q_emp = q_num as f64 / n_hist as f64;
    if !q_emp.is_finite() || q_emp < 1.0e-12 {
        bail!("empirical crossing tail probability Q_emp={q_emp:e} below 1e-12");
    }
    let n_exp = rho_local * (w_tot / n_hist as f64);
    if !n_exp.is_finite() || n_exp <= 0.0 {
        bail!("nonpositive empirical expected crossing count");
    }
    let mean_w = weighted_l_sum / w_tot;
    let mut var_sum = 0.0f64;
    if l_start <= m {
        for l in l_start..=m {
            let h = calib.insert_hist[l];
            if h == 0 {
                continue;
            }
            let weight = h as f64 * (l as f64 - t);
            if weight <= 0.0 {
                continue;
            }
            let d = l as f64 - mean_w;
            var_sum += weight * d * d;
        }
    }
    let v_cross = (var_sum / w_tot).max(0.0);
    if !v_cross.is_finite() {
        bail!("nonfinite empirical crossing variance {v_cross}");
    }
    let half = 0.5 * w_tot;
    let mut cum = 0.0f64;
    let mut e_cross: Option<f64> = None;
    if l_start <= m {
        for l in l_start..=m {
            let h = calib.insert_hist[l];
            if h == 0 {
                continue;
            }
            let weight = h as f64 * (l as f64 - t);
            if weight <= 0.0 {
                continue;
            }
            cum += weight;
            if cum > half {
                e_cross = Some(l as f64);
                break;
            }
            if cum == half {
                let mut next_l: Option<usize> = None;
                if l < m {
                    for lp in (l + 1)..=m {
                        let hp = calib.insert_hist[lp];
                        if hp > 0 && (lp as f64 - t) > 0.0 {
                            next_l = Some(lp);
                            break;
                        }
                    }
                }
                e_cross = Some(match next_l {
                    Some(lp) => 0.5 * (l as f64 + lp as f64),
                    None => l as f64,
                });
                break;
            }
        }
    }
    let Some(e_cross) = e_cross else {
        bail!("failed to locate empirical weighted median");
    };
    if !e_cross.is_finite() {
        bail!("nonfinite empirical crossing mean {e_cross}");
    }
    let v_n = n_exp + (0.25 * n_exp) * (0.25 * n_exp);
    let n_min_f = 3.0f64
        .max((n_exp - 2.0 * v_n.sqrt()).ceil())
        .max((0.5 * n_exp).ceil());
    if !n_min_f.is_finite() || n_min_f >= u64::MAX as f64 {
        bail!("unrepresentable empirical crossing count threshold");
    }
    let sigma = calib.sigma;
    let mu = calib.mu;
    let z = if sigma.is_finite() && sigma > 0.0 && mu.is_finite() {
        let z = (t - mu) / sigma;
        if z.is_finite() {
            z
        } else {
            0.0
        }
    } else {
        0.0
    };
    let phi = (-0.5 * z * z).exp() / SQRT_2PI;
    let q = q_function(z).unwrap_or(0.0);
    let lambda = if q > 0.0 { phi / q } else { 0.0 };
    let std_emp = v_cross.max(0.0).sqrt();
    let median_tol = (2.5 * std_emp).max(20.0);
    Ok(CrossingMoments {
        mu,
        sigma,
        rho: rho_local,
        t,
        z,
        phi,
        q,
        lambda,
        e_cross,
        v_cross,
        n_exp,
        n_min: n_min_f as u64,
        median_tol,
    })
}

pub fn median_f64(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
    let n = values.len();
    if n % 2 == 1 {
        Some(values[n / 2])
    } else {
        Some(0.5 * (values[n / 2 - 1] + values[n / 2]))
    }
}

fn lower_median_u32(values: &mut [u32]) -> Option<u32> {
    if values.is_empty() {
        return None;
    }
    values.sort_unstable();
    Some(values[(values.len() - 1) / 2])
}

// ---------------------------------------------------------------------------
// Insert calibration
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, Default, PartialEq)]
pub struct InsertCalibration {
    pub mu: f64,
    pub sigma: f64,
    pub rho: f64,
    pub m: usize,
    pub eligible_pairs: usize,
    pub domain_bases: u64,
    pub seed_rho: FxHashMap<u32, f64>,
    pub insert_hist: Vec<u32>,
    pub median_read_len: usize,
}

impl InsertCalibration {
    pub fn max_fragment_len(&self) -> f64 {
        self.mu + 4.0 * self.sigma
    }
}

/// Deterministic median individual-mate length from a packed PE pool.
pub fn median_pe_read_len(pe: &PackedPePool) -> usize {
    let n = pe.mate_count();
    if n == 0 {
        return 0;
    }
    let mut lens: Vec<usize> = (0..n as u32).map(|ord| pe.mate_len(ord)).collect();
    lens.sort_unstable();
    if n % 2 == 1 {
        lens[n / 2]
    } else {
        (lens[n / 2 - 1] + lens[n / 2]) / 2
    }
}

/// Effective local crossing-rate `rho` for a specific candidate seed pair.
///
/// Missing or non-finite per-seed rates fall back to the global `calib.rho`;
/// measured low-density values are floored at `0.25 * calib.rho` so a sparse
/// seed never drives `n_exp`/`n_min` to zero.
pub fn effective_rho_local(calib: &InsertCalibration, seed_a: u32, seed_b: u32) -> f64 {
    if !calib.rho.is_finite() || calib.rho <= 0.0 {
        return calib.rho;
    }
    let lookup = |id: u32| -> f64 {
        match calib.seed_rho.get(&id) {
            Some(&r) if r.is_finite() => r,
            _ => calib.rho,
        }
    };
    let ra = lookup(seed_a);
    let rb = lookup(seed_b);
    ra.min(rb).min(calib.rho).max(0.25 * calib.rho)
}

/// Shared per-candidate moments entry point using local `rho` and the
/// empirical insert histogram (falling back to Gaussian when absent).
pub fn crossing_moments_for_candidate(
    calib: &InsertCalibration,
    source_seed_id: u32,
    target_seed_id: u32,
    g_eff: f64,
) -> Result<CrossingMoments> {
    let rho_local = effective_rho_local(calib, source_seed_id, target_seed_id);
    crossing_moments_empirical(calib, rho_local, g_eff)
}

fn find_seed_ref(seeds: &[SeedSeq], id: u32) -> Option<&SeedSeq> {
    if let Some(s) = seeds.get(id as usize) {
        if s.id == id {
            return Some(s);
        }
    }
    seeds.iter().find(|s| s.id == id)
}

/// Deterministic contiguous pair chunk size for parallel calibration scans.
const CALIB_CHUNK_PAIRS: usize = 16_384;

#[derive(Default)]
struct CalibChunk {
    lengths: Vec<f64>,
    left_starts: Vec<(u32, usize)>,
}

fn calibrate_scan_chunk(
    chunk_idx: usize,
    pair_count: usize,
    pe: &PackedPePool,
    seeds: &[SeedSeq],
    uniq: &SeedUniqIndex,
) -> CalibChunk {
    let start = chunk_idx.saturating_mul(CALIB_CHUNK_PAIRS);
    let end = start.saturating_add(CALIB_CHUNK_PAIRS).min(pair_count);
    let mut out = CalibChunk::default();
    if start >= end {
        return out;
    }
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    for pair_idx in start..end {
        let ord0 = (pair_idx as u32).saturating_mul(2);
        let ord1 = ord0.saturating_add(1);
        if (ord1 as usize) >= pe.mate_count() {
            break;
        }
        pe.decode_mate_into(ord0, &mut r1);
        pe.decode_mate_into(ord1, &mut r2);
        let Some(p1) = uniq.unique_placement(seeds, &r1) else {
            continue;
        };
        let Some(p2) = uniq.unique_placement(seeds, &r2) else {
            continue;
        };
        if p1.seed_id != p2.seed_id || p1.is_rc == p2.is_rc {
            continue;
        }
        let Some(seed) = find_seed_ref(seeds, p1.seed_id) else {
            continue;
        };
        if seed.is_circular || seed.seq.len() < MIN_TRUSTED_SEED_LEN {
            continue;
        }
        let (fwd, rev, rev_len) = if !p1.is_rc {
            (p1, p2, r2.len())
        } else {
            (p2, p1, r1.len())
        };
        if fwd.start > rev.start {
            continue;
        }
        let rev_end = rev.start.saturating_add(rev_len);
        if rev_end > seed.seq.len() {
            continue;
        }
        let outer_len = rev_end.saturating_sub(fwd.start);
        if outer_len == 0 {
            continue;
        }
        out.lengths.push(outer_len as f64);
        out.left_starts.push((seed.id, fwd.start));
    }
    out
}

/// Parallel calibration from at least `min_calib_pairs` distinct original pairs
/// with unique inward-facing same-seed placements on trusted linear seeds.
///
/// Scans deterministic contiguous `CALIB_CHUNK_PAIRS` chunks inside `pool` and
/// reduces chunk statistics strictly in canonical ascending chunk order, so
/// `mu`, `sigma`, `rho`, `m` and `eligible_pairs` are bit-identical across
/// thread counts.
pub fn calibrate_insert_with_pool(
    pool: Option<&rayon::ThreadPool>,
    pe: &PackedPePool,
    seeds: &[SeedSeq],
    uniq: &SeedUniqIndex,
    min_calib_pairs: usize,
) -> Result<Option<InsertCalibration>> {
    let calib_start = std::time::Instant::now();
    let pair_count = pe.pair_count().min(pe.mate_count() / 2);
    let n_chunks = pair_count.div_ceil(CALIB_CHUNK_PAIRS).max(1);
    let chunks: Vec<CalibChunk> = match pool {
        Some(p) => p.install(|| {
            (0..n_chunks)
                .into_par_iter()
                .map(|ci| calibrate_scan_chunk(ci, pair_count, pe, seeds, uniq))
                .collect()
        }),
        None => (0..n_chunks)
            .map(|ci| calibrate_scan_chunk(ci, pair_count, pe, seeds, uniq))
            .collect(),
    };
    let total_lengths: usize = chunks.iter().map(|c| c.lengths.len()).sum();
    let total_left: usize = chunks.iter().map(|c| c.left_starts.len()).sum();
    let mut lengths: Vec<f64> = Vec::with_capacity(total_lengths);
    let mut left_starts: Vec<(u32, usize)> = Vec::with_capacity(total_left);
    for chunk in chunks {
        lengths.extend_from_slice(&chunk.lengths);
        left_starts.extend_from_slice(&chunk.left_starts);
    }
    if lengths.len() < min_calib_pairs {
        return Ok(None);
    }
    let mu = match median_f64(&mut lengths.clone()) {
        Some(v) => v,
        None => return Ok(None),
    };
    let mut deviations: Vec<f64> = lengths.iter().map(|&l| (l - mu).abs()).collect();
    let mad = median_f64(&mut deviations).unwrap_or(0.0);
    let sigma = (1.4826 * mad).max(1.0);
    if !mu.is_finite() || !sigma.is_finite() || mu < 0.0 || sigma <= 0.0 {
        return Ok(None);
    }
    let m_f = (mu + 4.0 * sigma).ceil();
    if !m_f.is_finite() || m_f < 0.0 || m_f >= usize::MAX as f64 {
        return Ok(None);
    }
    let m = m_f as usize;

    let mut domain_bases: u64 = 0;
    let mut seed_domains: FxHashMap<u32, (usize, bool)> = FxHashMap::default();
    for seed in seeds {
        if seed.is_circular || seed.seq.len() < MIN_TRUSTED_SEED_LEN {
            continue;
        }
        if seed.seq.len() > 2 * m {
            let d = (seed.seq.len() - 2 * m) as u64;
            domain_bases = domain_bases.saturating_add(d);
            seed_domains.insert(seed.id, (seed.seq.len(), true));
        }
    }
    if domain_bases == 0 {
        return Ok(None);
    }
    // `lengths` and `left_starts` are parallel placement arrays.  Exclude
    // oversized outliers (`lu > m`) from both `eligible_pairs`/`rho` and
    // per-seed `seed_rho` so the density domain is identical to
    // `insert_hist[0..=m]` (100% alignment between histogram and density).
    debug_assert_eq!(lengths.len(), left_starts.len());
    let mut eligible_pairs: usize = 0;
    let mut eligible_in_domain: u64 = 0;
    let mut seed_in_domain: FxHashMap<u32, u64> = FxHashMap::default();
    for (&l, &(seed_id, left_start)) in lengths.iter().zip(left_starts.iter()) {
        if !l.is_finite() || l < 0.0 {
            continue;
        }
        let lu = l.round() as usize;
        if lu > m {
            continue;
        }
        eligible_pairs = eligible_pairs.saturating_add(1);
        if let Some(&(len, _)) = seed_domains.get(&seed_id) {
            if left_start >= m && left_start < len.saturating_sub(m) {
                eligible_in_domain += 1;
                let entry = seed_in_domain.entry(seed_id).or_insert(0);
                *entry = entry.saturating_add(1);
            }
        }
    }
    let rho = eligible_in_domain as f64 / domain_bases as f64;
    if !rho.is_finite() || rho <= 0.0 {
        return Ok(None);
    }
    let mut seed_rho: FxHashMap<u32, f64> = FxHashMap::default();
    for (&seed_id, &(len, _)) in &seed_domains {
        let domain = len.saturating_sub(2 * m);
        if domain > 0 {
            let count = seed_in_domain.get(&seed_id).copied().unwrap_or(0);
            seed_rho.insert(seed_id, count as f64 / domain as f64);
        }
    }
    let mut insert_hist: Vec<u32> = vec![0u32; m + 1];
    for &l in &lengths {
        if l.is_finite() && l >= 0.0 {
            let lu = l.round() as usize;
            if lu <= m {
                insert_hist[lu] = insert_hist[lu].saturating_add(1);
            }
        }
    }
    let median_read_len = median_pe_read_len(pe);
    let calib_ms = calib_start.elapsed().as_millis() as u64;
    tracing::info!(
        "[SKESA_V2_S2_CALIB] mu={:.2} sigma={:.2} rho={:.6e} eligible={} m={} domain_bases={} median_read_len={} calib_ms={}",
        mu,
        sigma,
        rho,
        eligible_pairs,
        m,
        domain_bases,
        median_read_len,
        calib_ms
    );
    Ok(Some(InsertCalibration {
        mu,
        sigma,
        rho,
        m,
        eligible_pairs,
        domain_bases,
        seed_rho,
        insert_hist,
        median_read_len,
    }))
}

/// Serial-compatible calibration entry point (delegates without a thread pool).
pub fn calibrate_insert(
    pe: &PackedPePool,
    seeds: &[SeedSeq],
    uniq: &SeedUniqIndex,
    min_calib_pairs: usize,
) -> Result<Option<InsertCalibration>> {
    calibrate_insert_with_pool(None, pe, seeds, uniq, min_calib_pairs)
}

// ---------------------------------------------------------------------------
// Scoring placement engine
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum PlacementLocus {
    Collapsed,
    Seed(u32),
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Placement {
    pub locus: PlacementLocus,
    pub start: usize,
    pub is_rc: bool,
    pub subs: u32,
    pub anchors: u32,
    pub verified_len: usize,
    /// Mismatch offsets `i` relative to aligned forward interval start.
    pub mismatch_offsets: Vec<usize>,
}

impl Placement {
    fn score(&self) -> (usize, u32, u32) {
        (self.verified_len, self.subs, self.anchors)
    }
    fn better_than(&self, other: &Placement) -> bool {
        let a = self.score();
        let b = other.score();
        a.0 > b.0 || (a.0 == b.0 && (a.1 < b.1 || (a.1 == b.1 && a.2 > b.2)))
    }
    fn same_score(&self, other: &Placement) -> bool {
        self.score() == other.score()
    }
}

struct SeqAnchorMap {
    len: usize,
    circular: bool,
    map: FxHashMap<u64, Vec<(usize, bool)>>,
}

fn scan_canonical_31<F>(seq: &[u8], mut emit: F)
where
    F: FnMut(usize, u64, bool),
{
    if seq.len() < 31 {
        return;
    }
    let mask = (1u64 << 62) - 1;
    let mut fwd = 0u64;
    let mut rev = 0u64;
    let mut run = 0usize;
    for (pos, &b) in seq.iter().enumerate() {
        if !is_acgt_ascii(b) {
            fwd = 0;
            rev = 0;
            run = 0;
            continue;
        }
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = ((fwd << 2) | c) & mask;
        rev = (rev >> 2) | ((c ^ 3) << 60);
        run += 1;
        if run >= 31 {
            let start = pos + 1 - 31;
            let is_rc = rev < fwd;
            let key = if is_rc { rev } else { fwd };
            emit(start, key, is_rc);
        }
    }
}

impl SeqAnchorMap {
    fn build(seq: &[u8], circular: bool) -> Self {
        let len = seq.len();
        let mut map: FxHashMap<u64, Vec<(usize, bool)>> = FxHashMap::default();
        if len < 31 {
            return Self { len, circular, map };
        }
        if circular {
            let ext_len = len + 30;
            let ext: Vec<u8> = (0..ext_len).map(|i| seq[i % len]).collect();
            scan_canonical_31(&ext, |start, key, is_rc| {
                if start < len {
                    map.entry(key).or_default().push((start, is_rc));
                }
            });
        } else {
            scan_canonical_31(seq, |start, key, is_rc| {
                map.entry(key).or_default().push((start, is_rc));
            });
        }
        Self { len, circular, map }
    }
}

/// Shared, immutable per-round index of canonical k=31 anchors across all
/// seeds.  Maps each canonical anchor k-mer to deterministically sorted
/// `(seed_idx, seed_pos, is_rc)` postings, where `seed_idx` indexes the
/// `seeds` slice.  Built once per round and shared read-only across all
/// candidate verification threads.
struct GlobalSeedAnchorIndex {
    postings: FxHashMap<u64, Vec<(u32, u32, bool)>>,
    /// Reverse-complement sequence per seed slice index (avoids per-candidate
    /// full-seed cloning in Lock 4.4 bridge matching).
    seed_rcs: Vec<Vec<u8>>,
    filtered_repeat_keys: usize,
}

impl GlobalSeedAnchorIndex {
    fn build(seeds: &[SeedSeq]) -> Self {
        let mut postings: FxHashMap<u64, Vec<(u32, u32, bool)>> = FxHashMap::default();
        let mut seed_rcs: Vec<Vec<u8>> = Vec::with_capacity(seeds.len());
        for (seed_idx, seed) in seeds.iter().enumerate() {
            seed_rcs.push(reverse_complement_ascii(&seed.seq));
            if seed.seq.len() < 31 {
                continue;
            }
            let seed_idx = seed_idx as u32;
            if seed.is_circular {
                let len = seed.seq.len();
                let ext_len = len + 30;
                let ext: Vec<u8> = (0..ext_len).map(|i| seed.seq[i % len]).collect();
                scan_canonical_31(&ext, |start, key, is_rc| {
                    if start < len {
                        postings
                            .entry(key)
                            .or_default()
                            .push((seed_idx, start as u32, is_rc));
                    }
                });
            } else {
                scan_canonical_31(&seed.seq, |start, key, is_rc| {
                    postings
                        .entry(key)
                        .or_default()
                        .push((seed_idx, start as u32, is_rc));
                });
            }
        }
        let mut filtered_repeat_keys = 0usize;
        // Prune/sort in place: avoids holding a second duplicate posting map
        // (`retained`) concurrently with the freshly built `postings` map.
        postings.retain(|_, occs| {
            if occs.len() > GLOBAL_SEED_MAX_POSTINGS {
                filtered_repeat_keys += 1;
                false
            } else {
                occs.sort_unstable();
                true
            }
        });
        Self {
            postings,
            seed_rcs,
            filtered_repeat_keys,
        }
    }
}

fn evaluate_placement_at(
    seq: &[u8],
    len: usize,
    circular: bool,
    oriented: &[u8],
    st: usize,
    orient_rc: bool,
    locus: PlacementLocus,
    max_mismatch_pct: u32,
) -> Option<Placement> {
    let read_len = oriented.len();
    if !circular && st + read_len > len {
        return None;
    }
    let mut subs = 0u32;
    let max_subs = (max_mismatch_pct as u64 * read_len as u64) / 100;
    let mut mismatch_offsets: Vec<usize> = Vec::new();
    for i in 0..read_len {
        let seq_i = if circular { (st + i) % len } else { st + i };
        let rb = oriented[i];
        let sb = seq[seq_i];
        let mismatch = !is_acgt_ascii(rb) || !is_acgt_ascii(sb) || rb != sb;
        if mismatch {
            subs = subs.saturating_add(1);
            if subs as u64 > max_subs {
                return None;
            }
            mismatch_offsets.push(i);
        }
    }
    let mut anchors = 0u32;
    if read_len >= 31 {
        let max_start = read_len - 31;
        let mut mi = 0usize;
        for i in 0..=max_start {
            while mi < mismatch_offsets.len() && mismatch_offsets[mi] < i {
                mi += 1;
            }
            if mi >= mismatch_offsets.len() || mismatch_offsets[mi] > i + 30 {
                anchors = anchors.saturating_add(1);
            }
        }
    }
    if anchors == 0 {
        return None;
    }
    Some(Placement {
        locus,
        start: st,
        is_rc: orient_rc,
        subs,
        anchors,
        verified_len: read_len,
        mismatch_offsets,
    })
}

fn enumerate_placements_on_map_oriented(
    safe: &SeqAnchorMap,
    seq: &[u8],
    oriented: &[u8],
    orient_rc: bool,
    locus: PlacementLocus,
    max_mismatch_pct: u32,
) -> Option<Vec<Placement>> {
    if oriented.len() < 31 || safe.len < 31 {
        return Some(Vec::new());
    }
    let read_len = oriented.len();
    let mut out: Vec<Placement> = Vec::new();
    let mut starts: FxHashSet<usize> = FxHashSet::default();
    let mut overflow = false;
    scan_canonical_31(oriented, |rpos, key, rflag| {
        if overflow {
            return;
        }
        if let Some(occs) = safe.map.get(&key) {
            for &(spos, sflag) in occs {
                if rflag != sflag {
                    continue;
                }
                let start_i = spos as i64 - rpos as i64;
                if safe.circular {
                    let len_i = safe.len as i64;
                    let m = start_i.rem_euclid(len_i) as usize;
                    starts.insert(m);
                } else {
                    if start_i < 0 {
                        continue;
                    }
                    let st = start_i as usize;
                    if st + read_len <= safe.len {
                        starts.insert(st);
                    }
                }
                if starts.len() > MAX_PLACEMENT_STARTS_PER_READ {
                    overflow = true;
                    break;
                }
            }
        }
    });
    if overflow {
        return None;
    }
    let mut starts_sorted: Vec<usize> = starts.into_iter().collect();
    starts_sorted.sort_unstable();
    for st in starts_sorted {
        if let Some(p) = evaluate_placement_at(
            seq,
            safe.len,
            safe.circular,
            oriented,
            st,
            orient_rc,
            locus,
            max_mismatch_pct,
        ) {
            out.push(p);
        }
    }
    Some(out)
}

struct PlacementEngine<'a> {
    x_seq: &'a [u8],
    x_map: SeqAnchorMap,
    seeds: &'a [SeedSeq],
    seed_index: &'a GlobalSeedAnchorIndex,
    exclude_seed_a: u32,
    exclude_seed_b: u32,
    max_mismatch_pct: u32,
    preferred_window: Option<(usize, usize)>,
    /// For a self-closing proposal: `(a0, b0, seed_len)` so the two copies of
    /// the same linear seed in the unrolled collapsed sequence represent one
    /// physical base coordinate.
    self_copy: Option<(usize, usize, usize)>,
}

impl<'a> PlacementEngine<'a> {
    fn new(
        x_seq: &'a [u8],
        seeds: &'a [SeedSeq],
        seed_index: &'a GlobalSeedAnchorIndex,
        a_id: u32,
        b_id: u32,
    ) -> Self {
        Self {
            x_seq,
            x_map: SeqAnchorMap::build(x_seq, false),
            seeds,
            seed_index,
            exclude_seed_a: a_id,
            exclude_seed_b: b_id,
            max_mismatch_pct: 2,
            preferred_window: None,
            self_copy: None,
        }
    }

    fn configure_self_closure(
        &mut self,
        a0: usize,
        b0: usize,
        seed_len: usize,
        win_start: usize,
        win_end: usize,
    ) {
        self.preferred_window = Some((win_start, win_end));
        self.self_copy = Some((a0, b0, seed_len));
    }

    fn placement_intersects_window(&self, p: &Placement) -> bool {
        let Some((ws, we)) = self.preferred_window else {
            return true;
        };
        if p.locus != PlacementLocus::Collapsed {
            return true;
        }
        p.start < we && p.start + p.verified_len > ws
    }

    fn all_placements(&mut self, read: &[u8]) -> Vec<Placement> {
        let mut all: Vec<Placement> = Vec::new();
        if read.len() < 31 {
            return all;
        }
        let read_len = read.len();
        for orient_rc in [false, true] {
            let oriented_owned: Vec<u8>;
            let oriented: &[u8] = if orient_rc {
                oriented_owned = reverse_complement_ascii(read);
                &oriented_owned
            } else {
                read
            };
            let Some(x_placements) = enumerate_placements_on_map_oriented(
                &self.x_map,
                self.x_seq,
                oriented,
                orient_rc,
                PlacementLocus::Collapsed,
                self.max_mismatch_pct,
            ) else {
                continue;
            };
            let before_orientation = all.len();
            all.extend(x_placements);
            // Collect starts only for distinct seeds sharing at least one
            // anchor k-mer with this oriented read.  High-frequency repeat
            // keys and saturated start/seed counts conservatively yield no
            // seed placements for this orientation.
            let mut starts_by_seed: FxHashMap<u32, FxHashSet<usize>> = FxHashMap::default();
            let mut total_starts = 0usize;
            let mut overflow = false;
            scan_canonical_31(oriented, |rpos, key, rflag| {
                if overflow {
                    return;
                }
                if let Some(occs) = self.seed_index.postings.get(&key) {
                    for &(seed_idx, spos, sflag) in occs {
                        if rflag != sflag {
                            continue;
                        }
                        let seed = &self.seeds[seed_idx as usize];
                        if seed.id == self.exclude_seed_a || seed.id == self.exclude_seed_b {
                            continue;
                        }
                        let start_i = spos as i64 - rpos as i64;
                        let inserted = if seed.is_circular {
                            let len_i = seed.seq.len() as i64;
                            if len_i <= 0 {
                                false
                            } else {
                                let m = start_i.rem_euclid(len_i) as usize;
                                starts_by_seed.entry(seed_idx).or_default().insert(m)
                            }
                        } else {
                            if start_i < 0 {
                                false
                            } else {
                                let st = start_i as usize;
                                if st + read_len <= seed.seq.len() {
                                    starts_by_seed.entry(seed_idx).or_default().insert(st)
                                } else {
                                    false
                                }
                            }
                        };
                        if inserted {
                            total_starts += 1;
                            if total_starts > MAX_PLACEMENT_STARTS_PER_READ
                                || starts_by_seed.len() > MAX_PLACEMENT_SEEDS_PER_READ
                            {
                                overflow = true;
                                break;
                            }
                        }
                    }
                }
            });
            if overflow {
                // Conservative saturation: a repetitive read that exceeds the
                // seed/start cap yields no placements for this orientation.
                all.truncate(before_orientation);
                continue;
            }
            let mut candidates: Vec<(u32, FxHashSet<usize>)> = starts_by_seed.into_iter().collect();
            candidates.sort_unstable_by_key(|(seed_idx, _)| *seed_idx);
            for (seed_idx, starts) in candidates {
                let seed = &self.seeds[seed_idx as usize];
                let mut starts_sorted: Vec<usize> = starts.into_iter().collect();
                starts_sorted.sort_unstable();
                for st in starts_sorted {
                    if let Some(p) = evaluate_placement_at(
                        &seed.seq,
                        seed.seq.len(),
                        seed.is_circular,
                        oriented,
                        st,
                        orient_rc,
                        PlacementLocus::Seed(seed.id),
                        self.max_mismatch_pct,
                    ) {
                        all.push(p);
                    }
                }
            }
        }
        // Collapse same physical placement.
        all.sort_by(|a, b| {
            (
                a.locus,
                a.start,
                a.is_rc,
                std::cmp::Reverse(a.verified_len),
                a.subs,
                std::cmp::Reverse(a.anchors),
            )
                .cmp(&(
                    b.locus,
                    b.start,
                    b.is_rc,
                    std::cmp::Reverse(b.verified_len),
                    b.subs,
                    std::cmp::Reverse(b.anchors),
                ))
        });
        all.dedup_by(|a, b| a.locus == b.locus && a.start == b.start && a.is_rc == b.is_rc);
        all
    }

    fn top_placements(&mut self, read: &[u8]) -> Vec<Placement> {
        let all = self.all_placements(read);
        if all.is_empty() {
            return Vec::new();
        }
        let mut best = all[0].clone();
        for p in all.iter().skip(1) {
            if p.better_than(&best) {
                best = p.clone();
            }
        }
        let top: Vec<Placement> = all.into_iter().filter(|p| p.same_score(&best)).collect();
        let mut collapsed: Vec<Placement> = Vec::new();
        for p in top {
            if !collapsed
                .iter()
                .any(|q| q.locus == p.locus && q.start == p.start && q.is_rc == p.is_rc)
            {
                collapsed.push(p);
            }
        }
        // Collapse same physical seed base when a self-closing unrolled X
        // contains two copies of the same linear seed.
        if let Some((a0, b0, period)) = self.self_copy {
            let physical = |p: &Placement| -> Option<(usize, bool)> {
                if p.locus != PlacementLocus::Collapsed {
                    return None;
                }
                let end = p.start + p.verified_len;
                if end <= a0 {
                    Some((p.start, p.is_rc))
                } else if p.start >= b0 && end <= b0 + period {
                    Some((p.start - b0, p.is_rc))
                } else {
                    None
                }
            };
            let mut deduped: Vec<Placement> = Vec::new();
            let mut seen_keys: Vec<(Option<(usize, bool)>, usize)> = Vec::new();
            for p in collapsed {
                if let Some(pk) = physical(&p) {
                    if let Some(pos) = seen_keys.iter().position(|(k, _)| *k == Some(pk)) {
                        let existing_idx = seen_keys[pos].1;
                        let existing_pref =
                            self.placement_intersects_window(&deduped[existing_idx]);
                        let new_pref = self.placement_intersects_window(&p);
                        if new_pref && !existing_pref {
                            deduped[existing_idx] = p;
                        }
                        continue;
                    }
                    let idx = deduped.len();
                    seen_keys.push((Some(pk), idx));
                    deduped.push(p);
                } else {
                    seen_keys.push((None, deduped.len()));
                    deduped.push(p);
                }
            }
            collapsed = deduped;
        }
        collapsed
    }
}

#[derive(Clone, Debug)]
struct PairResolution {
    r1_top: Vec<Placement>,
    r2_top: Vec<Placement>,
    r1_unique: Option<Placement>,
    r2_unique: Option<Placement>,
}

fn placement_intervals_compatible_for_pair(
    a: &Placement,
    b: &Placement,
    calib: Option<&InsertCalibration>,
) -> bool {
    if a.locus != b.locus {
        return false;
    }
    if a.is_rc == b.is_rc {
        return false;
    }
    let (fwd, rev) = if !a.is_rc { (a, b) } else { (b, a) };
    if fwd.start > rev.start {
        return false;
    }
    let fwd_len = fwd.verified_len;
    let rev_len = rev.verified_len;
    let outer_start = fwd.start;
    let outer_end = rev.start + rev_len;
    if outer_end <= outer_start {
        return false;
    }
    if let Some(c) = calib {
        let len = (outer_end - outer_start) as f64;
        if len > c.mu + 8.0 * c.sigma.max(1.0) {
            return false;
        }
    }
    let _ = fwd_len;
    true
}

fn resolve_pair(
    engine: &mut PlacementEngine<'_>,
    r1: &[u8],
    r2: &[u8],
    calib: Option<&InsertCalibration>,
) -> PairResolution {
    let r1_top = engine.top_placements(r1);
    let r2_top = engine.top_placements(r2);
    let mut r1_unique = if r1_top.len() == 1 {
        Some(r1_top[0].clone())
    } else {
        None
    };
    let mut r2_unique = if r2_top.len() == 1 {
        Some(r2_top[0].clone())
    } else {
        None
    };
    if r1_unique.is_none() || r2_unique.is_none() {
        let mut consistent: Option<(Placement, Placement)> = None;
        let mut count = 0usize;
        for p1 in &r1_top {
            for p2 in &r2_top {
                if placement_intervals_compatible_for_pair(p1, p2, calib) {
                    count += 1;
                    if count == 1 {
                        consistent = Some((p1.clone(), p2.clone()));
                    }
                }
            }
        }
        if count == 1 {
            if let Some((p1, p2)) = consistent {
                r1_unique = Some(p1);
                r2_unique = Some(p2);
            }
        }
    }
    PairResolution {
        r1_top,
        r2_top,
        r1_unique,
        r2_unique,
    }
}

// ---------------------------------------------------------------------------
// Candidate / context / verification types
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct JoinCandidate {
    pub source_end: SeedEnd,
    pub target_end: SeedEnd,
    pub gap: i64,
    pub bridge: Vec<u8>,
    /// True only when Lock 1 promoted an exclusively one-sided dock proposal
    /// (never set by reciprocal pairing).
    pub one_sided: bool,
}

impl JoinCandidate {
    pub fn swapped(&self) -> Self {
        let bridge = if self.gap > 0 {
            reverse_complement_ascii(&self.bridge)
        } else {
            Vec::new()
        };
        Self {
            source_end: self.target_end,
            target_end: self.source_end,
            gap: self.gap,
            bridge,
            one_sided: self.one_sided,
        }
    }
    fn canonicalized(&self) -> Self {
        if (self.source_end, self.target_end) <= (self.target_end, self.source_end) {
            self.clone()
        } else {
            self.swapped()
        }
    }
}

#[derive(Clone, Debug)]
pub struct JoinVerification {
    pub accepted: bool,
    pub rejection: Option<&'static str>,
    /// Typed Lock 2 sub-reason single source of truth (`Some` iff Lock 2
    /// rejected this candidate).
    pub lock2_reason: Option<Lock2RejectReason>,
    pub candidate: JoinCandidate,
    pub g_eff: f64,
    pub x_a: Option<usize>,
    pub x_b: Option<usize>,
    pub moments: Option<CrossingMoments>,
    pub n_obs: u64,
    pub n_obs_gate: u64,
    pub median_l_obs: Option<f64>,
    pub junction_supports: Vec<u32>,
    pub competition_support: (u64, u64, u64),
    pub duplication_candidates: usize,
    pub repeat_exemptions: usize,
    pub window_len: usize,
    /// Candidate pairs entering the Lock 2/Lock 4 loops after filtering and
    /// deterministic subsampling.
    pub candidate_pairs: usize,
    /// Deduplicated eligible candidate pair count before subsampling.
    pub candidate_pairs_total: usize,
    /// High-frequency repeat validation keys skipped in this candidate.
    pub filtered_repeat_keys: usize,
    /// Whether `candidate_pairs` was deterministically subsampled.
    pub subsampled_pairs: bool,
    /// Worst observed Lock 4 discordance ratio `max_disc_num / max_disc_den`
    /// over informative window starts (`informative[k] > 0`).
    pub max_disc_num: u64,
    pub max_disc_den: u64,
}

impl JoinVerification {
    fn reject(mut self, reason: &'static str) -> Self {
        self.accepted = false;
        self.rejection = Some(reason);
        self
    }

    fn reject_lock2(mut self, reason: Lock2RejectReason) -> Self {
        self.accepted = false;
        self.lock2_reason = Some(reason);
        self.rejection = Some(reason.as_str());
        self
    }
}

pub fn reciprocal_proposals_match(forward: &DockProposal, reverse: &DockProposal) -> bool {
    if forward.source_end != reverse.target_end || forward.target_end != reverse.source_end {
        return false;
    }
    if forward.source_end == forward.target_end {
        return false;
    }
    if forward.gap != reverse.gap {
        return false;
    }
    if forward.gap > 0 {
        if forward.bridge.len() != forward.gap as usize
            || reverse.bridge.len() != reverse.gap as usize
        {
            return false;
        }
        reverse.bridge == reverse_complement_ascii(&forward.bridge)
    } else {
        forward.bridge.is_empty() && reverse.bridge.is_empty()
    }
}

/// Lock 1 reciprocal check for an explicit pair of oriented dock proposals.
pub fn check_reciprocal(forward: &DockProposal, reverse: &DockProposal) -> Option<JoinCandidate> {
    if !reciprocal_proposals_match(forward, reverse) {
        return None;
    }
    Some(
        JoinCandidate {
            source_end: forward.source_end,
            target_end: forward.target_end,
            gap: forward.gap,
            bridge: forward.bridge.clone(),
            one_sided: false,
        }
        .canonicalized(),
    )
}

/// Promotes a single oriented one-sided dock proposal into a candidate after
/// validating endpoint distinction and gap/bridge consistency.
pub fn promote_one_sided(p: &DockProposal) -> Option<JoinCandidate> {
    if p.source_end == p.target_end {
        return None;
    }
    if p.gap > 0 {
        if p.bridge.len() != p.gap as usize {
            return None;
        }
    } else if !p.bridge.is_empty() {
        return None;
    }
    Some(
        JoinCandidate {
            source_end: p.source_end,
            target_end: p.target_end,
            gap: p.gap,
            bridge: p.bridge.clone(),
            one_sided: true,
        }
        .canonicalized(),
    )
}

/// Lock 1 pairing over a completed local-extension round.
///
/// Reciprocal proposal pairs (`len == 2`) keep the strict reciprocal check and
/// never demote on mismatch. A lone proposal `A -> B` is promoted as strictly
/// exclusive one-sided iff all four exclusivity guards hold:
/// 1. `outgoing[A]` targets only `B`, with `A` not `AmbiguousDock`;
/// 2. `outgoing[B]` is empty and `B` is not `AmbiguousDock`;
/// 3. `incoming[B]` is sourced only from `A`;
/// 4. `incoming[A]` is empty (no competing `D -> A`).
pub fn pair_lock1_proposals(outcomes: &[LocalExtensionOutcome]) -> (Vec<JoinCandidate>, usize) {
    let mut outgoing: FxHashMap<SeedEnd, Vec<&DockProposal>> = FxHashMap::default();
    let mut incoming: FxHashMap<SeedEnd, Vec<&DockProposal>> = FxHashMap::default();
    let mut ambiguous_dock: FxHashSet<SeedEnd> = FxHashSet::default();
    let mut by_pair: FxHashMap<(SeedEnd, SeedEnd), Vec<DockProposal>> = FxHashMap::default();
    for outcome in outcomes {
        if outcome.stop_reason == StopReason::AmbiguousDock {
            ambiguous_dock.insert(outcome.source_end);
        }
        if let Some(p) = &outcome.proposal {
            outgoing.entry(p.source_end).or_default().push(p);
            incoming.entry(p.target_end).or_default().push(p);
            let key = if p.source_end <= p.target_end {
                (p.source_end, p.target_end)
            } else {
                (p.target_end, p.source_end)
            };
            by_pair.entry(key).or_default().push(p.clone());
        }
    }
    let mut pair_keys: Vec<(SeedEnd, SeedEnd)> = by_pair.keys().copied().collect();
    pair_keys.sort_unstable();
    let mut candidates: Vec<JoinCandidate> = Vec::new();
    let mut lock1_rejections = 0usize;
    for key in pair_keys {
        let proposals = by_pair.remove(&key).unwrap_or_default();
        match proposals.len() {
            2 => {
                let p_low = proposals
                    .iter()
                    .find(|p| p.source_end == key.0 && p.target_end == key.1);
                let p_high = proposals
                    .iter()
                    .find(|p| p.source_end == key.1 && p.target_end == key.0);
                let (Some(p_low), Some(p_high)) = (p_low, p_high) else {
                    lock1_rejections += 1;
                    continue;
                };
                let Some(cand) = check_reciprocal(p_low, p_high) else {
                    lock1_rejections += 1;
                    continue;
                };
                candidates.push(cand);
            }
            1 => {
                let p = &proposals[0];
                let a = p.source_end;
                let b = p.target_end;
                let a_out_only_b = !ambiguous_dock.contains(&a)
                    && outgoing
                        .get(&a)
                        .map_or(false, |list| list.len() == 1 && list[0].target_end == b);
                let b_has_no_outgoing = outgoing.get(&b).map_or(true, |list| list.is_empty())
                    && !ambiguous_dock.contains(&b);
                let b_in_only_a = incoming.get(&b).map_or(false, |list| list.len() == 1);
                let a_has_no_incoming = incoming.get(&a).map_or(true, |list| list.is_empty());
                if a_out_only_b && b_has_no_outgoing && b_in_only_a && a_has_no_incoming {
                    if let Some(cand) = promote_one_sided(p) {
                        candidates.push(cand);
                    } else {
                        lock1_rejections += 1;
                    }
                } else {
                    lock1_rejections += 1;
                }
            }
            _ => lock1_rejections += 1,
        }
    }
    (candidates, lock1_rejections)
}

// ---------------------------------------------------------------------------
// Anchor boundary, query-key and depth-profile helpers
// ---------------------------------------------------------------------------

fn unique_anchor_positions_in_x_interval(
    x_seq: &[u8],
    x_start: usize,
    x_end: usize,
    uniq: &SeedUniqIndex,
    seed: &SeedSeq,
    seq_is_rc: bool,
    x_region_offset: usize,
) -> Vec<usize> {
    let x_end = x_end.min(x_seq.len());
    if x_start >= x_end || x_end - x_start < 31 {
        return Vec::new();
    }
    let slice = &x_seq[x_start..x_end];
    let seed_len = seed.seq.len();
    let mut positions: Vec<usize> = Vec::new();
    scan_canonical_31(slice, |local_start, key, raw_is_rc| {
        let p = x_start + local_start;
        if p + 31 > x_end {
            return;
        }
        let Some((uid, upos, urc)) = uniq.unique_kmer(key) else {
            return;
        };
        if uid != seed.id {
            return;
        }
        if p < x_region_offset {
            return;
        }
        let q = p - x_region_offset;
        if q + 31 > seed_len {
            return;
        }
        let expected_pos = if seq_is_rc { seed_len - 31 - q } else { q };
        let expected_rc = if seq_is_rc { !raw_is_rc } else { raw_is_rc };
        if upos == expected_pos && urc == expected_rc {
            positions.push(p);
        }
    });
    positions.sort_unstable();
    positions.dedup();
    positions
}

fn rightmost_anchorable_boundary(
    x_seq: &[u8],
    interval_start: usize,
    interval_end: usize,
    uniq: &SeedUniqIndex,
    seed: &SeedSeq,
    seq_is_rc: bool,
    x_region_offset: usize,
    max_read_span: usize,
) -> Option<usize> {
    if max_read_span < LOCK2_MIN_ANCHOR_DEPTH {
        return None;
    }
    let positions = unique_anchor_positions_in_x_interval(
        x_seq,
        interval_start,
        interval_end,
        uniq,
        seed,
        seq_is_rc,
        x_region_offset,
    );
    if positions.len() < 2 {
        return None;
    }
    // O(N) two-pointer scan: positions[i] < positions[j] are non-overlapping
    // unique 31-mers that fit inside one read iff
    // `positions[j] >= positions[i] + 31`
    // and `positions[j] + 31 - positions[i] <= max_read_span`.
    let mut best: Option<usize> = None;
    let mut i = 0usize;
    for j in 1..positions.len() {
        while i + 1 < j && positions[i + 1] + 31 <= positions[j] {
            i += 1;
        }
        if positions[i] + 31 <= positions[j] && positions[j] + 31 - positions[i] <= max_read_span {
            best = Some(positions[j] + 31);
        }
    }
    best
}

fn leftmost_anchorable_boundary(
    x_seq: &[u8],
    interval_start: usize,
    interval_end: usize,
    uniq: &SeedUniqIndex,
    seed: &SeedSeq,
    seq_is_rc: bool,
    x_region_offset: usize,
    max_read_span: usize,
) -> Option<usize> {
    if max_read_span < LOCK2_MIN_ANCHOR_DEPTH {
        return None;
    }
    let positions = unique_anchor_positions_in_x_interval(
        x_seq,
        interval_start,
        interval_end,
        uniq,
        seed,
        seq_is_rc,
        x_region_offset,
    );
    if positions.len() < 2 {
        return None;
    }
    // O(N) two-pointer scan for the first i with a non-overlapping
    // j > i that fits inside one read of `max_read_span`.
    let mut j = 1usize;
    for i in 0..positions.len() - 1 {
        if j <= i {
            j = i + 1;
        }
        while j < positions.len() && positions[j] < positions[i] + 31 {
            j += 1;
        }
        if j >= positions.len() {
            break;
        }
        if positions[j] + 31 - positions[i] <= max_read_span {
            return Some(positions[i]);
        }
    }
    None
}

fn collect_31_keys_interval(seq: &[u8], start: usize, end: usize, out: &mut Vec<u64>) {
    let end = end.min(seq.len());
    if start >= end || end - start < 31 {
        return;
    }
    scan_canonical_31(&seq[start..end], |_local, key, _| out.push(key));
}

fn collect_31_keys_around_x(x_seq: &[u8], start: usize, end: usize, out: &mut Vec<u64>) {
    let end = end.min(x_seq.len());
    if start >= end || end - start < 31 {
        return;
    }
    scan_canonical_31(&x_seq[start..end], |local, key, _| {
        if start + local + 31 <= end {
            out.push(key);
        }
    });
}

fn collect_seed_flank_keys(seed: &SeedSeq, out: &mut Vec<u64>) {
    let len = seed.seq.len();
    if len < 31 {
        return;
    }
    let flank = len.min(100);
    if seed.is_circular {
        // Mirror `DepthProfile::seed_flank_baseline` exactly, including the
        // 30 wraparound starts `[len - 30, len)`.
        let max_off = flank.saturating_sub(31);
        for p in 0..=max_off {
            if let Some(key) = canonical_31_key_at(&seed.seq, p, true) {
                out.push(key);
            }
        }
        for p in (len - flank)..len {
            if let Some(key) = canonical_31_key_at(&seed.seq, p, true) {
                out.push(key);
            }
        }
    } else {
        collect_31_keys_interval(&seed.seq, 0, flank, out);
        collect_31_keys_interval(&seed.seq, len - flank, len, out);
    }
}

// ---------------------------------------------------------------------------
// Exact bridge / unrelated seed matching for Lock 4.4
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct BridgeMatch {
    pub seed_id: u32,
    pub seed_start: usize,
    pub bridge_start: usize,
    pub length: usize,
    pub reverse_strand: bool,
    pub circular: bool,
}

fn exact_31_hash_map(seq: &[u8]) -> FxHashMap<u64, Vec<usize>> {
    let mut map: FxHashMap<u64, Vec<usize>> = FxHashMap::default();
    if seq.len() < 31 {
        return map;
    }
    let mask = (1u64 << 62) - 1;
    let mut fwd = 0u64;
    let mut run = 0usize;
    for (pos, &b) in seq.iter().enumerate() {
        if !is_acgt_ascii(b) {
            fwd = 0;
            run = 0;
            continue;
        }
        fwd = ((fwd << 2) | ASCII_TO_2BIT[b as usize] as u64) & mask;
        run += 1;
        if run >= 31 {
            let start = pos + 1 - 31;
            map.entry(fwd).or_default().push(start);
        }
    }
    map
}

fn maximal_exact_matches<'a>(
    j: &[u8],
    j_map: &FxHashMap<u64, Vec<usize>>,
    t: &[u8],
    only_start_before: Option<usize>,
) -> Vec<(usize, usize, usize)> {
    let mut out: HashSetLike = FxHashSet::default();
    let mut results = Vec::new();
    if j.len() < 31 || t.len() < 31 {
        return results;
    }
    let mask = (1u64 << 62) - 1;
    let mut fwd = 0u64;
    let mut run = 0usize;
    for (pos, &b) in t.iter().enumerate() {
        if !is_acgt_ascii(b) {
            fwd = 0;
            run = 0;
            continue;
        }
        fwd = ((fwd << 2) | ASCII_TO_2BIT[b as usize] as u64) & mask;
        run += 1;
        if run < 31 {
            continue;
        }
        let t_start_seed = pos + 1 - 31;
        if let Some(limit) = only_start_before {
            if t_start_seed >= limit {
                break;
            }
        }
        if let Some(j_starts) = j_map.get(&fwd) {
            for &j_seed_start in j_starts {
                if j[j_seed_start..j_seed_start + 31] != t[t_start_seed..t_start_seed + 31] {
                    continue;
                }
                let mut js = j_seed_start;
                let mut ts = t_start_seed;
                while js > 0 && ts > 0 && j[js - 1] == t[ts - 1] {
                    js -= 1;
                    ts -= 1;
                }
                let mut je = j_seed_start + 31;
                let mut te = t_start_seed + 31;
                while je < j.len() && te < t.len() && j[je] == t[te] {
                    je += 1;
                    te += 1;
                }
                let len = je - js;
                if len >= 31 && out.insert((js, ts, len)) {
                    results.push((js, ts, len));
                }
            }
        }
    }
    results
}

type HashSetLike = FxHashSet<(usize, usize, usize)>;

fn find_bridge_matches_to_unrelated(
    bridge: &[u8],
    a_id: u32,
    b_id: u32,
    seeds: &[SeedSeq],
    seed_rcs: &[Vec<u8>],
) -> Vec<BridgeMatch> {
    if bridge.len() < 31 {
        return Vec::new();
    }
    let j_map = exact_31_hash_map(bridge);
    let mut matches: Vec<BridgeMatch> = Vec::new();
    for (seed_idx, seed) in seeds.iter().enumerate() {
        if seed.id == a_id || seed.id == b_id || seed.seq.len() < 31 {
            continue;
        }
        let len = seed.seq.len();
        let oriented_slices: [&[u8]; 2] = [
            seed.seq.as_slice(),
            seed_rcs.get(seed_idx).map(|v| v.as_slice()).unwrap_or(&[]),
        ];
        for (orient_idx, oriented) in oriented_slices.iter().enumerate() {
            let reverse_strand = orient_idx == 1;
            if oriented.is_empty() {
                continue;
            }
            if seed.is_circular {
                let repeats = ((len + bridge.len() + 31) / len).max(2);
                let mut text = Vec::with_capacity(len * repeats);
                for _ in 0..repeats {
                    text.extend_from_slice(oriented);
                }
                let found = maximal_exact_matches(bridge, &j_map, &text, Some(len));
                for (js, ts, mlen) in found {
                    let t_mod = ts % len;
                    let seed_start = if reverse_strand {
                        (len as i64 - t_mod as i64 - mlen as i64).rem_euclid(len as i64) as usize
                    } else {
                        t_mod
                    };
                    matches.push(BridgeMatch {
                        seed_id: seed.id,
                        seed_start,
                        bridge_start: js,
                        length: mlen,
                        reverse_strand,
                        circular: true,
                    });
                }
            } else {
                let found = maximal_exact_matches(bridge, &j_map, oriented, None);
                for (js, ts, mlen) in found {
                    if ts + mlen > len {
                        continue;
                    }
                    let seed_start = if reverse_strand { len - ts - mlen } else { ts };
                    matches.push(BridgeMatch {
                        seed_id: seed.id,
                        seed_start,
                        bridge_start: js,
                        length: mlen,
                        reverse_strand,
                        circular: false,
                    });
                }
            }
        }
    }
    matches.sort();
    matches.dedup();
    matches
}

fn canonical_31_key_at(seq: &[u8], start: usize, circular: bool) -> Option<u64> {
    let len = seq.len();
    if len < 31 {
        return None;
    }
    let mut buf = [0u8; 31];
    for i in 0..31 {
        let idx = if circular {
            (start + i) % len
        } else {
            if start + i >= len {
                return None;
            }
            start + i
        };
        buf[i] = seq[idx];
    }
    let kmer = Kmer9::from_ascii(&buf, 31)?;
    let (canon, _) = kmer.canonicalize(31);
    Some(canon.w[0])
}

struct DepthProfile<'a> {
    index: Option<&'a ValidationIndex>,
    cache: FxHashMap<u64, u32>,
}

impl<'a> DepthProfile<'a> {
    fn new(index: &'a ValidationIndex) -> Self {
        Self {
            index: Some(index),
            cache: FxHashMap::default(),
        }
    }

    fn from_cache(cache: FxHashMap<u64, u32>) -> Self {
        Self { index: None, cache }
    }

    fn depth_of_index_key(index: &ValidationIndex, key: u64) -> u32 {
        let mut last_pair: Option<u32> = None;
        let mut count: u32 = 0;
        for &posting in index.query(key) {
            if is_sr_posting(posting) {
                // Postings are sorted ascending; all SR-tagged ordinals follow
                // every PE ordinal, so remaining entries are SR-only.
                break;
            }
            let pair_id = pe_ord_pair_id(posting);
            if last_pair != Some(pair_id) {
                count = count.saturating_add(1);
                last_pair = Some(pair_id);
            }
        }
        count
    }

    /// Exact distinct-source-pair k=31 depth from corrected PE mates only
    /// (SR postings are excluded from the physical copy-number measurement).
    fn depth_of_key(&mut self, key: u64) -> u32 {
        if let Some(&d) = self.cache.get(&key) {
            return d;
        }
        let count = match self.index {
            Some(index) => Self::depth_of_index_key(index, key),
            None => 0,
        };
        self.cache.insert(key, count);
        count
    }

    fn seed_interval_depths(&mut self, seed: &SeedSeq, start: usize, match_len: usize) -> Vec<u32> {
        let mut out = Vec::new();
        if match_len < 31 {
            return out;
        }
        let n_vertices = match_len - 30;
        for i in 0..n_vertices {
            let p = if seed.is_circular {
                (start + i) % seed.seq.len()
            } else {
                start + i
            };
            if let Some(key) = canonical_31_key_at(&seed.seq, p, seed.is_circular) {
                out.push(self.depth_of_key(key));
            }
        }
        out
    }

    fn seed_flank_baseline(&mut self, seed: &SeedSeq) -> Option<u32> {
        let len = seed.seq.len();
        if len < 31 {
            return None;
        }
        let flank = len.min(100);
        let mut depths = Vec::new();
        if seed.is_circular {
            let max_off = flank.saturating_sub(31);
            for p in 0..=max_off {
                if let Some(key) = canonical_31_key_at(&seed.seq, p, true) {
                    depths.push(self.depth_of_key(key));
                }
            }
            for p in (len - flank)..len {
                if let Some(key) = canonical_31_key_at(&seed.seq, p, true) {
                    depths.push(self.depth_of_key(key));
                }
            }
        } else {
            let max_start_first = flank.saturating_sub(31);
            for p in 0..=max_start_first {
                if let Some(key) = canonical_31_key_at(&seed.seq, p, false) {
                    depths.push(self.depth_of_key(key));
                }
            }
            let last_start_min = len - flank;
            for p in last_start_min..=(len - 31) {
                if let Some(key) = canonical_31_key_at(&seed.seq, p, false) {
                    depths.push(self.depth_of_key(key));
                }
            }
        }
        lower_median_u32(&mut depths)
    }
}

fn count_exact_physical_loci(seeds: &[SeedSeq], pattern: &[u8]) -> usize {
    if pattern.len() < 31 {
        return 0;
    }
    let rc = reverse_complement_ascii(pattern);
    let mut loci: FxHashSet<(u32, usize)> = FxHashSet::default();
    for seed in seeds {
        if seed.seq.len() < pattern.len() && !seed.is_circular {
            continue;
        }
        if seed.is_circular {
            let len = seed.seq.len();
            let repeats = (pattern.len() / len.max(1)).max(1) + 2;
            let mut text = Vec::with_capacity(len * repeats);
            for _ in 0..repeats {
                text.extend_from_slice(&seed.seq);
            }
            for pat in [&pattern[..], &rc[..]] {
                if text.len() < pat.len() {
                    continue;
                }
                for start in 0..len {
                    if start + pat.len() <= text.len() && &text[start..start + pat.len()] == pat {
                        loci.insert((seed.id, start));
                    }
                }
            }
        } else {
            for pat in [&pattern[..], &rc[..]] {
                if pat.len() > seed.seq.len() {
                    continue;
                }
                for start in 0..=(seed.seq.len() - pat.len()) {
                    if &seed.seq[start..start + pat.len()] == pat {
                        loci.insert((seed.id, start));
                    }
                }
            }
        }
    }
    loci.len()
}

// ---------------------------------------------------------------------------
// Lock 3 competition helper
// ---------------------------------------------------------------------------

fn endpoint_distance_to_boundary(
    seed_len: usize,
    read_len: usize,
    placement: &crate::skesa_v2::local_index::Placement,
) -> Option<(SeedEnd, usize)> {
    if placement.start + read_len > seed_len {
        return None;
    }
    if placement.is_rc {
        let end = SeedEnd::new(placement.seed_id, TerminusSide::Left);
        // 3' end at start, outer 5' at start+read_len; distance from endpoint.
        Some((end, placement.start + read_len))
    } else {
        let end = SeedEnd::new(placement.seed_id, TerminusSide::Right);
        Some((end, seed_len - placement.start))
    }
}

#[derive(Clone, Copy, Debug)]
struct CompetitionEntry {
    other: SeedEnd,
    d_self: u32,
    d_other: u32,
}

/// Per-round cached Lock 3 endpoint competition evidence.
///
/// Built by scanning the PE pool exactly once per round (in deterministic
/// contiguous chunks) instead of rescanning every pair for every candidate
/// endpoint.  Only pairs touching a requested endpoint are retained.
#[derive(Clone, Debug, Default)]
struct RoundCompetitionIndex {
    by_endpoint: FxHashMap<SeedEnd, Vec<CompetitionEntry>>,
}

fn pair_competition_endpoints(
    pid: u32,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    uniq: &SeedUniqIndex,
    r1: &mut Vec<u8>,
    r2: &mut Vec<u8>,
) -> Option<(SeedEnd, u32, SeedEnd, u32)> {
    let ord0 = pid.saturating_mul(2);
    let ord1 = ord0.saturating_add(1);
    if (ord1 as usize) >= pe.mate_count() {
        return None;
    }
    pe.decode_mate_into(ord0, r1);
    pe.decode_mate_into(ord1, r2);
    let p1 = uniq.unique_placement(seeds, r1)?;
    let p2 = uniq.unique_placement(seeds, r2)?;
    let s1 = find_seed_ref(seeds, p1.seed_id)?;
    let s2 = find_seed_ref(seeds, p2.seed_id)?;
    if s1.is_circular || s2.is_circular {
        return None;
    }
    if s1.seq.len() < MIN_TRUSTED_SEED_LEN || s2.seq.len() < MIN_TRUSTED_SEED_LEN {
        return None;
    }
    let (e1, d1) = endpoint_distance_to_boundary(s1.seq.len(), r1.len(), &p1)?;
    let (e2, d2) = endpoint_distance_to_boundary(s2.seq.len(), r2.len(), &p2)?;
    if e1 == e2 {
        return None;
    }
    Some((
        e1,
        d1.min(u32::MAX as usize) as u32,
        e2,
        d2.min(u32::MAX as usize) as u32,
    ))
}

impl RoundCompetitionIndex {
    const CHUNK_PAIRS: usize = 16_384;

    fn scan_chunk(
        chunk_idx: usize,
        pair_count: usize,
        seeds: &[SeedSeq],
        pe: &PackedPePool,
        uniq: &SeedUniqIndex,
        needed: &FxHashSet<SeedEnd>,
    ) -> FxHashMap<SeedEnd, Vec<CompetitionEntry>> {
        let start = chunk_idx.saturating_mul(Self::CHUNK_PAIRS);
        let end = start.saturating_add(Self::CHUNK_PAIRS).min(pair_count);
        let mut out: FxHashMap<SeedEnd, Vec<CompetitionEntry>> = FxHashMap::default();
        if start >= end {
            return out;
        }
        let mut r1 = Vec::new();
        let mut r2 = Vec::new();
        for pid_idx in start..end {
            let pid = pid_idx as u32;
            let Some((e1, d1, e2, d2)) =
                pair_competition_endpoints(pid, seeds, pe, uniq, &mut r1, &mut r2)
            else {
                continue;
            };
            if needed.contains(&e1) {
                out.entry(e1).or_default().push(CompetitionEntry {
                    other: e2,
                    d_self: d1,
                    d_other: d2,
                });
            }
            if needed.contains(&e2) {
                out.entry(e2).or_default().push(CompetitionEntry {
                    other: e1,
                    d_self: d2,
                    d_other: d1,
                });
            }
        }
        out
    }

    fn build(
        pool: Option<&rayon::ThreadPool>,
        seeds: &[SeedSeq],
        pe: &PackedPePool,
        uniq: &SeedUniqIndex,
        needed: &FxHashSet<SeedEnd>,
    ) -> Self {
        let pair_count = pe.pair_count().min(pe.mate_count() / 2);
        let n_chunks = pair_count.div_ceil(Self::CHUNK_PAIRS).max(1);
        let per_chunk: Vec<FxHashMap<SeedEnd, Vec<CompetitionEntry>>> = match pool {
            Some(p) => p.install(|| {
                (0..n_chunks)
                    .into_par_iter()
                    .map(|ci| Self::scan_chunk(ci, pair_count, seeds, pe, uniq, needed))
                    .collect()
            }),
            None => (0..n_chunks)
                .map(|ci| Self::scan_chunk(ci, pair_count, seeds, pe, uniq, needed))
                .collect(),
        };
        let mut by_endpoint: FxHashMap<SeedEnd, Vec<CompetitionEntry>> = FxHashMap::default();
        for mut chunk_map in per_chunk {
            let mut keys: Vec<SeedEnd> = chunk_map.keys().copied().collect();
            keys.sort_unstable();
            for ep in keys {
                if let Some(mut entries) = chunk_map.remove(&ep) {
                    by_endpoint.entry(ep).or_default().append(&mut entries);
                }
            }
        }
        Self { by_endpoint }
    }

    fn endpoint_support(
        &self,
        endpoint: SeedEnd,
        partner: SeedEnd,
        gap: i64,
        calib: &InsertCalibration,
    ) -> (u64, u64) {
        let Some(entries) = self.by_endpoint.get(&endpoint) else {
            return (0, 0);
        };
        let sigma = calib.sigma.max(1.0);
        let max_support_len = calib.mu + 6.0 * sigma;
        let min_support_len = (calib.mu - 6.0 * sigma).max(0.0);
        let alt_bound = calib.mu + 4.0 * sigma;
        let mut proposed: u64 = 0;
        let mut alternatives: FxHashMap<SeedEnd, u64> = FxHashMap::default();
        for entry in entries {
            if entry.other == partner {
                let l = entry.d_self as i64 + gap + entry.d_other as i64;
                let lf = l as f64;
                if lf > 0.0 && lf >= min_support_len && lf <= max_support_len {
                    proposed = proposed.saturating_add(1);
                }
            } else if (entry.d_self as u64 + entry.d_other as u64) as f64 <= alt_bound {
                let slot = alternatives.entry(entry.other).or_insert(0);
                *slot = slot.saturating_add(1);
            }
        }
        let r = alternatives.values().copied().max().unwrap_or(0);
        (proposed, r)
    }
}

fn competition_for_endpoint(
    endpoint: SeedEnd,
    partner: SeedEnd,
    gap: i64,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
) -> (u64, u64) {
    let mut needed: FxHashSet<SeedEnd> = FxHashSet::default();
    needed.insert(endpoint);
    let index = RoundCompetitionIndex::build(None, seeds, pe, uniq, &needed);
    index.endpoint_support(endpoint, partner, gap, calib)
}

/// Public Lock-3 helper used by adversarial boundary tests.
pub fn competition_support_for_endpoint(
    endpoint: SeedEnd,
    partner: SeedEnd,
    gap: i64,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
) -> (u64, u64) {
    competition_for_endpoint(endpoint, partner, gap, seeds, pe, uniq, calib)
}

fn max_record_len_in_pools(pe: &PackedPePool, sr: &PackedSuperReadPool) -> usize {
    let mut max_len = 0usize;
    for w in pe.offsets.windows(2) {
        let l = w[1].saturating_sub(w[0]) as usize;
        if l > max_len {
            max_len = l;
        }
    }
    for w in sr.offsets.windows(2) {
        let l = w[1].saturating_sub(w[0]) as usize;
        if l > max_len {
            max_len = l;
        }
    }
    max_len
}

fn alignment_flank_has_two_unique_anchors(
    x_seq: &[u8],
    aligned_forward: &[u8],
    placement_start: usize,
    is_rc_placement: bool,
    portion_start: usize,
    portion_end: usize,
    uniq: &SeedUniqIndex,
    seed: &SeedSeq,
    seed_seq_is_rc: bool,
    x_region_offset: usize,
) -> bool {
    let place_end = placement_start.saturating_add(aligned_forward.len());
    let start = portion_start.max(placement_start);
    let end = portion_end.min(place_end).min(x_seq.len());
    if start + 31 > end {
        return false;
    }
    let _ = is_rc_placement;
    let seed_len = seed.seq.len();
    let mut positions: Vec<usize> = Vec::new();
    for p in start..=(end - 31) {
        let off = p - placement_start;
        if off + 31 > aligned_forward.len() {
            continue;
        }
        let x_win = &x_seq[p..p + 31];
        let a_win = &aligned_forward[off..off + 31];
        if x_win != a_win || !x_win.iter().all(|&b| is_acgt_ascii(b)) {
            continue;
        }
        let Some(kmer) = Kmer9::from_ascii(a_win, 31) else {
            continue;
        };
        let (canon, raw_is_rc) = kmer.canonicalize(31);
        let Some((uid, upos, urc)) = uniq.unique_kmer(canon.w[0]) else {
            continue;
        };
        if uid != seed.id || p < x_region_offset {
            continue;
        }
        let q = p - x_region_offset;
        if q + 31 > seed_len {
            continue;
        }
        let expected_pos = if seed_seq_is_rc { seed_len - 31 - q } else { q };
        let expected_rc = if seed_seq_is_rc {
            !raw_is_rc
        } else {
            raw_is_rc
        };
        if upos == expected_pos && urc == expected_rc {
            positions.push(p);
        }
    }
    if positions.len() < 2 {
        return false;
    }
    positions.sort_unstable();
    for i in 0..positions.len() {
        for j in (i + 1)..positions.len() {
            if positions[j] >= positions[i] + 31 {
                return true;
            }
        }
    }
    false
}

fn collect_candidate_pairs_all(
    index: &ValidationIndex,
    keys: &[u64],
    sr_pool: &PackedSuperReadPool,
    posting_cap: usize,
) -> (Vec<u32>, usize) {
    let mut pairs: Vec<u32> = Vec::new();
    let mut filtered_repeat_keys = 0usize;
    for &key in keys {
        let postings = index.query(key);
        if postings.len() > posting_cap {
            filtered_repeat_keys += 1;
            continue;
        }
        for &posting in postings {
            if is_sr_posting(posting) {
                if let Some(pid) = sr_pool.pair_id(untag_sr_ord(posting)) {
                    pairs.push(pid);
                }
            } else {
                pairs.push(pe_ord_pair_id(posting));
            }
        }
    }
    pairs.sort_unstable();
    pairs.dedup();
    (pairs, filtered_repeat_keys)
}

fn build_validation_index_counted(
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    keys: &[u64],
    max_index_build_keys: &AtomicUsize,
) -> Result<ValidationIndex> {
    max_index_build_keys.fetch_max(keys.len(), AtomicOrdering::Relaxed);
    ValidationIndex::build_for_keys(pe, sr, keys)
}

fn collect_candidate_pairs_chunked(
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    keys: &[u64],
    posting_cap: usize,
    max_keys: usize,
    max_index_build_keys: &AtomicUsize,
) -> Result<(Vec<u32>, usize)> {
    let chunk_limit = max_keys.max(1);
    let mut pairs: Vec<u32> = Vec::new();
    let mut filtered_repeat_keys = 0usize;
    for chunk in keys.chunks(chunk_limit) {
        let index = build_validation_index_counted(pe, sr, chunk, max_index_build_keys)?;
        let (chunk_pairs, chunk_filtered) =
            collect_candidate_pairs_all(&index, chunk, sr, posting_cap);
        pairs.extend(chunk_pairs);
        filtered_repeat_keys = filtered_repeat_keys.saturating_add(chunk_filtered);
        drop(index);
    }
    pairs.sort_unstable();
    pairs.dedup();
    Ok((pairs, filtered_repeat_keys))
}

fn collect_depth_profile_keys(seeds: &[SeedSeq], matches: &[BridgeMatch]) -> Vec<u64> {
    let mut keys: Vec<u64> = Vec::new();
    let mut matched_seed_ids: BTreeSet<u32> = BTreeSet::new();
    for m in matches {
        matched_seed_ids.insert(m.seed_id);
        let Some(cseed) = find_seed_ref(seeds, m.seed_id) else {
            continue;
        };
        if cseed.is_circular {
            let len = cseed.seq.len();
            if len > 0 {
                for i in 0..m.length.saturating_sub(30) {
                    let p = (m.seed_start + i) % len;
                    if let Some(key) = canonical_31_key_at(&cseed.seq, p, true) {
                        keys.push(key);
                    }
                }
            }
        } else if m.seed_start + m.length <= cseed.seq.len() {
            collect_31_keys_interval(&cseed.seq, m.seed_start, m.seed_start + m.length, &mut keys);
        }
    }
    for cid in matched_seed_ids {
        if let Some(cseed) = find_seed_ref(seeds, cid) {
            collect_seed_flank_keys(cseed, &mut keys);
        }
    }
    keys.sort_unstable();
    keys.dedup();
    keys
}

fn prebuild_depth_profile_cache(
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    seeds: &[SeedSeq],
    matches: &[BridgeMatch],
    max_keys: usize,
    max_index_build_keys: &AtomicUsize,
) -> Result<FxHashMap<u64, u32>> {
    let keys = collect_depth_profile_keys(seeds, matches);
    let chunk_limit = max_keys.max(1);
    let mut cache: FxHashMap<u64, u32> = FxHashMap::default();
    cache.reserve(keys.len());
    for chunk in keys.chunks(chunk_limit) {
        let index = build_validation_index_counted(pe, sr, chunk, max_index_build_keys)?;
        for &key in chunk {
            let depth = DepthProfile::depth_of_index_key(&index, key);
            cache.insert(key, depth);
        }
        drop(index);
    }
    Ok(cache)
}

fn validation_posting_cap(
    seeds: &[SeedSeq],
    calib: &InsertCalibration,
    c1_override: Option<u32>,
) -> usize {
    let c1_approx = match c1_override.filter(|&c| c > 0) {
        Some(c1) => c1 as f64,
        None => {
            let mut c1_positive: Vec<u32> = seeds
                .iter()
                .map(|s| s.c1_origin)
                .filter(|&c| c > 0)
                .collect();
            if !c1_positive.is_empty() {
                c1_positive.sort_unstable();
                c1_positive[c1_positive.len() / 2] as f64
            } else {
                let denom = calib.domain_bases.max(1) as f64;
                let est = calib.eligible_pairs as f64 * calib.mu / denom;
                if est.is_finite() && est > 0.0 {
                    est
                } else {
                    0.0
                }
            }
        }
    };
    if c1_approx <= 0.0 {
        VALIDATION_POSTING_CAP_FLOOR
    } else {
        ((VALIDATION_POSTING_CAP_MULTIPLIER * c1_approx).ceil() as usize)
            .max(VALIDATION_POSTING_CAP_FLOOR)
    }
}

fn subsample_candidate_pairs(pairs: Vec<u32>, cap: usize) -> (Vec<u32>, usize, bool) {
    let total = pairs.len();
    if total <= cap {
        return (pairs, total, false);
    }
    let mut ranked: Vec<(u64, u32)> = pairs
        .into_iter()
        .map(|pid| (mix64(pid as u64), pid))
        .collect();
    ranked.sort_unstable();
    ranked.truncate(cap);
    let mut out: Vec<u32> = ranked.into_iter().map(|(_, pid)| pid).collect();
    out.sort_unstable();
    (out, total, true)
}

fn pair_union_window_ranges(
    win_start: usize,
    win_len: usize,
    intervals: &[(usize, usize)],
) -> Vec<(usize, usize)> {
    if win_len < 100 || intervals.is_empty() {
        return Vec::new();
    }
    let max_k = win_len - 100;
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    for &(s, e) in intervals {
        if e <= win_start || s >= win_start + win_len || s >= e {
            continue;
        }
        let k_min_i = s as i64 - win_start as i64 - 99;
        let k_max_i = e as i64 - win_start as i64 - 1;
        let k_min = k_min_i.max(0) as usize;
        let k_max = k_max_i.min(max_k as i64);
        if k_max < 0 {
            continue;
        }
        let k_max_u = k_max as usize;
        if k_min <= k_max_u {
            ranges.push((k_min, k_max_u));
        }
    }
    if ranges.is_empty() {
        return ranges;
    }
    ranges.sort_unstable();
    let mut merged: Vec<(usize, usize)> = Vec::new();
    for (a, b) in ranges {
        if let Some(last) = merged.last_mut() {
            if a <= last.1.saturating_add(1) {
                if b > last.1 {
                    last.1 = b;
                }
                continue;
            }
        }
        merged.push((a, b));
    }
    merged
}

/// Applies the preserved Lock 4 discordance veto over window-start arrays
/// (`d >= 3 && 4*d >= t` for every `LOCK4_DISCORDANCE_WINDOW`-wide start) and
/// reports the worst `discordant[k] / informative[k]` ratio across all
/// `k` with `informative[k] > 0` (u128 cross-multiplication, first
/// informative window initializes explicitly, ties prefer larger discordant).
pub fn lock4_discordance_veto(
    discordant: &[u32],
    informative: &[u32],
    window: usize,
) -> (bool, u64, u64) {
    let len = discordant.len().min(informative.len());
    let mut rejected = false;
    if window > 0 && len >= window {
        for k in 0..=(len - window) {
            let d = discordant[k] as u64;
            let t = informative[k] as u64;
            if d >= 3 && d.saturating_mul(4) >= t {
                rejected = true;
            }
        }
    }
    let mut max_num = 0u64;
    let mut max_den = 0u64;
    let mut initialized = false;
    for k in 0..len {
        let t = informative[k] as u64;
        if t == 0 {
            continue;
        }
        let d = discordant[k] as u64;
        if !initialized {
            max_num = d;
            max_den = t;
            initialized = true;
            continue;
        }
        let lhs = (d as u128) * (max_den as u128);
        let rhs = (max_num as u128) * (t as u128);
        if lhs > rhs || (lhs == rhs && d > max_num) {
            max_num = d;
            max_den = t;
        }
    }
    (rejected, max_num, max_den)
}

/// Collects the exact validation query key union (`x_keys`) and the full
/// candidate validation key set (`all_keys`, including matched-seed support
/// and flank keys) for an already-validated join geometry.
fn collect_join_validation_keys(
    seeds: &[SeedSeq],
    x_seq: &[u8],
    x_a: usize,
    x_b: usize,
    win_start: usize,
    win_end: usize,
    matches: &[BridgeMatch],
    calib: &InsertCalibration,
    max_record_len: usize,
) -> (Vec<u64>, Vec<u64>) {
    let x_len = x_seq.len();
    let pad = max_record_len.min(4096).max(256);
    let mut x_keys: Vec<u64> = Vec::new();
    collect_31_keys_around_x(
        x_seq,
        win_start.saturating_sub(pad),
        win_end.saturating_add(pad).min(x_len),
        &mut x_keys,
    );
    let lock2_pad = pad.saturating_add(calib.m).max(512);
    collect_31_keys_around_x(
        x_seq,
        x_a.saturating_sub(lock2_pad),
        (x_a + lock2_pad).min(x_len),
        &mut x_keys,
    );
    collect_31_keys_around_x(
        x_seq,
        x_b.saturating_sub(lock2_pad),
        (x_b + lock2_pad).min(x_len),
        &mut x_keys,
    );
    x_keys.sort_unstable();
    x_keys.dedup();
    let mut all_keys = x_keys.clone();
    let mut matched_seed_ids: BTreeSet<u32> = BTreeSet::new();
    for m in matches {
        matched_seed_ids.insert(m.seed_id);
        if let Some(cseed) = find_seed_ref(seeds, m.seed_id) {
            if cseed.is_circular {
                let len = cseed.seq.len();
                if len > 0 {
                    for i in 0..m.length.saturating_sub(30) {
                        let p = (m.seed_start + i) % len;
                        if let Some(key) = canonical_31_key_at(&cseed.seq, p, true) {
                            all_keys.push(key);
                        }
                    }
                }
            } else if m.seed_start + m.length <= cseed.seq.len() {
                collect_31_keys_interval(
                    &cseed.seq,
                    m.seed_start,
                    m.seed_start + m.length,
                    &mut all_keys,
                );
            }
        }
    }
    for cid in matched_seed_ids {
        if let Some(cseed) = find_seed_ref(seeds, cid) {
            collect_seed_flank_keys(cseed, &mut all_keys);
        }
    }
    all_keys.sort_unstable();
    all_keys.dedup();
    (x_keys, all_keys)
}

/// Collects a candidate's `all_keys` for the shared per-round
/// `ValidationIndex` union.  Returns `None` when the candidate is rejected by
/// an early structural/geometry gate (such candidates never reach Lock 2+).
fn candidate_validation_keys(
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    seed_index: &GlobalSeedAnchorIndex,
    max_record_len: usize,
    candidate_in: &JoinCandidate,
) -> Option<Vec<u64>> {
    let cand = candidate_in.canonicalized();
    let source_seed = find_seed_ref(seeds, cand.source_end.seed_id)?;
    let target_seed = find_seed_ref(seeds, cand.target_end.seed_id)?;
    if source_seed.is_circular || target_seed.is_circular {
        return None;
    }
    if source_seed.seq.len() < MIN_TRUSTED_SEED_LEN || target_seed.seq.len() < MIN_TRUSTED_SEED_LEN
    {
        return None;
    }
    if cand.source_end == cand.target_end {
        return None;
    }
    if cand.source_end.seed_id == cand.target_end.seed_id
        && cand.source_end.side == cand.target_end.side
    {
        return None;
    }
    let a_seq = oriented_seed_sequence(source_seed, cand.source_end);
    let b_seq = inward_seed_sequence(target_seed, cand.target_end);
    let a_is_rc = cand.source_end.is_rc_orientation();
    let b_is_rc = !cand.target_end.is_rc_orientation();
    let a0 = a_seq.len();
    let b_len = b_seq.len();
    let (x_seq, b0): (Vec<u8>, usize) = if cand.gap > 0 {
        if cand.bridge.len() != cand.gap as usize {
            return None;
        }
        let b0 = a0.checked_add(cand.gap as usize)?;
        let mut x = Vec::with_capacity(a0 + cand.bridge.len() + b_len);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&cand.bridge);
        x.extend_from_slice(&b_seq);
        (x, b0)
    } else if cand.gap == 0 {
        if !cand.bridge.is_empty() {
            return None;
        }
        let mut x = Vec::with_capacity(a0 + b_len);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&b_seq);
        (x, a0)
    } else {
        if !cand.bridge.is_empty() {
            return None;
        }
        let overlap_i = cand.gap.checked_neg()?;
        if overlap_i <= 0 {
            return None;
        }
        let overlap_i = overlap_i as usize;
        if overlap_i >= a0 || overlap_i >= b_len {
            return None;
        }
        let b0 = a0 - overlap_i;
        if a_seq[b0..] != b_seq[..overlap_i] {
            return None;
        }
        let mut x = Vec::with_capacity(a0 + b_len - overlap_i);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&b_seq[overlap_i..]);
        (x, b0)
    };
    let x_len = x_seq.len();
    if b0 + b_len != x_len {
        return None;
    }
    let fa_end = a0.min(b0);
    let fb_start = a0.max(b0);
    let max_read_span = if calib.median_read_len > 0 {
        calib.median_read_len
    } else {
        median_pe_read_len(pe)
    };
    let x_a = rightmost_anchorable_boundary(
        &x_seq,
        0,
        fa_end,
        uniq,
        source_seed,
        a_is_rc,
        0,
        max_read_span,
    )?;
    let x_b = leftmost_anchorable_boundary(
        &x_seq,
        fb_start,
        x_len,
        uniq,
        target_seed,
        b_is_rc,
        b0,
        max_read_span,
    )?;
    let g_eff = ((x_b as i64 - x_a as i64).max(0)) as f64;
    crossing_moments_for_candidate(calib, source_seed.id, target_seed.id, g_eff).ok()?;
    let (win_start, win_end) = if cand.gap > 0 {
        if a0 < LOCK4_FLANK_BASES || b0.saturating_add(LOCK4_FLANK_BASES) > x_len {
            return None;
        }
        (a0 - LOCK4_FLANK_BASES, b0 + LOCK4_FLANK_BASES)
    } else {
        let left_boundary = a0.min(b0);
        let right_boundary = a0.max(b0);
        if left_boundary < LOCK4_FLANK_BASES
            || right_boundary.saturating_add(LOCK4_FLANK_BASES) > x_len
        {
            return None;
        }
        (
            left_boundary - LOCK4_FLANK_BASES,
            right_boundary + LOCK4_FLANK_BASES,
        )
    };
    let matches: Vec<BridgeMatch> = if cand.gap > 0 {
        find_bridge_matches_to_unrelated(
            &x_seq[a0..b0],
            source_seed.id,
            target_seed.id,
            seeds,
            &seed_index.seed_rcs,
        )
    } else {
        Vec::new()
    };
    let (_, all_keys) = collect_join_validation_keys(
        seeds,
        &x_seq,
        x_a,
        x_b,
        win_start,
        win_end,
        &matches,
        calib,
        max_record_len,
    );
    Some(all_keys)
}

/// Runs Locks 2, 3 and 4 (full indexed physical validation + `RT-S0-10`
/// copy-number provenance) against an immutable round snapshot.  Lock 1 is
/// performed by the caller via [`check_reciprocal`].
pub fn verify_join(
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidate_in: &JoinCandidate,
) -> Result<JoinVerification> {
    verify_join_with_index(seeds, pe, sr, uniq, calib, candidate_in, None)
}

#[derive(Clone, Copy)]
enum ValidationSource<'a> {
    Shared(&'a ValidationIndex),
    Chunked { max_keys: usize },
}

struct VerifySharedContext<'a> {
    validation: ValidationSource<'a>,
    seed_index: &'a GlobalSeedAnchorIndex,
    competition_index: &'a RoundCompetitionIndex,
    posting_cap: usize,
    max_record_len: usize,
    max_index_build_keys: &'a AtomicUsize,
}

fn verify_join_with_index(
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidate_in: &JoinCandidate,
    shared: Option<&VerifySharedContext<'_>>,
) -> Result<JoinVerification> {
    let cand = candidate_in.canonicalized();
    let base_ver = JoinVerification {
        accepted: false,
        rejection: None,
        lock2_reason: None,
        candidate: cand.clone(),
        g_eff: 0.0,
        x_a: None,
        x_b: None,
        moments: None,
        n_obs: 0,
        n_obs_gate: 0,
        median_l_obs: None,
        junction_supports: Vec::new(),
        competition_support: (0, 0, 0),
        duplication_candidates: 0,
        repeat_exemptions: 0,
        window_len: 0,
        candidate_pairs: 0,
        candidate_pairs_total: 0,
        filtered_repeat_keys: 0,
        subsampled_pairs: false,
        max_disc_num: 0,
        max_disc_den: 0,
    };
    let Some(source_seed) = find_seed_ref(seeds, cand.source_end.seed_id) else {
        return Ok(base_ver.reject("MissingSourceSeed"));
    };
    let Some(target_seed) = find_seed_ref(seeds, cand.target_end.seed_id) else {
        return Ok(base_ver.reject("MissingTargetSeed"));
    };
    if source_seed.is_circular || target_seed.is_circular {
        return Ok(base_ver.reject("CircleEndpoint"));
    }
    if source_seed.seq.len() < MIN_TRUSTED_SEED_LEN || target_seed.seq.len() < MIN_TRUSTED_SEED_LEN
    {
        return Ok(base_ver.reject("ShortSeedEndpoint"));
    }
    if cand.source_end == cand.target_end {
        return Ok(base_ver.reject("Lock1SameEnd"));
    }
    if cand.source_end.seed_id == cand.target_end.seed_id
        && cand.source_end.side == cand.target_end.side
    {
        return Ok(base_ver.reject("Lock1Inversion"));
    }

    let a_seq = oriented_seed_sequence(source_seed, cand.source_end);
    let b_seq = inward_seed_sequence(target_seed, cand.target_end);
    let a_is_rc = cand.source_end.is_rc_orientation();
    // inward_seed_sequence is seed forward for Left and RC for Right.
    let b_is_rc = !cand.target_end.is_rc_orientation();
    let a0 = a_seq.len();
    let b_len = b_seq.len();

    let (x_seq, b0): (Vec<u8>, usize) = if cand.gap > 0 {
        if cand.bridge.len() != cand.gap as usize {
            return Ok(base_ver.reject("GapBridgeMismatch"));
        }
        let b0 = match a0.checked_add(cand.gap as usize) {
            Some(v) => v,
            None => return Ok(base_ver.reject("CoordinateOverflow")),
        };
        let mut x = Vec::with_capacity(a0 + cand.bridge.len() + b_len);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&cand.bridge);
        x.extend_from_slice(&b_seq);
        (x, b0)
    } else if cand.gap == 0 {
        if !cand.bridge.is_empty() {
            return Ok(base_ver.reject("GapBridgeMismatch"));
        }
        let mut x = Vec::with_capacity(a0 + b_len);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&b_seq);
        (x, a0)
    } else {
        if !cand.bridge.is_empty() {
            return Ok(base_ver.reject("GapBridgeMismatch"));
        }
        let overlap_i = match cand.gap.checked_neg() {
            Some(v) if v > 0 => v as usize,
            _ => return Ok(base_ver.reject("NegativeGapOverflow")),
        };
        if overlap_i >= a0 || overlap_i >= b_len {
            return Ok(base_ver.reject("ContainedOverlap"));
        }
        let b0 = a0 - overlap_i;
        if a_seq[b0..] != b_seq[..overlap_i] {
            return Ok(base_ver.reject("OverlapMismatch"));
        }
        let mut x = Vec::with_capacity(a0 + b_len - overlap_i);
        x.extend_from_slice(&a_seq);
        x.extend_from_slice(&b_seq[overlap_i..]);
        (x, b0)
    };
    let x_len = x_seq.len();
    if b0 + b_len != x_len {
        return Ok(base_ver.reject("CollapsedCoordinateMismatch"));
    }

    let fa_end = a0.min(b0);
    let fb_start = a0.max(b0);
    let max_read_span = if calib.median_read_len > 0 {
        calib.median_read_len
    } else {
        median_pe_read_len(pe)
    };
    let x_a = rightmost_anchorable_boundary(
        &x_seq,
        0,
        fa_end,
        uniq,
        source_seed,
        a_is_rc,
        0,
        max_read_span,
    );
    let x_b = leftmost_anchorable_boundary(
        &x_seq,
        fb_start,
        x_len,
        uniq,
        target_seed,
        b_is_rc,
        b0,
        max_read_span,
    );
    let (Some(x_a), Some(x_b)) = (x_a, x_b) else {
        return Ok(base_ver.reject_lock2(Lock2RejectReason::NoAnchorableBoundary));
    };
    let g_eff = ((x_b as i64 - x_a as i64).max(0)) as f64;
    let mut s = base_ver;
    s.g_eff = g_eff;
    s.x_a = Some(x_a);
    s.x_b = Some(x_b);
    let moments = match crossing_moments_for_candidate(calib, source_seed.id, target_seed.id, g_eff)
    {
        Ok(m) => m,
        Err(_) => return Ok(s.reject_lock2(Lock2RejectReason::MomentsRejected)),
    };
    s.moments = Some(moments.clone());

    // Lock 4 validation window.
    let (win_start, win_end) = if cand.gap > 0 {
        if a0 < LOCK4_FLANK_BASES || b0.saturating_add(LOCK4_FLANK_BASES) > x_len {
            return Ok(s.reject("InsufficientFlankContext"));
        }
        (a0 - LOCK4_FLANK_BASES, b0 + LOCK4_FLANK_BASES)
    } else {
        let left_boundary = a0.min(b0);
        let right_boundary = a0.max(b0);
        if left_boundary < LOCK4_FLANK_BASES
            || right_boundary.saturating_add(LOCK4_FLANK_BASES) > x_len
        {
            return Ok(s.reject("InsufficientFlankContext"));
        }
        (
            left_boundary - LOCK4_FLANK_BASES,
            right_boundary + LOCK4_FLANK_BASES,
        )
    };
    let win_len = win_end - win_start;
    s.window_len = win_len;

    let owned_seed_index;
    let seed_index: &GlobalSeedAnchorIndex = match shared {
        Some(ctx) => ctx.seed_index,
        None => {
            owned_seed_index = GlobalSeedAnchorIndex::build(seeds);
            &owned_seed_index
        }
    };
    let max_record_len = match shared {
        Some(ctx) => ctx.max_record_len,
        None => max_record_len_in_pools(pe, sr),
    };

    // Precompute exact bridge/unrelated-seed matches for Lock 4.4.
    let matches: Vec<BridgeMatch> = if cand.gap > 0 {
        find_bridge_matches_to_unrelated(
            &x_seq[a0..b0],
            source_seed.id,
            target_seed.id,
            seeds,
            &seed_index.seed_rcs,
        )
    } else {
        Vec::new()
    };

    // Build the exact validation-query key union.
    let (x_keys, all_keys) = collect_join_validation_keys(
        seeds,
        &x_seq,
        x_a,
        x_b,
        win_start,
        win_end,
        &matches,
        calib,
        max_record_len,
    );
    let standalone_max_index_build_keys = AtomicUsize::new(0);
    let max_index_build_keys: &AtomicUsize = match shared {
        Some(ctx) => ctx.max_index_build_keys,
        None => &standalone_max_index_build_keys,
    };
    let owned_validation_index;
    let validation_source = match shared {
        Some(ctx) => ctx.validation,
        None => {
            if all_keys.len() > VALIDATION_BATCH_MAX_UNION_KEYS {
                ValidationSource::Chunked {
                    max_keys: VALIDATION_BATCH_MAX_UNION_KEYS.max(1),
                }
            } else {
                owned_validation_index =
                    build_validation_index_counted(pe, sr, &all_keys, max_index_build_keys)?;
                ValidationSource::Shared(&owned_validation_index)
            }
        }
    };
    let posting_cap = match shared {
        Some(ctx) => ctx.posting_cap,
        None => validation_posting_cap(seeds, calib, None),
    };
    let (raw_pairs, filtered_repeat_keys) = match validation_source {
        ValidationSource::Shared(index) => {
            collect_candidate_pairs_all(index, &x_keys, sr, posting_cap)
        }
        ValidationSource::Chunked { max_keys } => collect_candidate_pairs_chunked(
            pe,
            sr,
            &x_keys,
            posting_cap,
            max_keys,
            max_index_build_keys,
        )?,
    };
    let (candidate_pairs, candidate_pairs_total, subsampled_pairs) =
        subsample_candidate_pairs(raw_pairs, MAX_VERIFY_CANDIDATE_PAIRS);
    s.candidate_pairs = candidate_pairs.len();
    s.candidate_pairs_total = candidate_pairs_total;
    s.filtered_repeat_keys = filtered_repeat_keys;
    s.subsampled_pairs = subsampled_pairs;

    // Lock 2: left-truncated conditional insert test.
    let mut engine =
        PlacementEngine::new(&x_seq, seeds, seed_index, source_seed.id, target_seed.id);
    if cand.source_end.seed_id == cand.target_end.seed_id {
        engine.configure_self_closure(a0, b0, source_seed.seq.len(), win_start, win_end);
    }
    let mut observed_lengths: Vec<f64> = Vec::new();
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    // Cache each pair's single `resolve_pair` result so Lock 4 never
    // re-runs placement enumeration for the same pair_id.
    let mut pair_cache: Vec<Option<PairResolution>> = Vec::with_capacity(candidate_pairs.len());
    for &pid in &candidate_pairs {
        let ord0 = pid.saturating_mul(2);
        let ord1 = ord0.saturating_add(1);
        if (ord1 as usize) >= pe.mate_count() {
            pair_cache.push(None);
            continue;
        }
        pe.decode_mate_into(ord0, &mut r1);
        pe.decode_mate_into(ord1, &mut r2);
        let res = resolve_pair(&mut engine, &r1, &r2, Some(calib));
        'lock2_pair: {
            let (Some(p1), Some(p2)) = (res.r1_unique.as_ref(), res.r2_unique.as_ref()) else {
                break 'lock2_pair;
            };
            if p1.locus != PlacementLocus::Collapsed || p2.locus != PlacementLocus::Collapsed {
                break 'lock2_pair;
            }
            if p1.is_rc == p2.is_rc {
                break 'lock2_pair;
            }
            let fwd_is_r1 = !p1.is_rc;
            let (fwd, rev) = if fwd_is_r1 { (p1, p2) } else { (p2, p1) };
            if fwd.start > rev.start {
                break 'lock2_pair;
            }
            let fwd_end = fwd.start + fwd.verified_len;
            let rev_end = rev.start + rev.verified_len;
            let left_intersection = fwd_end.min(x_a).saturating_sub(fwd.start.min(x_a));
            if left_intersection < LOCK2_MIN_ANCHOR_DEPTH {
                break 'lock2_pair;
            }
            let right_start = rev.start.max(x_b);
            let right_intersection = rev_end.min(x_len).saturating_sub(right_start);
            if right_intersection < LOCK2_MIN_ANCHOR_DEPTH {
                break 'lock2_pair;
            }
            let left_aligned = if fwd.is_rc {
                reverse_complement_ascii(if fwd_is_r1 {
                    r1.as_slice()
                } else {
                    r2.as_slice()
                })
            } else if fwd_is_r1 {
                r1.clone()
            } else {
                r2.clone()
            };
            let right_aligned = if rev.is_rc {
                reverse_complement_ascii(if fwd_is_r1 {
                    r2.as_slice()
                } else {
                    r1.as_slice()
                })
            } else if fwd_is_r1 {
                r2.clone()
            } else {
                r1.clone()
            };
            let left_portion_end = fwd_end.min(x_a);
            if !alignment_flank_has_two_unique_anchors(
                &x_seq,
                &left_aligned,
                fwd.start,
                fwd.is_rc,
                fwd.start,
                left_portion_end,
                uniq,
                source_seed,
                a_is_rc,
                0,
            ) {
                break 'lock2_pair;
            }
            let right_portion_start = rev.start.max(x_b);
            if !alignment_flank_has_two_unique_anchors(
                &x_seq,
                &right_aligned,
                rev.start,
                rev.is_rc,
                right_portion_start,
                rev_end.min(x_len),
                uniq,
                target_seed,
                b_is_rc,
                b0,
            ) {
                break 'lock2_pair;
            }
            let outer_start = fwd.start.min(rev.start);
            let outer_end = fwd_end.max(rev_end);
            observed_lengths.push((outer_end.saturating_sub(outer_start)) as f64);
        }
        pair_cache.push(Some(res));
    }
    let n_obs_sample = observed_lengths.len() as u64;
    let median_l_obs = median_f64(&mut observed_lengths.clone());
    s.n_obs = n_obs_sample;
    s.median_l_obs = median_l_obs;
    let sample_pairs = candidate_pairs.len() as u128;
    let total_pairs = candidate_pairs_total as u128;
    let n_obs_gate = if total_pairs > sample_pairs && sample_pairs > 0 {
        ((n_obs_sample as u128).saturating_mul(total_pairs) / sample_pairs).min(u64::MAX as u128)
            as u64
    } else {
        n_obs_sample
    };
    s.n_obs_gate = n_obs_gate;
    // Require at least 3 raw observed crossing pairs before Horvitz-Thompson
    // upscaling (5 for one-sided promotion); prevents a single pair at high
    // depth from being inflated past the Lock 2 `n_min` gate.
    let min_raw: u64 = if cand.one_sided { 5 } else { 3 };
    if n_obs_sample < min_raw {
        return Ok(s.reject_lock2(Lock2RejectReason::NObsSampleLt3));
    }
    if n_obs_gate < moments.n_min {
        return Ok(s.reject_lock2(Lock2RejectReason::HtCountBelowMin));
    }
    let Some(med) = median_l_obs else {
        return Ok(s.reject_lock2(Lock2RejectReason::HtCountBelowMin));
    };
    if (med - moments.e_cross).abs() > moments.median_tolerance() {
        return Ok(s.reject_lock2(Lock2RejectReason::MedianMismatch));
    }

    // Lock 3: two-sided 25% competition independently at both endpoints.
    let owned_comp_index;
    let comp_index: &RoundCompetitionIndex = match shared {
        Some(ctx) => ctx.competition_index,
        None => {
            let mut needed: FxHashSet<SeedEnd> = FxHashSet::default();
            needed.insert(cand.source_end);
            needed.insert(cand.target_end);
            owned_comp_index = RoundCompetitionIndex::build(None, seeds, pe, uniq, &needed);
            &owned_comp_index
        }
    };
    let (s_a, r_a) = comp_index.endpoint_support(cand.source_end, cand.target_end, cand.gap, calib);
    let (s_b, r_b) = comp_index.endpoint_support(cand.target_end, cand.source_end, cand.gap, calib);
    s.competition_support = (s_a.min(s_b), r_a.max(r_b), s_a.max(s_b));
    let min_comp: u64 = if cand.one_sided { 5 } else { 3 };
    if s_a < min_comp || (r_a as u128) * 4 >= s_a as u128 {
        return Ok(s.reject("Lock3CompetitionSource"));
    }
    if s_b < min_comp || (r_b as u128) * 4 >= s_b as u128 {
        return Ok(s.reject("Lock3CompetitionTarget"));
    }

    // Lock 4: full indexed physical bridge validation.
    let mut d_all: Vec<u32> = vec![0; win_len];
    let mut d_linked: Vec<u32> = vec![0; win_len];
    let junction_coords: Vec<usize> = if cand.gap > 0 { vec![a0, b0] } else { vec![a0] };
    let mut junction_supports: Vec<u32> = vec![0; junction_coords.len()];
    let mut informative: Vec<u32> = vec![0; win_len];
    let mut discordant: Vec<u32> = vec![0; win_len];
    let exclusive_left_end = a0.min(b0);
    let exclusive_right_start = a0.max(b0);
    let mut sr_buf = Vec::new();
    for (pair_idx, &pid) in candidate_pairs.iter().enumerate() {
        let Some(res) = pair_cache[pair_idx].as_ref() else {
            continue;
        };
        let sr_ord = sr.sr_ord_for_pair(pid);
        let sr_top: Vec<Placement> = if let Some(ord) = sr_ord {
            sr.decode_sr_into(ord, &mut sr_buf);
            engine.top_placements(&sr_buf)
        } else {
            Vec::new()
        };
        let sr_unique = if sr_top.len() == 1 {
            Some(sr_top[0].clone())
        } else {
            None
        };

        // D_all: all admissible top placements, one vote per pair per base.
        let mut covered_all: FxHashSet<usize> = FxHashSet::default();
        let mut flank_linked = false;
        for top in [&res.r1_top, &res.r2_top, &sr_top] {
            for p in top {
                if p.locus != PlacementLocus::Collapsed {
                    continue;
                }
                let ps = p.start;
                let pe_end = p.start + p.verified_len;
                let s0 = ps.max(win_start);
                let e0 = pe_end.min(win_end);
                if s0 < e0 {
                    for x in s0..e0 {
                        covered_all.insert(x - win_start);
                    }
                }
            }
        }
        // Unique placements for linked depth / junction / discordance.
        let mut unique_list: Vec<&Placement> = Vec::new();
        if let Some(p) = res.r1_unique.as_ref() {
            unique_list.push(p);
        }
        if let Some(p) = res.r2_unique.as_ref() {
            unique_list.push(p);
        }
        if let Some(p) = sr_unique.as_ref() {
            unique_list.push(p);
        }
        for p in &unique_list {
            if p.locus != PlacementLocus::Collapsed {
                continue;
            }
            let ps = p.start;
            let pe_end = p.start + p.verified_len;
            if ps < exclusive_left_end && pe_end > 0 {
                flank_linked = true;
            }
            if pe_end > exclusive_right_start && ps < x_len {
                flank_linked = true;
            }
        }
        for off in covered_all {
            d_all[off] = d_all[off].saturating_add(1);
        }
        if flank_linked {
            let mut covered_linked: FxHashSet<usize> = FxHashSet::default();
            for p in &unique_list {
                if p.locus != PlacementLocus::Collapsed {
                    continue;
                }
                let s0 = p.start.max(win_start);
                let e0 = (p.start + p.verified_len).min(win_end);
                if s0 < e0 {
                    for x in s0..e0 {
                        covered_linked.insert(x - win_start);
                    }
                }
            }
            for off in covered_linked {
                d_linked[off] = d_linked[off].saturating_add(1);
            }
        }

        // Junction support: distinct pairs with exact >=20 bp each side.
        for (jidx, &j) in junction_coords.iter().enumerate() {
            if j < LOCK4_JUNCTION_SIDE_BASES || j + LOCK4_JUNCTION_SIDE_BASES > x_len {
                continue;
            }
            let need_start = j - LOCK4_JUNCTION_SIDE_BASES;
            let need_end = j + LOCK4_JUNCTION_SIDE_BASES;
            let mut spans = false;
            for p in &unique_list {
                if p.locus != PlacementLocus::Collapsed {
                    continue;
                }
                let ps = p.start;
                let pe_end = p.start + p.verified_len;
                if ps > need_start || pe_end < need_end {
                    continue;
                }
                let mut exact = true;
                for &moff in &p.mismatch_offsets {
                    let xpos = ps + moff;
                    if xpos >= need_start && xpos < need_end {
                        exact = false;
                        break;
                    }
                }
                if exact {
                    spans = true;
                    break;
                }
            }
            if spans {
                junction_supports[jidx] = junction_supports[jidx].saturating_add(1);
            }
        }

        // Lock 4.3 discordance and informative pair accounting.
        let Some(p1) = res.r1_unique.as_ref() else {
            continue;
        };
        let Some(p2) = res.r2_unique.as_ref() else {
            continue;
        };
        let mut intervals: Vec<(usize, usize)> = Vec::new();
        for p in [p1, p2] {
            if p.locus == PlacementLocus::Collapsed {
                intervals.push((p.start, p.start + p.verified_len));
            }
        }
        if intervals.is_empty() {
            continue;
        }
        let disc = match (p1.locus, p2.locus) {
            (PlacementLocus::Seed(_), _) | (_, PlacementLocus::Seed(_)) => true,
            (PlacementLocus::Collapsed, PlacementLocus::Collapsed) => {
                if p1.is_rc == p2.is_rc {
                    true
                } else {
                    let sf = if !p1.is_rc { p1.start } else { p2.start };
                    let sr = if p1.is_rc { p1.start } else { p2.start };
                    sf > sr
                }
            }
        };
        let ranges = pair_union_window_ranges(win_start, win_len, &intervals);
        for (ka, kb) in ranges {
            for k in ka..=kb {
                if k < win_len {
                    informative[k] = informative[k].saturating_add(1);
                    if disc {
                        discordant[k] = discordant[k].saturating_add(1);
                    }
                }
            }
        }
    }
    s.junction_supports = junction_supports.clone();
    let (lock4_discordance_rejected, max_disc_num, max_disc_den) =
        lock4_discordance_veto(&discordant, &informative, LOCK4_DISCORDANCE_WINDOW);
    s.max_disc_num = max_disc_num;
    s.max_disc_den = max_disc_den;

    // Baselines over combined 100 outermost bases of each flank.
    let mut outer_all = Vec::new();
    let mut outer_linked = Vec::new();
    if win_len < 2 * LOCK4_CORE_BASELINE_BASES {
        return Ok(s.reject("ValidationWindowTooSmall"));
    }
    for i in 0..LOCK4_CORE_BASELINE_BASES {
        outer_all.push(d_all[i]);
        outer_all.push(d_all[win_len - 1 - i]);
        outer_linked.push(d_linked[i]);
        outer_linked.push(d_linked[win_len - 1 - i]);
    }
    let Some(b_all) = lower_median_u32(&mut outer_all) else {
        return Ok(s.reject("BaselineZero"));
    };
    let Some(b_linked) = lower_median_u32(&mut outer_linked) else {
        return Ok(s.reject("BaselineZero"));
    };
    if b_all == 0 || b_linked == 0 {
        return Ok(s.reject("BaselineZero"));
    }
    if d_all.iter().any(|&v| v == 0) {
        return Ok(s.reject("Lock4CoverageHole"));
    }
    for (jidx, &cnt) in junction_supports.iter().enumerate() {
        if cnt < LOCK4_MIN_JUNCTION_PAIRS as u32 {
            let _ = jidx;
            return Ok(s.reject("Lock4JunctionSupport"));
        }
    }
    for start in 0..=(win_len - LOCK4_DEPTH_WINDOW) {
        let mut block_all: Vec<u32> = d_all[start..start + LOCK4_DEPTH_WINDOW].to_vec();
        let mut block_linked: Vec<u32> = d_linked[start..start + LOCK4_DEPTH_WINDOW].to_vec();
        let med_all = lower_median_u32(&mut block_all).unwrap_or(0);
        let med_linked = lower_median_u32(&mut block_linked).unwrap_or(0);
        if (med_all as u64) * 4 < b_all as u64 {
            return Ok(s.reject("Lock4LowerDepth"));
        }
        if (med_linked as u64) > (b_linked as u64).saturating_mul(4) {
            return Ok(s.reject("Lock4UpperLinkedDepth"));
        }
    }
    if lock4_discordance_rejected {
        return Ok(s.reject("Lock4Discordance"));
    }

    // Lock 4.4 duplication and verified multi-copy exemption (RT-S0-10).
    if cand.gap > 0 && !matches.is_empty() {
        let mut profile = match validation_source {
            ValidationSource::Shared(index) => DepthProfile::new(index),
            ValidationSource::Chunked { max_keys } => {
                let cache = prebuild_depth_profile_cache(
                    pe,
                    sr,
                    seeds,
                    &matches,
                    max_keys,
                    max_index_build_keys,
                )?;
                DepthProfile::from_cache(cache)
            }
        };
        let bridge_len = cand.bridge.len();
        let bridge_slice = &x_seq[a0..b0];
        for m in &matches {
            if m.length < 31 || m.bridge_start + m.length > bridge_len {
                continue;
            }
            let mut predicate1 = false;
            {
                let match_start = m.bridge_start;
                let match_end = match_start + m.length;
                let mut unique_positions: Vec<usize> = Vec::new();
                let Some(cseed) = find_seed_ref(seeds, m.seed_id) else {
                    continue;
                };
                let c_len = cseed.seq.len();
                for p in match_start..=(match_end.saturating_sub(31)) {
                    let Some(kmer) = Kmer9::from_ascii(&bridge_slice[p..p + 31], 31) else {
                        continue;
                    };
                    let (canon, raw_is_rc) = kmer.canonicalize(31);
                    let Some((uid, upos, urc)) = uniq.unique_kmer(canon.w[0]) else {
                        continue;
                    };
                    if uid != m.seed_id {
                        continue;
                    }
                    let rel = p - match_start;
                    let expected_pos = if m.reverse_strand {
                        if m.circular {
                            (m.seed_start as i64 + m.length as i64 - rel as i64 - 31)
                                .rem_euclid(c_len.max(1) as i64)
                                as usize
                        } else {
                            let v = m.seed_start as i64 + m.length as i64 - rel as i64 - 31;
                            if v < 0 || v as usize + 31 > c_len {
                                continue;
                            }
                            v as usize
                        }
                    } else if m.circular {
                        (m.seed_start + rel) % c_len.max(1)
                    } else {
                        m.seed_start + rel
                    };
                    let expected_rc = if m.reverse_strand {
                        !raw_is_rc
                    } else {
                        raw_is_rc
                    };
                    if upos == expected_pos && urc == expected_rc {
                        unique_positions.push(p);
                    }
                }
                unique_positions.sort_unstable();
                unique_positions.dedup();
                for i in 0..unique_positions.len() {
                    for j in (i + 1)..unique_positions.len() {
                        if unique_positions[j] >= unique_positions[i] + 31 {
                            predicate1 = true;
                            break;
                        }
                    }
                    if predicate1 {
                        break;
                    }
                }
            }
            let raw_predicate2 = m.length >= LOCK4_DUP_LONG_MATCH_LEN;
            if !predicate1 && !raw_predicate2 {
                continue;
            }
            let pattern = &bridge_slice[m.bridge_start..m.bridge_start + m.length];
            let loci = count_exact_physical_loci(seeds, pattern);
            let exempt_bullet1 = loci >= 2;
            let mut exempt_bullet2 = false;
            let mut single_copy_depth = true;
            if let Some(cseed) = find_seed_ref(seeds, m.seed_id) {
                let depths = profile.seed_interval_depths(cseed, m.seed_start, m.length);
                if !depths.is_empty() {
                    if let Some(baseline) = profile.seed_flank_baseline(cseed) {
                        if baseline > 0 {
                            let mut sorted = depths.clone();
                            let med = lower_median_u32(&mut sorted).unwrap_or(0);
                            let above = depths
                                .iter()
                                .filter(|&&d| (d as u64) * 2 > (baseline as u64) * 3)
                                .count();
                            let med_gt = (med as u64) * 2 > (baseline as u64) * 3;
                            let frac_ok = (above as u64) * 5 >= (depths.len() as u64) * 4;
                            exempt_bullet2 = med_gt && frac_ok;
                            // Predicate 2 is the `<= 1.5x` single-copy test;
                            // a median above 1.5x without the 80% verified
                            // repeat fraction is neither a single-copy call
                            // nor a verified multi-copy exemption.
                            single_copy_depth = !med_gt;
                        } else {
                            // Missing baseline measurement cannot authorize a
                            // join; conservatively retain the single-copy test.
                            single_copy_depth = true;
                        }
                    } else {
                        single_copy_depth = true;
                    }
                }
            }
            let predicate2 = raw_predicate2 && single_copy_depth;
            if !predicate1 && !predicate2 {
                continue;
            }
            if exempt_bullet1 || exempt_bullet2 {
                s.repeat_exemptions += 1;
            } else {
                s.duplication_candidates += 1;
                return Ok(s.reject("Lock4Duplication"));
            }
        }
    }

    s.accepted = true;
    Ok(s)
}

// ---------------------------------------------------------------------------
// Shared per-round verification preparation and batch diagnostics
// ---------------------------------------------------------------------------

fn rejection_class(reason: &str) -> u8 {
    match reason {
        "Lock3CompetitionSource" | "Lock3CompetitionTarget" => 3,
        other
            if other.starts_with("Lock4")
                || other == "InsufficientFlankContext"
                || other == "ValidationWindowTooSmall"
                || other == "BaselineZero" =>
        {
            4
        }
        _ => 1,
    }
}

// ---------------------------------------------------------------------------
// Shared per-round verification preparation and batch diagnostics
// ---------------------------------------------------------------------------

/// Typed Lock 2 rejection sub-reasons (diagnostic only; zero threshold change).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Lock2RejectReason {
    NoAnchorableBoundary,
    MomentsRejected,
    NObsSampleLt3,
    HtCountBelowMin,
    MedianMismatch,
}

impl Lock2RejectReason {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NoAnchorableBoundary => "Lock2NoAnchorableBoundary",
            Self::MomentsRejected => "Lock2MomentsRejected",
            Self::NObsSampleLt3 => "Lock2RawSampleBelowMinimum",
            Self::HtCountBelowMin => "Lock2CountBelowMinimum",
            Self::MedianMismatch => "Lock2MedianMismatch",
        }
    }
}

/// Deterministic Lock 2 sub-reason counter breakdown.  Invariant:
/// `total() == lock2_rej`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Lock2RejectBreakdown {
    pub no_anchorable_boundary: usize,
    pub moments_rejected: usize,
    pub n_obs_sample_lt_3: usize,
    pub ht_count_below_min: usize,
    pub median_mismatch: usize,
}

impl Lock2RejectBreakdown {
    pub fn record(&mut self, reason: Lock2RejectReason) {
        match reason {
            Lock2RejectReason::NoAnchorableBoundary => {
                self.no_anchorable_boundary = self.no_anchorable_boundary.saturating_add(1);
            }
            Lock2RejectReason::MomentsRejected => {
                self.moments_rejected = self.moments_rejected.saturating_add(1);
            }
            Lock2RejectReason::NObsSampleLt3 => {
                self.n_obs_sample_lt_3 = self.n_obs_sample_lt_3.saturating_add(1);
            }
            Lock2RejectReason::HtCountBelowMin => {
                self.ht_count_below_min = self.ht_count_below_min.saturating_add(1);
            }
            Lock2RejectReason::MedianMismatch => {
                self.median_mismatch = self.median_mismatch.saturating_add(1);
            }
        }
    }

    pub fn merge(&mut self, other: &Self) {
        self.no_anchorable_boundary = self
            .no_anchorable_boundary
            .saturating_add(other.no_anchorable_boundary);
        self.moments_rejected = self.moments_rejected.saturating_add(other.moments_rejected);
        self.n_obs_sample_lt_3 = self
            .n_obs_sample_lt_3
            .saturating_add(other.n_obs_sample_lt_3);
        self.ht_count_below_min = self
            .ht_count_below_min
            .saturating_add(other.ht_count_below_min);
        self.median_mismatch = self.median_mismatch.saturating_add(other.median_mismatch);
    }

    pub fn total(&self) -> usize {
        self.no_anchorable_boundary
            .saturating_add(self.moments_rejected)
            .saturating_add(self.n_obs_sample_lt_3)
            .saturating_add(self.ht_count_below_min)
            .saturating_add(self.median_mismatch)
    }
}

struct VerifyCoreResult {
    results: Vec<Result<JoinVerification>>,
    verify_wall_ms: u64,
    top5_slow: Vec<(usize, u64, usize)>,
    filtered_repeat_keys: usize,
    subsampled_cands: usize,
    lock1_pass: usize,
    lock1_structural_rej: usize,
    lock2_pass: usize,
    lock2_rej: usize,
    lock2_breakdown: Lock2RejectBreakdown,
    lock3_pass: usize,
    lock3_rej: usize,
    lock4_pass: usize,
    lock4_rej: usize,
}

fn verify_candidates_core(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidates: &[JoinCandidate],
    candidate_offset: usize,
    shared: &VerifySharedContext<'_>,
) -> Result<VerifyCoreResult> {
    let verify_start = std::time::Instant::now();
    let mut timed: Vec<(usize, Result<JoinVerification>, u64)> = pool.install(|| {
        candidates
            .par_iter()
            .enumerate()
            .map(|(idx, cand)| {
                let orig_idx = candidate_offset.saturating_add(idx);
                let t0 = std::time::Instant::now();
                let res = verify_join_with_index(seeds, pe, sr, uniq, calib, cand, Some(shared));
                (orig_idx, res, t0.elapsed().as_millis() as u64)
            })
            .collect()
    });
    let verify_wall_ms = verify_start.elapsed().as_millis() as u64;
    timed.sort_unstable_by_key(|(idx, _, _)| *idx);
    let mut results: Vec<Result<JoinVerification>> = Vec::with_capacity(timed.len());
    let mut slow: Vec<(usize, u64, usize)> = Vec::with_capacity(timed.len());
    let mut filtered_repeat_keys = 0usize;
    let mut subsampled_cands = 0usize;
    for (idx, res, elapsed_ms) in timed {
        if let Ok(ver) = &res {
            if let Some(reason) = ver.lock2_reason {
                let (t, n_exp, n_min, e_cross) = match &ver.moments {
                    Some(m) => (m.t, m.n_exp, m.n_min, m.e_cross),
                    None => (f64::NAN, f64::NAN, 0, f64::NAN),
                };
                let median_l_obs = ver.median_l_obs.unwrap_or(f64::NAN);
                tracing::info!(
                    "[SKESA_V2_S2_LOCK2_REJ] cand={} src={:?} dst={:?} reason={} gap={} g_eff={:.1} t={:.1} n_obs_sample={} n_obs_gate={} n_exp={:.2} n_min={} median_l_obs={:.2} e_cross={:.2}",
                    idx,
                    ver.candidate.source_end,
                    ver.candidate.target_end,
                    reason.as_str(),
                    ver.candidate.gap,
                    ver.g_eff,
                    t,
                    ver.n_obs,
                    ver.n_obs_gate,
                    n_exp,
                    n_min,
                    median_l_obs,
                    e_cross
                );
            }
            if !ver.accepted && ver.lock2_reason.is_none() {
                let reason = ver.rejection.unwrap_or("Unknown");
                if rejection_class(reason) == 4 {
                    tracing::info!(
                        "[SKESA_V2_S2_LOCK4_REJ] cand={} src={:?} dst={:?} gap={} reason={} window_len={} cand_pairs={} n_obs={} junction_supports={:?} dup_cands={} repeat_exempt={} max_disc_num={} max_disc_den={}",
                        idx,
                        ver.candidate.source_end,
                        ver.candidate.target_end,
                        ver.candidate.gap,
                        reason,
                        ver.window_len,
                        ver.candidate_pairs,
                        ver.n_obs,
                        ver.junction_supports,
                        ver.duplication_candidates,
                        ver.repeat_exemptions,
                        ver.max_disc_num,
                        ver.max_disc_den
                    );
                }
            }
        }
        let (pairs, filtered, subsampled) = match &res {
            Ok(ver) => (
                ver.candidate_pairs_total,
                ver.filtered_repeat_keys,
                ver.subsampled_pairs,
            ),
            Err(_) => (0, 0, false),
        };
        filtered_repeat_keys = filtered_repeat_keys.saturating_add(filtered);
        if subsampled {
            subsampled_cands += 1;
        }
        slow.push((idx, elapsed_ms, pairs));
        results.push(res);
    }
    let mut lock2_breakdown = Lock2RejectBreakdown::default();
    let mut lock3_rej = 0usize;
    let mut lock4_rej = 0usize;
    let mut structural_rej = 0usize;
    for res in &results {
        match res {
            Ok(ver) => {
                if !ver.accepted {
                    if let Some(reason) = ver.lock2_reason {
                        lock2_breakdown.record(reason);
                    } else {
                        let reason = ver.rejection.unwrap_or("Unknown");
                        match rejection_class(reason) {
                            1 => structural_rej += 1,
                            3 => lock3_rej += 1,
                            _ => lock4_rej += 1,
                        }
                    }
                }
            }
            Err(_) => structural_rej += 1,
        }
    }
    let lock2_rej = lock2_breakdown.total();
    let total = results.len();
    let lock1_pass = total.saturating_sub(structural_rej);
    let lock2_pass = lock1_pass.saturating_sub(lock2_rej);
    let lock3_pass = lock2_pass.saturating_sub(lock3_rej);
    let lock4_pass = lock3_pass.saturating_sub(lock4_rej);
    slow.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    slow.truncate(5);
    Ok(VerifyCoreResult {
        results,
        verify_wall_ms,
        top5_slow: slow,
        filtered_repeat_keys,
        subsampled_cands,
        lock1_pass,
        lock1_structural_rej: structural_rej,
        lock2_pass,
        lock2_rej,
        lock2_breakdown,
        lock3_pass,
        lock3_rej,
        lock4_pass,
        lock4_rej,
    })
}

/// Detailed diagnostics for a batch verification round.
#[derive(Clone, Debug, Default)]
pub struct VerifyBatchReport {
    pub verifications: Vec<JoinVerification>,
    pub verify_wall_ms: u64,
    /// Total preparation + per-batch CSR build wall time.
    pub build_ms: u64,
    pub filtered_repeat_keys: usize,
    pub seed_filtered_repeat_keys: usize,
    pub subsampled_cands: usize,
    pub top5_slow: Vec<(usize, u64, usize)>,
    pub lock1_pass: usize,
    pub lock1_rej: usize,
    pub lock2_pass: usize,
    pub lock2_rej: usize,
    pub lock2_breakdown: Lock2RejectBreakdown,
    pub lock3_pass: usize,
    pub lock3_rej: usize,
    pub lock4_pass: usize,
    pub lock4_rej: usize,
    /// Number of deterministic `ValidationIndex` batches executed.
    pub verify_batches: usize,
    /// Maximum unique union-key count across batches (does not double-count
    /// keys shared between batches).
    pub max_batch_union_keys: usize,
    /// Number of oversized singleton candidates validated via chunked
    /// temporary `ValidationIndex` builds.
    pub oversized_singletons: usize,
    /// Maximum physical key count passed to any `ValidationIndex` build.
    pub max_index_build_keys: usize,
}

fn verify_join_batch_impl(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidates: &[JoinCandidate],
    max_union_keys: usize,
    c1_override: Option<u32>,
    log_round: Option<usize>,
) -> Result<VerifyBatchReport> {
    if candidates.is_empty() {
        if let Some(round) = log_round {
            crate::skesa_v2::log_s2_stage_rss("AfterVerifyBuild", round);
            crate::skesa_v2::log_s2_stage_rss("AfterVerifyCore", round);
        }
        return Ok(VerifyBatchReport::default());
    }
    let effective_limit = max_union_keys.max(1);
    let build_start = std::time::Instant::now();
    let seed_index = GlobalSeedAnchorIndex::build(seeds);
    let max_record_len = max_record_len_in_pools(pe, sr);
    let posting_cap = validation_posting_cap(seeds, calib, c1_override);
    let mut per_candidate_keys: Vec<Option<Vec<u64>>> = pool.install(|| {
        candidates
            .par_iter()
            .map(|cand| {
                candidate_validation_keys(seeds, pe, uniq, calib, &seed_index, max_record_len, cand)
            })
            .collect()
    });
    let mut needed: FxHashSet<SeedEnd> = FxHashSet::default();
    for cand in candidates {
        needed.insert(cand.source_end);
        needed.insert(cand.target_end);
    }
    let competition_index = RoundCompetitionIndex::build(Some(pool), seeds, pe, uniq, &needed);
    let mut build_duration = build_start.elapsed();

    // Deterministic contiguous partition: `None` candidates add zero keys; a
    // candidate larger than the limit forms its own singleton batch.
    let mut batches: Vec<(usize, usize)> = Vec::new();
    let mut batch_start = 0usize;
    let mut batch_set: FxHashSet<u64> = FxHashSet::default();
    for i in 0..candidates.len() {
        let new_keys = per_candidate_keys[i].as_ref().map_or(0, |ks| ks.len());
        if i > batch_start && batch_set.len().saturating_add(new_keys) > effective_limit {
            batches.push((batch_start, i));
            batch_start = i;
            batch_set.clear();
        }
        if let Some(keys) = &per_candidate_keys[i] {
            for &key in keys {
                batch_set.insert(key);
            }
        }
    }
    if batch_start < candidates.len() {
        batches.push((batch_start, candidates.len()));
    }
    drop(batch_set);

    let seed_filtered_repeat_keys = seed_index.filtered_repeat_keys;
    let verify_batches = batches.len();
    let mut report = VerifyBatchReport {
        seed_filtered_repeat_keys,
        verify_batches,
        ..VerifyBatchReport::default()
    };
    let mut global_slow: Vec<(usize, u64, usize)> = Vec::new();
    let mut max_batch_union_keys = 0usize;
    let max_index_build_keys_counter = AtomicUsize::new(0);
    for (start, end) in batches {
        let mut union_keys: Vec<u64> = Vec::new();
        for idx in start..end {
            if let Some(keys) = per_candidate_keys[idx].take() {
                union_keys.extend(keys);
            }
        }
        union_keys.sort_unstable();
        union_keys.dedup();
        let union_len = union_keys.len();
        max_batch_union_keys = max_batch_union_keys.max(union_len);
        let validation_index = if union_len > effective_limit {
            report.oversized_singletons = report.oversized_singletons.saturating_add(1);
            drop(union_keys);
            tracing::warn!(
                "[SKESA_V2_S2_OVERSIZED_SINGLETON] round={} cand={} union_keys={} limit={} mode=chunked_validation_index",
                log_round.unwrap_or(0),
                start,
                union_len,
                effective_limit
            );
            None
        } else {
            let batch_build_start = std::time::Instant::now();
            let built = pool.install(|| {
                build_validation_index_counted(pe, sr, &union_keys, &max_index_build_keys_counter)
            })?;
            build_duration += batch_build_start.elapsed();
            drop(union_keys);
            Some(built)
        };
        if let Some(round) = log_round {
            crate::skesa_v2::log_s2_stage_rss("AfterVerifyBuild", round);
        }
        let validation_source = match &validation_index {
            Some(index) => ValidationSource::Shared(index),
            None => ValidationSource::Chunked {
                max_keys: effective_limit,
            },
        };
        let shared = VerifySharedContext {
            validation: validation_source,
            seed_index: &seed_index,
            competition_index: &competition_index,
            posting_cap,
            max_record_len,
            max_index_build_keys: &max_index_build_keys_counter,
        };
        let core = verify_candidates_core(
            pool,
            seeds,
            pe,
            sr,
            uniq,
            calib,
            &candidates[start..end],
            start,
            &shared,
        )?;
        drop(validation_index);
        let VerifyCoreResult {
            results,
            verify_wall_ms,
            top5_slow,
            filtered_repeat_keys,
            subsampled_cands,
            lock1_pass,
            lock1_structural_rej,
            lock2_pass,
            lock2_rej,
            lock2_breakdown,
            lock3_pass,
            lock3_rej,
            lock4_pass,
            lock4_rej,
        } = core;
        for res in results {
            report.verifications.push(res?);
        }
        report.verify_wall_ms = report.verify_wall_ms.saturating_add(verify_wall_ms);
        report.filtered_repeat_keys = report
            .filtered_repeat_keys
            .saturating_add(filtered_repeat_keys);
        report.subsampled_cands = report.subsampled_cands.saturating_add(subsampled_cands);
        report.lock1_pass = report.lock1_pass.saturating_add(lock1_pass);
        report.lock1_rej = report.lock1_rej.saturating_add(lock1_structural_rej);
        report.lock2_pass = report.lock2_pass.saturating_add(lock2_pass);
        report.lock2_rej = report.lock2_rej.saturating_add(lock2_rej);
        report.lock2_breakdown.merge(&lock2_breakdown);
        report.lock3_pass = report.lock3_pass.saturating_add(lock3_pass);
        report.lock3_rej = report.lock3_rej.saturating_add(lock3_rej);
        report.lock4_pass = report.lock4_pass.saturating_add(lock4_pass);
        report.lock4_rej = report.lock4_rej.saturating_add(lock4_rej);
        global_slow.extend(top5_slow);
    }
    global_slow.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    global_slow.truncate(5);
    report.top5_slow = global_slow;
    report.build_ms = build_duration.as_millis() as u64;
    report.max_batch_union_keys = max_batch_union_keys;
    report.max_index_build_keys = max_index_build_keys_counter.load(AtomicOrdering::Relaxed);
    if let Some(round) = log_round {
        crate::skesa_v2::log_s2_stage_rss("AfterVerifyCore", round);
    }
    Ok(report)
}

/// Verifies a batch of join candidates with one shared read-only round
/// snapshot (`GlobalSeedAnchorIndex`, Lock 3 endpoint competition index) and
/// deterministic per-batch `ValidationIndex` builds bounded by
/// [`VALIDATION_BATCH_MAX_UNION_KEYS`].
pub fn verify_join_batch(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidates: &[JoinCandidate],
) -> Result<VerifyBatchReport> {
    verify_join_batch_with_key_limit(
        pool,
        seeds,
        pe,
        sr,
        uniq,
        calib,
        candidates,
        VALIDATION_BATCH_MAX_UNION_KEYS,
    )
}

/// Same as [`verify_join_batch`] with an explicit per-batch unique union-key
/// ceiling.
pub fn verify_join_batch_with_key_limit(
    pool: &rayon::ThreadPool,
    seeds: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    uniq: &SeedUniqIndex,
    calib: &InsertCalibration,
    candidates: &[JoinCandidate],
    max_union_keys: usize,
) -> Result<VerifyBatchReport> {
    verify_join_batch_impl(
        pool,
        seeds,
        pe,
        sr,
        uniq,
        calib,
        candidates,
        max_union_keys,
        None,
        None,
    )
}

// ---------------------------------------------------------------------------
// Round execution, deterministic commit and island reclamation
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct S2Config {
    pub num_rounds: usize,
    pub min_calib_pairs: usize,
    pub local: LocalExtensionConfig,
    /// Phase-S1 calibrated haploid depth C1 when available (`manifest.c1`);
    /// used by Lock 4 validation posting-cap estimation.
    pub s1_c1: Option<u32>,
}

impl Default for S2Config {
    fn default() -> Self {
        Self {
            num_rounds: PRODUCTION_ROUNDS,
            min_calib_pairs: DEFAULT_MIN_CALIB_PAIRS,
            local: LocalExtensionConfig::default(),
            s1_c1: None,
        }
    }
}

impl S2Config {
    pub fn for_tests() -> Self {
        Self {
            num_rounds: PRODUCTION_ROUNDS,
            min_calib_pairs: 20,
            local: LocalExtensionConfig::for_tests(),
            s1_c1: None,
        }
    }
}

#[derive(Clone, Debug, Default)]
pub struct RoundDiagnostics {
    pub round: usize,
    pub endpoints: usize,
    pub recruited_pairs: u64,
    pub walks_ok: u64,
    pub max_k_loc: usize,
    pub stop_counts: StopReasonCounts,
    pub accepted_joins: usize,
    pub accepted_reciprocal: usize,
    pub accepted_onesided: usize,
    pub circles_closed: usize,
    pub calibratable: bool,
    pub mu: f64,
    pub sigma: f64,
    pub rho: f64,
    pub eligible_calib_pairs: usize,
    pub lock1_rejections: usize,
    pub lock2_rejections: usize,
    pub lock2_breakdown: Lock2RejectBreakdown,
    pub anchored_pairs_admitted: u64,
    pub repeat_tail_anchors_rejected: u64,
    pub anchor_resolved_branches: u64,
    pub tip_resolved_branches: u64,
    pub bubble_resolved_branches: u64,
    pub graph_cache_evictions: u64,
    pub lock3_rejections: usize,
    pub lock4_rejections: usize,
    pub lock4_duplication_rejections: usize,
    pub lock4_repeat_exemptions: usize,
    pub vmhwm_mib: f64,
}

#[derive(Clone, Debug)]
pub struct S2Outcome {
    pub seeds: Vec<SeedSeq>,
    pub reclaimed_islands: usize,
    pub remaining_islands: Vec<SeedSeq>,
    pub rounds: Vec<RoundDiagnostics>,
}

impl S2Outcome {
    pub fn walks_ok(&self) -> u64 {
        self.rounds.iter().map(|r| r.walks_ok).sum()
    }
}

#[derive(Clone, Debug)]
struct VerifiedJoin {
    candidate: JoinCandidate,
    min_support: u64,
    residual: f64,
    junction_supports: Vec<u32>,
    closure_support: u32,
}

fn canonical_linear_seq(seq: &[u8]) -> Vec<u8> {
    let rc = reverse_complement_ascii(seq);
    if rc < seq.to_vec() {
        rc
    } else {
        seq.to_vec()
    }
}

fn canonical_circle_seq(seq: &[u8]) -> Vec<u8> {
    let rc = reverse_complement_ascii(seq);
    let a = minimal_rotation(seq);
    let b = minimal_rotation(&rc);
    if a <= b {
        a
    } else {
        b
    }
}

fn other_side(side: TerminusSide) -> TerminusSide {
    match side {
        TerminusSide::Left => TerminusSide::Right,
        TerminusSide::Right => TerminusSide::Left,
    }
}

fn opposite_end(end: SeedEnd) -> SeedEnd {
    SeedEnd::new(end.seed_id, other_side(end.side))
}

fn join_oriented_bridge(
    join: &VerifiedJoin,
    from: SeedEnd,
    gap: i64,
) -> Option<(SeedEnd, Vec<u8>)> {
    if join.candidate.source_end == from {
        Some((join.candidate.target_end, join.candidate.bridge.clone()))
    } else if join.candidate.target_end == from {
        let bridge = if gap > 0 {
            reverse_complement_ascii(&join.candidate.bridge)
        } else {
            Vec::new()
        };
        Some((join.candidate.source_end, bridge))
    } else {
        None
    }
}

fn commit_components(
    seeds: &[SeedSeq],
    selected: &[VerifiedJoin],
) -> Result<(Vec<SeedSeq>, usize, usize, usize, usize, usize, usize)> {
    if selected.is_empty() {
        return Ok((seeds.to_vec(), 0, 0, 0, 0, 0, 0));
    }
    let mut incident: FxHashMap<SeedEnd, Vec<usize>> = FxHashMap::default();
    for (idx, join) in selected.iter().enumerate() {
        incident
            .entry(join.candidate.source_end)
            .or_default()
            .push(idx);
        incident
            .entry(join.candidate.target_end)
            .or_default()
            .push(idx);
    }
    // Seed-node connected components over selected joins.
    let mut seed_adj: FxHashMap<u32, Vec<usize>> = FxHashMap::default();
    for (idx, join) in selected.iter().enumerate() {
        seed_adj
            .entry(join.candidate.source_end.seed_id)
            .or_default()
            .push(idx);
        if join.candidate.target_end.seed_id != join.candidate.source_end.seed_id {
            seed_adj
                .entry(join.candidate.target_end.seed_id)
                .or_default()
                .push(idx);
        }
    }
    let mut visited_seeds: FxHashSet<u32> = FxHashSet::default();
    let mut seed_ids_sorted: Vec<u32> = seed_adj.keys().copied().collect();
    seed_ids_sorted.sort_unstable();
    let mut committed: Vec<SeedSeq> = Vec::new();
    let mut consumed: FxHashSet<u32> = FxHashSet::default();
    let mut accepted_join_count = 0usize;
    let mut accepted_reciprocal = 0usize;
    let mut accepted_onesided = 0usize;
    let mut circles_closed = 0usize;
    let mut rejected_components = 0usize;
    let mut merged_contigs = 0usize;
    for start_seed in seed_ids_sorted {
        if visited_seeds.contains(&start_seed) {
            continue;
        }
        let mut stack: Vec<u32> = vec![start_seed];
        let mut component_seeds: Vec<u32> = Vec::new();
        let mut component_join_set: FxHashSet<usize> = FxHashSet::default();
        visited_seeds.insert(start_seed);
        while let Some(sid) = stack.pop() {
            component_seeds.push(sid);
            if let Some(js) = seed_adj.get(&sid) {
                for &j in js {
                    component_join_set.insert(j);
                    let other_id = if selected[j].candidate.source_end.seed_id == sid {
                        selected[j].candidate.target_end.seed_id
                    } else {
                        selected[j].candidate.source_end.seed_id
                    };
                    if visited_seeds.insert(other_id) {
                        stack.push(other_id);
                    }
                }
            }
        }
        component_seeds.sort_unstable();
        let component_joins: Vec<usize> = component_join_set.into_iter().collect();
        if component_seeds.len() == 1 {
            let sid = component_seeds[0];
            let Some(seed) = find_seed_ref(seeds, sid) else {
                rejected_components += 1;
                continue;
            };
            if component_joins.len() != 1 {
                rejected_components += 1;
                continue;
            }
            let join = &selected[component_joins[0]];
            if join.candidate.source_end.seed_id != sid
                || join.candidate.target_end.seed_id != sid
                || join.candidate.source_end.side == join.candidate.target_end.side
            {
                rejected_components += 1;
                continue;
            }
            let a_seq = oriented_seed_sequence(seed, join.candidate.source_end);
            let gap = join.candidate.gap;
            let circle_seq = if gap > 0 {
                let mut s = a_seq;
                s.extend_from_slice(&join.candidate.bridge);
                s
            } else if gap == 0 {
                a_seq
            } else {
                let period_i = a_seq.len() as i64 + gap;
                if period_i <= 0 || period_i as usize > a_seq.len() {
                    rejected_components += 1;
                    continue;
                }
                a_seq[..period_i as usize].to_vec()
            };
            if circle_seq.is_empty() {
                rejected_components += 1;
                continue;
            }
            let junction_min = join.junction_supports.iter().copied().min().unwrap_or(1);
            let closure_support = join.closure_support.min(junction_min.max(1)).max(1);
            committed.push(SeedSeq::new(
                seed.id,
                circle_seq,
                true,
                closure_support,
                seed.k_origin,
                seed.c1_origin,
            ));
            consumed.insert(sid);
            accepted_join_count += 1;
            if join.candidate.one_sided {
                accepted_onesided += 1;
            } else {
                accepted_reciprocal += 1;
            }
            circles_closed += 1;
            merged_contigs += 1;
            continue;
        }
        // Multi-node component: require a simple path (edges = nodes - 1).
        if component_joins.len() != component_seeds.len() - 1 {
            // Multi-node cycle (or inconsistent multigraph).
            rejected_components += 1;
            continue;
        }
        let mut start_node: Option<u32> = None;
        for &sid in &component_seeds {
            let deg = seed_adj.get(&sid).map(|v| v.len()).unwrap_or(0);
            if deg == 1 {
                start_node = Some(sid);
                break;
            }
        }
        let Some(start_id) = start_node else {
            rejected_components += 1;
            continue;
        };
        let start_seed = match find_seed_ref(seeds, start_id) {
            Some(s) => s,
            None => {
                rejected_components += 1;
                continue;
            }
        };
        let first_join_idx = seed_adj.get(&start_id).and_then(|v| v.first().copied());
        let Some(first_join_idx) = first_join_idx else {
            rejected_components += 1;
            continue;
        };
        let first_join = &selected[first_join_idx];
        let start_endpoint = if first_join.candidate.source_end.seed_id == start_id {
            first_join.candidate.source_end
        } else {
            first_join.candidate.target_end
        };
        let mut merged = oriented_seed_sequence(start_seed, start_endpoint);
        let mut consumed_seed_ids: Vec<u32> = vec![start_id];
        let mut used_joins: FxHashSet<usize> = FxHashSet::default();
        let mut current_seed_id = start_id;
        let mut current_join_endpoint = start_endpoint;
        let mut valid_path = true;
        let mut join_closure = u32::MAX;
        loop {
            let incident_list = match incident.get(&current_join_endpoint) {
                Some(v) => v,
                None => {
                    valid_path = false;
                    break;
                }
            };
            let join_idx = incident_list
                .iter()
                .copied()
                .find(|j| !used_joins.contains(j));
            let Some(join_idx) = join_idx else {
                valid_path = false;
                break;
            };
            if used_joins.contains(&join_idx) {
                valid_path = false;
                break;
            }
            used_joins.insert(join_idx);
            let join = &selected[join_idx];
            if join.candidate.source_end == current_join_endpoint
                && join.candidate.target_end == current_join_endpoint
            {
                valid_path = false;
                break;
            }
            let Some((next_endpoint, bridge)) =
                join_oriented_bridge(join, current_join_endpoint, join.candidate.gap)
            else {
                valid_path = false;
                break;
            };
            if next_endpoint == current_join_endpoint {
                valid_path = false;
                break;
            }
            let next_seed_id = next_endpoint.seed_id;
            if consumed_seed_ids.contains(&next_seed_id) {
                valid_path = false;
                break;
            }
            let Some(next_seed) = find_seed_ref(seeds, next_seed_id) else {
                valid_path = false;
                break;
            };
            let inward = inward_seed_sequence(next_seed, next_endpoint);
            if join.candidate.gap > 0 {
                merged.extend_from_slice(&bridge);
                merged.extend_from_slice(&inward);
            } else if join.candidate.gap == 0 {
                merged.extend_from_slice(&inward);
            } else {
                let overlap = match join.candidate.gap.checked_neg() {
                    Some(v) if v > 0 => v as usize,
                    _ => {
                        valid_path = false;
                        break;
                    }
                };
                if overlap >= inward.len() {
                    valid_path = false;
                    break;
                }
                merged.extend_from_slice(&inward[overlap..]);
            }
            consumed_seed_ids.push(next_seed_id);
            join_closure = join_closure.min(join.closure_support.max(1));
            let free_endpoint = opposite_end(next_endpoint);
            if incident
                .get(&free_endpoint)
                .map_or(false, |v| v.iter().any(|j| !used_joins.contains(j)))
            {
                current_seed_id = next_seed_id;
                current_join_endpoint = free_endpoint;
                continue;
            }
            let _ = current_seed_id;
            break;
        }
        if !valid_path
            || used_joins.len() != component_joins.len()
            || consumed_seed_ids.len() != component_seeds.len()
        {
            rejected_components += 1;
            continue;
        }
        let mut closure_support = if join_closure == u32::MAX {
            1
        } else {
            join_closure.max(1)
        };
        let mut k_origin = 0usize;
        let mut c1_origin = u32::MAX;
        for &sid in &consumed_seed_ids {
            if let Some(s) = find_seed_ref(seeds, sid) {
                closure_support = closure_support.min(s.closure_support.max(1)).max(1);
                k_origin = k_origin.max(s.k_origin);
                c1_origin = c1_origin.min(s.c1_origin);
            }
            consumed.insert(sid);
        }
        if c1_origin == u32::MAX {
            c1_origin = 0;
        }
        committed.push(SeedSeq::new(
            consumed_seed_ids[0],
            merged,
            false,
            closure_support,
            k_origin,
            c1_origin,
        ));
        accepted_join_count += used_joins.len();
        for &join_idx in &used_joins {
            if selected[join_idx].candidate.one_sided {
                accepted_onesided += 1;
            } else {
                accepted_reciprocal += 1;
            }
        }
        merged_contigs += 1;
    }
    // Keep unconsumed seeds byte-identical, then append committed components in
    // deterministic canonical order and assign dense IDs.
    let mut final_seeds: Vec<SeedSeq> = Vec::new();
    for seed in seeds {
        if !consumed.contains(&seed.id) {
            final_seeds.push(seed.clone());
        }
    }
    committed.sort_by(|a, b| {
        let ca = if a.is_circular {
            canonical_circle_seq(&a.seq)
        } else {
            canonical_linear_seq(&a.seq)
        };
        let cb = if b.is_circular {
            canonical_circle_seq(&b.seq)
        } else {
            canonical_linear_seq(&b.seq)
        };
        (std::cmp::Reverse(a.seq.len()), ca, a.is_circular).cmp(&(
            std::cmp::Reverse(b.seq.len()),
            cb,
            b.is_circular,
        ))
    });
    final_seeds.extend(committed);
    for (idx, s) in final_seeds.iter_mut().enumerate() {
        s.id = idx as u32;
    }
    let _ = rejected_components;
    debug_assert_eq!(
        accepted_reciprocal.saturating_add(accepted_onesided),
        accepted_join_count
    );
    Ok((
        final_seeds,
        accepted_join_count,
        accepted_reciprocal,
        accepted_onesided,
        circles_closed,
        rejected_components,
        merged_contigs,
    ))
}

fn canonical_31_keys_of_seq(seq: &[u8], circular: bool) -> Vec<u64> {
    let mut keys: Vec<u64> = Vec::new();
    if circular && !seq.is_empty() {
        let len = seq.len();
        let ext: Vec<u8> = (0..len + 30).map(|i| seq[i % len]).collect();
        scan_canonical_31(&ext, |start, key, _| {
            if start < len {
                keys.push(key);
            }
        });
    } else {
        scan_canonical_31(seq, |_, key, _| keys.push(key));
    }
    keys.sort_unstable();
    keys.dedup();
    keys
}

fn circle_contains(haystack: &[u8], needle: &[u8], needle_rc: &[u8]) -> bool {
    if haystack.is_empty() || needle.is_empty() {
        return false;
    }
    let need_len = haystack.len() + needle.len().min(haystack.len());
    let mut text = Vec::with_capacity(need_len);
    while text.len() < need_len {
        text.extend_from_slice(haystack);
    }
    let text = &text[..need_len.min(text.len())];
    let _n = needle.len();
    let matches = |pat: &[u8]| -> bool {
        if pat.len() > text.len() {
            return false;
        }
        (0..=(text.len() - pat.len())).any(|i| &text[i..i + pat.len()] == pat)
    };
    matches(needle) || matches(needle_rc)
}

fn linear_contains(haystack: &[u8], needle: &[u8], needle_rc: &[u8]) -> bool {
    if needle.len() > haystack.len() {
        return false;
    }
    (0..=(haystack.len() - needle.len())).any(|i| {
        &haystack[i..i + needle.len()] == needle || &haystack[i..i + needle.len()] == needle_rc
    })
}

fn reclaim_islands(final_seeds: &[SeedSeq], islands: &[SeedSeq]) -> (Vec<SeedSeq>, Vec<SeedSeq>) {
    if islands.is_empty() {
        return (final_seeds.to_vec(), Vec::new());
    }
    // Freeze within-reserve occurrence counts before the first reclamation.
    let mut frozen_counts: FxHashMap<u64, u64> = FxHashMap::default();
    for island in islands {
        if island.seq.len() < 31 {
            continue;
        }
        let keys = canonical_31_keys_of_seq(&island.seq, false);
        let _ = keys;
        scan_canonical_31(&island.seq, |_, key, _| {
            *frozen_counts.entry(key).or_insert(0) += 1;
        });
        if island.is_circular && !island.seq.is_empty() {
            let len = island.seq.len();
            let ext: Vec<u8> = (0..len + 30).map(|i| island.seq[i % len]).collect();
            scan_canonical_31(&ext, |start, key, _| {
                if start < len {
                    *frozen_counts.entry(key).or_insert(0) += 1;
                }
            });
        }
    }
    // Processing order: descending length, ascending canonical sequence.
    let mut order: Vec<usize> = (0..islands.len()).collect();
    order.sort_by(|&ia, &ib| {
        let a = &islands[ia];
        let b = &islands[ib];
        (
            std::cmp::Reverse(a.seq.len()),
            canonical_linear_seq(&a.seq),
            a.id,
        )
            .cmp(&(
                std::cmp::Reverse(b.seq.len()),
                canonical_linear_seq(&b.seq),
                b.id,
            ))
    });
    let mut covered: FxHashSet<u64> = FxHashSet::default();
    let mut accepted_seqs: Vec<(Vec<u8>, bool)> = Vec::new();
    for seed in final_seeds {
        for k in canonical_31_keys_of_seq(&seed.seq, seed.is_circular) {
            covered.insert(k);
        }
        accepted_seqs.push((seed.seq.clone(), seed.is_circular));
    }
    let mut reclaimed: Vec<SeedSeq> = Vec::new();
    let mut rejected: Vec<SeedSeq> = Vec::new();
    for idx in order {
        let island = &islands[idx];
        if island.seq.len() < 31 {
            rejected.push(island.clone());
            continue;
        }
        let distinct_keys = canonical_31_keys_of_seq(&island.seq, false);
        if distinct_keys.is_empty() {
            rejected.push(island.clone());
            continue;
        }
        let total = distinct_keys.len() as u64;
        let covered_count = distinct_keys
            .iter()
            .filter(|k| covered.contains(*k))
            .count() as u64;
        if covered_count * 10 >= total * 9 {
            rejected.push(island.clone());
            continue;
        }
        let rc = reverse_complement_ascii(&island.seq);
        let mut contained = false;
        for (seq, circ) in &accepted_seqs {
            let hit = if *circ {
                circle_contains(seq, &island.seq, &rc)
            } else {
                linear_contains(seq, &island.seq, &rc)
            };
            if hit {
                contained = true;
                break;
            }
        }
        if contained {
            rejected.push(island.clone());
            continue;
        }
        let unique_count = distinct_keys
            .iter()
            .filter(|k| frozen_counts.get(*k) == Some(&1))
            .count() as u64;
        if unique_count * 10 < total * 9 {
            rejected.push(island.clone());
            continue;
        }
        let mut rec = island.clone();
        rec.is_circular = false;
        rec.id = (final_seeds.len() + reclaimed.len()) as u32;
        for k in &distinct_keys {
            covered.insert(*k);
        }
        accepted_seqs.push((rec.seq.clone(), false));
        reclaimed.push(rec);
    }
    let mut out = final_seeds.to_vec();
    for rec in &reclaimed {
        out.push(rec.clone());
    }
    for (i, s) in out.iter_mut().enumerate() {
        s.id = i as u32;
    }
    (out, rejected)
}

/// Runs the exact three immutable-snapshot S2 rounds, commits deterministic
/// components, and reclaims eligible `500..=999 bp` islands after round three.
pub fn run_s2_rounds(
    pool: &rayon::ThreadPool,
    mut seeds: Vec<SeedSeq>,
    islands: &[SeedSeq],
    pe: &PackedPePool,
    sr: &PackedSuperReadPool,
    cfg: &S2Config,
) -> Result<S2Outcome> {
    let mut rounds: Vec<RoundDiagnostics> = Vec::new();
    let mut minimizer_cache = PersistentMinimizerCache::new();
    for round in 1..=cfg.num_rounds {
        let mut diag = RoundDiagnostics {
            round,
            ..RoundDiagnostics::default()
        };
        let active_endpoints = seeds
            .iter()
            .filter(|s| !s.is_circular && s.seq.len() >= MIN_TRUSTED_SEED_LEN)
            .count()
            .saturating_mul(2);
        diag.endpoints = active_endpoints;
        let uniq = SeedUniqIndex::build(&seeds)?;
        let dock = SeedDockIndex::build_from_uniq(&seeds, &uniq)?;
        let calib_opt =
            calibrate_insert_with_pool(Some(pool), pe, &seeds, &uniq, cfg.min_calib_pairs)?;
        let Some(calib) = calib_opt else {
            diag.calibratable = false;
            tracing::info!(
                "[SKESA_V2_S2_VERIFY] round={} candidates={} max_batch_union_keys={} batches={} build_ms={} verify_ms={} verify_wall_ms={} filtered_repeat_keys={} seed_filtered_repeat_keys={} subsampled_cands={} lock1_pass={} lock1_rej={} lock2_pass={} lock2_rej={} lock2_no_anchor={} lock2_moments={} lock2_raw_lt3={} lock2_ht_min={} lock2_med_mis={} lock3_pass={} lock3_rej={} lock4_pass={} lock4_rej={} accepted={} accepted_joins={} accepted_reciprocal={} accepted_onesided={} circles_closed={} merged_contigs={} top5_slow={:?}",
                round,
                0usize,
                0usize,
                0usize,
                0u64,
                0u64,
                0u64,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                Vec::<(usize, u64, usize)>::new()
            );
            diag.vmhwm_mib = crate::skesa_v2::vmhwm_mib();
            rounds.push(diag);
            tracing::info!(
                "[SKESA_V2_S2_ROUND_EARLY_STOP] round={} reason={} accepted_joins=0",
                round,
                "calibration_unavailable"
            );
            break;
        };
        diag.calibratable = true;
        diag.mu = calib.mu;
        diag.sigma = calib.sigma;
        diag.rho = calib.rho;
        diag.eligible_calib_pairs = calib.eligible_pairs;
        crate::skesa_v2::log_s2_stage_rss("AfterCalib", round);
        let terminal_keys = crate::skesa_v2::local_index::terminal_minimizer_keys_calibrated(
            &seeds,
            calib.mu,
            calib.sigma,
        );
        let _ = pool.install(|| {
            minimizer_cache.ensure_keys(pe, sr, &terminal_keys, MINIMIZER_MAX_FREQUENCY)
        })?;
        drop(terminal_keys);
        let ext = run_local_extension_round_with_cache(
            pool,
            &seeds,
            pe,
            sr,
            &mut minimizer_cache,
            &uniq,
            &dock,
            &cfg.local,
            Some((calib.mu, calib.sigma)),
        )?;
        diag.endpoints = ext.outcomes.len();
        diag.recruited_pairs = ext.outcomes.iter().map(|o| o.recruited_pairs as u64).sum();
        diag.walks_ok = ext.walks_ok();
        diag.max_k_loc = ext.outcomes.iter().map(|o| o.max_k_loc).max().unwrap_or(0);
        diag.stop_counts = ext.stop_counts.clone();
        diag.anchored_pairs_admitted = ext.anchored_pairs_admitted;
        diag.repeat_tail_anchors_rejected = ext.repeat_tail_anchors_rejected;
        diag.anchor_resolved_branches = ext.anchor_resolved_branches;
        diag.tip_resolved_branches = ext.tip_resolved_branches;
        diag.bubble_resolved_branches = ext.bubble_resolved_branches;
        diag.graph_cache_evictions = ext.graph_cache_evictions;
        crate::skesa_v2::log_s2_stage_rss("AfterExtend", round);
        // `dock` and the cross-round minimizer CSR cache are dead once local
        // extension completes; release both before Lock 1/verify so they never
        // overlap the ValidationIndex peak.  The cache is rebuilt
        // deterministically (identical posting union) on the next round.
        drop(dock);
        minimizer_cache = PersistentMinimizerCache::new();

        // Lock 1: reciprocal pairing plus strictly exclusive one-sided promotion.
        let (candidates, lock1_rejections) = pair_lock1_proposals(&ext.outcomes);
        diag.lock1_rejections = diag.lock1_rejections.saturating_add(lock1_rejections);
        let candidate_count = candidates.len();
        let verify_report = verify_join_batch_impl(
            pool,
            &seeds,
            pe,
            sr,
            &uniq,
            &calib,
            &candidates,
            VALIDATION_BATCH_MAX_UNION_KEYS,
            cfg.s1_c1,
            Some(round),
        )?;
        let VerifyBatchReport {
            verifications: verification_results,
            verify_wall_ms,
            build_ms,
            filtered_repeat_keys,
            seed_filtered_repeat_keys,
            subsampled_cands,
            top5_slow,
            lock1_pass,
            lock2_pass,
            lock2_rej,
            lock2_breakdown,
            lock3_pass,
            lock3_rej,
            lock4_pass,
            lock4_rej,
            verify_batches,
            max_batch_union_keys,
            oversized_singletons,
            max_index_build_keys,
            ..
        } = verify_report;
        let verify_ms = verify_wall_ms;
        tracing::info!(
            "[SKESA_V2_S2_VERIFY_START] round={} candidates={} max_batch_union_keys={} oversized_singletons={} max_index_build_keys={} batches={} build_ms={}",
            round,
            candidate_count,
            max_batch_union_keys,
            oversized_singletons,
            max_index_build_keys,
            verify_batches,
            build_ms
        );
        debug_assert_eq!(lock2_breakdown.total(), lock2_rej);
        diag.lock2_breakdown = lock2_breakdown;
        diag.lock2_rejections = diag.lock2_breakdown.total();
        let mut verified_joins: Vec<VerifiedJoin> = Vec::new();
        for ver in verification_results {
            if !ver.accepted {
                if let Some(reason) = ver.lock2_reason {
                    debug_assert_eq!(ver.rejection, Some(reason.as_str()));
                    continue;
                }
                let reason = ver.rejection.unwrap_or("Unknown");
                match rejection_class(reason) {
                    1 => diag.lock1_rejections += 1,
                    3 => diag.lock3_rejections += 1,
                    _ => {
                        diag.lock4_rejections += 1;
                        if reason == "Lock4Duplication" {
                            diag.lock4_duplication_rejections += 1;
                        }
                    }
                }
                continue;
            }
            diag.lock4_repeat_exemptions += ver.repeat_exemptions;
            let residual = match (ver.median_l_obs, ver.moments.as_ref()) {
                (Some(med), Some(m)) => (med - m.e_cross).abs(),
                _ => f64::INFINITY,
            };
            let junction_min = ver
                .junction_supports
                .iter()
                .copied()
                .min()
                .unwrap_or(1)
                .max(1);
            let closure_support = (ver.n_obs.min(junction_min as u64)).max(1) as u32;
            verified_joins.push(VerifiedJoin {
                candidate: ver.candidate,
                min_support: ver.n_obs,
                residual,
                junction_supports: ver.junction_supports,
                closure_support,
            });
        }
        debug_assert_eq!(diag.lock2_breakdown.total(), diag.lock2_rejections);
        // Deterministic acceptance order.
        verified_joins.sort_by(|a, b| {
            b.min_support
                .cmp(&a.min_support)
                .then_with(|| {
                    a.residual
                        .partial_cmp(&b.residual)
                        .unwrap_or(Ordering::Equal)
                })
                .then_with(|| {
                    (a.candidate.source_end, a.candidate.target_end)
                        .cmp(&(b.candidate.source_end, b.candidate.target_end))
                })
                .then_with(|| {
                    canonical_linear_seq(&a.candidate.bridge)
                        .cmp(&canonical_linear_seq(&b.candidate.bridge))
                })
        });
        // Select mutually compatible proposals; endpoints unique.
        let mut selected: Vec<VerifiedJoin> = Vec::new();
        let mut used_endpoints: FxHashSet<SeedEnd> = FxHashSet::default();
        for join in verified_joins
            .iter()
            .filter(|j| j.candidate.source_end.seed_id != j.candidate.target_end.seed_id)
        {
            if used_endpoints.contains(&join.candidate.source_end)
                || used_endpoints.contains(&join.candidate.target_end)
            {
                continue;
            }
            used_endpoints.insert(join.candidate.source_end);
            used_endpoints.insert(join.candidate.target_end);
            selected.push(join.clone());
        }
        let external_endpoints: FxHashSet<SeedEnd> = selected
            .iter()
            .flat_map(|j| [j.candidate.source_end, j.candidate.target_end])
            .collect();
        for join in verified_joins
            .iter()
            .filter(|j| j.candidate.source_end.seed_id == j.candidate.target_end.seed_id)
        {
            let e1 = join.candidate.source_end;
            let e2 = join.candidate.target_end;
            if e1 == e2
                || used_endpoints.contains(&e1)
                || used_endpoints.contains(&e2)
                || external_endpoints.contains(&e1)
                || external_endpoints.contains(&e2)
            {
                continue;
            }
            // Reject self-loop when any other passing external join touches
            // either endpoint.
            if verified_joins.iter().any(|other| {
                other.candidate.source_end.seed_id != other.candidate.target_end.seed_id
                    && [other.candidate.source_end, other.candidate.target_end]
                        .iter()
                        .any(|e| *e == e1 || *e == e2)
            }) {
                continue;
            }
            used_endpoints.insert(e1);
            used_endpoints.insert(e2);
            selected.push(join.clone());
        }

        if selected.is_empty() {
            tracing::info!(
                "[SKESA_V2_S2_VERIFY] round={} candidates={} max_batch_union_keys={} batches={} build_ms={} verify_ms={} verify_wall_ms={} filtered_repeat_keys={} seed_filtered_repeat_keys={} subsampled_cands={} lock1_pass={} lock1_rej={} lock2_pass={} lock2_rej={} lock2_no_anchor={} lock2_moments={} lock2_raw_lt3={} lock2_ht_min={} lock2_med_mis={} lock3_pass={} lock3_rej={} lock4_pass={} lock4_rej={} accepted={} accepted_joins={} accepted_reciprocal={} accepted_onesided={} circles_closed={} merged_contigs={} top5_slow={:?}",
                round,
                candidate_count,
                max_batch_union_keys,
                verify_batches,
                build_ms,
                verify_ms,
                verify_wall_ms,
                filtered_repeat_keys,
                seed_filtered_repeat_keys,
                subsampled_cands,
                lock1_pass,
                diag.lock1_rejections,
                lock2_pass,
                lock2_rej,
                diag.lock2_breakdown.no_anchorable_boundary,
                diag.lock2_breakdown.moments_rejected,
                diag.lock2_breakdown.n_obs_sample_lt_3,
                diag.lock2_breakdown.ht_count_below_min,
                diag.lock2_breakdown.median_mismatch,
                lock3_pass,
                lock3_rej,
                lock4_pass,
                lock4_rej,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                0usize,
                top5_slow
            );
            diag.vmhwm_mib = crate::skesa_v2::vmhwm_mib();
            rounds.push(diag);
            tracing::info!(
                "[SKESA_V2_S2_ROUND_EARLY_STOP] round={} reason={} accepted_joins=0",
                round,
                "selected_empty"
            );
            break;
        }
        let (
            new_seeds,
            accepted_joins,
            accepted_reciprocal,
            accepted_onesided,
            circles_closed,
            _rejected_components,
            merged_contigs,
        ) = commit_components(&seeds, &selected)?;
        debug_assert_eq!(
            accepted_reciprocal.saturating_add(accepted_onesided),
            accepted_joins
        );
        diag.accepted_joins = accepted_joins;
        diag.accepted_reciprocal = accepted_reciprocal;
        diag.accepted_onesided = accepted_onesided;
        diag.circles_closed = circles_closed;
        tracing::info!(
            "[SKESA_V2_S2_VERIFY] round={} candidates={} max_batch_union_keys={} batches={} build_ms={} verify_ms={} verify_wall_ms={} filtered_repeat_keys={} seed_filtered_repeat_keys={} subsampled_cands={} lock1_pass={} lock1_rej={} lock2_pass={} lock2_rej={} lock2_no_anchor={} lock2_moments={} lock2_raw_lt3={} lock2_ht_min={} lock2_med_mis={} lock3_pass={} lock3_rej={} lock4_pass={} lock4_rej={} accepted={} accepted_joins={} accepted_reciprocal={} accepted_onesided={} circles_closed={} merged_contigs={} top5_slow={:?}",
            round,
            candidate_count,
            max_batch_union_keys,
            verify_batches,
            build_ms,
            verify_ms,
            verify_wall_ms,
            filtered_repeat_keys,
            seed_filtered_repeat_keys,
            subsampled_cands,
            lock1_pass,
            diag.lock1_rejections,
            lock2_pass,
            lock2_rej,
            diag.lock2_breakdown.no_anchorable_boundary,
            diag.lock2_breakdown.moments_rejected,
            diag.lock2_breakdown.n_obs_sample_lt_3,
            diag.lock2_breakdown.ht_count_below_min,
            diag.lock2_breakdown.median_mismatch,
            lock3_pass,
            lock3_rej,
            lock4_pass,
            lock4_rej,
            lock4_pass,
            accepted_joins,
            accepted_reciprocal,
            accepted_onesided,
            circles_closed,
            merged_contigs,
            top5_slow
        );
        let changed = accepted_joins > 0;
        if changed {
            seeds = new_seeds;
        }
        diag.vmhwm_mib = crate::skesa_v2::vmhwm_mib();
        rounds.push(diag);
        if accepted_joins == 0 {
            tracing::info!(
                "[SKESA_V2_S2_ROUND_EARLY_STOP] round={} reason={} accepted_joins=0",
                round,
                "accepted_joins_zero"
            );
            break;
        }
    }
    let (final_seeds, remaining_islands) = reclaim_islands(&seeds, islands);
    let reclaimed_islands = final_seeds.len().saturating_sub(seeds.len());
    Ok(S2Outcome {
        seeds: final_seeds,
        reclaimed_islands,
        remaining_islands,
        rounds,
    })
}
