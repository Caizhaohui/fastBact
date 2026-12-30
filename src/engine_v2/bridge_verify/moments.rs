use super::*;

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

pub(super) fn lower_median_u32(values: &mut [u32]) -> Option<u32> {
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

pub(super) fn find_seed_ref(seeds: &[SeedSeq], id: u32) -> Option<&SeedSeq> {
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
        "[FASTBACT_V2_S2_CALIB] mu={:.2} sigma={:.2} rho={:.6e} eligible={} m={} domain_bases={} median_read_len={} calib_ms={}",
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
