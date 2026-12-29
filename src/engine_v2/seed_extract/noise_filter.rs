// Immutable-count noise filter calibration (§2.3)
// ---------------------------------------------------------------------------

/// Result of histrogram-calibrated immutable-count noise filtering.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NoiseCalibration {
    pub c_mode: u32,
    pub valley: u32,
    pub upper_floor: u32,
    pub min_edge_sup: u32,
    pub fallback_reason: Option<&'static str>,
    pub hist_mass_n: u64,
    pub overflow_count: u64,
}

fn five_bin_means(hist: &[u64; 4096]) -> (Vec<u128>, Vec<u128>) {
    let mut d_sum = vec![0u128; 4096];
    let mut d_cnt = vec![0u128; 4096];
    for c in 2..=4094usize {
        let lo = c.saturating_sub(2).max(2);
        let hi = (c + 2).min(4094);
        let mut sum = 0u128;
        for &h in &hist[lo..=hi] {
            sum = sum.saturating_add(h as u128);
        }
        d_sum[c] = sum;
        d_cnt[c] = (hi - lo + 1) as u128;
    }
    (d_sum, d_cnt)
}

/// Calibrates `C_mode(k)`, raw first valley `V_k`, `U_k` and
/// `min_edge_sup(k)` from the exact transition support histogram.
///
/// `U_k = 2` for ultra-low-depth datasets (`C_mode < 30`, protecting 10-25x
/// data), otherwise `U_k = max(3, floor(0.10 * C_mode))`.  Then
/// `min_edge_sup(k) = clamp(V_k, 2, U_k)`.
pub fn calibrate_noise_histogram(hist: &[u64; 4096]) -> NoiseCalibration {
    let mut n_u128 = 0u128;
    for &v in hist[2..=4094].iter() {
        n_u128 = n_u128.saturating_add(v as u128);
    }
    let overflow_count = hist[4095];
    let f_u128 = overflow_count as u128;
    let denom = n_u128.saturating_add(f_u128);

    let mut c_mode = 0usize;
    let mut best_weight = 0u128;
    for (c, &h) in hist.iter().enumerate().take(4095).skip(3) {
        let weight = (h as u128).saturating_mul(c as u128);
        if weight > best_weight {
            best_weight = weight;
            c_mode = c;
        }
    }

    let upper_floor = if c_mode < 30 {
        2u32
    } else {
        (c_mode / 10).max(3) as u32
    };

    let fallback = |reason: &'static str, valley: u32| NoiseCalibration {
        c_mode: c_mode as u32,
        valley,
        upper_floor,
        min_edge_sup: valley.clamp(2, upper_floor.max(2)),
        fallback_reason: Some(reason),
        hist_mass_n: u64::try_from(n_u128).unwrap_or(u64::MAX),
        overflow_count,
    };

    if n_u128 == 0 && overflow_count == 0 {
        return fallback("EMPTY", 2);
    }
    if denom > 0 && 10u128.saturating_mul(f_u128) > 9u128.saturating_mul(denom) {
        return fallback("OVERFLOW_DOMINATED", 2);
    }
    if n_u128 < 1000 || c_mode < 8 || hist[c_mode] < 10 {
        return fallback("INSUFFICIENT", 2);
    }

    let (d_sum, d_cnt) = five_bin_means(hist);
    let d_gt = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) > d_sum[b].saturating_mul(d_cnt[a])
    };
    let d_eq = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) == d_sum[b].saturating_mul(d_cnt[a])
    };
    let d_lt = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) < d_sum[b].saturating_mul(d_cnt[a])
    };

    let flat_end = 64usize.min(c_mode);
    let mut min_idx = 2usize;
    let mut max_idx = 2usize;
    for c in 3..=flat_end {
        if d_lt(c, min_idx) {
            min_idx = c;
        }
        if d_gt(c, max_idx) {
            max_idx = c;
        }
    }
    let is_flat = if d_sum[max_idx] == 0 {
        true
    } else {
        let smax = d_sum[max_idx];
        let cmax = d_cnt[max_idx];
        let smin = d_sum[min_idx];
        let cmin = d_cnt[min_idx];
        let diff_num = smax
            .saturating_mul(cmin)
            .saturating_sub(smin.saturating_mul(cmax));
        let lhs = 100u128.saturating_mul(diff_num);
        let rhs = 5u128.saturating_mul(smax).saturating_mul(cmin);
        lhs <= rhs
    };
    if is_flat {
        return fallback("FLAT", 2);
    }

    let scan_end = 32usize.min(c_mode.saturating_sub(1));
    let mut found: Option<usize> = None;
    if scan_end >= 3 {
        for c in 3..=scan_end {
            if !d_gt(c - 1, c) {
                continue;
            }
            let mut j = c;
            while j + 1 < c_mode && d_eq(j + 1, c) {
                j += 1;
            }
            if j + 1 < 4096 && d_gt(j + 1, c) && d_lt(c, 2) {
                found = Some(c);
                break;
            }
        }
    }
    match found {
        Some(v) => {
            let valley = v as u32;
            NoiseCalibration {
                c_mode: c_mode as u32,
                valley,
                upper_floor,
                min_edge_sup: valley.clamp(2, upper_floor.max(2)),
                fallback_reason: None,
                hist_mass_n: u64::try_from(n_u128).unwrap_or(u64::MAX),
                overflow_count,
            }
        }
        None => fallback("NO_VALLEY", 2),
    }
}

/// Subordinate-port predicate (§2.3) using integer arithmetic.
#[inline]
pub fn is_subordinate_edge(support: u32, s_alt: u32) -> bool {
    if s_alt < 20 {
        return false;
    }
    if support <= 2 {
        return true;
    }
    (support as u128) * 100 <= 3u128 * (s_alt as u128)
}

// ---------------------------------------------------------------------------
