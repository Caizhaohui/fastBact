use super::*;

/// Result of estimating `solid_min` from the coverage histogram.
#[derive(Clone, Debug, PartialEq)]
pub struct ThresholdEstimate {
    /// Total occupied table entries counted into the histogram (all bins).
    pub hist_entries: u64,
    /// N = sum(H[2..=4094]).
    pub mass_n: u64,
    /// F = H[4095] (overflow bin).
    pub overflow_count: u64,
    /// F / (N + F), zero when N + F == 0.
    pub overflow_fraction: f64,
    /// Lowest argmax(c * H[c]) over c = 3..=4094, or 0 when absent.
    pub c_peak: usize,
    /// First qualified valley coverage, or 0 when fallback/no valley.
    pub c_valley: usize,
    /// RT-11 upper bound: clamp(floor((12*peak+50)/100), 3, 32).
    pub upper: usize,
    /// Selected solid threshold (3 on every fallback).
    pub solid_min: u16,
    /// Explicit fallback reason, or None when the first-valley threshold won.
    pub fallback_reason: Option<&'static str>,
    /// H[peak] count.
    pub h_peak: u64,
}

/// Exact-rational first-valley threshold estimator (HYBRID_CB_SPEC §2.2).
///
/// `H[0]`, `H[1]`, and overflow `H[4095]` are strictly ignored during
/// estimation.  `D[c]` is the radius-2 mean of `H[max(2,c-2)..=min(4094,c+2)]`
/// and all comparisons use exact u128 cross-multiplication.
pub fn estimate_solid_min_from_hist(hist: &[u64; HIST_BINS]) -> ThresholdEstimate {
    let mut hist_entries_u128: u128 = 0;
    for &v in hist.iter() {
        hist_entries_u128 = hist_entries_u128.saturating_add(v as u128);
    }
    let mut n_u128: u128 = 0;
    for &v in hist[2..=HIST_MAX - 1].iter() {
        n_u128 = n_u128.saturating_add(v as u128);
    }
    let overflow_count = hist[HIST_MAX];
    let f_u128 = overflow_count as u128;
    let denom = n_u128.saturating_add(f_u128);
    let overflow_fraction = if denom == 0 {
        0.0
    } else {
        f_u128 as f64 / denom as f64
    };
    let hist_entries = u64::try_from(hist_entries_u128).unwrap_or(u64::MAX);
    let mass_n = u64::try_from(n_u128).unwrap_or(u64::MAX);

    // D[c] = mean(H[max(2,c-2)..=min(4094,c+2)]) as exact numerator/denominator.
    let mut d_sum = [0u128; HIST_BINS];
    let mut d_cnt = [0u128; HIST_BINS];
    for c in 2..=HIST_MAX - 1 {
        let lo = c.saturating_sub(2).max(2);
        let hi = (c + 2).min(HIST_MAX - 1);
        let mut sum: u128 = 0;
        for &h in &hist[lo..=hi] {
            sum = sum.saturating_add(h as u128);
        }
        d_sum[c] = sum;
        d_cnt[c] = (hi - lo + 1) as u128;
    }

    let d_gt = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) > d_sum[b].saturating_mul(d_cnt[a])
    };
    let d_eq = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) == d_sum[b].saturating_mul(d_cnt[a])
    };
    let d_lt = |a: usize, b: usize| -> bool {
        d_sum[a].saturating_mul(d_cnt[b]) < d_sum[b].saturating_mul(d_cnt[a])
    };

    // Peak = lowest argmax(c * H[c]) over c = 3..=4094 (overflow ignored).
    let mut c_peak = 0usize;
    let mut best_weight: u128 = 0;
    for (c, &h) in hist.iter().enumerate().take(HIST_MAX).skip(3) {
        let weight = (h as u128).saturating_mul(c as u128);
        if weight > best_weight {
            best_weight = weight;
            c_peak = c;
        }
    }
    let h_peak = hist[c_peak];

    let upper_for = |peak: usize| -> usize {
        let raw = (12u128.saturating_mul(peak as u128) + 50) / 100;
        let raw = usize::try_from(raw).unwrap_or(usize::MAX);
        raw.clamp(3, 32)
    };
    let upper = upper_for(c_peak);

    let fallback = |reason: &'static str, c_valley: usize, upper: usize| -> ThresholdEstimate {
        ThresholdEstimate {
            hist_entries,
            mass_n,
            overflow_count,
            overflow_fraction,
            c_peak,
            c_valley,
            upper,
            solid_min: 3,
            fallback_reason: Some(reason),
            h_peak,
        }
    };

    // Ordered fallback predicates.
    if n_u128 == 0 && overflow_count == 0 {
        return fallback("EMPTY", 0, upper);
    }
    if 10u128.saturating_mul(f_u128) > 9u128.saturating_mul(n_u128.saturating_add(f_u128)) {
        return fallback("OVERFLOW_DOMINATED", 0, upper);
    }
    if n_u128 < 1000 || c_peak < 8 || h_peak < 10 {
        return fallback("INSUFFICIENT", 0, upper);
    }

    // FLAT over c = 2..=min(64, peak).
    let flat_end = 64usize.min(c_peak);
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
    let max_is_zero = d_sum[max_idx] == 0;
    let is_flat = if max_is_zero {
        true
    } else {
        let smax = d_sum[max_idx];
        let cmax = d_cnt[max_idx];
        let smin = d_sum[min_idx];
        let cmin = d_cnt[min_idx];
        // 100*(Dmax - Dmin) <= 5*Dmax, exact after multiplying by cmax*cmin.
        let diff_num = smax
            .saturating_mul(cmin)
            .saturating_sub(smin.saturating_mul(cmax));
        let lhs = 100u128.saturating_mul(diff_num);
        let rhs = 5u128.saturating_mul(smax).saturating_mul(cmin);
        lhs <= rhs
    };
    if is_flat {
        return fallback("FLAT", 0, upper);
    }

    // First-valley scan: c = 3..=min(32, peak-1), strictly first match.
    let scan_end = 32usize.min(c_peak.saturating_sub(1));
    let mut found_valley: Option<usize> = None;
    if scan_end >= 3 {
        for c in 3..=scan_end {
            if !d_gt(c - 1, c) {
                continue;
            }
            // Maximal plateau endpoint j below peak with D[c..=j] == D[c].
            let mut j = c;
            while j + 1 < c_peak && d_eq(j + 1, c) {
                j += 1;
            }
            if d_gt(j + 1, c) && d_lt(c, 2) {
                found_valley = Some(c);
                break;
            }
        }
    }

    match found_valley {
        Some(c_valley) => {
            let solid_min = c_valley.clamp(3, upper) as u16;
            ThresholdEstimate {
                hist_entries,
                mass_n,
                overflow_count,
                overflow_fraction,
                c_peak,
                c_valley,
                upper,
                solid_min,
                fallback_reason: None,
                h_peak,
            }
        }
        None => fallback("NO_VALLEY", 0, upper),
    }
}
