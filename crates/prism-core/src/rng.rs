//! Deterministic discrete photon-counting and speckle RNG over [`fs_rand::Stream`].
//!
//! All transcendental evaluations route through [`fs_math::det`] so every draw is
//! cross-ISA reproducible from `(seed, kernel, tile)` stream identity.

use crate::CoreError;
use fs_math::det;
use fs_rand::{Stream, StreamKey};

/// Exact precomputed `ln(k!)` for `k <= 32` to avoid Stirling overhead on small counts.
const LN_FACTORIAL_TABLE: [f64; 33] = [
    0.0,
    0.0,
    core::f64::consts::LN_2,
    1.791_759_469_228_055,
    3.178_053_830_347_945_8,
    4.787_491_742_782_046,
    6.579_251_212_010_101,
    8.525_161_361_065_415,
    10.604_602_902_745_25,
    12.801_827_480_081_469,
    15.104_412_573_075_516,
    17.502_307_845_873_887,
    19.987_214_495_661_885,
    22.552_163_853_123_42,
    25.191_221_182_738_68,
    27.899_271_383_840_89,
    30.671_860_106_080_672,
    33.505_073_450_136_89,
    36.395_445_208_033_05,
    39.339_884_187_199_495,
    42.335_616_460_753_485,
    45.380_138_898_476_91,
    48.471_181_351_835_23,
    51.606_675_567_764_38,
    54.784_729_398_112_32,
    58.003_605_222_980_52,
    61.261_701_761_002,
    64.557_538_627_006_34,
    67.889_743_137_181_53,
    71.257_038_967_168,
    74.658_236_348_830_16,
    78.092_223_553_315_3,
    81.557_959_456_115_03,
];

/// Derive a fresh deterministic [`Stream`] at index 0 for a logical PrismSim kernel.
#[must_use]
pub fn stream_for(seed: u64, kernel: u32, tile: u32) -> Stream {
    StreamKey { seed, kernel, tile }.stream()
}

/// Draw a single deterministic `f64` in `[0, 1)` from `stream`.
pub fn next_unit_f64(stream: &mut Stream) -> f64 {
    stream.next_f64()
}

/// Deterministic `ln(k!)` accurate to `< 1e-13` relative error for all `k: u64`.
#[must_use]
pub fn ln_factorial(k: u64) -> f64 {
    if let Ok(idx) = usize::try_from(k)
        && idx < LN_FACTORIAL_TABLE.len()
    {
        return LN_FACTORIAL_TABLE[idx];
    }
    let n = k as f64;
    let inv_n = 1.0 / n;
    let inv_n2 = inv_n * inv_n;
    // Stirling series with Bernoulli terms B2..B8: remainder < 1e-17 for k >= 33.
    let series = inv_n
        * (1.0 / 12.0 - inv_n2 * (1.0 / 360.0 - inv_n2 * (1.0 / 1260.0 - inv_n2 * (1.0 / 1680.0))));
    let half_ln_2pi = 0.5 * det::ln(2.0 * core::f64::consts::PI);
    (n + 0.5) * det::ln(n) - n + half_ln_2pi + series
}

/// Draw `K ~ Poisson(lambda)` deterministically from `stream`.
///
/// Uses exact Knuth inversion for `lambda < 30.0` and Hörmann PTRS (1993) for
/// `lambda >= 30.0`, giving `O(1)` expected draws up to large photon budgets.
pub fn poisson(stream: &mut Stream, lambda: f64) -> Result<u64, CoreError> {
    if !lambda.is_finite() || lambda < 0.0 || lambda > 1.0e15 {
        return Err(CoreError::InvalidQuantity {
            field: "poisson_lambda",
            value: lambda,
        });
    }
    if lambda == 0.0 {
        return Ok(0);
    }
    if lambda < 30.0 {
        return Ok(poisson_knuth(stream, lambda));
    }
    Ok(poisson_ptrs(stream, lambda))
}

fn poisson_knuth(stream: &mut Stream, lambda: f64) -> u64 {
    let limit = det::exp(-lambda);
    let mut k = 0u64;
    let mut prod = 1.0;
    loop {
        prod *= 1.0 - stream.next_f64();
        if prod <= limit {
            return k;
        }
        k += 1;
    }
}

/// Hörmann (1993) PTRS: Transformed Rejection with Squeeze for `lambda >= 10`.
fn poisson_ptrs(stream: &mut Stream, lambda: f64) -> u64 {
    let slam = det::sqrt(lambda);
    let loglam = det::ln(lambda);
    let b = 0.931 + 2.53 * slam;
    let a = -0.059 + 0.024_83 * b;
    let inv_alpha = 1.1239 + 1.1328 / (b - 3.4);
    let v_r = 0.9277 - 3.6224 / (b - 2.0);

    loop {
        let u = stream.next_f64() - 0.5;
        let v = stream.next_f64();
        let us = 0.5 - u.abs();
        let k_f = ((2.0 * a / us + b) * u + lambda + 0.43).floor();
        if k_f < 0.0 {
            continue;
        }
        let k = k_f as u64;
        if us >= 0.07 && v <= v_r {
            return k;
        }
        if k < 10 && us <= 0.013 && v > us {
            continue;
        }
        let lhs = det::ln(v.max(f64::MIN_POSITIVE) * inv_alpha / (a / (us * us) + b));
        let rhs = -lambda + (k as f64) * loglam - ln_factorial(k);
        if lhs <= rhs {
            return k;
        }
    }
}

/// Draw `K ~ Binomial(n, p)` deterministically from `stream`.
///
/// Uses exact inversion (BINV) for `n * min(p, 1 - p) < 30.0` and
/// Kachitvichyanukul–Schmeiser BTPE (1988) for larger means.
pub fn binomial(stream: &mut Stream, n: u64, p: f64) -> Result<u64, CoreError> {
    if !p.is_finite() || !(0.0..=1.0).contains(&p) {
        return Err(CoreError::InvalidQuantity {
            field: "binomial_p",
            value: p,
        });
    }
    if n == 0 || p == 0.0 {
        return Ok(0);
    }
    if p >= 1.0 {
        return Ok(n);
    }

    let flip = p > 0.5;
    let pp = if flip { 1.0 - p } else { p };
    let mean = (n as f64) * pp;
    let k = if mean < 30.0 {
        binomial_inversion(stream, n, pp)
    } else {
        binomial_btpe(stream, n, pp)
    };
    Ok(if flip { n - k } else { k })
}

fn binomial_inversion(stream: &mut Stream, n: u64, p: f64) -> u64 {
    let q = 1.0 - p;
    let s = p / q;
    let a = ((n as f64) + 1.0) * s;
    let mut r = det::exp((n as f64) * det::ln(q));
    let mut u = stream.next_f64();
    let mut k = 0u64;
    while u > r && k < n {
        u -= r;
        k += 1;
        r *= a / (k as f64) - s;
        if r <= 0.0 {
            break;
        }
    }
    k
}

/// Kachitvichyanukul & Schmeiser (1988) BTPE algorithm for `n * p >= 30`, `p <= 0.5`.
fn binomial_btpe(stream: &mut Stream, n: u64, p: f64) -> u64 {
    let nf = n as f64;
    let q = 1.0 - p;
    let fm = nf * p + p;
    let m = fm.floor() as i64;
    let p1 = (2.195 * det::sqrt(nf * p * q) - 4.6 * q).floor() + 0.5;
    let xm = (m as f64) + 0.5;
    let xl = xm - p1;
    let xr = xm + p1;
    let c = 0.134 + 20.5 / (15.3 + (m as f64));
    let al = (fm - xl) / (fm - xl * p);
    let lambda_l = al * (1.0 + 0.5 * al);
    let ar = (xr - fm) / (xr * q);
    let lambda_r = ar * (1.0 + 0.5 * ar);
    let p2 = p1 * (1.0 + 2.0 * c);
    let p3 = p2 + c / lambda_l;
    let p4 = p3 + c / lambda_r;

    let ln_n_fact = ln_factorial(n);
    let ln_p = det::ln(p);
    let ln_q = det::ln(q);
    let m_u64 = m as u64;
    let ln_pmf_m = ln_n_fact - ln_factorial(m_u64) - ln_factorial(n - m_u64)
        + (m_u64 as f64) * ln_p
        + ((n - m_u64) as f64) * ln_q;

    loop {
        let u = stream.next_f64() * p4;
        let mut v = stream.next_f64();

        if u <= p1 {
            // Region 1 (triangular region strictly underneath the PMF): immediate accept.
            let y = (xm - p1 * v + u).floor() as i64;
            if y >= 0 && y <= n as i64 {
                return y as u64;
            }
            continue;
        }

        let y: i64 = if u <= p2 {
            let x = xl + (u - p1) / c;
            v = v * c + 1.0 - (m as f64 - x + 0.5).abs() / p1;
            if v > 1.0 {
                continue;
            }
            x.floor() as i64
        } else if u <= p3 {
            let y_cand = (xl + det::ln(v.max(f64::MIN_POSITIVE)) / lambda_l).floor() as i64;
            if y_cand < 0 {
                continue;
            }
            v *= (u - p2) * lambda_l;
            y_cand
        } else {
            let y_cand = (xr - det::ln(v.max(f64::MIN_POSITIVE)) / lambda_r).floor() as i64;
            if y_cand > n as i64 {
                continue;
            }
            v *= (u - p3) * lambda_r;
            y_cand
        };

        if y < 0 || y > n as i64 {
            continue;
        }
        let y_u64 = y as u64;
        let ln_pmf_y = ln_n_fact - ln_factorial(y_u64) - ln_factorial(n - y_u64)
            + (y_u64 as f64) * ln_p
            + ((n - y_u64) as f64) * ln_q;
        if det::ln(v.max(f64::MIN_POSITIVE)) <= ln_pmf_y - ln_pmf_m {
            return y_u64;
        }
    }
}

/// Draw `X ~ Gamma(shape, scale)` deterministically from `stream`.
///
/// Uses Marsaglia–Tsang (2000) for `shape >= 1` and the `U^(1/shape)` boost
/// for `0 < shape < 1`.
pub fn gamma(stream: &mut Stream, shape: f64, scale: f64) -> Result<f64, CoreError> {
    if !shape.is_finite() || shape <= 0.0 {
        return Err(CoreError::InvalidQuantity {
            field: "gamma_shape",
            value: shape,
        });
    }
    if !scale.is_finite() || scale <= 0.0 {
        return Err(CoreError::InvalidQuantity {
            field: "gamma_scale",
            value: scale,
        });
    }
    if shape < 1.0 {
        let g = gamma_ge_one(stream, shape + 1.0);
        let u = (1.0 - stream.next_f64()).max(f64::MIN_POSITIVE);
        return Ok(g * det::pow(u, 1.0 / shape) * scale);
    }
    Ok(gamma_ge_one(stream, shape) * scale)
}

fn gamma_ge_one(stream: &mut Stream, shape: f64) -> f64 {
    let d = shape - 1.0 / 3.0;
    let c = 1.0 / det::sqrt(9.0 * d);
    loop {
        let x = stream.next_normal();
        let v_root = 1.0 + c * x;
        if v_root <= 0.0 {
            continue;
        }
        let v = v_root * v_root * v_root;
        let u = (1.0 - stream.next_f64()).max(f64::MIN_POSITIVE);
        let x2 = x * x;
        if u < 1.0 - 0.0331 * x2 * x2 {
            return d * v;
        }
        if det::ln(u) < 0.5 * x2 + d * (1.0 - v + det::ln(v)) {
            return d * v;
        }
    }
}

/// Draw unit-mean speckle intensity `I ~ Gamma(M, 1/M)` (`E[I] = 1`, `Var[I] = 1/M`).
pub fn speckle_intensity(stream: &mut Stream, modes: f64) -> Result<f64, CoreError> {
    if !modes.is_finite() || modes <= 0.0 {
        return Err(CoreError::InvalidQuantity {
            field: "speckle_modes",
            value: modes,
        });
    }
    gamma(stream, modes, 1.0 / modes)
}

/// Draw `K ~ Borel(lambda)` (`K >= 1`, `0 <= lambda < 1`) via exact Poisson
/// Galton–Watson branching cascade.
///
/// Exact PMF: `P(K = k) = exp(-lambda * k) * (lambda * k)^(k - 1) / k!`.
/// Mean: `1 / (1 - lambda)`. Variance: `lambda / (1 - lambda)^3`.
pub fn borel(stream: &mut Stream, lambda: f64) -> Result<u64, CoreError> {
    borel_tanner(stream, 1, lambda)
}

/// Draw `K ~ Borel-Tanner(n_roots, lambda)` (`0 <= lambda < 1`), the exact total
/// avalanche count from `n_roots` primary carriers under prompt optical crosstalk
/// branching parameter `lambda`.
pub fn borel_tanner(stream: &mut Stream, n_roots: u64, lambda: f64) -> Result<u64, CoreError> {
    if !lambda.is_finite() || !(0.0..1.0).contains(&lambda) {
        return Err(CoreError::InvalidQuantity {
            field: "borel_lambda",
            value: lambda,
        });
    }
    if n_roots == 0 || lambda == 0.0 {
        return Ok(n_roots);
    }
    let mut total = n_roots;
    let mut frontier = n_roots;
    while frontier > 0 {
        let next = poisson(stream, (frontier as f64) * lambda)?;
        total = total.checked_add(next).ok_or(CoreError::InvalidQuantity {
            field: "borel_total",
            value: f64::INFINITY,
        })?;
        frontier = next;
    }
    Ok(total)
}

/// Draw a compound Poisson–Borel avalanche count: `N ~ Poisson(primary_mean)`,
/// followed by `K | N ~ Borel-Tanner(N, crosstalk_lambda)`.
///
/// Exact moments: `E[K] = mu / (1 - lambda)`, `Var[K] = mu / (1 - lambda)^3`.
pub fn compound_poisson_borel(
    stream: &mut Stream,
    primary_mean: f64,
    crosstalk_lambda: f64,
) -> Result<u64, CoreError> {
    let n_primary = poisson(stream, primary_mean)?;
    borel_tanner(stream, n_primary, crosstalk_lambda)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ln_factorial_matches_exact_recurrence() {
        let mut exact = 0.0;
        for k in 1u64..=200 {
            exact += det::ln(k as f64);
            let approx = ln_factorial(k);
            assert!(
                (approx - exact).abs() <= 1.0e-12 * exact.max(1.0),
                "k={k}: approx={approx}, exact={exact}"
            );
        }
    }

    #[test]
    fn poisson_matches_exact_mean_and_variance_across_regimes() {
        for (idx, &lambda) in [0.0, 0.4, 4.5, 29.0, 31.0, 250.0, 10_000.0]
            .iter()
            .enumerate()
        {
            let mut s = stream_for(101, 1, idx as u32);
            let n = 40_000usize;
            let mut sum = 0.0;
            let mut sum_sq = 0.0;
            for _ in 0..n {
                let k = poisson(&mut s, lambda).expect("valid lambda") as f64;
                sum += k;
                sum_sq += k * k;
            }
            let mean = sum / (n as f64);
            let var = sum_sq / (n as f64) - mean * mean;
            if lambda == 0.0 {
                assert_eq!(mean.to_bits(), 0.0_f64.to_bits());
                assert_eq!(var.to_bits(), 0.0_f64.to_bits());
            } else {
                let se_mean = det::sqrt(lambda / (n as f64));
                assert!(
                    (mean - lambda).abs() <= 4.5 * se_mean,
                    "lambda={lambda}: mean={mean} outside 4.5 SE ({se_mean})"
                );
                let rel_var = (var - lambda).abs() / lambda;
                assert!(
                    rel_var < 0.04,
                    "lambda={lambda}: var={var} deviated by {rel_var}"
                );
            }
        }
    }

    #[test]
    fn binomial_matches_exact_mean_and_variance_binv_and_btpe() {
        let cases = [
            (20u64, 0.25),
            (100, 0.85),
            (1000, 0.05),
            (5676, 0.35),
            (5676, 0.72),
        ];
        for (idx, &(trials, p)) in cases.iter().enumerate() {
            let mut s = stream_for(202, 2, idx as u32);
            let samples = 30_000usize;
            let mut sum = 0.0;
            let mut sum_sq = 0.0;
            for _ in 0..samples {
                let k = binomial(&mut s, trials, p).expect("valid binomial");
                assert!(k <= trials);
                let kf = k as f64;
                sum += kf;
                sum_sq += kf * kf;
            }
            let expected_mean = (trials as f64) * p;
            let expected_var = expected_mean * (1.0 - p);
            let mean = sum / (samples as f64);
            let var = sum_sq / (samples as f64) - mean * mean;
            let se = det::sqrt(expected_var / (samples as f64));
            assert!(
                (mean - expected_mean).abs() <= 4.5 * se,
                "n={trials}, p={p}: mean={mean}, expected={expected_mean}"
            );
            let rel_var = (var - expected_var).abs() / expected_var;
            assert!(
                rel_var < 0.045,
                "n={trials}, p={p}: var={var}, expected={expected_var}"
            );
        }
    }

    #[test]
    fn gamma_and_speckle_match_exact_moments() {
        for (idx, &(shape, scale)) in [(0.5, 2.0), (1.0, 1.0), (3.0, 1.0 / 3.0), (12.5, 0.4)]
            .iter()
            .enumerate()
        {
            let mut s = stream_for(303, 3, idx as u32);
            let n = 40_000usize;
            let mut sum = 0.0;
            let mut sum_sq = 0.0;
            for _ in 0..n {
                let x = gamma(&mut s, shape, scale).expect("valid gamma");
                assert!(x > 0.0);
                sum += x;
                sum_sq += x * x;
            }
            let expected_mean = shape * scale;
            let expected_var = shape * scale * scale;
            let mean = sum / (n as f64);
            let var = sum_sq / (n as f64) - mean * mean;
            let se = det::sqrt(expected_var / (n as f64));
            assert!((mean - expected_mean).abs() <= 4.5 * se);
            assert!((var - expected_var).abs() / expected_var < 0.05);
        }
    }

    #[test]
    fn borel_matches_exact_pmf_and_compound_moments() {
        let lambda = 0.20;
        let mut s = stream_for(404, 4, 0);
        let n = 50_000usize;
        let mut hist = [0usize; 8];
        let mut sum = 0.0;
        for _ in 0..n {
            let k = borel(&mut s, lambda).expect("valid borel");
            sum += k as f64;
            if (k as usize) < hist.len() {
                hist[k as usize] += 1;
            }
        }
        let mean = sum / (n as f64);
        let expected_mean = 1.0 / (1.0 - lambda);
        assert!((mean - expected_mean).abs() < 0.015);
        // Check exact Borel PMF for k = 1, 2, 3
        for (k, &count) in hist.iter().enumerate().take(4).skip(1) {
            let kf = k as f64;
            let exact_p = det::exp(-lambda * kf) * det::pow(lambda * kf, kf - 1.0)
                / det::exp(ln_factorial(k as u64));
            let emp_p = (count as f64) / (n as f64);
            assert!(
                (emp_p - exact_p).abs() < 0.008,
                "k={k}: emp={emp_p}, exact={exact_p}"
            );
        }

        // Check compound Poisson-Borel exact mean and variance:
        // E[K] = mu / (1 - lambda), Var[K] = mu / (1 - lambda)^3.
        let mu = 6.0;
        let mut s2 = stream_for(405, 4, 1);
        let mut csum = 0.0;
        let mut csum_sq = 0.0;
        for _ in 0..n {
            let k = compound_poisson_borel(&mut s2, mu, lambda).expect("valid compound") as f64;
            csum += k;
            csum_sq += k * k;
        }
        let cmean = csum / (n as f64);
        let cvar = csum_sq / (n as f64) - cmean * cmean;
        let exp_cmean = mu / (1.0 - lambda);
        let exp_cvar = mu / det::powi(1.0 - lambda, 3);
        assert!((cmean - exp_cmean).abs() / exp_cmean < 0.015);
        assert!((cvar - exp_cvar).abs() / exp_cvar < 0.04);
    }

    #[test]
    fn rejects_invalid_rng_parameters() {
        let mut s = stream_for(1, 0, 0);
        assert!(poisson(&mut s, -1.0).is_err());
        assert!(poisson(&mut s, f64::NAN).is_err());
        assert!(binomial(&mut s, 10, 1.1).is_err());
        assert!(gamma(&mut s, 0.0, 1.0).is_err());
        assert!(borel(&mut s, 1.0).is_err());
        assert!(borel(&mut s, -0.1).is_err());
    }
}
