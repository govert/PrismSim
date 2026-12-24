//! Exact `[S]` Campbell cumulants and FFT characteristic-function (`FFT-CF`)
//! propagation for marked inhomogeneous compound-Poisson SiPM waveforms.
//!
//! Uses upstream [`fs_fft::Fft`] directly for deterministic characteristic-function
//! inversion near ADC clipping rails and in low-photon non-Gaussian regimes.

use crate::PhotodetError;
use fs_fft::{C64, Fft};
use fs_math::det;
use prism_core::rng::ln_factorial;

/// Exact first three raw moments of `M ~ Borel(lambda)` (`0 <= lambda < 1`).
///
/// - `E[M]   = 1 / (1 - λ)`
/// - `E[M^2] = 1 / (1 - λ)^3`
/// - `E[M^3] = (1 + 2λ) / (1 - λ)^5`
#[must_use]
pub fn borel_raw_moments(lambda: f64) -> (f64, f64, f64) {
    let q = 1.0 - lambda;
    let m1 = 1.0 / q;
    let m2 = 1.0 / det::powi(q, 3);
    let m3 = (1.0 + 2.0 * lambda) / det::powi(q, 5);
    (m1, m2, m3)
}

/// Exact Borel PMF table `[P(M=1), P(M=2), ...]` truncated once tail mass `< 1e-14`.
#[must_use]
pub fn borel_pmf_table(lambda: f64) -> Vec<f64> {
    if lambda <= 0.0 {
        return vec![1.0];
    }
    let mut probs = Vec::with_capacity(32);
    let mut cum = 0.0;
    for k in 1u64..=256 {
        let kf = k as f64;
        let ln_p = -lambda * kf + (kf - 1.0) * det::ln(lambda * kf) - ln_factorial(k);
        let p = det::exp(ln_p);
        probs.push(p);
        cum += p;
        if 1.0 - cum < 1.0e-14 {
            break;
        }
    }
    probs
}

/// Exact Campbell cumulants `(mean, variance, third_cumulant)` at every time bin.
#[derive(Debug, Clone, PartialEq)]
pub struct CampbellMoments {
    /// Mean voltage `κ_1(t_j)` per time bin (V).
    pub mean_v: Vec<f64>,
    /// Variance `κ_2(t_j)` per time bin (`V^2`), including additive Gaussian noise.
    pub variance_v2: Vec<f64>,
    /// Third central cumulant `κ_3(t_j)` per time bin (`V^3`).
    pub third_cumulant_v3: Vec<f64>,
}

/// Build a causal discrete single-avalanche Gaussian impulse kernel `h[k]`
/// (peak amplitude `v_1pe_v`, width `fwhm_s`, bin width `dt_s`, truncated at `±4.5σ`).
pub fn gaussian_impulse_kernel(
    v_1pe_v: f64,
    fwhm_s: f64,
    dt_s: f64,
) -> Result<Vec<f64>, PhotodetError> {
    if !v_1pe_v.is_finite() || v_1pe_v < 0.0 {
        return Err(PhotodetError::InvalidParameter {
            field: "v_1pe_v",
            value: v_1pe_v,
        });
    }
    if !fwhm_s.is_finite() || fwhm_s <= 0.0 {
        return Err(PhotodetError::InvalidParameter {
            field: "fwhm_s",
            value: fwhm_s,
        });
    }
    if !dt_s.is_finite() || dt_s <= 0.0 {
        return Err(PhotodetError::InvalidParameter {
            field: "dt_s",
            value: dt_s,
        });
    }
    let sigma = fwhm_s / (2.0 * det::sqrt(2.0 * det::ln(2.0)));
    let half_bins = ((4.5 * sigma) / dt_s).ceil() as usize;
    let len = 2 * half_bins + 1;
    let center = half_bins as f64;
    let mut kernel = Vec::with_capacity(len);
    for k in 0..len {
        let t = ((k as f64) - center) * dt_s;
        let z = t / sigma;
        kernel.push(v_1pe_v * det::exp(-0.5 * z * z));
    }
    Ok(kernel)
}

/// Compute exact Campbell cumulants for a discrete marked inhomogeneous compound-Poisson
/// process with per-bin primary trigger expectations `primary_rate_per_bin`, causal impulse
/// kernel `kernel_v` (peak at index `kernel_peak_idx`), Borel prompt-crosstalk `lambda_xt`,
/// and additive Gaussian front-end noise `noise_sigma_v`.
pub fn campbell_cumulants(
    primary_rate_per_bin: &[f64],
    kernel_v: &[f64],
    kernel_peak_idx: usize,
    lambda_xt: f64,
    noise_sigma_v: f64,
) -> Result<CampbellMoments, PhotodetError> {
    if !lambda_xt.is_finite() || !(0.0..1.0).contains(&lambda_xt) {
        return Err(PhotodetError::InvalidParameter {
            field: "lambda_xt",
            value: lambda_xt,
        });
    }
    if !noise_sigma_v.is_finite() || noise_sigma_v < 0.0 {
        return Err(PhotodetError::InvalidParameter {
            field: "noise_sigma_v",
            value: noise_sigma_v,
        });
    }
    let n = primary_rate_per_bin.len();
    let (m1, m2, m3) = borel_raw_moments(lambda_xt);
    let noise_var = noise_sigma_v * noise_sigma_v;

    let mut mean_v = vec![0.0; n];
    let mut variance_v2 = vec![noise_var; n];
    let mut third_cumulant_v3 = vec![0.0; n];

    for (src_idx, &lam) in primary_rate_per_bin.iter().enumerate() {
        if !lam.is_finite() || lam < 0.0 {
            return Err(PhotodetError::InvalidParameter {
                field: "primary_rate_per_bin",
                value: lam,
            });
        }
        if lam == 0.0 {
            continue;
        }
        for (k_idx, &h) in kernel_v.iter().enumerate() {
            let Some(dst_idx) = (src_idx + k_idx).checked_sub(kernel_peak_idx) else {
                continue;
            };
            if dst_idx >= n {
                continue;
            }
            let h2 = h * h;
            let h3 = h2 * h;
            mean_v[dst_idx] += lam * m1 * h;
            variance_v2[dst_idx] += lam * m2 * h2;
            third_cumulant_v3[dst_idx] += lam * m3 * h3;
        }
    }

    Ok(CampbellMoments {
        mean_v,
        variance_v2,
        third_cumulant_v3,
    })
}

/// Inverted voltage PDF and rail-clipped statistics from exact FFT characteristic-function inversion.
#[derive(Debug, Clone, PartialEq)]
pub struct FftCfDistribution {
    /// Lower grid voltage bound (V).
    pub v_min: f64,
    /// Uniform voltage bin spacing (V).
    pub dv: f64,
    /// Discrete probability mass per grid bin (normalized to sum to 1).
    pub pmf: Vec<f64>,
    /// Unclipped distribution mean (V).
    pub mean_v: f64,
    /// Unclipped distribution variance (`V^2`).
    pub variance_v2: f64,
}

impl FftCfDistribution {
    /// Compute exact mean, variance, and lower/upper clip probabilities after hard
    /// rail clipping to `[rail_min_v, rail_max_v]`.
    #[must_use]
    pub fn clipped_moments(&self, rail_min_v: f64, rail_max_v: f64) -> ClippedMoments {
        let mut mean = 0.0;
        let mut second = 0.0;
        let mut p_low = 0.0;
        let mut p_high = 0.0;
        for (idx, &p) in self.pmf.iter().enumerate() {
            let v = self.v_min + (idx as f64) * self.dv;
            let vc = if v <= rail_min_v {
                p_low += p;
                rail_min_v
            } else if v >= rail_max_v {
                p_high += p;
                rail_max_v
            } else {
                v
            };
            mean += p * vc;
            second += p * vc * vc;
        }
        ClippedMoments {
            mean_v: mean,
            variance_v2: (second - mean * mean).max(0.0),
            clip_low_prob: p_low,
            clip_high_prob: p_high,
        }
    }
}

/// Exact moments after hard voltage rail clipping.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ClippedMoments {
    /// Expected clipped voltage (V).
    pub mean_v: f64,
    /// Clipped voltage variance (`V^2`).
    pub variance_v2: f64,
    /// Probability mass at or below `rail_min_v`.
    pub clip_low_prob: f64,
    /// Probability mass at or above `rail_max_v`.
    pub clip_high_prob: f64,
}

fn build_cf_spectrum(
    terms: &[(f64, f64)],
    borel_pmf: &[f64],
    noise_sigma_v: f64,
    v_min: f64,
    span: f64,
    fft_len: usize,
) -> Vec<C64> {
    let d_omega = 2.0 * core::f64::consts::PI / span;
    let half = fft_len / 2;
    let mut spectrum = vec![C64::default(); fft_len];
    for (m, slot) in spectrum.iter_mut().enumerate() {
        let signed_m = if m <= half {
            m as f64
        } else {
            (m as f64) - (fft_len as f64)
        };
        let omega = signed_m * d_omega;
        let mut re_exp = -0.5 * noise_sigma_v * noise_sigma_v * omega * omega;
        let mut im_exp = -omega * v_min;
        for &(lam, h) in terms {
            let theta = omega * h;
            let mut pm_re = 0.0;
            let mut pm_im = 0.0;
            for (k_zero, &pk) in borel_pmf.iter().enumerate() {
                let k = (k_zero + 1) as f64;
                let (s, c) = det::sin_cos(theta * k);
                pm_re += pk * c;
                pm_im += pk * s;
            }
            re_exp += lam * (pm_re - 1.0);
            im_exp += lam * pm_im;
        }
        let amp = det::exp(re_exp);
        let (s, c) = det::sin_cos(im_exp);
        *slot = C64::new(amp * c, amp * s);
    }
    spectrum[half].im = 0.0;
    spectrum
}

/// Invert the exact characteristic function of a single time bin's compound-Poisson
/// Borel-marked voltage + Gaussian noise via [`fs_fft::Fft`].
///
/// `fft_len` must be a power of two `>= 64` (e.g. `1024` or `2048`).
pub fn invert_bin_fft_cf(
    primary_rate_per_bin: &[f64],
    kernel_v: &[f64],
    kernel_peak_idx: usize,
    target_bin: usize,
    lambda_xt: f64,
    noise_sigma_v: f64,
    fft_len: usize,
) -> Result<FftCfDistribution, PhotodetError> {
    if fft_len < 64 || !fft_len.is_power_of_two() {
        return Err(PhotodetError::InvalidParameter {
            field: "fft_len",
            value: fft_len as f64,
        });
    }
    if target_bin >= primary_rate_per_bin.len() {
        return Err(PhotodetError::InvalidParameter {
            field: "target_bin",
            value: target_bin as f64,
        });
    }
    if !lambda_xt.is_finite() || !(0.0..1.0).contains(&lambda_xt) {
        return Err(PhotodetError::InvalidParameter {
            field: "lambda_xt",
            value: lambda_xt,
        });
    }
    if !noise_sigma_v.is_finite() || noise_sigma_v < 0.0 {
        return Err(PhotodetError::InvalidParameter {
            field: "noise_sigma_v",
            value: noise_sigma_v,
        });
    }

    let mut terms: Vec<(f64, f64)> = Vec::new();
    let (m1, m2, _) = borel_raw_moments(lambda_xt);
    let mut mean = 0.0;
    let mut var = noise_sigma_v * noise_sigma_v;

    for (k_idx, &h) in kernel_v.iter().enumerate() {
        let Some(src_idx) = (target_bin + kernel_peak_idx).checked_sub(k_idx) else {
            continue;
        };
        if src_idx >= primary_rate_per_bin.len() {
            continue;
        }
        let lam = primary_rate_per_bin[src_idx];
        if lam > 0.0 && h != 0.0 {
            terms.push((lam, h));
            mean += lam * m1 * h;
            var += lam * m2 * h * h;
        }
    }

    let std_dev = det::sqrt(var.max(1.0e-24));
    let half_span = (10.0 * std_dev).max(1.0e-6);
    let v_min = mean - half_span;
    let span = 2.0 * half_span;
    let dv = span / (fft_len as f64);
    let borel_pmf = borel_pmf_table(lambda_xt);

    let mut spectrum = build_cf_spectrum(&terms, &borel_pmf, noise_sigma_v, v_min, span, fft_len);
    let fft = Fft::new(fft_len);
    let mut scratch = vec![C64::default(); fft_len];
    fft.inverse(&mut spectrum, &mut scratch);

    let mut pmf: Vec<f64> = spectrum.iter().map(|z| z.re.max(0.0)).collect();
    let mass: f64 = pmf.iter().sum();
    if mass > 0.0 {
        let inv = 1.0 / mass;
        for p in &mut pmf {
            *p *= inv;
        }
    }

    let mut inv_mean = 0.0;
    let mut inv_second = 0.0;
    for (idx, &p) in pmf.iter().enumerate() {
        let v = v_min + (idx as f64) * dv;
        inv_mean += p * v;
        inv_second += p * v * v;
    }

    Ok(FftCfDistribution {
        v_min,
        dv,
        pmf,
        mean_v: inv_mean,
        variance_v2: (inv_second - inv_mean * inv_mean).max(0.0),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fft_cf_matches_exact_campbell_mean_and_variance() {
        let dt_s = 0.25e-9;
        let kernel = gaussian_impulse_kernel(1.5e-3, 1.5e-9, dt_s).expect("kernel");
        let peak_idx = kernel.len() / 2;
        let mut rates = vec![0.05; 80];
        for (i, r) in rates.iter_mut().enumerate().skip(30).take(15) {
            let z = ((i as f64) - 37.0) / 3.0;
            *r += 4.0 * det::exp(-0.5 * z * z);
        }

        let lambda_xt = 0.15;
        let noise_v = 0.25e-3;
        let camp = campbell_cumulants(&rates, &kernel, peak_idx, lambda_xt, noise_v).expect("camp");
        let dist =
            invert_bin_fft_cf(&rates, &kernel, peak_idx, 37, lambda_xt, noise_v, 1024).expect("cf");

        let rel_mean = (dist.mean_v - camp.mean_v[37]).abs() / camp.mean_v[37];
        let rel_var = (dist.variance_v2 - camp.variance_v2[37]).abs() / camp.variance_v2[37];
        assert!(rel_mean < 1.0e-5, "rel_mean={rel_mean}");
        assert!(rel_var < 1.0e-4, "rel_var={rel_var}");
    }
}
