//! Independent `[F]` per-cell event Monte Carlo auditor for SiPM microcell
//! saturation, recovery memory, Borel prompt crosstalk, and Hawkes afterpulsing.
//!
//! Keyed deterministically via [`fs_rand::StreamKey`] so every audit run is
//! bit-replayable and directly cross-checks `[S]` Campbell + FFT-CF predictions.

use crate::PhotodetError;
use fs_math::det;
use fs_rand::StreamKey;
use prism_core::rng::{borel_tanner, poisson};

/// Configuration for the per-cell event-MC auditor.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EventMcConfig {
    /// Number of independent microcells (`>= 1`).
    pub microcell_count: u32,
    /// Time bin width in seconds (`> 0`).
    pub dt_s: f64,
    /// Microcell RC recharge time constant in seconds (`> 0`).
    pub cell_recovery_tau_s: f64,
    /// Borel prompt-crosstalk branching parameter `λ_xt ∈ [0, 1)`.
    pub crosstalk_lambda: f64,
    /// Delayed afterpulsing probability per triggered avalanche in `[0, 1)`.
    pub afterpulse_prob: f64,
    /// Exponential afterpulsing release time constant in seconds (`> 0`).
    pub afterpulse_tau_s: f64,
    /// Additive Gaussian front-end noise standard deviation (V, `>= 0`).
    pub noise_sigma_v: f64,
    /// Optional symmetric voltage rail clip `[-rail_v, +rail_v]` (`None` = unclipped).
    pub rail_clip_v: Option<f64>,
    /// Number of Monte Carlo shots (`>= 1`).
    pub shots: u32,
    /// Deterministic Philox stream seed.
    pub seed: u64,
}

impl EventMcConfig {
    /// Validate event-MC configuration parameters.
    pub fn validate(&self) -> Result<(), PhotodetError> {
        if self.microcell_count == 0 {
            return Err(PhotodetError::ZeroMicrocells);
        }
        if self.shots == 0 {
            return Err(PhotodetError::InvalidParameter {
                field: "shots",
                value: 0.0,
            });
        }
        for (field, value) in [
            ("dt_s", self.dt_s),
            ("cell_recovery_tau_s", self.cell_recovery_tau_s),
            ("afterpulse_tau_s", self.afterpulse_tau_s),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(PhotodetError::InvalidParameter { field, value });
            }
        }
        if !self.crosstalk_lambda.is_finite() || !(0.0..1.0).contains(&self.crosstalk_lambda) {
            return Err(PhotodetError::InvalidParameter {
                field: "crosstalk_lambda",
                value: self.crosstalk_lambda,
            });
        }
        if !self.afterpulse_prob.is_finite() || !(0.0..1.0).contains(&self.afterpulse_prob) {
            return Err(PhotodetError::InvalidParameter {
                field: "afterpulse_prob",
                value: self.afterpulse_prob,
            });
        }
        if !self.noise_sigma_v.is_finite() || self.noise_sigma_v < 0.0 {
            return Err(PhotodetError::InvalidParameter {
                field: "noise_sigma_v",
                value: self.noise_sigma_v,
            });
        }
        if let Some(rail) = self.rail_clip_v
            && (!rail.is_finite() || rail <= 0.0)
        {
            return Err(PhotodetError::InvalidParameter {
                field: "rail_clip_v",
                value: rail,
            });
        }
        Ok(())
    }
}

/// Aggregated per-bin statistics emitted by the per-cell event-MC auditor.
#[derive(Debug, Clone, PartialEq)]
pub struct EventMcAuditReport {
    /// Number of simulated shots.
    pub shots: u32,
    /// Empirical mean voltage per bin (V).
    pub mean_v: Vec<f64>,
    /// Empirical variance per bin (`V^2`).
    pub variance_v2: Vec<f64>,
    /// Mean total triggered avalanches per shot (including crosstalk & afterpulses).
    pub mean_total_avalanches: f64,
    /// Fraction of samples clipped at `+rail_clip_v` per bin (0 if unclipped).
    pub clip_high_rate: Vec<f64>,
}

/// Run the Philox-keyed per-cell event Monte Carlo auditor over `primary_pe_per_bin`.
///
#[allow(clippy::too_many_arguments)]
fn simulate_one_shot(
    primary_pe_per_bin: &[f64],
    kernel_v: &[f64],
    kernel_peak_idx: usize,
    cfg: &EventMcConfig,
    stream: &mut fs_rand::Stream,
    last_fire_s: &mut [f64],
    afterpulse_bins: &mut [u64],
    shot_v: &mut [f64],
) -> Result<u64, PhotodetError> {
    let n_bins = primary_pe_per_bin.len();
    let n_cells_u64 = u64::from(cfg.microcell_count);
    last_fire_s.fill(f64::NEG_INFINITY);
    afterpulse_bins.fill(0);
    shot_v.fill(0.0);

    let mut total_avalanches = 0u64;
    for (bin_idx, &mu_pe) in primary_pe_per_bin.iter().enumerate() {
        if !mu_pe.is_finite() || mu_pe < 0.0 {
            return Err(PhotodetError::InvalidParameter {
                field: "primary_pe_per_bin",
                value: mu_pe,
            });
        }
        let t_now = (bin_idx as f64 + 0.5) * cfg.dt_s;
        let n_primary = poisson(stream, mu_pe).map_err(|_| PhotodetError::InvalidParameter {
            field: "primary_pe_per_bin",
            value: mu_pe,
        })?;
        let n_ap_due = afterpulse_bins[bin_idx];

        let mut bin_weight = 0.0;
        for _ in 0..(n_primary + n_ap_due) {
            let cell = stream.next_below(n_cells_u64) as usize;
            let elapsed = t_now - last_fire_s[cell];
            let recovery = if elapsed.is_finite() {
                1.0 - det::exp(-elapsed / cfg.cell_recovery_tau_s)
            } else {
                1.0
            };
            if stream.next_f64() < recovery {
                last_fire_s[cell] = t_now;
                let mult = borel_tanner(stream, 1, cfg.crosstalk_lambda).map_err(|_| {
                    PhotodetError::InvalidParameter {
                        field: "crosstalk_lambda",
                        value: cfg.crosstalk_lambda,
                    }
                })?;
                total_avalanches += mult;
                bin_weight += recovery + ((mult - 1) as f64);

                if cfg.afterpulse_prob > 0.0 {
                    for _ in 0..mult {
                        if stream.next_f64() < cfg.afterpulse_prob {
                            let delay_s = stream.next_exponential() * cfg.afterpulse_tau_s;
                            let delay_bins = (delay_s / cfg.dt_s).round() as usize;
                            let dst = bin_idx + delay_bins.max(1);
                            if dst < n_bins {
                                afterpulse_bins[dst] += 1;
                            }
                        }
                    }
                }
            }
        }

        if bin_weight > 0.0 {
            for (k_idx, &h) in kernel_v.iter().enumerate() {
                let Some(dst) = (bin_idx + k_idx).checked_sub(kernel_peak_idx) else {
                    continue;
                };
                if dst < n_bins {
                    shot_v[dst] += bin_weight * h;
                }
            }
        }
    }
    Ok(total_avalanches)
}

/// Tracks every microcell's individual last-fire timestamp `last_fire[c]`: when a photon
/// lands on cell `c` at bin `t`, the cell fires with probability equal to its recovery
/// factor `r = 1 - exp(-(t - t_last) / tau_rec)` and delivers charge proportional to `r`.
/// Prompt crosstalk uses exact [`borel_tanner`] cascades, and delayed afterpulses are
/// scheduled exponentially into future bins.
pub fn run_event_mc_audit(
    primary_pe_per_bin: &[f64],
    kernel_v: &[f64],
    kernel_peak_idx: usize,
    cfg: &EventMcConfig,
) -> Result<EventMcAuditReport, PhotodetError> {
    cfg.validate()?;
    let n_bins = primary_pe_per_bin.len();
    let n_cells = cfg.microcell_count as usize;

    let mut sum_v = vec![0.0; n_bins];
    let mut sum_v2 = vec![0.0; n_bins];
    let mut clip_hi = vec![0u64; n_bins];
    let mut total_av_sum = 0.0;

    let mut last_fire_s = vec![f64::NEG_INFINITY; n_cells];
    let mut afterpulse_bins = vec![0u64; n_bins];
    let mut shot_v = vec![0.0; n_bins];

    for shot in 0..cfg.shots {
        let mut stream = StreamKey {
            seed: cfg.seed,
            kernel: 0x5150_4D01,
            tile: shot,
        }
        .stream();

        let av = simulate_one_shot(
            primary_pe_per_bin,
            kernel_v,
            kernel_peak_idx,
            cfg,
            &mut stream,
            &mut last_fire_s,
            &mut afterpulse_bins,
            &mut shot_v,
        )?;
        total_av_sum += av as f64;

        for (bin_idx, v) in shot_v.iter_mut().enumerate() {
            if cfg.noise_sigma_v > 0.0 {
                *v += cfg.noise_sigma_v * stream.next_normal();
            }
            if let Some(rail) = cfg.rail_clip_v {
                if *v >= rail {
                    *v = rail;
                    clip_hi[bin_idx] += 1;
                } else if *v <= -rail {
                    *v = -rail;
                }
            }
            sum_v[bin_idx] += *v;
            sum_v2[bin_idx] += (*v) * (*v);
        }
    }

    let inv_shots = 1.0 / f64::from(cfg.shots);
    let mut mean_v = Vec::with_capacity(n_bins);
    let mut variance_v2 = Vec::with_capacity(n_bins);
    let mut clip_high_rate = Vec::with_capacity(n_bins);

    for i in 0..n_bins {
        let m = sum_v[i] * inv_shots;
        let var = (sum_v2[i] * inv_shots - m * m).max(0.0);
        mean_v.push(m);
        variance_v2.push(var);
        clip_high_rate.push((clip_hi[i] as f64) * inv_shots);
    }

    Ok(EventMcAuditReport {
        shots: cfg.shots,
        mean_v,
        variance_v2,
        mean_total_avalanches: total_av_sum * inv_shots,
        clip_high_rate,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::campbell::{campbell_cumulants, gaussian_impulse_kernel, invert_bin_fft_cf};

    #[test]
    fn event_mc_auditor_agrees_with_campbell_and_fft_cf_clipped_moments() {
        let dt_s = 0.5e-9;
        let kernel = gaussian_impulse_kernel(2.0e-3, 1.5e-9, dt_s).expect("kernel");
        let peak_idx = kernel.len() / 2;

        // Low-occupancy regime (5676 cells, ~12 total p.e.) so saturation is negligible
        // and per-cell MC must match Campbell + FFT-CF closely, including rail clipping!
        let mut rates = vec![0.02; 40];
        for (i, r) in rates.iter_mut().enumerate().skip(15).take(9) {
            let z = ((i as f64) - 19.0) / 1.8;
            *r += 2.5 * det::exp(-0.5 * z * z);
        }

        let xt = 0.14;
        let noise = 0.5e-3;
        let rail = 10.0e-3;

        let camp = campbell_cumulants(&rates, &kernel, peak_idx, xt, noise).expect("camp");
        let cf = invert_bin_fft_cf(&rates, &kernel, peak_idx, 19, xt, noise, 1024).expect("cf");
        let cf_clipped = cf.clipped_moments(-rail, rail);

        // Unclipped MC vs Campbell
        let mc_unclipped = run_event_mc_audit(
            &rates,
            &kernel,
            peak_idx,
            &EventMcConfig {
                microcell_count: 5676,
                dt_s,
                cell_recovery_tau_s: 45.0e-9,
                crosstalk_lambda: xt,
                afterpulse_prob: 0.0,
                afterpulse_tau_s: 30.0e-9,
                noise_sigma_v: noise,
                rail_clip_v: None,
                shots: 4_000,
                seed: 9001,
            },
        )
        .expect("mc unclipped");

        let rel_mean = (mc_unclipped.mean_v[19] - camp.mean_v[19]).abs() / camp.mean_v[19];
        let rel_var =
            (mc_unclipped.variance_v2[19] - camp.variance_v2[19]).abs() / camp.variance_v2[19];
        assert!(rel_mean < 0.03, "unclipped mean rel_err={rel_mean}");
        assert!(rel_var < 0.08, "unclipped var rel_err={rel_var}");

        // Clipped MC vs FFT-CF clipped moments
        let mc_clipped = run_event_mc_audit(
            &rates,
            &kernel,
            peak_idx,
            &EventMcConfig {
                microcell_count: 5676,
                dt_s,
                cell_recovery_tau_s: 45.0e-9,
                crosstalk_lambda: xt,
                afterpulse_prob: 0.0,
                afterpulse_tau_s: 30.0e-9,
                noise_sigma_v: noise,
                rail_clip_v: Some(rail),
                shots: 4_000,
                seed: 9002,
            },
        )
        .expect("mc clipped");

        let clip_mean_err = (mc_clipped.mean_v[19] - cf_clipped.mean_v).abs() / cf_clipped.mean_v;
        let clip_prob_err = (mc_clipped.clip_high_rate[19] - cf_clipped.clip_high_prob).abs();
        assert!(
            clip_mean_err < 0.03,
            "clipped mean err={clip_mean_err} (mc={}, cf={})",
            mc_clipped.mean_v[19],
            cf_clipped.mean_v
        );
        assert!(
            clip_prob_err < 0.03,
            "clip prob err={clip_prob_err} (mc={}, cf={})",
            mc_clipped.clip_high_rate[19],
            cf_clipped.clip_high_prob
        );
    }
}
