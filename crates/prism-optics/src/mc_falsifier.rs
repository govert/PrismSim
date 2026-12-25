//! Control-variate multiple-scatter transient Monte Carlo falsifier (`[F]`)
//! and Error Budget Pie discrepancy reporting for participating dust clouds.
//!
//! Uses deterministic Philox-keyed (`fs_rand::StreamKey`) 3D photon-packet
//! transport with Henyey–Greenstein scattering and next-event estimation (NEE)
//! into the receiver aperture & FOV cone, separating 1st-order single-scatter
//! from `>= 2nd-order` multiple-scatter returns and computing an anytime-valid
//! discrepancy e-value against a declared single-scatter tolerance.

use crate::dust_stray::LayeredDustProfile;
use crate::{OpticsError, STANDARD_AIR_GROUP_INDEX};
use fs_evidence::{ClaimClass, EvidenceRegime};
use fs_math::det;
use fs_rand::{Stream, StreamKey};
use prism_core::SPEED_OF_LIGHT_M_S;

/// Configuration for the control-variate multiple-scatter transient MC falsifier.
#[derive(Debug, Clone, PartialEq)]
pub struct McFalsifierConfig {
    /// Participating dust profile (`EmpiricalDust`).
    pub dust: LayeredDustProfile,
    /// Single-scattering albedo `ω_0` of dust particles in `(0, 1]`.
    pub dust_single_scattering_albedo: f64,
    /// One-way range to target plane in metres (`> 0`).
    pub target_range_m: f64,
    /// Transmitted optical pulse energy in joules (`> 0`).
    pub pulse_energy_j: f64,
    /// Receiver clear aperture area `A_rx` in `m^2` (`> 0`).
    pub rx_aperture_area_m2: f64,
    /// Receiver half-angle field of view in radians (`> 0`, `< pi/2`).
    pub rx_fov_half_angle_rad: f64,
    /// Round-trip optical transmittance in `(0, 1]`.
    pub optical_transmittance: f64,
    /// Minimum range where geometric overlap admits foreground scatter (`> 0`).
    pub overlap_start_range_m: f64,
    /// Maximum scattering order simulated per packet (`>= 2`).
    pub max_scatter_order: usize,
    /// Number of independent photon packets (`>= 16`).
    pub packet_count: usize,
    /// Time bin width for path-length-binned MC histograms in seconds (`> 0`).
    pub dt_s: f64,
    /// Number of time bins (`>= 1`).
    pub bin_count: usize,
    /// Tolerance fraction `E_ms / E_ss_analytic` above which single-scatter is
    /// considered falsified (`> 0`, e.g. `0.10` for 10%).
    pub falsification_tolerance_fraction: f64,
    /// Deterministic Philox seed.
    pub seed: u64,
}

impl McFalsifierConfig {
    /// Validate MC falsifier parameters.
    pub fn validate(&self) -> Result<(), OpticsError> {
        for (field, value) in [
            ("target_range_m", self.target_range_m),
            ("pulse_energy_j", self.pulse_energy_j),
            ("rx_aperture_area_m2", self.rx_aperture_area_m2),
            ("rx_fov_half_angle_rad", self.rx_fov_half_angle_rad),
            ("overlap_start_range_m", self.overlap_start_range_m),
            ("dt_s", self.dt_s),
            (
                "falsification_tolerance_fraction",
                self.falsification_tolerance_fraction,
            ),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(OpticsError::InvalidParameter { field, value });
            }
        }
        if self.rx_fov_half_angle_rad >= core::f64::consts::FRAC_PI_2 {
            return Err(OpticsError::InvalidParameter {
                field: "rx_fov_half_angle_rad",
                value: self.rx_fov_half_angle_rad,
            });
        }
        if !self.dust_single_scattering_albedo.is_finite()
            || self.dust_single_scattering_albedo <= 0.0
            || self.dust_single_scattering_albedo > 1.0
        {
            return Err(OpticsError::InvalidParameter {
                field: "dust_single_scattering_albedo",
                value: self.dust_single_scattering_albedo,
            });
        }
        if !self.optical_transmittance.is_finite()
            || self.optical_transmittance <= 0.0
            || self.optical_transmittance > 1.0
        {
            return Err(OpticsError::InvalidParameter {
                field: "optical_transmittance",
                value: self.optical_transmittance,
            });
        }
        if self.max_scatter_order < 2 {
            return Err(OpticsError::InvalidParameter {
                field: "max_scatter_order",
                value: self.max_scatter_order as f64,
            });
        }
        if self.packet_count < 16 {
            return Err(OpticsError::InvalidParameter {
                field: "packet_count",
                value: self.packet_count as f64,
            });
        }
        if self.bin_count == 0 {
            return Err(OpticsError::ZeroBins);
        }
        Ok(())
    }
}

/// Control-variate multiple-scatter discrepancy report & Error Budget Pie.
#[derive(Debug, Clone, PartialEq)]
pub struct McFalsifierReport {
    /// Number of simulated photon packets.
    pub packet_count: usize,
    /// Analytic single-scatter foreground dust energy in joules (HG phase matched).
    pub analytic_single_scatter_j: f64,
    /// MC-estimated 1st-order single-scatter dust energy in joules (parity audit).
    pub mc_single_scatter_j: f64,
    /// MC-estimated `>= 2nd-order` multiple-scatter residual energy `Δ_ms` in joules.
    pub mc_multiple_scatter_delta_j: f64,
    /// Standard error of `mc_multiple_scatter_delta_j` across packets (J).
    pub mc_multiple_scatter_se_j: f64,
    /// Control-variate corrected total dust energy `E_ss_analytic + Δ_ms` (J).
    pub control_variate_total_dust_j: f64,
    /// Ratio `Δ_ms / (E_ss_analytic + Δ_ms)` in `[0, 1]`.
    pub multiple_scatter_share: f64,
    /// Anytime-valid sequential e-value testing `H1: Δ_ms > tol * E_ss_analytic`.
    pub anytime_e_value: f64,
    /// `true` if `anytime_e_value >= 20.0` (single-scatter assumption falsified at `α = 5%`).
    pub falsifies_single_scatter: bool,
    /// Time-binned `1st-order` MC dust power waveform (W).
    pub single_scatter_power_w: Vec<f64>,
    /// Time-binned `>= 2nd-order` MC multiple-scatter power waveform (W).
    pub multiple_scatter_power_w: Vec<f64>,
    /// Explicit evidence claim class.
    pub claim_class: ClaimClass,
    /// Explicit evidence regime.
    pub evidence_regime: EvidenceRegime,
}

/// Henyey–Greenstein phase density `P_HG(cos_theta; g)` in `sr^-1` (`∫ P dΩ = 1`).
#[must_use]
fn hg_phase_sr_inv(cos_theta: f64, g: f64) -> f64 {
    let denom = (1.0 + g * g - 2.0 * g * cos_theta).max(1.0e-12);
    (1.0 - g * g) / (4.0 * core::f64::consts::PI * denom * det::sqrt(denom))
}

/// Exact Henyey–Greenstein polar cosine draw `cos_theta ∈ [-1, 1]` from `u ∈ (0, 1)`.
#[must_use]
fn sample_hg_cos(u: f64, g: f64) -> f64 {
    if g.abs() < 1.0e-6 {
        return (2.0 * u - 1.0).clamp(-1.0, 1.0);
    }
    let s = (1.0 - g * g) / (1.0 - g + 2.0 * g * u);
    ((1.0 + g * g - s * s) / (2.0 * g)).clamp(-1.0, 1.0)
}

/// Rotate unit vector `dir` by local scattering `(cos_theta, phi)`.
#[must_use]
fn scatter_direction(dir: [f64; 3], cos_theta: f64, phi: f64) -> [f64; 3] {
    let sin_theta = det::sqrt((1.0 - cos_theta * cos_theta).max(0.0));
    let (sp, cp) = (det::sin(phi), det::cos(phi));
    let (dx, dy, dz) = (dir[0], dir[1], dir[2]);
    let (ux, uy, uz) = if dz.abs() < 0.999 {
        let inv = 1.0 / det::hypot(dx, dy);
        (-dy * inv, dx * inv, 0.0)
    } else {
        (1.0, 0.0, 0.0)
    };
    let vx = dy * uz - dz * uy;
    let vy = dz * ux - dx * uz;
    let vz = dx * uy - dy * ux;
    let nx = sin_theta * (cp * ux + sp * vx) + cos_theta * dx;
    let ny = sin_theta * (cp * uy + sp * vy) + cos_theta * dy;
    let nz = sin_theta * (cp * uz + sp * vz) + cos_theta * dz;
    let norm = det::sqrt(nx * nx + ny * ny + nz * nz).max(1.0e-15);
    [nx / norm, ny / norm, nz / norm]
}

/// Invert optical depth `tau_target` along a straight ray starting at `z0` with
/// axial direction `dir_z` across `LayeredDustProfile`, returning distance `s_m`
/// or `None` if the ray escapes `[0, z_max]` before accumulating `tau_target`.
fn sample_free_flight_m(
    dust: &LayeredDustProfile,
    z0: f64,
    dir_z: f64,
    z_max: f64,
    tau_target: f64,
) -> Option<f64> {
    if dir_z.abs() < 1.0e-9 {
        let (kappa, _, _) = dust.properties_at(z0);
        return (kappa > 0.0).then_some(tau_target / kappa);
    }
    let mut tau_rem = tau_target;
    let mut z_curr = z0;
    let mut s_total = 0.0;
    if dir_z > 0.0 {
        for layer in &dust.layers {
            if layer.z_end_m <= z_curr || layer.z_start_m >= z_max {
                continue;
            }
            let seg_lo = z_curr.max(layer.z_start_m);
            let seg_hi = z_max.min(layer.z_end_m);
            s_total += (seg_lo - z_curr) / dir_z;
            let seg_len = (seg_hi - seg_lo) / dir_z;
            let seg_tau = layer.extinction_m_inv * seg_len;
            if seg_tau >= tau_rem && layer.extinction_m_inv > 0.0 {
                return Some(s_total + tau_rem / layer.extinction_m_inv);
            }
            tau_rem -= seg_tau;
            s_total += seg_len;
            z_curr = seg_hi;
        }
        None
    } else {
        let inv_neg = -1.0 / dir_z;
        for layer in dust.layers.iter().rev() {
            if layer.z_start_m >= z_curr || layer.z_end_m <= 0.0 {
                continue;
            }
            let seg_hi = z_curr.min(layer.z_end_m);
            let seg_lo = 0.0_f64.max(layer.z_start_m);
            s_total += (z_curr - seg_hi) * inv_neg;
            let seg_len = (seg_hi - seg_lo) * inv_neg;
            let seg_tau = layer.extinction_m_inv * seg_len;
            if seg_tau >= tau_rem && layer.extinction_m_inv > 0.0 {
                return Some(s_total + tau_rem / layer.extinction_m_inv);
            }
            tau_rem -= seg_tau;
            s_total += seg_len;
            z_curr = seg_lo;
        }
        None
    }
}

/// Compute exact analytic single-scatter foreground dust energy using the same
/// Henyey–Greenstein `180°` backscatter phase density (`omega_0 * kappa * P_HG(-1; g)`)
/// as the MC falsifier for exact control-variate parity.
fn analytic_hg_single_scatter_energy_j(cfg: &McFalsifierConfig) -> f64 {
    let n_quad = 512_usize;
    let z_lo = cfg.overlap_start_range_m;
    let z_hi = cfg.target_range_m;
    if z_hi <= z_lo {
        return 0.0;
    }
    let dz = (z_hi - z_lo) / n_quad as f64;
    let mut integral = 0.0;
    for i in 0..n_quad {
        let z = z_lo + (i as f64 + 0.5) * dz;
        let (kappa, _, g) = cfg.dust.properties_at(z);
        if kappa <= 0.0 {
            continue;
        }
        let beta_hg = cfg.dust_single_scattering_albedo * kappa * hg_phase_sr_inv(-1.0, g);
        let t2 = cfg.dust.two_way_transmission(z);
        integral += beta_hg * t2 * (cfg.rx_aperture_area_m2 / (z * z)) * dz;
    }
    cfg.pulse_energy_j * cfg.optical_transmittance * integral
}

struct PacketScore {
    ss_j: f64,
    ms_j: f64,
}

fn trace_one_packet(
    cfg: &McFalsifierConfig,
    stream: &mut Stream,
    ss_bins: &mut [f64],
    ms_bins: &mut [f64],
) -> PacketScore {
    let mut pos = [0.0_f64, 0.0, 0.0];
    let mut dir = [0.0_f64, 0.0, 1.0];
    let mut weight = 1.0_f64;
    let mut path_m = 0.0_f64;
    let mut ss_j = 0.0;
    let mut ms_j = 0.0;
    let cos_fov = det::cos(cfg.rx_fov_half_angle_rad);
    let scale = cfg.pulse_energy_j * cfg.optical_transmittance;

    let tau_total = cfg.dust.optical_depth_to(cfg.target_range_m);
    if tau_total <= 0.0 {
        return PacketScore {
            ss_j: 0.0,
            ms_j: 0.0,
        };
    }
    let p_first_coll = -det::expm1(-tau_total);

    for order in 1..=cfg.max_scatter_order {
        let u_free = stream.next_f64().clamp(1.0e-12, 1.0 - 1.0e-12);
        // Forced first collision across [0, target_range_m] gives exact
        // unbiased variance reduction in optically thin dust.
        let tau_draw = if order == 1 {
            weight *= p_first_coll;
            -det::ln(1.0 - u_free * p_first_coll)
        } else {
            -det::ln(u_free)
        };
        let Some(step_m) =
            sample_free_flight_m(&cfg.dust, pos[2], dir[2], cfg.target_range_m, tau_draw)
        else {
            break;
        };
        pos[0] += step_m * dir[0];
        pos[1] += step_m * dir[1];
        pos[2] += step_m * dir[2];
        path_m += step_m;

        if pos[2] <= 0.0 || pos[2] >= cfg.target_range_m {
            break;
        }
        let (kappa, _, g) = cfg.dust.properties_at(pos[2]);
        if kappa <= 0.0 {
            break;
        }

        // Next-event estimation back to receiver at origin (0, 0, 0).
        let dist = det::sqrt(pos[0] * pos[0] + pos[1] * pos[1] + pos[2] * pos[2]);
        if dist >= cfg.overlap_start_range_m && (pos[2] / dist) >= cos_fov {
            let to_rx = [-pos[0] / dist, -pos[1] / dist, -pos[2] / dist];
            let cos_scat =
                (dir[0] * to_rx[0] + dir[1] * to_rx[1] + dir[2] * to_rx[2]).clamp(-1.0, 1.0);
            let phase = hg_phase_sr_inv(cos_scat, g);
            // Slant optical depth along straight segment from pos back to origin:
            // τ_return = τ_vertical(z) / cos(θ_rx) = τ_vertical(z) * (dist / pos[2]).
            let tau_ret = cfg.dust.optical_depth_to(pos[2]) * (dist / pos[2].max(1.0e-12));
            let contrib = scale
                * weight
                * cfg.dust_single_scattering_albedo
                * phase
                * (cfg.rx_aperture_area_m2 / (dist * dist))
                * det::exp(-tau_ret);
            let t_arr = STANDARD_AIR_GROUP_INDEX * (path_m + dist) / SPEED_OF_LIGHT_M_S;
            let bin = (t_arr / cfg.dt_s) as usize;
            if order == 1 {
                ss_j += contrib;
                if bin < ss_bins.len() {
                    ss_bins[bin] += contrib;
                }
            } else {
                ms_j += contrib;
                if bin < ms_bins.len() {
                    ms_bins[bin] += contrib;
                }
            }
        }

        // Continue packet via Henyey–Greenstein scatter and Russian roulette.
        weight *= cfg.dust_single_scattering_albedo;
        if weight < 1.0e-4 {
            let p_survive = 0.25;
            if stream.next_f64() > p_survive {
                break;
            }
            weight /= p_survive;
        }
        let cos_new = sample_hg_cos(stream.next_f64().clamp(1.0e-12, 1.0 - 1.0e-12), g);
        let phi_new = 2.0 * core::f64::consts::PI * stream.next_f64();
        dir = scatter_direction(dir, cos_new, phi_new);
    }
    PacketScore { ss_j, ms_j }
}

/// Execute the deterministic control-variate multiple-scatter transient MC
/// falsifier and emit the Error Budget Pie report.
pub fn run_multiple_scatter_falsifier(
    cfg: &McFalsifierConfig,
) -> Result<McFalsifierReport, OpticsError> {
    cfg.validate()?;
    let analytic_ss = analytic_hg_single_scatter_energy_j(cfg);

    let mut ss_bins = vec![0.0; cfg.bin_count];
    let mut ms_bins = vec![0.0; cfg.bin_count];
    let mut sum_ss = 0.0;
    let mut sum_ms = 0.0;
    let mut sum_ms_sq = 0.0;

    // Anytime-valid one-sided Gaussian-sub-exponential e-process testing
    // H0: E[ms_j] <= threshold_j against H1: E[ms_j] > threshold_j.
    let threshold_j = cfg.falsification_tolerance_fraction * analytic_ss;
    let mut ms_samples = Vec::with_capacity(cfg.packet_count);

    for idx in 0..cfg.packet_count {
        let mut stream = StreamKey::from_exec_parts(cfg.seed, 0x4D43_4641, idx as u64, 0)
            .map_err(|err| OpticsError::Upstream(format!("mc falsifier stream key: {err:?}")))?
            .stream();
        let score = trace_one_packet(cfg, &mut stream, &mut ss_bins, &mut ms_bins);
        sum_ss += score.ss_j;
        sum_ms += score.ms_j;
        sum_ms_sq += score.ms_j * score.ms_j;
        ms_samples.push(score.ms_j);
    }

    let n = cfg.packet_count as f64;
    let mc_ss = sum_ss / n;
    let mc_ms = sum_ms / n;
    let var_ms = ((sum_ms_sq / n) - mc_ms * mc_ms).max(0.0);
    let se_ms = det::sqrt(var_ms / n);

    // Compute anytime-valid e-value on independent mini-batches (size 32)
    // using strictly past variance estimates (predictable betting martingale)
    // so heavy-tailed single-packet 1/z^2 spikes are averaged without bias.
    let batch_size = 32_usize.min(cfg.packet_count.max(1));
    let mut batch_means = Vec::with_capacity(cfg.packet_count / batch_size);
    for chunk in ms_samples.chunks_exact(batch_size) {
        let m: f64 = chunk.iter().sum::<f64>() / batch_size as f64;
        batch_means.push(m);
    }
    let mut log_e = 0.0_f64;
    let mut running_mean = 0.0_f64;
    let mut running_m2 = 0.0_f64;
    let scale_floor = (threshold_j * 0.25).max(1.0e-24);
    for (i, &bm) in batch_means.iter().enumerate() {
        let count = (i + 1) as f64;
        if i >= 4 {
            let sd = det::sqrt((running_m2 / (count - 1.0)).max(scale_floor * scale_floor));
            let z = (bm - threshold_j) / sd;
            let lam = 0.25;
            log_e = (log_e + lam * z - 0.5 * lam * lam).clamp(-50.0, 50.0);
        }
        let delta = bm - running_mean;
        running_mean += delta / count;
        running_m2 += delta * (bm - running_mean);
    }
    let anytime_e_value = det::exp(log_e);

    let bin_norm = 1.0 / (n * cfg.dt_s);
    for v in &mut ss_bins {
        *v *= bin_norm;
    }
    for v in &mut ms_bins {
        *v *= bin_norm;
    }

    let cv_total = analytic_ss + mc_ms;
    let ms_share = if cv_total > 0.0 {
        (mc_ms / cv_total).clamp(0.0, 1.0)
    } else {
        0.0
    };

    Ok(McFalsifierReport {
        packet_count: cfg.packet_count,
        analytic_single_scatter_j: analytic_ss,
        mc_single_scatter_j: mc_ss,
        mc_multiple_scatter_delta_j: mc_ms,
        mc_multiple_scatter_se_j: se_ms,
        control_variate_total_dust_j: cv_total,
        multiple_scatter_share: ms_share,
        anytime_e_value,
        falsifies_single_scatter: anytime_e_value >= 20.0,
        single_scatter_power_w: ss_bins,
        multiple_scatter_power_w: ms_bins,
        claim_class: ClaimClass::BroadbandSpectrum,
        evidence_regime: EvidenceRegime::NoUsefulBound,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dust_stray::DustLayer;

    #[test]
    fn mc_single_scatter_matches_analytic_oracle_in_optically_thin_dust() {
        let dust = LayeredDustProfile::new(vec![DustLayer {
            z_start_m: 1.0,
            z_end_m: 30.0,
            extinction_m_inv: 0.005, // optically thin tau = 0.145
            lidar_ratio_sr: 25.0,
            asymmetry_g: 0.50,
        }])
        .expect("thin dust");
        let cfg = McFalsifierConfig {
            dust,
            dust_single_scattering_albedo: 0.85,
            target_range_m: 30.0,
            pulse_energy_j: 1.0e-9,
            rx_aperture_area_m2: 3.8e-4,
            rx_fov_half_angle_rad: 0.005, // narrow FOV -> negligible multiple scatter
            optical_transmittance: 0.70,
            overlap_start_range_m: 1.0,
            max_scatter_order: 6,
            packet_count: 8_000,
            dt_s: 1.0e-9,
            bin_count: 250,
            falsification_tolerance_fraction: 0.15,
            seed: 2026_0401,
        };
        let rep = run_multiple_scatter_falsifier(&cfg).expect("mc thin");
        let rel_ss = (rep.mc_single_scatter_j - rep.analytic_single_scatter_j).abs()
            / rep.analytic_single_scatter_j;
        assert!(
            rel_ss < 0.08,
            "thin-dust MC single-scatter ({:.4e}) should match analytic ({:.4e}), rel={rel_ss:.4}",
            rep.mc_single_scatter_j,
            rep.analytic_single_scatter_j
        );
        assert!(
            rep.multiple_scatter_share < 0.08,
            "narrow FOV thin dust should have small multiple scatter share={:.4}",
            rep.multiple_scatter_share
        );
        assert!(!rep.falsifies_single_scatter);
    }

    #[test]
    fn dense_forward_scattering_dust_with_wide_fov_falsifies_single_scatter() {
        let dust = LayeredDustProfile::new(vec![DustLayer {
            z_start_m: 1.0,
            z_end_m: 15.0,
            extinction_m_inv: 0.25, // dense silo curtain tau = 3.5!
            lidar_ratio_sr: 25.0,
            asymmetry_g: 0.75, // strong forward scatter feeds multiple scattering
        }])
        .expect("dense dust");
        let cfg = McFalsifierConfig {
            dust,
            dust_single_scattering_albedo: 0.95,
            target_range_m: 15.0,
            pulse_energy_j: 1.0e-9,
            rx_aperture_area_m2: 3.8e-4,
            rx_fov_half_angle_rad: 0.25, // wide FOV captures forward-scattered halo
            optical_transmittance: 0.70,
            overlap_start_range_m: 1.0,
            max_scatter_order: 8,
            packet_count: 4_000,
            dt_s: 1.0e-9,
            bin_count: 200,
            falsification_tolerance_fraction: 0.10,
            seed: 2026_0402,
        };
        let rep = run_multiple_scatter_falsifier(&cfg).expect("mc dense");
        assert!(
            rep.multiple_scatter_share > 0.25,
            "dense dust + wide FOV should have strong multiple scatter share={:.4}",
            rep.multiple_scatter_share
        );
        assert!(
            rep.falsifies_single_scatter,
            "expected anytime_e_value >= 20, got {:.3}",
            rep.anytime_e_value
        );
    }
}
