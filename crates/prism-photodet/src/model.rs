//! Physical 2D microcell SiPM / SPAD model with temperature/overvoltage laws,
//! series-resistor anode droop, and microcell saturation / first-arrival walk.

use crate::PhotodetError;
use fs_math::det;

/// Comprehensive physical SiPM / microcell array specification.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SipmSpec {
    /// Total number of microcells (`>= 1`, e.g. `5676`).
    pub microcell_count: u32,
    /// Breakdown voltage at `ref_temp_k` in volts (`> 0`).
    pub v_br_ref_v: f64,
    /// Breakdown voltage temperature coefficient in `V / K` (`>= 0`).
    pub v_br_temp_coeff_v_per_k: f64,
    /// Reference temperature in kelvin (`> 0`).
    pub ref_temp_k: f64,
    /// Applied reverse bias voltage in volts (`> 0`).
    pub v_bias_v: f64,
    /// Series anode shunt/filter resistance in ohms (`>= 0`) causing `V_ov` droop under load.
    pub anode_series_ohm: f64,
    /// Asymptotic photon detection efficiency at high overvoltage in `(0, 1]`.
    pub pde_max: f64,
    /// Characteristic overvoltage scale `V_0` in volts (`> 0`) for `PDE = pde_max * (1 - exp(-V_ov/V_0))`.
    pub pde_v0_v: f64,
    /// Single-avalanche charge gain per volt of overvoltage in `C / V` (`> 0`).
    pub charge_per_v_ov_c: f64,
    /// Single-avalanche fast-output peak voltage per volt of overvoltage in `V / V` (`> 0`).
    pub v_1pe_per_v_ov: f64,
    /// Reference dark count rate in Hz at `(v_ov_ref_v, ref_temp_k)` (`>= 0`).
    pub dcr_ref_hz: f64,
    /// Reference overvoltage in volts (`> 0`) for `dcr_ref_hz`.
    pub v_ov_ref_v: f64,
    /// Exponential DCR slope vs. overvoltage in `1 / V` (`>= 0`).
    pub dcr_v_ov_slope: f64,
    /// Temperature interval in kelvin over which DCR doubles (`> 0`).
    pub dcr_temp_doubling_k: f64,
    /// Prompt optical crosstalk Borel branching parameter per volt of overvoltage (`>= 0`).
    pub crosstalk_lambda_per_v_ov: f64,
    /// Delayed afterpulsing probability per avalanche in `[0, 1)`.
    pub afterpulse_prob: f64,
    /// Exponential afterpulsing release time constant in seconds (`> 0`).
    pub afterpulse_tau_s: f64,
    /// Microcell RC recovery time constant in seconds (`> 0`).
    pub cell_recovery_tau_s: f64,
    /// Single-avalanche fast-output Gaussian pulse FWHM in seconds (`> 0`).
    pub fast_pulse_fwhm_s: f64,
}

impl SipmSpec {
    /// Validate physical domains for all SiPM parameters.
    pub fn validate(&self) -> Result<(), PhotodetError> {
        if self.microcell_count == 0 {
            return Err(PhotodetError::ZeroMicrocells);
        }
        let positive = [
            ("v_br_ref_v", self.v_br_ref_v),
            ("ref_temp_k", self.ref_temp_k),
            ("v_bias_v", self.v_bias_v),
            ("pde_v0_v", self.pde_v0_v),
            ("charge_per_v_ov_c", self.charge_per_v_ov_c),
            ("v_1pe_per_v_ov", self.v_1pe_per_v_ov),
            ("v_ov_ref_v", self.v_ov_ref_v),
            ("dcr_temp_doubling_k", self.dcr_temp_doubling_k),
            ("afterpulse_tau_s", self.afterpulse_tau_s),
            ("cell_recovery_tau_s", self.cell_recovery_tau_s),
            ("fast_pulse_fwhm_s", self.fast_pulse_fwhm_s),
        ];
        for (field, value) in positive {
            if !value.is_finite() || value <= 0.0 {
                return Err(PhotodetError::InvalidParameter { field, value });
            }
        }
        let non_negative = [
            ("v_br_temp_coeff_v_per_k", self.v_br_temp_coeff_v_per_k),
            ("anode_series_ohm", self.anode_series_ohm),
            ("dcr_ref_hz", self.dcr_ref_hz),
            ("dcr_v_ov_slope", self.dcr_v_ov_slope),
            ("crosstalk_lambda_per_v_ov", self.crosstalk_lambda_per_v_ov),
        ];
        for (field, value) in non_negative {
            if !value.is_finite() || value < 0.0 {
                return Err(PhotodetError::InvalidParameter { field, value });
            }
        }
        if !(self.pde_max.is_finite() && self.pde_max > 0.0 && self.pde_max <= 1.0) {
            return Err(PhotodetError::InvalidParameter {
                field: "pde_max",
                value: self.pde_max,
            });
        }
        if !self.afterpulse_prob.is_finite() || !(0.0..1.0).contains(&self.afterpulse_prob) {
            return Err(PhotodetError::InvalidParameter {
                field: "afterpulse_prob",
                value: self.afterpulse_prob,
            });
        }
        Ok(())
    }

    /// Breakdown voltage at temperature `temp_k` (kelvin).
    #[must_use]
    pub fn breakdown_voltage_v(&self, temp_k: f64) -> f64 {
        self.v_br_ref_v + self.v_br_temp_coeff_v_per_k * (temp_k - self.ref_temp_k)
    }

    /// Photon detection efficiency at effective overvoltage `v_ov_v`.
    #[must_use]
    pub fn pde_at(&self, v_ov_v: f64) -> f64 {
        if v_ov_v <= 0.0 {
            0.0
        } else {
            self.pde_max * (1.0 - det::exp(-v_ov_v / self.pde_v0_v))
        }
    }

    /// Single-cell avalanche charge in coulombs at `v_ov_v`.
    #[must_use]
    pub fn single_cell_charge_c(&self, v_ov_v: f64) -> f64 {
        (v_ov_v.max(0.0)) * self.charge_per_v_ov_c
    }

    /// Single-p.e. fast-output peak voltage in volts at `v_ov_v`.
    #[must_use]
    pub fn v_1pe_v(&self, v_ov_v: f64) -> f64 {
        (v_ov_v.max(0.0)) * self.v_1pe_per_v_ov
    }

    /// Aggregate dark count rate in Hz at `(v_ov_v, temp_k)`.
    #[must_use]
    pub fn dcr_hz_at(&self, v_ov_v: f64, temp_k: f64) -> f64 {
        if v_ov_v <= 0.0 {
            return 0.0;
        }
        let v_factor = det::exp(self.dcr_v_ov_slope * (v_ov_v - self.v_ov_ref_v));
        let t_factor = det::pow(2.0, (temp_k - self.ref_temp_k) / self.dcr_temp_doubling_k);
        self.dcr_ref_hz * v_factor * t_factor
    }

    /// Borel prompt-crosstalk branching parameter `λ_xt ∈ [0, 0.95]` at `v_ov_v`.
    #[must_use]
    pub fn crosstalk_lambda_at(&self, v_ov_v: f64) -> f64 {
        (v_ov_v.max(0.0) * self.crosstalk_lambda_per_v_ov).min(0.95)
    }

    /// Solve the self-consistent steady-state operating point under temperature `temp_k`
    /// and steady ambient background photon rate `bg_photon_rate_hz`, accounting for
    /// series-resistor anode droop `V_ov = V_bias - V_br(T) - I_dc(V_ov) * R_anode`.
    pub fn solve_operating_point(
        &self,
        temp_k: f64,
        bg_photon_rate_hz: f64,
    ) -> Result<SipmOperatingPoint, PhotodetError> {
        self.validate()?;
        if !temp_k.is_finite() || temp_k <= 0.0 {
            return Err(PhotodetError::InvalidParameter {
                field: "temp_k",
                value: temp_k,
            });
        }
        if !bg_photon_rate_hz.is_finite() || bg_photon_rate_hz < 0.0 {
            return Err(PhotodetError::InvalidParameter {
                field: "bg_photon_rate_hz",
                value: bg_photon_rate_hz,
            });
        }

        let v_br = self.breakdown_voltage_v(temp_k);
        let v_ov_unloaded = (self.v_bias_v - v_br).max(0.0);
        if v_ov_unloaded == 0.0 {
            return Ok(SipmOperatingPoint::below_breakdown(v_br));
        }

        let dc_current_at = |v_ov: f64| -> f64 {
            let pde = self.pde_at(v_ov);
            let dcr = self.dcr_hz_at(v_ov, temp_k);
            let primary_rate = pde * bg_photon_rate_hz + dcr;
            let xt_lam = self.crosstalk_lambda_at(v_ov);
            let mult = 1.0 / ((1.0 - xt_lam) * (1.0 - self.afterpulse_prob));
            let total_rate = primary_rate * mult;
            // Steady-state microcell occupancy reduction under continuous background:
            let n_cells = f64::from(self.microcell_count);
            let busy_factor = 1.0 / (1.0 + (total_rate / n_cells) * self.cell_recovery_tau_s);
            total_rate * busy_factor * self.single_cell_charge_c(v_ov)
        };

        // f(v) = v + I_dc(v) * R_anode - v_ov_unloaded is strictly increasing on [0, v_ov_unloaded].
        let v_ov_eff = if self.anode_series_ohm == 0.0 {
            v_ov_unloaded
        } else {
            let mut lo = 0.0;
            let mut hi = v_ov_unloaded;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let resid = mid + dc_current_at(mid) * self.anode_series_ohm - v_ov_unloaded;
                if resid > 0.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            0.5 * (lo + hi)
        };

        let dc_current_a = dc_current_at(v_ov_eff);
        let xt_lam = self.crosstalk_lambda_at(v_ov_eff);
        let pde = self.pde_at(v_ov_eff);
        let dcr_hz = self.dcr_hz_at(v_ov_eff, temp_k);
        let primary_rate = pde * bg_photon_rate_hz + dcr_hz;
        let total_rate = primary_rate / ((1.0 - xt_lam) * (1.0 - self.afterpulse_prob));
        let active_fraction =
            1.0 / (1.0 + (total_rate / f64::from(self.microcell_count)) * self.cell_recovery_tau_s);

        Ok(SipmOperatingPoint {
            v_br_v: v_br,
            v_ov_unloaded_v: v_ov_unloaded,
            v_ov_effective_v: v_ov_eff,
            anode_droop_v: v_ov_unloaded - v_ov_eff,
            dc_current_a,
            pde,
            v_1pe_v: self.v_1pe_v(v_ov_eff),
            single_cell_charge_c: self.single_cell_charge_c(v_ov_eff),
            dcr_hz,
            crosstalk_lambda: xt_lam,
            excess_noise_factor: 1.0 / (1.0 - xt_lam),
            steady_active_cell_fraction: active_fraction,
        })
    }
}

/// Solved steady-state SiPM operating point including anode droop and cell occupancy.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SipmOperatingPoint {
    /// Breakdown voltage at operating temperature (V).
    pub v_br_v: f64,
    /// Unloaded overvoltage `V_bias - V_br(T)` (V).
    pub v_ov_unloaded_v: f64,
    /// Effective overvoltage after series-resistor anode droop (V).
    pub v_ov_effective_v: f64,
    /// Voltage dropped across `anode_series_ohm` (V).
    pub anode_droop_v: f64,
    /// Steady-state DC anode current (A).
    pub dc_current_a: f64,
    /// Effective photon detection efficiency at `v_ov_effective_v`.
    pub pde: f64,
    /// Single-p.e. fast-output peak voltage at `v_ov_effective_v` (V).
    pub v_1pe_v: f64,
    /// Single-cell charge gain at `v_ov_effective_v` (C).
    pub single_cell_charge_c: f64,
    /// Aggregate dark count rate at `(v_ov_effective_v, T)` (Hz).
    pub dcr_hz: f64,
    /// Borel prompt-crosstalk branching parameter `λ_xt`.
    pub crosstalk_lambda: f64,
    /// Prompt-crosstalk excess noise factor `F_ex = 1 / (1 - λ_xt)`.
    pub excess_noise_factor: f64,
    /// Fraction of microcells recovered and armed under steady background load.
    pub steady_active_cell_fraction: f64,
}

impl SipmOperatingPoint {
    fn below_breakdown(v_br_v: f64) -> Self {
        Self {
            v_br_v,
            v_ov_unloaded_v: 0.0,
            v_ov_effective_v: 0.0,
            anode_droop_v: 0.0,
            dc_current_a: 0.0,
            pde: 0.0,
            v_1pe_v: 0.0,
            single_cell_charge_c: 0.0,
            dcr_hz: 0.0,
            crosstalk_lambda: 0.0,
            excess_noise_factor: 1.0,
            steady_active_cell_fraction: 1.0,
        }
    }
}

/// Evaluate exact short-pulse microcell saturation compression and effective
/// per-bin primary trigger rate under arbitrary spatial illumination weights
/// `cell_weights` (non-negative weights summing to 1 across illuminated cells).
///
/// For a pulse shorter than `cell_recovery_tau_s`, each microcell `c` with
/// cumulative expected primary photoelectrons `Λ_c(t) = w_c * ∫_0^t r(τ) dτ`
/// fires for the first time at rate `w_c * r(t) * exp(-Λ_c(t))`, producing exact
/// leading-edge saturation and first-arrival timing walk.
pub fn saturate_short_pulse_bins(
    primary_pe_per_bin: &[f64],
    cell_weights: &[f64],
) -> Result<Vec<f64>, PhotodetError> {
    if cell_weights.is_empty() {
        return Err(PhotodetError::ZeroMicrocells);
    }
    let mut weight_sum = 0.0;
    for &w in cell_weights {
        if !w.is_finite() || w < 0.0 {
            return Err(PhotodetError::InvalidParameter {
                field: "cell_weight",
                value: w,
            });
        }
        weight_sum += w;
    }
    if weight_sum <= 0.0 {
        return Err(PhotodetError::InvalidParameter {
            field: "cell_weight_sum",
            value: weight_sum,
        });
    }

    let inv_sum = 1.0 / weight_sum;
    let norm_weights: Vec<f64> = cell_weights.iter().map(|&w| w * inv_sum).collect();
    let mut cumulative_mu = 0.0;
    let mut out = Vec::with_capacity(primary_pe_per_bin.len());

    for &mu_bin in primary_pe_per_bin {
        if !mu_bin.is_finite() || mu_bin < 0.0 {
            return Err(PhotodetError::InvalidParameter {
                field: "primary_pe_per_bin",
                value: mu_bin,
            });
        }
        let next_mu = cumulative_mu + mu_bin;
        // Exact integral over the bin: sum_c [exp(-w_c * prev) - exp(-w_c * next)].
        let mut fired_in_bin = 0.0;
        for &w in &norm_weights {
            let p_prev = det::exp(-w * cumulative_mu);
            let p_next = det::exp(-w * next_mu);
            fired_in_bin += p_prev - p_next;
        }
        out.push(fired_in_bin.max(0.0));
        cumulative_mu = next_mu;
    }

    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reference_sipm() -> SipmSpec {
        SipmSpec {
            microcell_count: 5676,
            v_br_ref_v: 24.5,
            v_br_temp_coeff_v_per_k: 0.0215,
            ref_temp_k: 298.15,
            v_bias_v: 27.5,
            anode_series_ohm: 100.0,
            pde_max: 0.25,
            pde_v0_v: 3.0,
            charge_per_v_ov_c: 5.0e-14,
            v_1pe_per_v_ov: 0.5e-3,
            dcr_ref_hz: 1.2e6,
            v_ov_ref_v: 3.0,
            dcr_v_ov_slope: 0.35,
            dcr_temp_doubling_k: 10.0,
            crosstalk_lambda_per_v_ov: 0.04,
            afterpulse_prob: 0.02,
            afterpulse_tau_s: 30.0e-9,
            cell_recovery_tau_s: 45.0e-9,
            fast_pulse_fwhm_s: 1.5e-9,
        }
    }

    #[test]
    fn anode_shunt_droop_reduces_effective_overvoltage_under_bright_glare() {
        let spec = reference_sipm();
        let dark = spec.solve_operating_point(298.15, 0.0).expect("dark");
        let bright = spec.solve_operating_point(298.15, 1.0e11).expect("bright");
        assert!(bright.anode_droop_v > dark.anode_droop_v);
        assert!(bright.v_ov_effective_v < dark.v_ov_effective_v);
        assert!(bright.dc_current_a > dark.dc_current_a);
        // Self-consistency check: v_ov_eff + I_dc * R_anode == v_ov_unloaded
        assert!(
            (bright.v_ov_effective_v + bright.dc_current_a * spec.anode_series_ohm
                - bright.v_ov_unloaded_v)
                .abs()
                < 1.0e-12
        );
    }

    #[test]
    fn short_pulse_saturation_matches_closed_form_and_shifts_centroid_earlier() {
        let n_cells = 100usize;
        let weights = vec![1.0 / (n_cells as f64); n_cells];
        // Symmetric pulse centered at bin 4 with high flux (mu_total = 300 -> strong saturation)
        let shape = [0.02, 0.08, 0.15, 0.25, 0.25, 0.15, 0.08, 0.02];
        let mu_total = 300.0;
        let bins: Vec<f64> = shape.iter().map(|&s| s * mu_total).collect();

        let sat = saturate_short_pulse_bins(&bins, &weights).expect("sat");
        let total_fired: f64 = sat.iter().sum();
        let exact_total = (n_cells as f64) * (1.0 - det::exp(-mu_total / (n_cells as f64)));
        assert!((total_fired - exact_total).abs() < 1.0e-11);

        // First-arrival timing walk: saturated centroid must be strictly earlier than symmetric 3.5.
        let centroid: f64 = sat
            .iter()
            .enumerate()
            .map(|(i, &v)| (i as f64) * v)
            .sum::<f64>()
            / total_fired;
        assert!(
            centroid < 3.0,
            "expected leading-edge walk < 3.0, got {centroid}"
        );
    }
}
