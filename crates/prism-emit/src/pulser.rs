//! Structurally passive `fs-phs` RLC laser pulser discharge coupled to an
//! electro-thermal, chirping, imperfect pulsed laser diode.
//!
//! All port-Hamiltonian circuit stepping passes through [`crate::upstream_bridge`]
//! and reports exact Gonzalez discrete energy balance residuals and passivity
//! supply defects.

use crate::EmitError;
use crate::upstream_bridge::PassiveRlcLoop;
use fs_math::det;
use fs_rand::Stream;
use prism_core::imperfection::ComponentImperfectionCard;
use prism_core::spectra::LineSpectrum;

/// Capacitor-discharge RLC laser diode pulser specification.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PulserCircuitSpec {
    /// Energy storage capacitance `C` in farads (`> 0`).
    pub storage_capacitance_f: f64,
    /// Total pulser loop parasitic inductance `L` in henries (`> 0`).
    pub loop_inductance_h: f64,
    /// Total loop series resistance `R_loop` (switch + ESR + diode `R_s`) in ohms (`>= 0`).
    pub loop_resistance_ohm: f64,
    /// Initial capacitor charge voltage `V_charge` in volts (`> diode_forward_drop_v`).
    pub charge_voltage_v: f64,
    /// Forward voltage drop `V_f` across the laser diode junction in volts (`>= 0`).
    pub diode_forward_drop_v: f64,
    /// Integration time step `dt` in seconds (`> 0`).
    pub dt_s: f64,
    /// Number of discrete integration steps (`>= 4`).
    pub step_count: usize,
}

impl PulserCircuitSpec {
    /// Validate pulser circuit parameters.
    pub fn validate(&self) -> Result<(), EmitError> {
        for (field, value) in [
            ("storage_capacitance_f", self.storage_capacitance_f),
            ("loop_inductance_h", self.loop_inductance_h),
            ("charge_voltage_v", self.charge_voltage_v),
            ("dt_s", self.dt_s),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(EmitError::InvalidParameter { field, value });
            }
        }
        for (field, value) in [
            ("loop_resistance_ohm", self.loop_resistance_ohm),
            ("diode_forward_drop_v", self.diode_forward_drop_v),
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err(EmitError::InvalidParameter { field, value });
            }
        }
        if self.charge_voltage_v <= self.diode_forward_drop_v {
            return Err(EmitError::InvalidParameter {
                field: "charge_voltage_v",
                value: self.charge_voltage_v,
            });
        }
        if self.step_count < 4 {
            return Err(EmitError::InvalidParameter {
                field: "step_count",
                value: self.step_count as f64,
            });
        }
        Ok(())
    }
}

/// Imperfect pulsed laser diode electro-thermal and spectral specification.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LaserDiodeSpec {
    /// Reference junction temperature in kelvin (typically `298.15 K`).
    pub ref_temp_k: f64,
    /// Lasing threshold current `I_th` at `ref_temp_k` in amperes (`>= 0`).
    pub i_th_ref_a: f64,
    /// Characteristic threshold temperature `T_0` in kelvin (`> 0`).
    pub t0_k: f64,
    /// Slope efficiency `η_s = dP/dI` at `ref_temp_k` in `W / A` (`> 0`).
    pub slope_eff_ref_w_per_a: f64,
    /// Characteristic slope-efficiency temperature `T_1` in kelvin (`> 0`).
    pub t1_k: f64,
    /// Nominal center wavelength at `ref_temp_k` in metres (`> 0`).
    pub wavelength_ref_m: f64,
    /// Thermal wavelength drift `dλ/dT` in `m / K`.
    pub dlambda_dt_m_per_k: f64,
    /// Pulsed current spectral chirp `dλ/dI` in `m / A`.
    pub chirp_m_per_a: f64,
    /// Optical spectral linewidth FWHM in metres (`> 0`).
    pub linewidth_fwhm_m: f64,
    /// Causal optical pulse decay tail time constant in seconds (`>= 0`).
    pub optical_tail_tau_s: f64,
    /// Junction-to-ambient thermal resistance `R_th` in `K / W` (`>= 0`).
    pub thermal_resistance_k_per_w: f64,
    /// Fractional first-shot energy uplift after long idle (`>= 0`).
    pub idle_recovery_gain: f64,
    /// Idle-time recovery time constant in seconds (`> 0`).
    pub idle_recovery_tau_s: f64,
    /// Active emitting facet area in `m^2` (`> 0`, used for COD facet-irradiance check).
    pub emitter_area_m2: f64,
}

impl LaserDiodeSpec {
    /// Validate diode physical parameters.
    pub fn validate(&self) -> Result<(), EmitError> {
        for (field, value) in [
            ("ref_temp_k", self.ref_temp_k),
            ("t0_k", self.t0_k),
            ("slope_eff_ref_w_per_a", self.slope_eff_ref_w_per_a),
            ("t1_k", self.t1_k),
            ("wavelength_ref_m", self.wavelength_ref_m),
            ("linewidth_fwhm_m", self.linewidth_fwhm_m),
            ("idle_recovery_tau_s", self.idle_recovery_tau_s),
            ("emitter_area_m2", self.emitter_area_m2),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(EmitError::InvalidParameter { field, value });
            }
        }
        for (field, value) in [
            ("i_th_ref_a", self.i_th_ref_a),
            ("optical_tail_tau_s", self.optical_tail_tau_s),
            (
                "thermal_resistance_k_per_w",
                self.thermal_resistance_k_per_w,
            ),
            ("idle_recovery_gain", self.idle_recovery_gain),
        ] {
            if !value.is_finite() || value < 0.0 {
                return Err(EmitError::InvalidParameter { field, value });
            }
        }
        if !self.dlambda_dt_m_per_k.is_finite() || !self.chirp_m_per_a.is_finite() {
            return Err(EmitError::InvalidParameter {
                field: "dlambda_dt_m_per_k",
                value: self.dlambda_dt_m_per_k,
            });
        }
        Ok(())
    }

    /// Reference 658 nm AlGaInP pulsed edge-emitting diode preset (public generic class).
    #[must_use]
    pub const fn red_658nm_generic() -> Self {
        Self {
            ref_temp_k: 298.15,
            i_th_ref_a: 0.08,
            t0_k: 95.0,
            slope_eff_ref_w_per_a: 0.90,
            t1_k: 160.0,
            wavelength_ref_m: 658.0e-9,
            dlambda_dt_m_per_k: 0.22e-9,
            chirp_m_per_a: 0.12e-9,
            linewidth_fwhm_m: 1.5e-9,
            optical_tail_tau_s: 0.45e-9,
            thermal_resistance_k_per_w: 45.0,
            idle_recovery_gain: 0.08,
            idle_recovery_tau_s: 20.0e-6,
            emitter_area_m2: 2.0e-11, // ~20 um^2 facet
        }
    }

    /// Reference 905 nm GaAs multi-junction pulsed lidar diode preset (public generic class).
    #[must_use]
    pub const fn nir_905nm_generic() -> Self {
        Self {
            ref_temp_k: 298.15,
            i_th_ref_a: 0.60,
            t0_k: 140.0,
            slope_eff_ref_w_per_a: 2.40,
            t1_k: 240.0,
            wavelength_ref_m: 905.0e-9,
            dlambda_dt_m_per_k: 0.28e-9,
            chirp_m_per_a: 0.08e-9,
            linewidth_fwhm_m: 4.0e-9,
            optical_tail_tau_s: 0.35e-9,
            thermal_resistance_k_per_w: 30.0,
            idle_recovery_gain: 0.05,
            idle_recovery_tau_s: 15.0e-6,
            emitter_area_m2: 1.5e-10, // ~150 um^2 multi-junction facet
        }
    }

    /// Threshold current `I_th(T_j) = I_th_ref * exp((T_j - T_ref) / T_0)` in amperes.
    #[must_use]
    pub fn threshold_current_a(&self, junction_temp_k: f64) -> f64 {
        self.i_th_ref_a * det::exp((junction_temp_k - self.ref_temp_k) / self.t0_k)
    }

    /// Slope efficiency `η_s(T_j) = η_s_ref * exp(-(T_j - T_ref) / T_1)` in `W / A`.
    #[must_use]
    pub fn slope_efficiency_w_per_a(&self, junction_temp_k: f64) -> f64 {
        self.slope_eff_ref_w_per_a * det::exp(-(junction_temp_k - self.ref_temp_k) / self.t1_k)
    }

    /// Idle-time recovery uplift factor `1 + α * (1 - exp(-t_idle / τ_idle))`.
    #[must_use]
    pub fn idle_uplift_factor(&self, idle_time_s: f64) -> f64 {
        let t = idle_time_s.max(0.0);
        1.0 + self.idle_recovery_gain * (-det::expm1(-t / self.idle_recovery_tau_s))
    }

    /// Sample one perturbed unit diode from a [`ComponentImperfectionCard`]
    /// supporting `"wavelength_ref_m"`, `"i_th_ref_a"`, and `"slope_eff_ref_w_per_a"`.
    pub fn sample_unit_from_card(
        &self,
        card: &ComponentImperfectionCard,
        stream: &mut Stream,
        lot_wavelength_offset_m: f64,
        lot_ith_offset_a: f64,
        lot_slope_offset: f64,
    ) -> Result<Self, EmitError> {
        card.validate()?;
        let mut out = *self;
        if let Some(p) = card.parameter("wavelength_ref_m") {
            out.wavelength_ref_m =
                p.sample_unit_given_lot(stream, lot_wavelength_offset_m, self.ref_temp_k);
        }
        if let Some(p) = card.parameter("i_th_ref_a") {
            out.i_th_ref_a = p.sample_unit_given_lot(stream, lot_ith_offset_a, self.ref_temp_k);
        }
        if let Some(p) = card.parameter("slope_eff_ref_w_per_a") {
            out.slope_eff_ref_w_per_a =
                p.sample_unit_given_lot(stream, lot_slope_offset, self.ref_temp_k);
        }
        out.validate()?;
        Ok(out)
    }
}

/// Complete electrical, optical, spectral, and passivity-audited pulse result.
#[derive(Debug, Clone, PartialEq)]
pub struct EmittedPulseReport {
    /// Simulation time step in seconds.
    pub dt_s: f64,
    /// Time-resolved diode forward current `i(t)` in amperes.
    pub current_a: Vec<f64>,
    /// Time-resolved emitted optical power `P_opt(t)` in watts.
    pub optical_power_w: Vec<f64>,
    /// Peak forward current in amperes.
    pub peak_current_a: f64,
    /// Peak emitted optical power in watts.
    pub peak_optical_power_w: f64,
    /// Integrated emitted optical pulse energy in joules.
    pub pulse_energy_j: f64,
    /// Emitted optical pulse FWHM in seconds.
    pub optical_fwhm_s: f64,
    /// Self-consistent steady-state diode junction temperature in kelvin.
    pub junction_temp_k: f64,
    /// Temperature-adjusted lasing threshold current in amperes.
    pub threshold_current_a: f64,
    /// Temperature-adjusted slope efficiency in `W / A`.
    pub slope_efficiency_w_per_a: f64,
    /// Applied idle-time recovery uplift multiplier (`>= 1.0`).
    pub idle_uplift_factor: f64,
    /// Emitted laser line spectrum including thermal drift and current chirp.
    pub line_spectrum: LineSpectrum,
    /// Initial capacitor energy `0.5 * C * V_charge^2` in joules.
    pub initial_stored_energy_j: f64,
    /// Energy dissipated in loop series resistance `R_loop` in joules.
    pub dissipated_loop_energy_j: f64,
    /// Electrical energy delivered to the diode forward-voltage port in joules.
    pub diode_electrical_energy_j: f64,
    /// Maximum per-step `fs-phs` Gonzalez discrete energy balance residual (J).
    pub max_phs_balance_residual_j: f64,
    /// Maximum per-step `fs-phs` passivity supply defect (J; `<= 0` for passive).
    pub max_phs_supply_defect_j: f64,
}

/// Raw RLC electrical discharge result before electro-optical conversion.
struct RawDischarge {
    current_a: Vec<f64>,
    peak_current_a: f64,
    initial_stored_energy_j: f64,
    dissipated_loop_energy_j: f64,
    diode_electrical_energy_j: f64,
    max_phs_balance_residual_j: f64,
    max_phs_supply_defect_j: f64,
}

fn simulate_rlc_discharge(pulser: &PulserCircuitSpec) -> Result<RawDischarge, EmitError> {
    pulser.validate()?;
    let rlc = PassiveRlcLoop::try_new(
        pulser.storage_capacitance_f,
        pulser.loop_inductance_h,
        pulser.loop_resistance_ohm,
    )?;

    let mut q = pulser.storage_capacitance_f * pulser.charge_voltage_v;
    let mut phi = 0.0;
    let initial_stored_energy_j = rlc.energy_j(q, phi);
    let mut current_a = Vec::with_capacity(pulser.step_count);
    let mut peak_current_a = 0.0_f64;
    let mut dissipated_loop_energy_j = 0.0;
    let mut diode_electrical_energy_j = 0.0;
    let mut max_balance = 0.0_f64;
    let mut max_defect = f64::NEG_INFINITY;
    let mut diode_open = false;

    for _ in 0..pulser.step_count {
        if diode_open {
            current_a.push(0.0);
            continue;
        }
        let step_res = rlc.advance(q, phi, pulser.diode_forward_drop_v, pulser.dt_s)?;
        max_balance = max_balance.max(step_res.balance_residual_j.abs());
        max_defect = max_defect.max(step_res.supply_defect_j);
        dissipated_loop_energy_j += step_res.dissipated_j;
        // Supplied_j = dt * v_f * (-i_avg) <= 0 during forward conduction, so
        // electrical work delivered INTO the diode junction is -supplied_j.
        diode_electrical_energy_j += (-step_res.supplied_j).max(0.0);

        if step_res.i_loop_a <= 0.0 && peak_current_a > 0.0 {
            diode_open = true;
            current_a.push(0.0);
            continue;
        }
        q = step_res.q_c;
        phi = step_res.phi_wb;
        let i_fwd = step_res.i_loop_a.max(0.0);
        peak_current_a = peak_current_a.max(i_fwd);
        current_a.push(i_fwd);
    }

    Ok(RawDischarge {
        current_a,
        peak_current_a,
        initial_stored_energy_j,
        dissipated_loop_energy_j,
        diode_electrical_energy_j,
        max_phs_balance_residual_j: max_balance,
        max_phs_supply_defect_j: max_defect.max(0.0),
    })
}

fn measure_fwhm_s(samples: &[f64], dt_s: f64) -> f64 {
    let peak = samples.iter().copied().fold(0.0_f64, f64::max);
    if peak <= 0.0 {
        return 0.0;
    }
    let half = 0.5 * peak;
    let first = samples.iter().position(|&v| v >= half);
    let last = samples.iter().rposition(|&v| v >= half);
    match (first, last) {
        (Some(a), Some(b)) if b >= a => (b - a + 1) as f64 * dt_s,
        _ => 0.0,
    }
}

/// Simulate a complete coupled `fs-phs` RLC pulser discharge -> electro-thermal
/// laser diode optical pulse at ambient temperature `ambient_temp_k`, repetition
/// rate `prf_hz` (`>= 0`), and pre-shot idle time `idle_time_s` (`>= 0`).
pub fn simulate_emitted_pulse(
    pulser: &PulserCircuitSpec,
    diode: &LaserDiodeSpec,
    ambient_temp_k: f64,
    prf_hz: f64,
    idle_time_s: f64,
) -> Result<EmittedPulseReport, EmitError> {
    pulser.validate()?;
    diode.validate()?;
    if !ambient_temp_k.is_finite() || ambient_temp_k <= 0.0 {
        return Err(EmitError::InvalidParameter {
            field: "ambient_temp_k",
            value: ambient_temp_k,
        });
    }
    if !prf_hz.is_finite() || prf_hz < 0.0 {
        return Err(EmitError::InvalidParameter {
            field: "prf_hz",
            value: prf_hz,
        });
    }
    if !idle_time_s.is_finite() || idle_time_s < 0.0 {
        return Err(EmitError::InvalidParameter {
            field: "idle_time_s",
            value: idle_time_s,
        });
    }

    let raw = simulate_rlc_discharge(pulser)?;
    let uplift = diode.idle_uplift_factor(idle_time_s);

    // Fixed-point solve for steady-state diode junction self-heating:
    // T_j = T_amb + R_th * prf_hz * (E_diode_elec - E_opt(T_j)).
    let mut t_j = ambient_temp_k;
    let mut optical_power_w = vec![0.0; raw.current_a.len()];
    let mut pulse_energy_j = 0.0;
    let mut i_th = diode.threshold_current_a(t_j);
    let mut eta_s = diode.slope_efficiency_w_per_a(t_j);

    let alpha_tail = if diode.optical_tail_tau_s > 0.0 {
        1.0 - det::exp(-pulser.dt_s / diode.optical_tail_tau_s)
    } else {
        1.0
    };

    for _ in 0..8 {
        i_th = diode.threshold_current_a(t_j);
        eta_s = diode.slope_efficiency_w_per_a(t_j);
        let mut p_filt = 0.0;
        let mut e_opt = 0.0;
        for (idx, &i_a) in raw.current_a.iter().enumerate() {
            let p_inst = ((i_a - i_th).max(0.0)) * eta_s * uplift;
            p_filt += alpha_tail * (p_inst - p_filt);
            optical_power_w[idx] = p_filt;
            e_opt += p_filt * pulser.dt_s;
        }
        pulse_energy_j = e_opt;
        let waste_energy_j = (raw.diode_electrical_energy_j - e_opt).max(0.0);
        let next_t_j = ambient_temp_k + diode.thermal_resistance_k_per_w * prf_hz * waste_energy_j;
        if (next_t_j - t_j).abs() < 1.0e-6 {
            t_j = next_t_j;
            break;
        }
        t_j = next_t_j;
    }

    let peak_optical_power_w = optical_power_w.iter().copied().fold(0.0_f64, f64::max);
    let optical_fwhm_s = measure_fwhm_s(&optical_power_w, pulser.dt_s);

    // Thermal shift + effective pulsed current chirp (evaluated at half-peak average current).
    let thermal_shift_m = diode.dlambda_dt_m_per_k * (t_j - diode.ref_temp_k);
    let chirp_shift_m = diode.chirp_m_per_a * (0.5 * raw.peak_current_a);
    let line_spectrum = LineSpectrum {
        center_m: diode.wavelength_ref_m,
        fwhm_m: diode.linewidth_fwhm_m,
        shift_m: thermal_shift_m + chirp_shift_m,
    };
    line_spectrum.validate()?;

    Ok(EmittedPulseReport {
        dt_s: pulser.dt_s,
        current_a: raw.current_a,
        optical_power_w,
        peak_current_a: raw.peak_current_a,
        peak_optical_power_w,
        pulse_energy_j,
        optical_fwhm_s,
        junction_temp_k: t_j,
        threshold_current_a: i_th,
        slope_efficiency_w_per_a: eta_s,
        idle_uplift_factor: uplift,
        line_spectrum,
        initial_stored_energy_j: raw.initial_stored_energy_j,
        dissipated_loop_energy_j: raw.dissipated_loop_energy_j,
        diode_electrical_energy_j: raw.diode_electrical_energy_j,
        max_phs_balance_residual_j: raw.max_phs_balance_residual_j,
        max_phs_supply_defect_j: raw.max_phs_supply_defect_j,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use fs_rand::StreamKey;
    use prism_core::imperfection::ParameterSpread;

    fn default_pulser() -> PulserCircuitSpec {
        PulserCircuitSpec {
            storage_capacitance_f: 1.5e-9,
            loop_inductance_h: 1.8e-9,
            loop_resistance_ohm: 1.4,
            charge_voltage_v: 18.0,
            diode_forward_drop_v: 2.2,
            dt_s: 0.05e-9,
            step_count: 400,
        }
    }

    #[test]
    fn fs_phs_pulser_passes_energy_passivity_audit_and_emits_nanosecond_pulse() {
        let pulser = default_pulser();
        let diode = LaserDiodeSpec::red_658nm_generic();
        let rep = simulate_emitted_pulse(&pulser, &diode, 298.15, 25_000.0, 0.0).expect("pulse");

        assert!(rep.max_phs_balance_residual_j < 1.0e-14);
        assert!(rep.max_phs_supply_defect_j <= 1.0e-14);
        assert!(rep.peak_current_a > 5.0);
        assert!(rep.peak_optical_power_w > 4.0);
        assert!(rep.optical_fwhm_s > 1.0e-9 && rep.optical_fwhm_s < 12.0e-9);
        assert!(
            rep.dissipated_loop_energy_j + rep.diode_electrical_energy_j
                <= rep.initial_stored_energy_j * 1.0001
        );
    }

    #[test]
    fn thermal_and_prf_ablation_causally_shifts_wavelength_threshold_and_pulse_energy() {
        let pulser = default_pulser();
        let diode = LaserDiodeSpec::red_658nm_generic();
        let cold = simulate_emitted_pulse(&pulser, &diode, 293.15, 10_000.0, 0.0).expect("cold");
        let hot = simulate_emitted_pulse(&pulser, &diode, 333.15, 200_000.0, 0.0).expect("hot");

        assert!(hot.junction_temp_k > cold.junction_temp_k + 40.0);
        assert!(hot.threshold_current_a > cold.threshold_current_a);
        assert!(hot.slope_efficiency_w_per_a < cold.slope_efficiency_w_per_a);
        assert!(hot.pulse_energy_j < cold.pulse_energy_j);
        // 40+ K junction heating shifts 658 nm diode redward by > 8.8 nm!
        assert!(
            hot.line_spectrum.effective_center_m() - cold.line_spectrum.effective_center_m()
                > 8.8e-9
        );

        // Idle-time recovery monotonically uplifts first-shot pulse energy.
        let idle =
            simulate_emitted_pulse(&pulser, &diode, 293.15, 10_000.0, 100.0e-6).expect("idle");
        assert!(idle.idle_uplift_factor > 1.07);
        assert!(idle.pulse_energy_j > cold.pulse_energy_j * 1.07);
    }

    #[test]
    fn hierarchical_imperfection_card_samples_reproducible_diode_units() {
        let diode = LaserDiodeSpec::red_658nm_generic();
        let card = ComponentImperfectionCard {
            component_id: "generic-658nm-ld".to_string(),
            category: "emitter".to_string(),
            lot_id: Some("LOT-A".to_string()),
            parameters: vec![ParameterSpread {
                name: "wavelength_ref_m".to_string(),
                unit: "m".to_string(),
                nominal: 658.0e-9,
                sigma_unit: 1.5e-9,
                sigma_lot: 2.0e-9,
                temp_coeff_per_k: 0.22e-9,
                ref_temp_k: 298.15,
                valid_min: 645.0e-9,
                valid_max: 675.0e-9,
            }],
            unit_cost_usd: 14.0,
            incoming_screen_cost_usd: 2.0,
            calibration_time_s: 30.0,
            validity_note: "Generic catalog spread".to_string(),
        };
        let mut s1 = StreamKey::from_exec_parts(77, 1, 0, 0).unwrap().stream();
        let mut s2 = StreamKey::from_exec_parts(77, 1, 0, 0).unwrap().stream();
        let u1 = diode
            .sample_unit_from_card(&card, &mut s1, 1.0e-9, 0.0, 0.0)
            .expect("u1");
        let u2 = diode
            .sample_unit_from_card(&card, &mut s2, 1.0e-9, 0.0, 0.0)
            .expect("u2");
        assert_eq!(u1, u2);
        assert!((u1.wavelength_ref_m - diode.wavelength_ref_m).abs() > 1.0e-12);
    }
}
