//! Multi-stress Weibull / Arrhenius–Eyring emitter wear-out kinetics paired
//! with an explicit empirical-wall guard for nanosecond Catastrophic Optical
//! Damage (COD).
//!
//! Per PrismSim's honest empirical-wall doctrine, nanosecond diode COD is NEVER
//! extrapolated from CW ratings or modeled from first principles; callers must
//! supply a measured bench COD envelope or receive an explicit
//! [`CodWallStatus::UnmodeledNanosecondCod`] flag.

use crate::EmitError;
use fs_evidence::{ClaimClass, EvidenceRegime};
use fs_math::det;
use prism_core::imperfection::WeibullArrheniusLaw;

/// Explicit empirical-wall classification for pulsed facet optical irradiance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CodWallStatus {
    /// Facet optical power density sits below a caller-supplied bench-measured
    /// nanosecond COD envelope (advisory only; still not physical certification).
    WithinEmpiricalEnvelope {
        /// Peak facet irradiance `P_peak / A_emitter` in `W / m^2`.
        facet_irradiance_w_per_m2: f64,
        /// Caller-supplied bench empirical COD limit in `W / m^2`.
        empirical_limit_w_per_m2: f64,
        /// Headroom factor `empirical_limit / facet_irradiance >= 1.0`.
        margin_ratio: f64,
    },
    /// Facet optical power density meets or exceeds the caller-supplied bench
    /// empirical nanosecond COD envelope.
    AboveEmpiricalEnvelope {
        /// Peak facet irradiance `P_peak / A_emitter` in `W / m^2`.
        facet_irradiance_w_per_m2: f64,
        /// Caller-supplied bench empirical COD limit in `W / m^2`.
        empirical_limit_w_per_m2: f64,
        /// Overload ratio `facet_irradiance / empirical_limit >= 1.0`.
        overload_ratio: f64,
    },
    /// No bench-measured nanosecond COD envelope was supplied; PrismSim refuses
    /// to extrapolate nanosecond COD from CW specifications.
    UnmodeledNanosecondCod {
        /// Peak facet irradiance `P_peak / A_emitter` in `W / m^2`.
        facet_irradiance_w_per_m2: f64,
    },
}

/// Multi-stress pulsed emitter wear-out and COD empirical-wall specification.
#[derive(Debug, Clone, PartialEq)]
pub struct EmitterAgingSpec {
    /// Multi-stress Weibull + Arrhenius–Eyring wear-out law (`Estimated` authority).
    pub wearout_law: WeibullArrheniusLaw,
    /// Reference peak current `I_ref` in amperes corresponding to `stress_ratio = 1.0`.
    pub ref_peak_current_a: f64,
    /// Fractional optical power drop defining wear-out end-of-life (e.g. `0.20` for -20%).
    pub eol_power_drop_fraction: f64,
    /// Optional caller-supplied bench-measured nanosecond COD facet irradiance
    /// ceiling in `W / m^2` (`None` keeps the explicit unmodeled-COD wall active).
    pub empirical_cod_limit_w_per_m2: Option<f64>,
}

impl EmitterAgingSpec {
    /// Validate aging parameters.
    pub fn validate(&self) -> Result<(), EmitError> {
        self.wearout_law.validate()?;
        if !self.ref_peak_current_a.is_finite() || self.ref_peak_current_a <= 0.0 {
            return Err(EmitError::InvalidParameter {
                field: "ref_peak_current_a",
                value: self.ref_peak_current_a,
            });
        }
        if !self.eol_power_drop_fraction.is_finite()
            || self.eol_power_drop_fraction <= 0.0
            || self.eol_power_drop_fraction >= 1.0
        {
            return Err(EmitError::InvalidParameter {
                field: "eol_power_drop_fraction",
                value: self.eol_power_drop_fraction,
            });
        }
        if let Some(lim) = self.empirical_cod_limit_w_per_m2
            && (!lim.is_finite() || lim <= 0.0)
        {
            return Err(EmitError::InvalidParameter {
                field: "empirical_cod_limit_w_per_m2",
                value: lim,
            });
        }
        Ok(())
    }

    /// Generic AlGaInP/GaAs pulsed edge-emitter wear-out baseline (`E_a = 0.45 eV`,
    /// `β = 1.6`, `η_ref = 20_000 h` at `25 °C`, `n_stress = 1.8`).
    #[must_use]
    pub fn generic_pulsed_diode(ref_peak_current_a: f64) -> Self {
        Self {
            wearout_law: WeibullArrheniusLaw {
                beta_shape: 1.6,
                eta_ref_hours: 20_000.0,
                activation_energy_ev: 0.45,
                ref_temp_k: 298.15,
                stress_exponent: 1.8,
                empirical_wall_note: "Advisory Weibull/Arrhenius-Eyring wear-out curve only; \
                                      does not model nanosecond facet COD or lot-specific infant mortality."
                    .to_string(),
            },
            ref_peak_current_a,
            eol_power_drop_fraction: 0.20,
            empirical_cod_limit_w_per_m2: None,
        }
    }
}

/// Multi-stress wear-out lifetime & nanosecond COD empirical-wall report.
#[derive(Debug, Clone, PartialEq)]
pub struct EmitterReliabilityReport {
    /// Evaluated steady-state junction temperature in kelvin.
    pub junction_temp_k: f64,
    /// Dimensionless current stress ratio `I_peak / I_ref`.
    pub stress_ratio: f64,
    /// Characteristic Weibull life `η(T_j, stress)` in operating hours.
    pub characteristic_life_hours: f64,
    /// `B10` lifetime (10% cumulative failure quantile) in operating hours.
    pub b10_hours: f64,
    /// `B50` median lifetime in operating hours.
    pub b50_hours: f64,
    /// Survival probability `S(mission_hours)` in `[0, 1]`.
    pub survival_at_mission: f64,
    /// Expected fractional optical power retention at `mission_hours` in `(0, 1]`.
    pub expected_power_retention: f64,
    /// Explicit nanosecond COD empirical-wall status.
    pub cod_status: CodWallStatus,
    /// Explicit evidence claim class.
    pub claim_class: ClaimClass,
    /// Explicit evidence regime.
    pub evidence_regime: EvidenceRegime,
    /// Mandatory empirical-wall disclosure note.
    pub empirical_wall_note: String,
}

/// Evaluate multi-stress emitter wear-out lifetime at `(junction_temp_k,
/// peak_current_a, peak_optical_power_w, emitter_area_m2, mission_hours)`.
pub fn evaluate_emitter_reliability(
    spec: &EmitterAgingSpec,
    junction_temp_k: f64,
    peak_current_a: f64,
    peak_optical_power_w: f64,
    emitter_area_m2: f64,
    mission_hours: f64,
) -> Result<EmitterReliabilityReport, EmitError> {
    spec.validate()?;
    for (field, value) in [
        ("junction_temp_k", junction_temp_k),
        ("peak_current_a", peak_current_a),
        ("emitter_area_m2", emitter_area_m2),
    ] {
        if !value.is_finite() || value <= 0.0 {
            return Err(EmitError::InvalidParameter { field, value });
        }
    }
    for (field, value) in [
        ("peak_optical_power_w", peak_optical_power_w),
        ("mission_hours", mission_hours),
    ] {
        if !value.is_finite() || value < 0.0 {
            return Err(EmitError::InvalidParameter { field, value });
        }
    }

    let stress_ratio = peak_current_a / spec.ref_peak_current_a;
    let eta = spec
        .wearout_law
        .scale_hours(junction_temp_k, stress_ratio)?;
    let b10_hours = spec
        .wearout_law
        .b_life_hours(0.10, junction_temp_k, stress_ratio)?;
    let b50_hours = spec
        .wearout_law
        .b_life_hours(0.50, junction_temp_k, stress_ratio)?;
    let survival_at_mission =
        spec.wearout_law
            .survival_prob(mission_hours, junction_temp_k, stress_ratio)?;

    // Smooth gradual optical-power retention trajectory calibrated so that
    // t = eta reaches (1 - eol_power_drop_fraction).
    let decay_rate = -det::ln(1.0 - spec.eol_power_drop_fraction);
    let expected_power_retention = if mission_hours == 0.0 {
        1.0
    } else {
        det::exp(-decay_rate * det::pow(mission_hours / eta, spec.wearout_law.beta_shape))
            .clamp(0.0, 1.0)
    };

    let facet_irradiance_w_per_m2 = peak_optical_power_w / emitter_area_m2;
    let cod_status = match spec.empirical_cod_limit_w_per_m2 {
        None => CodWallStatus::UnmodeledNanosecondCod {
            facet_irradiance_w_per_m2,
        },
        Some(limit) if facet_irradiance_w_per_m2 < limit => {
            CodWallStatus::WithinEmpiricalEnvelope {
                facet_irradiance_w_per_m2,
                empirical_limit_w_per_m2: limit,
                margin_ratio: limit / facet_irradiance_w_per_m2.max(1.0e-30),
            }
        }
        Some(limit) => CodWallStatus::AboveEmpiricalEnvelope {
            facet_irradiance_w_per_m2,
            empirical_limit_w_per_m2: limit,
            overload_ratio: facet_irradiance_w_per_m2 / limit,
        },
    };

    Ok(EmitterReliabilityReport {
        junction_temp_k,
        stress_ratio,
        characteristic_life_hours: eta,
        b10_hours,
        b50_hours,
        survival_at_mission,
        expected_power_retention,
        cod_status,
        claim_class: ClaimClass::LongHorizonMeanLoad,
        evidence_regime: EvidenceRegime::NoUsefulBound,
        empirical_wall_note: spec.wearout_law.empirical_wall_note.clone(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn higher_temperature_and_current_stress_accelerate_weibull_wearout() {
        let spec = EmitterAgingSpec::generic_pulsed_diode(8.0);
        let mild =
            evaluate_emitter_reliability(&spec, 298.15, 8.0, 6.0, 2.0e-11, 5_000.0).expect("mild");
        let hot_stressed = evaluate_emitter_reliability(&spec, 348.15, 12.0, 9.0, 2.0e-11, 5_000.0)
            .expect("hot_stressed");

        assert!(hot_stressed.characteristic_life_hours < 0.2 * mild.characteristic_life_hours);
        assert!(hot_stressed.b10_hours < mild.b10_hours);
        assert!(hot_stressed.survival_at_mission < mild.survival_at_mission);
        assert!(hot_stressed.expected_power_retention < mild.expected_power_retention);
        assert!(matches!(
            mild.cod_status,
            CodWallStatus::UnmodeledNanosecondCod { .. }
        ));
    }

    #[test]
    fn cod_empirical_wall_flags_within_and_above_bench_envelope() {
        let mut spec = EmitterAgingSpec::generic_pulsed_diode(8.0);
        spec.empirical_cod_limit_w_per_m2 = Some(4.0e11); // 40 MW/cm^2 bench envelope

        let ok_rep =
            evaluate_emitter_reliability(&spec, 300.0, 6.0, 5.0, 2.0e-11, 1_000.0).expect("ok");
        assert!(matches!(
            ok_rep.cod_status,
            CodWallStatus::WithinEmpiricalEnvelope { margin_ratio, .. } if margin_ratio > 1.5
        ));

        let bad_rep =
            evaluate_emitter_reliability(&spec, 300.0, 14.0, 12.0, 2.0e-11, 1_000.0).expect("bad");
        assert!(matches!(
            bad_rep.cod_status,
            CodWallStatus::AboveEmpiricalEnvelope { overload_ratio, .. } if overload_ratio >= 1.5
        ));
    }
}
