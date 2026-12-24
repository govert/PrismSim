//! Advisory-only IEC 60825-1:2014 (Class 1 retinal hazard) and IEC 60079-28
//! (`op is` explosive-atmosphere optical radiation) single-fault safety margin
//! evaluator.
//!
//! All outputs carry `EvidenceRegime::NoUsefulBound` and an explicit advisory
//! `no_claim` banner: PrismSim never issues regulatory safety certifications.

use crate::EmitError;
use fs_evidence::{ClaimClass, EvidenceRegime};
use fs_math::det;

/// Standard IEC 60825-1:2014 minimum angular subtense `α_min = 1.5 mrad`.
pub const IEC_ALPHA_MIN_RAD: f64 = 1.5e-3;

/// Standard IEC 60825-1:2014 unaided eye pupil diameter `7.0 mm` (Condition 3).
pub const IEC_PUPIL_DIAMETER_M: f64 = 7.0e-3;

/// Standard IEC 60825-1:2014 Condition 3 measurement distance `100 mm`.
pub const IEC_MEASUREMENT_DISTANCE_M: f64 = 0.100;

/// IEC 60079-28 `op is` explosive-atmosphere temperature class.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ExTempClass {
    /// T4 (`<= 135 °C` surface class): `35 mW` continuous optical power ceiling.
    T4,
    /// T6 (`<= 85 °C` surface class): `15 mW` continuous optical power ceiling.
    T6,
}

impl ExTempClass {
    /// Advisory IEC 60079-28 `op is` continuous optical power ceiling in watts.
    #[must_use]
    pub const fn max_average_power_w(self) -> f64 {
        match self {
            Self::T4 => 35.0e-3,
            Self::T6 => 15.0e-3,
        }
    }
}

/// Emitter optical output and fault envelope for advisory safety evaluation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SafetyEmitterProfile {
    /// Emission wavelength in metres (`400 nm ..= 1050 nm` retinal hazard band).
    pub wavelength_m: f64,
    /// Single-pulse emitted optical energy in joules (`> 0`).
    pub pulse_energy_j: f64,
    /// Optical pulse duration FWHM in seconds (`> 0`).
    pub pulse_duration_s: f64,
    /// Nominal pulse repetition frequency in Hz (`> 0`).
    pub prf_hz: f64,
    /// Apparent source angular subtense `α` in radians at 100 mm (`>= 1.5 mrad`).
    pub source_angular_subtense_rad: f64,
    /// Beam `1/e^2` radius at exit aperture in metres (`> 0`).
    pub exit_beam_radius_m: f64,
    /// Far-field `1/e^2` half-angle beam divergence in radians (`>= 0`).
    pub beam_divergence_half_rad: f64,
    /// Single-fault stuck-on CW optical power in watts (`> 0`, e.g. hardware-limited clamp).
    pub cw_fault_power_w: f64,
    /// IEC 60079-28 target temperature class (`T4` or `T6`).
    pub ex_temp_class: ExTempClass,
}

impl SafetyEmitterProfile {
    /// Validate safety profile inputs.
    pub fn validate(&self) -> Result<(), EmitError> {
        if !self.wavelength_m.is_finite()
            || self.wavelength_m < 400.0e-9
            || self.wavelength_m > 1050.0e-9
        {
            return Err(EmitError::InvalidParameter {
                field: "wavelength_m",
                value: self.wavelength_m,
            });
        }
        for (field, value) in [
            ("pulse_energy_j", self.pulse_energy_j),
            ("pulse_duration_s", self.pulse_duration_s),
            ("prf_hz", self.prf_hz),
            (
                "source_angular_subtense_rad",
                self.source_angular_subtense_rad,
            ),
            ("exit_beam_radius_m", self.exit_beam_radius_m),
            ("cw_fault_power_w", self.cw_fault_power_w),
        ] {
            if !value.is_finite() || value <= 0.0 {
                return Err(EmitError::InvalidParameter { field, value });
            }
        }
        if !self.beam_divergence_half_rad.is_finite() || self.beam_divergence_half_rad < 0.0 {
            return Err(EmitError::InvalidParameter {
                field: "beam_divergence_half_rad",
                value: self.beam_divergence_half_rad,
            });
        }
        Ok(())
    }
}

/// IEC 60825-1:2014 wavelength correction factor `C_4` over `400–1050 nm`.
#[must_use]
pub fn iec_c4(wavelength_m: f64) -> f64 {
    let wl_nm = wavelength_m * 1.0e9;
    if wl_nm <= 700.0 {
        1.0
    } else {
        det::pow(10.0, 0.002 * (wl_nm - 700.0))
    }
}

/// IEC 60825-1:2014 extended-source maximum angular subtense `α_max(t)` in radians.
#[must_use]
pub fn iec_alpha_max_rad(duration_s: f64) -> f64 {
    if duration_s <= 625.0e-6 {
        5.0e-3
    } else if duration_s <= 0.25 {
        0.2 * det::sqrt(duration_s)
    } else {
        0.100
    }
}

/// IEC 60825-1:2014 extended-source factor `C_6(α, t)`.
#[must_use]
pub fn iec_c6(alpha_rad: f64, duration_s: f64) -> f64 {
    let alpha_eff = alpha_rad.clamp(IEC_ALPHA_MIN_RAD, iec_alpha_max_rad(duration_s));
    alpha_eff / IEC_ALPHA_MIN_RAD
}

/// IEC 60825-1:2014 thermal integration duration `T_2(α)` in seconds (`10..=100 s`).
#[must_use]
pub fn iec_t2_s(alpha_rad: f64) -> f64 {
    if alpha_rad <= IEC_ALPHA_MIN_RAD {
        10.0
    } else if alpha_rad >= 0.100 {
        100.0
    } else {
        10.0 * det::pow(
            10.0,
            (alpha_rad - IEC_ALPHA_MIN_RAD) / (0.100 - IEC_ALPHA_MIN_RAD),
        )
    }
}

/// Fraction of a centered Gaussian beam collected by a `7 mm` eye pupil at
/// `distance_m` (`1 - exp(-2 * r_pupil^2 / w(z)^2)`).
#[must_use]
pub fn pupil_collection_fraction(
    exit_beam_radius_m: f64,
    divergence_half_rad: f64,
    distance_m: f64,
) -> f64 {
    let w_z = det::hypot(exit_beam_radius_m, divergence_half_rad * distance_m);
    let r_p = 0.5 * IEC_PUPIL_DIAMETER_M;
    (-det::expm1(-2.0 * (r_p * r_p) / (w_z * w_z))).clamp(0.0, 1.0)
}

/// Single-fault operating scenario evaluated in the advisory safety matrix.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SafetyFaultCase {
    /// Normal intended operating point.
    NominalOperation,
    /// Timing/clock fault doubling the pulse repetition frequency (`2× PRF`).
    PrfDoubledClockFault,
    /// Diffuser/homogenizer detachment collapsing apparent source to point-source `α_min`.
    DiffuserDetachedPointSource,
    /// Open-loop APC/current-drive surge increasing single-pulse energy by `1.5×`.
    ApcOvercurrentFault,
    /// Stuck-on continuous-wave driver failure at `cw_fault_power_w`.
    StuckOnCwDriverFault,
}

impl SafetyFaultCase {
    /// Stable machine-readable fault identifier.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::NominalOperation => "nominal",
            Self::PrfDoubledClockFault => "prf-doubled-clock-fault",
            Self::DiffuserDetachedPointSource => "diffuser-detached-point-source",
            Self::ApcOvercurrentFault => "apc-overcurrent-1p5x",
            Self::StuckOnCwDriverFault => "stuck-on-cw-driver-fault",
        }
    }
}

/// Per-fault advisory safety margin assessment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FaultSafetyOutcome {
    /// Evaluated operating or single-fault case.
    pub case: SafetyFaultCase,
    /// Fraction of emitted power collected by a 7 mm pupil at 100 mm.
    pub pupil_collection_fraction: f64,
    /// IEC 60825-1 Class 1 single-pulse energy margin `AEL_sp / E_collected` (`> 1` below AEL).
    pub iec60825_single_pulse_margin: f64,
    /// IEC 60825-1 Class 1 average-power margin `AEL_avg / P_collected` (`> 1` below AEL).
    pub iec60825_avg_power_margin: f64,
    /// IEC 60825-1 Class 1 repetitive-pulse (`C_5`) margin (`> 1` below AEL).
    pub iec60825_repetitive_margin: f64,
    /// Governing (minimum) IEC 60825-1 Class 1 margin for this fault case.
    pub iec60825_governing_margin: f64,
    /// IEC 60079-28 `op is` average-power margin (`P_limit / P_avg`).
    pub iec60079_power_margin: f64,
    /// IEC 60079-28 `op is` continuous irradiance (`5 mW/mm^2`) or short-pulse fluence
    /// (`0.1 mJ/mm^2`) governing margin.
    pub iec60079_irradiance_margin: f64,
    /// Governing (minimum) IEC 60079-28 margin for this fault case.
    pub iec60079_governing_margin: f64,
}

/// Complete advisory IEC 60825-1 & IEC 60079-28 fault-matrix report.
#[derive(Debug, Clone, PartialEq)]
pub struct SafetyFaultMatrixReport {
    /// Per-scenario outcomes (nominal + 4 single-fault cases).
    pub outcomes: Vec<FaultSafetyOutcome>,
    /// Worst-case IEC 60825-1 Class 1 margin across all evaluated cases.
    pub worst_iec60825_margin: f64,
    /// Fault case driving `worst_iec60825_margin`.
    pub worst_iec60825_case: SafetyFaultCase,
    /// Worst-case IEC 60079-28 `op is` margin across all evaluated cases.
    pub worst_iec60079_margin: f64,
    /// Fault case driving `worst_iec60079_margin`.
    pub worst_iec60079_case: SafetyFaultCase,
    /// Explicit evidence claim class.
    pub claim_class: ClaimClass,
    /// Explicit evidence regime (strictly `NoUsefulBound` — advisory only).
    pub evidence_regime: EvidenceRegime,
    /// Mandatory advisory-only no-claim disclosure.
    pub no_claim: &'static str,
}

fn evaluate_single_case(
    profile: &SafetyEmitterProfile,
    case: SafetyFaultCase,
) -> FaultSafetyOutcome {
    let (energy_j, prf_hz, alpha_rad, div_rad, cw_only) = match case {
        SafetyFaultCase::NominalOperation => (
            profile.pulse_energy_j,
            profile.prf_hz,
            profile.source_angular_subtense_rad,
            profile.beam_divergence_half_rad,
            false,
        ),
        SafetyFaultCase::PrfDoubledClockFault => (
            profile.pulse_energy_j,
            2.0 * profile.prf_hz,
            profile.source_angular_subtense_rad,
            profile.beam_divergence_half_rad,
            false,
        ),
        SafetyFaultCase::DiffuserDetachedPointSource => (
            profile.pulse_energy_j,
            profile.prf_hz,
            IEC_ALPHA_MIN_RAD,
            0.5e-3_f64.min(profile.beam_divergence_half_rad),
            false,
        ),
        SafetyFaultCase::ApcOvercurrentFault => (
            1.5 * profile.pulse_energy_j,
            profile.prf_hz,
            profile.source_angular_subtense_rad,
            profile.beam_divergence_half_rad,
            false,
        ),
        SafetyFaultCase::StuckOnCwDriverFault => (
            0.0,
            0.0,
            profile.source_angular_subtense_rad,
            profile.beam_divergence_half_rad,
            true,
        ),
    };

    let c4 = iec_c4(profile.wavelength_m);
    let c6_sp = iec_c6(alpha_rad, profile.pulse_duration_s);
    let t2 = iec_t2_s(alpha_rad);
    let c6_avg = iec_c6(alpha_rad, t2);
    let pupil_frac = pupil_collection_fraction(
        profile.exit_beam_radius_m,
        div_rad,
        IEC_MEASUREMENT_DISTANCE_M,
    );

    // IEC 60825-1:2014 Class 1 AEL (400–1050 nm):
    // - Short single pulse (<= 5 us): 2.0e-7 * C4 * C6 J
    // - Continuous average power over T2: 3.9e-4 * C4 * C6 W
    let ael_sp_j = 2.0e-7 * c4 * c6_sp;
    let ael_avg_w = 3.9e-4 * c4 * c6_avg;

    let avg_power_w = if cw_only {
        profile.cw_fault_power_w
    } else {
        energy_j * prf_hz
    };
    let collected_avg_w = avg_power_w * pupil_frac;
    let iec60825_avg_power_margin = ael_avg_w / collected_avg_w.max(1.0e-30);

    let (iec60825_single_pulse_margin, iec60825_repetitive_margin) = if cw_only {
        (iec60825_avg_power_margin, iec60825_avg_power_margin)
    } else {
        let collected_sp_j = energy_j * pupil_frac;
        let sp_margin = ael_sp_j / collected_sp_j.max(1.0e-30);
        // IEC 60825-1:2014 Ed.3 C5: 1.0 for small sources (alpha <= 5 mrad);
        // max(0.4, N^(-0.25)) for extended sources (alpha > 5 mrad).
        let n_pulses = (prf_hz * t2).max(1.0);
        let c5 = if alpha_rad <= 5.0e-3 {
            1.0
        } else {
            det::pow(n_pulses, -0.25).max(0.4)
        };
        let rep_margin = (ael_sp_j * c5) / collected_sp_j.max(1.0e-30);
        (sp_margin, rep_margin)
    };
    let iec60825_governing_margin = iec60825_single_pulse_margin
        .min(iec60825_avg_power_margin)
        .min(iec60825_repetitive_margin);

    // IEC 60079-28 op is limits:
    // - Continuous power <= 35 mW (T4) / 15 mW (T6)
    // - Continuous irradiance <= 5 mW/mm^2 (5000 W/m^2)
    // - Short-pulse (< 10 us) fluence <= 0.1 mJ/mm^2 (100 J/m^2)
    let beam_area_m2 =
        core::f64::consts::PI * profile.exit_beam_radius_m * profile.exit_beam_radius_m;
    let iec60079_power_margin =
        profile.ex_temp_class.max_average_power_w() / avg_power_w.max(1.0e-30);
    let cont_irrad_margin = 5_000.0 / (avg_power_w / beam_area_m2).max(1.0e-30);
    let iec60079_irradiance_margin = if cw_only {
        cont_irrad_margin
    } else {
        let pulse_fluence_margin = 100.0 / (energy_j / beam_area_m2).max(1.0e-30);
        cont_irrad_margin.min(pulse_fluence_margin)
    };
    let iec60079_governing_margin = iec60079_power_margin.min(iec60079_irradiance_margin);

    FaultSafetyOutcome {
        case,
        pupil_collection_fraction: pupil_frac,
        iec60825_single_pulse_margin,
        iec60825_avg_power_margin,
        iec60825_repetitive_margin,
        iec60825_governing_margin,
        iec60079_power_margin,
        iec60079_irradiance_margin,
        iec60079_governing_margin,
    }
}

/// Run the full advisory IEC 60825-1:2014 & IEC 60079-28 single-fault safety
/// matrix across nominal operation and 4 canonical single-fault modes.
pub fn evaluate_safety_fault_matrix(
    profile: &SafetyEmitterProfile,
) -> Result<SafetyFaultMatrixReport, EmitError> {
    profile.validate()?;
    let cases = [
        SafetyFaultCase::NominalOperation,
        SafetyFaultCase::PrfDoubledClockFault,
        SafetyFaultCase::DiffuserDetachedPointSource,
        SafetyFaultCase::ApcOvercurrentFault,
        SafetyFaultCase::StuckOnCwDriverFault,
    ];
    let outcomes: Vec<FaultSafetyOutcome> = cases
        .iter()
        .map(|&c| evaluate_single_case(profile, c))
        .collect();

    let (worst_iec60825_case, worst_iec60825_margin) = outcomes
        .iter()
        .min_by(|a, b| {
            a.iec60825_governing_margin
                .total_cmp(&b.iec60825_governing_margin)
        })
        .map_or((SafetyFaultCase::NominalOperation, 0.0), |o| {
            (o.case, o.iec60825_governing_margin)
        });
    let (worst_iec60079_case, worst_iec60079_margin) = outcomes
        .iter()
        .min_by(|a, b| {
            a.iec60079_governing_margin
                .total_cmp(&b.iec60079_governing_margin)
        })
        .map_or((SafetyFaultCase::NominalOperation, 0.0), |o| {
            (o.case, o.iec60079_governing_margin)
        });

    Ok(SafetyFaultMatrixReport {
        outcomes,
        worst_iec60825_margin,
        worst_iec60825_case,
        worst_iec60079_margin,
        worst_iec60079_case,
        claim_class: ClaimClass::ShortHorizonReachability,
        evidence_regime: EvidenceRegime::NoUsefulBound,
        no_claim: "Advisory IEC 60825-1:2014 and IEC 60079-28 engineering estimate only; \
                   does NOT constitute regulatory laser-safety or explosive-atmosphere certification.",
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iec_60825_factors_match_standard_published_values() {
        assert!((iec_c4(658.0e-9) - 1.0).abs() < 1.0e-15);
        // At 905 nm: C4 = 10^(0.002 * 205) = 10^0.41 ≈ 2.5703958
        assert!((iec_c4(905.0e-9) - 2.570_395_78).abs() < 1.0e-6);
        assert!((iec_c6(1.5e-3, 1.0e-9) - 1.0).abs() < 1.0e-15);
        // Extended source 15 mrad at t = 10 s -> C6 = 10.0
        assert!((iec_c6(15.0e-3, 10.0) - 10.0).abs() < 1.0e-12);
        assert!((iec_t2_s(1.5e-3) - 10.0).abs() < 1.0e-12);
        assert!((iec_t2_s(0.100) - 100.0).abs() < 1.0e-12);
    }

    #[test]
    fn fault_matrix_exposes_stuck_cw_and_diffuser_detachment_margin_collapse() {
        let profile = SafetyEmitterProfile {
            wavelength_m: 658.0e-9,
            pulse_energy_j: 2.0e-9, // 2 nJ pulse
            pulse_duration_s: 3.0e-9,
            prf_hz: 50_000.0, // 0.1 mW average power (< 0.39 mW Class 1!)
            source_angular_subtense_rad: 8.0e-3,
            exit_beam_radius_m: 2.0e-3,
            beam_divergence_half_rad: 0.04, // diffused cone
            cw_fault_power_w: 25.0e-3,      // 25 mW stuck-on CW fault (> Class 1, > T6 15 mW!)
            ex_temp_class: ExTempClass::T6,
        };
        let matrix = evaluate_safety_fault_matrix(&profile).expect("safety matrix");
        assert_eq!(matrix.outcomes.len(), 5);
        assert_eq!(matrix.evidence_regime, EvidenceRegime::NoUsefulBound);

        let nominal = matrix.outcomes[0];
        let prf_2x = matrix.outcomes[1];
        let no_diff = matrix.outcomes[2];
        let cw_fault = matrix.outcomes[4];

        // Nominal operation has comfortable Class 1 and T6 op-is margins (> 1.0).
        assert!(nominal.iec60825_governing_margin > 3.0);
        assert!(nominal.iec60079_governing_margin > 100.0);

        // Doubling PRF halves average-power margin exactly.
        assert!(
            (prf_2x.iec60825_avg_power_margin * 2.0 - nominal.iec60825_avg_power_margin).abs()
                < 1.0e-9
        );

        // Diffuser detachment collapses angular subtense & pupil dilution.
        assert!(no_diff.iec60825_governing_margin < nominal.iec60825_governing_margin);

        // Stuck-on 25 mW CW fault violates both Class 1 and T6 (15 mW limit)!
        assert!(cw_fault.iec60825_governing_margin < 1.0);
        assert!(cw_fault.iec60079_governing_margin < 1.0);
        assert_eq!(
            matrix.worst_iec60825_case,
            SafetyFaultCase::StuckOnCwDriverFault
        );
        assert_eq!(
            matrix.worst_iec60079_case,
            SafetyFaultCase::StuckOnCwDriverFault
        );
    }
}
