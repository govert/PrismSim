//! Slice 3 `prism safety` CLI subcommand — runs the `fs-phs` passive RLC pulser
//! -> electro-thermal/chirp laser diode -> multi-stress Weibull/Arrhenius
//! degradation & COD empirical-wall check -> advisory IEC 60825-1:2014 &
//! IEC 60079-28 (`op is`) single-fault safety matrix.

use prism_emit::degradation::{CodWallStatus, EmitterAgingSpec, evaluate_emitter_reliability};
use prism_emit::pulser::{LaserDiodeSpec, PulserCircuitSpec, simulate_emitted_pulse};
use prism_emit::safety::{ExTempClass, SafetyEmitterProfile, evaluate_safety_fault_matrix};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum DiodeChoice {
    Red658,
    Nir905,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct SafetyOptions {
    pub(crate) diode: DiodeChoice,
    pub(crate) v_charge_v: f64,
    pub(crate) prf_hz: f64,
    pub(crate) temp_c: f64,
    pub(crate) mission_hours: f64,
    pub(crate) cw_fault_mw: f64,
    pub(crate) ex_class: ExTempClass,
}

impl Default for SafetyOptions {
    fn default() -> Self {
        Self {
            diode: DiodeChoice::Red658,
            v_charge_v: 14.0,
            prf_hz: 25_000.0,
            temp_c: 25.0,
            mission_hours: 5_000.0,
            cw_fault_mw: 12.0,
            ex_class: ExTempClass::T6,
        }
    }
}

pub(crate) fn parse_safety_options(args: &[String]) -> Result<SafetyOptions, String> {
    let mut opts = SafetyOptions::default();
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        let next = |idx: usize| -> Result<&str, String> {
            args.get(idx + 1)
                .map(String::as_str)
                .ok_or_else(|| format!("missing value for {flag}"))
        };
        match flag {
            "--diode" => {
                opts.diode = match next(i)? {
                    "658nm" => DiodeChoice::Red658,
                    "905nm" => DiodeChoice::Nir905,
                    other => return Err(format!("invalid --diode {other:?} (use 658nm|905nm)")),
                };
                i += 2;
            }
            "--v-charge" => {
                opts.v_charge_v = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --v-charge value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--prf-hz" => {
                opts.prf_hz = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --prf-hz value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--temp-c" => {
                opts.temp_c = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --temp-c value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--mission-hours" => {
                opts.mission_hours = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --mission-hours value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--cw-fault-mw" => {
                opts.cw_fault_mw = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --cw-fault-mw value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--ex-class" => {
                opts.ex_class = match next(i)? {
                    "t4" | "T4" => ExTempClass::T4,
                    "t6" | "T6" => ExTempClass::T6,
                    other => return Err(format!("invalid --ex-class {other:?} (use t4|t6)")),
                };
                i += 2;
            }
            other => return Err(format!("unknown safety option {other:?}")),
        }
    }
    Ok(opts)
}

fn format_cod_status(status: CodWallStatus) -> String {
    match status {
        CodWallStatus::WithinEmpiricalEnvelope {
            facet_irradiance_w_per_m2,
            empirical_limit_w_per_m2,
            margin_ratio,
        } => format!(
            "{{\"status\": \"within-empirical-envelope\", \"facet_irradiance_w_m2\": {facet_irradiance_w_per_m2:.4e}, \
             \"empirical_limit_w_m2\": {empirical_limit_w_per_m2:.4e}, \"margin_ratio\": {margin_ratio:.3}}}"
        ),
        CodWallStatus::AboveEmpiricalEnvelope {
            facet_irradiance_w_per_m2,
            empirical_limit_w_per_m2,
            overload_ratio,
        } => format!(
            "{{\"status\": \"above-empirical-envelope\", \"facet_irradiance_w_m2\": {facet_irradiance_w_per_m2:.4e}, \
             \"empirical_limit_w_m2\": {empirical_limit_w_per_m2:.4e}, \"overload_ratio\": {overload_ratio:.3}}}"
        ),
        CodWallStatus::UnmodeledNanosecondCod {
            facet_irradiance_w_per_m2,
        } => format!(
            "{{\"status\": \"unmodeled-nanosecond-cod-empirical-wall\", \
             \"facet_irradiance_w_m2\": {facet_irradiance_w_per_m2:.4e}}}"
        ),
    }
}

pub(crate) fn run_slice3_safety_json(opts: &SafetyOptions) -> Result<String, String> {
    let (diode, v_f) = match opts.diode {
        DiodeChoice::Red658 => (LaserDiodeSpec::red_658nm_generic(), 2.2),
        DiodeChoice::Nir905 => (LaserDiodeSpec::nir_905nm_generic(), 1.8),
    };
    let pulser = PulserCircuitSpec {
        storage_capacitance_f: 0.6e-9,
        loop_inductance_h: 1.5e-9,
        loop_resistance_ohm: 2.2,
        charge_voltage_v: opts.v_charge_v,
        diode_forward_drop_v: v_f,
        dt_s: 0.05e-9,
        step_count: 400,
    };

    let pulse = simulate_emitted_pulse(&pulser, &diode, opts.temp_c + 273.15, opts.prf_hz, 0.0)
        .map_err(|e| e.to_string())?;
    let aging_spec = EmitterAgingSpec::generic_pulsed_diode(pulse.peak_current_a.max(1.0));
    let rel = evaluate_emitter_reliability(
        &aging_spec,
        pulse.junction_temp_k,
        pulse.peak_current_a,
        pulse.peak_optical_power_w,
        diode.emitter_area_m2,
        opts.mission_hours,
    )
    .map_err(|e| e.to_string())?;

    let safety_profile = SafetyEmitterProfile {
        wavelength_m: pulse.line_spectrum.effective_center_m(),
        pulse_energy_j: pulse.pulse_energy_j,
        pulse_duration_s: pulse.optical_fwhm_s.max(1.0e-10),
        prf_hz: opts.prf_hz,
        source_angular_subtense_rad: 6.0e-3,
        exit_beam_radius_m: 2.0e-3,
        beam_divergence_half_rad: 0.035,
        cw_fault_power_w: opts.cw_fault_mw * 1.0e-3,
        ex_temp_class: opts.ex_class,
    };
    let matrix = evaluate_safety_fault_matrix(&safety_profile).map_err(|e| e.to_string())?;

    let fault_rows: Vec<String> = matrix
        .outcomes
        .iter()
        .map(|o| {
            format!(
                "    {{\"case\": \"{}\", \"pupil_fraction\": {:.4}, \"iec60825_margin\": {:.4}, \
                 \"iec60079_margin\": {:.4}}}",
                o.case.code(),
                o.pupil_collection_fraction,
                o.iec60825_governing_margin,
                o.iec60079_governing_margin
            )
        })
        .collect();

    Ok(format!(
        "{{\n  \"schema\": \"prismsim.slice3.safety.v1\",\n  \
         \"claim_class\": \"{}\",\n  \
         \"evidence_regime\": \"{}\",\n  \
         \"no_claim\": \"{}\",\n  \
         \"emitted_center_wavelength_nm\": {:.3},\n  \
         \"junction_temp_c\": {:.2},\n  \
         \"peak_current_a\": {:.3},\n  \
         \"peak_optical_power_w\": {:.3},\n  \
         \"pulse_energy_nj\": {:.4},\n  \
         \"optical_fwhm_ns\": {:.3},\n  \
         \"phs_max_balance_residual_j\": {:.3e},\n  \
         \"phs_max_supply_defect_j\": {:.3e},\n  \
         \"weibull_b10_hours\": {:.1},\n  \
         \"weibull_survival_at_mission\": {:.5},\n  \
         \"expected_power_retention\": {:.5},\n  \
         \"cod_empirical_wall\": {},\n  \
         \"worst_iec60825_case\": \"{}\",\n  \
         \"worst_iec60825_margin\": {:.4},\n  \
         \"worst_iec60079_case\": \"{}\",\n  \
         \"worst_iec60079_margin\": {:.4},\n  \
         \"fault_matrix\": [\n{}\n  ]\n}}",
        matrix.claim_class.code(),
        matrix.evidence_regime.code(),
        matrix.no_claim,
        pulse.line_spectrum.effective_center_m() * 1.0e9,
        pulse.junction_temp_k - 273.15,
        pulse.peak_current_a,
        pulse.peak_optical_power_w,
        pulse.pulse_energy_j * 1.0e9,
        pulse.optical_fwhm_s * 1.0e9,
        pulse.max_phs_balance_residual_j,
        pulse.max_phs_supply_defect_j,
        rel.b10_hours,
        rel.survival_at_mission,
        rel.expected_power_retention,
        format_cod_status(rel.cod_status),
        matrix.worst_iec60825_case.code(),
        matrix.worst_iec60825_margin,
        matrix.worst_iec60079_case.code(),
        matrix.worst_iec60079_margin,
        fault_rows.join(",\n"),
    ))
}
