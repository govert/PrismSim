//! `prism` — L6 CLI driver for PrismSim.
//!
//! Slice 1 commands:
//! - `prism run`: runs the deterministic photon-to-accumulator spine.
//! - `prism rtl-vectors`: emits quarantined `ADPT-2026-07` RTL test vectors.
//! - `prism version` / `prism --help`: prints version and usage information.

mod upstream_bridge;

use prism_acq::{AdcSpec, AfeSpec, accumulate_stationary, build_rtl_vector_set, digitize_current};
use prism_optics::{SingleScatterSpec, simulate_single_scatter_return};
use prism_photodet::{DetectorSpec, simulate_expected_current};
use std::process::ExitCode;

fn default_slice1_specs() -> (SingleScatterSpec, DetectorSpec, AfeSpec, AdcSpec, u32) {
    let optics = SingleScatterSpec {
        pulse_energy_j: 1.0e-7,
        pulse_fwhm_s: 4.0e-9,
        wavelength_m: 905.0e-9,
        target_range_m: 15.0,
        target_reflectance: 0.5,
        rx_aperture_area_m2: 1.0e-4,
        optical_transmittance: 0.8,
        t0_s: 0.0,
        dt_s: 1.0e-9,
        bin_count: 200,
    };
    let detector = DetectorSpec {
        pde: 0.15,
        microcell_count: 1024,
        dark_count_rate_hz: 1.0e5,
        single_cell_charge_c: 1.602_176_634e-13,
    };
    let afe = AfeSpec {
        transimpedance_ohm: 5_000.0,
        offset_v: 0.0,
    };
    let adc = AdcSpec {
        bits: 8,
        full_scale_v: 1.0,
    };
    (optics, detector, afe, adc, 16)
}

fn run_slice1_spine_json() -> Result<String, String> {
    let (optics, detector, afe, adc, shots) = default_slice1_specs();
    let irradiance = simulate_single_scatter_return(&optics).map_err(|e| e.to_string())?;
    let current = simulate_expected_current(&irradiance, &detector).map_err(|e| e.to_string())?;
    let quantized = digitize_current(&current.current_a, &afe, &adc).map_err(|e| e.to_string())?;
    let accumulated = accumulate_stationary(&quantized, shots).map_err(|e| e.to_string())?;

    let (peak_bin, peak_accum) = accumulated
        .bins
        .iter()
        .copied()
        .enumerate()
        .max_by_key(|&(_, v)| v)
        .unwrap_or((0, 0));

    let claim_class = upstream_bridge::slice1_claim_class_code();
    let evidence_regime = upstream_bridge::slice1_evidence_regime_code();
    Ok(format!(
        "{{\n  \"schema\": \"prismsim.slice1.run.v1\",\n  \"claim_class\": \"{claim_class}\",\n  \
         \"evidence_regime\": \"{evidence_regime}\",\n  \
         \"no_claim\": \"Slice 1 scaffold: clear-air unity-overlap single-scatter + linear \
         detector + ideal ADC; no calibration, safety certification, or blind validation claim.\",\n  \
         \"bins\": {},\n  \"shots\": {},\n  \"total_received_energy_j\": {:.6e},\n  \
         \"total_mean_photons\": {:.6},\n  \"total_mean_avalanches\": {:.6},\n  \
         \"clip_low_count\": {},\n  \"clip_high_count\": {},\n  \"peak_bin\": {},\n  \
         \"peak_accum_code\": {}\n}}",
        irradiance.len(),
        accumulated.shots,
        irradiance.total_energy().value(),
        irradiance.total_mean_photons().0,
        current.total_avalanches().0,
        quantized.clip_low_count,
        quantized.clip_high_count,
        peak_bin,
        peak_accum,
    ))
}

fn run_rtl_vectors_json() -> Result<String, String> {
    let (optics, detector, afe, adc, shots) = default_slice1_specs();
    let irradiance = simulate_single_scatter_return(&optics).map_err(|e| e.to_string())?;
    let current = simulate_expected_current(&irradiance, &detector).map_err(|e| e.to_string())?;
    let quantized = digitize_current(&current.current_a, &afe, &adc).map_err(|e| e.to_string())?;
    let accumulated = accumulate_stationary(&quantized, shots).map_err(|e| e.to_string())?;
    let vectors = build_rtl_vector_set(&quantized, &accumulated);

    let active_vectors: Vec<String> = vectors
        .iter()
        .filter(|v| v.adc_code != 0 || v.expected_accum != 0)
        .take(16)
        .map(|v| {
            format!(
                "    {{\"bin\": {}, \"adc_code\": {}, \"expected_accum\": {}}}",
                v.bin_index, v.adc_code, v.expected_accum
            )
        })
        .collect();

    Ok(format!(
        "{{\n  \"schema\": \"prismsim.rtl-vectors.v1\",\n  \"quarantine\": \"ADPT-2026-07\",\n  \
         \"claim_class\": \"{}\",\n  \"evidence_regime\": \"{}\",\n  \
         \"no_claim\": \"Quarantined file-artifact test vectors only; \
         external HDL comparison required out-of-process.\",\n  \"shots\": {},\n  \
         \"total_bins\": {},\n  \"nonzero_preview\": [\n{}\n  ]\n}}",
        upstream_bridge::slice1_claim_class_code(),
        upstream_bridge::slice1_evidence_regime_code(),
        shots,
        vectors.len(),
        active_vectors.join(",\n"),
    ))
}

fn print_help() {
    println!(
        "prism {} — PrismSim active optical sensor simulation CLI\n\n\
         USAGE:\n  prism <COMMAND>\n\n\
         COMMANDS:\n  \
         run          Run the Slice 1 deterministic photon-to-accumulator spine\n  \
         rtl-vectors  Emit quarantined ADPT-2026-07 RTL verification vectors\n  \
         version      Print PrismSim crate versions\n  \
         help         Show this help message",
        env!("CARGO_PKG_VERSION")
    );
}

fn main() -> ExitCode {
    let mut args = std::env::args().skip(1);
    let Some(cmd) = args.next() else {
        print_help();
        return ExitCode::SUCCESS;
    };

    match cmd.as_str() {
        "run" => match run_slice1_spine_json() {
            Ok(json) => {
                println!("{json}");
                ExitCode::SUCCESS
            }
            Err(err) => {
                eprintln!("prism run failed: {err}");
                ExitCode::FAILURE
            }
        },
        "rtl-vectors" => match run_rtl_vectors_json() {
            Ok(json) => {
                println!("{json}");
                ExitCode::SUCCESS
            }
            Err(err) => {
                eprintln!("prism rtl-vectors failed: {err}");
                ExitCode::FAILURE
            }
        },
        "version" | "--version" | "-V" => {
            println!(
                "prism-cli {} (core={}, optics={}, photodet={}, acq={})",
                env!("CARGO_PKG_VERSION"),
                prism_core::VERSION,
                prism_optics::VERSION,
                prism_photodet::VERSION,
                prism_acq::VERSION,
            );
            ExitCode::SUCCESS
        }
        "help" | "--help" | "-h" => {
            print_help();
            ExitCode::SUCCESS
        }
        other => {
            eprintln!("unknown command: {other:?}\nRun `prism --help` for usage.");
            ExitCode::from(2)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slice1_spine_is_deterministic_and_honest() {
        let a = run_slice1_spine_json().expect("run a");
        let b = run_slice1_spine_json().expect("run b");
        assert_eq!(a, b);
        assert!(a.contains("\"claim_class\": \"conserved-quantity\""));
        assert!(a.contains("\"evidence_regime\": \"no-useful-bound\""));
        assert!(a.contains("\"no_claim\""));
    }

    #[test]
    fn rtl_vectors_are_deterministic_and_quarantined() {
        let a = run_rtl_vectors_json().expect("rtl a");
        let b = run_rtl_vectors_json().expect("rtl b");
        assert_eq!(a, b);
        assert!(a.contains("\"quarantine\": \"ADPT-2026-07\""));
    }
}
