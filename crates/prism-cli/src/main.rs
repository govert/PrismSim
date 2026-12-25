//! `prism` — L6 CLI driver for PrismSim.
//!
//! Slice 1 & 2 commands:
//! - `prism run [OPTIONS]`: executes the full deterministic photon-to-accumulator
//!   spine (`prism-optics` -> `prism-core` -> `prism-photodet` Campbell/FFT-CF +
//!   optional event-MC audit -> `prism-acq` wideband AFE + imperfect ADC +
//!   dual-bank Vernier accumulator).
//! - `prism optics [OPTIONS]`: executes the Slice 2 real-glass sequential optics,
//!   3D non-axisymmetric overlap `O(R)`, `fs-asbuilt` alignment, filter OOB NIR
//!   leakage, Airy Fresnel, and frozen diffuser speckle audit.
//! - `prism rtl-vectors [OPTIONS]`: emits quarantined `ADPT-2026-07` dual-bank
//!   Vernier RTL verification vectors.
//! - `prism version` / `prism --help`: prints version and usage information.

mod optics_cmd;
mod safety_cmd;
mod transport_cmd;
mod twin_cmd;
mod upstream_bridge;
mod validation_cmd;

use prism_acq::{
    AdcImperfectionSpec, AdcSpec, BankSelect, DualBankAccumulator, VernierSpec, WidebandAfeSpec,
    digitize_voltage, process_wideband_afe, synthesize_vernier_superframe,
};
use prism_core::SPEED_OF_LIGHT_M_S;
use prism_optics::{ActiveLidarScene, PulseShape, STANDARD_AIR_GROUP_INDEX, ThinLensHead};
use prism_photodet::{
    EventMcConfig, SipmSpec, campbell_cumulants, gaussian_impulse_kernel, invert_bin_fft_cf,
    primary_photoelectrons_per_bin, run_event_mc_audit,
};
use std::process::ExitCode;

#[derive(Debug, Clone, Copy)]
struct RunOptions {
    range_m: f64,
    reflectance: f64,
    dust_kappa: f64,
    v_bias_v: f64,
    temp_c: f64,
    pairs: u32,
    bins: u32,
    mc_audit_shots: u32,
}

impl Default for RunOptions {
    fn default() -> Self {
        Self {
            range_m: 25.0,
            reflectance: 0.20,
            dust_kappa: 0.0,
            v_bias_v: 27.5,
            temp_c: 25.0,
            pairs: 4,
            bins: 2048,
            mc_audit_shots: 0,
        }
    }
}

fn parse_run_options(args: &[String]) -> Result<RunOptions, String> {
    let mut opts = RunOptions::default();
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        let next = |idx: usize| -> Result<&str, String> {
            args.get(idx + 1)
                .map(String::as_str)
                .ok_or_else(|| format!("missing value for {flag}"))
        };
        match flag {
            "--range-m" => {
                opts.range_m = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --range-m value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--reflectance" => {
                opts.reflectance = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --reflectance value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--dust-kappa" => {
                opts.dust_kappa = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --dust-kappa value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--v-bias" => {
                opts.v_bias_v = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --v-bias value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--temp-c" => {
                opts.temp_c = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --temp-c value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--pairs" => {
                opts.pairs = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --pairs value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--bins" => {
                opts.bins = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --bins value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--mc-audit" => {
                opts.mc_audit_shots = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --mc-audit value {:?}", args[i + 1]))?;
                i += 2;
            }
            other => return Err(format!("unknown option {other:?}")),
        }
    }
    if opts.pairs == 0 {
        return Err("--pairs must be >= 1".into());
    }
    Ok(opts)
}

fn default_specs(
    opts: &RunOptions,
) -> (
    VernierSpec,
    ActiveLidarScene,
    SipmSpec,
    WidebandAfeSpec,
    AdcImperfectionSpec,
) {
    let vernier = VernierSpec {
        adc_clock_hz: 80_000_000.0,
        shots_per_superframe: 63,
        bins_per_superframe: opts.bins,
    };
    let dt_s = vernier.equivalent_dt_s();

    let head = ThinLensHead {
        focal_length_m: 0.050,
        rx_aperture_diameter_m: 0.022,
        central_obscuration_diameter_m: 0.003,
        field_stop_diameter_m: 200.0e-6,
        encircled_energy: 0.90,
        optical_transmittance: 0.65,
    };
    let scene = ActiveLidarScene {
        head,
        pulse_energy_j: 0.6e-9,
        pulse_shape: PulseShape::Emg {
            sigma_s: 0.7e-9,
            tail_tau_s: 0.4e-9,
        },
        wavelength_m: 658.0e-9,
        air_group_index: STANDARD_AIR_GROUP_INDEX,
        target_range_m: opts.range_m,
        target_reflectance: opts.reflectance,
        dust_extinction_m_inv: opts.dust_kappa,
        dust_lidar_ratio_sr: 30.0,
        overlap_start_range_m: 1.0,
        t0_tap_fraction: 3.1e-8,
        t0_tap_delay_s: 2.0e-9,
        ambient_radiance_w_sr_m2: 0.5,
        bg_oob_mult: 1.2,
        t0_s: 0.0,
        dt_s,
        bin_count: opts.bins as usize,
    };
    let sipm = SipmSpec {
        microcell_count: 5676,
        v_br_ref_v: 24.5,
        v_br_temp_coeff_v_per_k: 0.0215,
        ref_temp_k: 298.15,
        v_bias_v: opts.v_bias_v,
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
    };
    let afe = WidebandAfeSpec {
        transimpedance_ohm: 1_500.0,
        attenuator_db: 0.0,
        low_cutoff_hz: 2.0e6,
        high_cutoff_hz: 300.0e6,
        limiter_clamp_v: 1.2,
        overdrive_threshold_v: 0.9,
        overdrive_recovery_tau_s: 65.0e-9,
        overdrive_tail_fraction: 0.2,
        output_noise_rms_v: 0.0,
        offset_v: 0.0,
    };
    let adc = AdcImperfectionSpec {
        adc: AdcSpec {
            bits: 8,
            full_scale_v: 0.512,
        },
        aperture_jitter_rms_s: 0.0,
        inl_bow_lsb: 0.25,
        offset_lsb: 0.0,
    };
    (vernier, scene, sipm, afe, adc)
}

#[allow(clippy::too_many_arguments)]
fn format_mc_audit_json(
    primary_pe: &[f64],
    kernel: &[f64],
    peak_k: usize,
    target_peak_bin: usize,
    sipm: &SipmSpec,
    dt_s: f64,
    crosstalk_lambda: f64,
    full_scale_v: f64,
    cf_clipped_mean_v: f64,
    shots: u32,
) -> Result<String, String> {
    if shots == 0 {
        return Ok("null".into());
    }
    let mc = run_event_mc_audit(
        primary_pe,
        kernel,
        peak_k,
        &EventMcConfig {
            microcell_count: sipm.microcell_count,
            dt_s,
            cell_recovery_tau_s: sipm.cell_recovery_tau_s,
            crosstalk_lambda,
            afterpulse_prob: 0.0,
            afterpulse_tau_s: sipm.afterpulse_tau_s,
            noise_sigma_v: 0.15e-3,
            rail_clip_v: Some(full_scale_v),
            shots,
            seed: 2026_1224,
        },
    )
    .map_err(|e| e.to_string())?;
    let rel_diff = (mc.mean_v[target_peak_bin] - cf_clipped_mean_v).abs()
        / cf_clipped_mean_v.abs().max(1.0e-12);
    Ok(format!(
        "{{\"shots\": {}, \"mc_peak_mean_v\": {:.6e}, \"fft_cf_clipped_mean_v\": {:.6e}, \
         \"rel_diff\": {:.6}}}",
        mc.shots, mc.mean_v[target_peak_bin], cf_clipped_mean_v, rel_diff
    ))
}

fn accumulate_vernier_pairs(
    vernier: VernierSpec,
    codes: &[prism_core::AdcCodes],
    pairs: u32,
    clip_per_sf: u32,
) -> Result<prism_acq::DualBankSnapshot, String> {
    let mut acc = DualBankAccumulator::new(vernier).map_err(|e| e.to_string())?;
    for pair in 0..pairs {
        let slip_a = (pair * 7) % vernier.shots_per_superframe;
        let slip_b = (pair * 7 + 3) % vernier.shots_per_superframe;
        let sf_a =
            synthesize_vernier_superframe(&vernier, codes, slip_a).map_err(|e| e.to_string())?;
        let sf_b =
            synthesize_vernier_superframe(&vernier, codes, slip_b).map_err(|e| e.to_string())?;
        acc.ingest_superframe(&sf_a, BankSelect::BankA, slip_a, clip_per_sf)
            .map_err(|e| e.to_string())?;
        acc.ingest_superframe(&sf_b, BankSelect::BankB, slip_b, clip_per_sf)
            .map_err(|e| e.to_string())?;
    }
    acc.atomic_pair_snapshot().map_err(|e| e.to_string())
}

struct RunSummary {
    range_m: f64,
    est_range_m: f64,
    eq_rate_hz: f64,
    bins: u32,
    pair_count: u32,
    target_energy_j: f64,
    v_ov_effective_v: f64,
    anode_droop_v: f64,
    pde: f64,
    target_peak_bin: usize,
    campbell_peak_mean_v: f64,
    cf_clipped_mean_v: f64,
    cf_clip_high_prob: f64,
    afe_overdrive_samples: usize,
    adc_clip_low: usize,
    adc_clip_high: usize,
    accum_peak_bin: usize,
    accum_peak_code: i64,
    bank_ab_max_abs_diff: i64,
    mc_audit_json: String,
}

impl RunSummary {
    fn to_json(&self) -> String {
        format!(
            "{{\n  \"schema\": \"prismsim.slice1.run.v2\",\n  \
             \"claim_class\": \"{}\",\n  \
             \"evidence_regime\": \"{}\",\n  \
             \"no_claim\": \"Slice 1 thin-lens single-scatter + SiPM Campbell/FFT-CF + wideband AFE/ADC/Vernier; \
             no bench calibration, laser-safety certification, or blind-validation claim.\",\n  \
             \"target_range_m\": {:.3},\n  \
             \"estimated_range_m\": {:.4},\n  \
             \"equivalent_sample_rate_hz\": {:.1},\n  \
             \"bins\": {},\n  \
             \"superframe_pairs\": {},\n  \
             \"target_energy_j\": {:.6e},\n  \
             \"sipm_v_ov_effective_v\": {:.4},\n  \
             \"sipm_anode_droop_v\": {:.6},\n  \
             \"sipm_pde\": {:.5},\n  \
             \"campbell_peak_bin\": {},\n  \
             \"campbell_peak_mean_v\": {:.6e},\n  \
             \"fft_cf_peak_clipped_mean_v\": {:.6e},\n  \
             \"fft_cf_peak_clip_high_prob\": {:.6},\n  \
             \"afe_overdrive_samples\": {},\n  \
             \"adc_clip_low\": {},\n  \
             \"adc_clip_high\": {},\n  \
             \"vernier_peak_bin\": {},\n  \
             \"vernier_bank_a_peak\": {},\n  \
             \"bank_ab_max_abs_diff\": {},\n  \
             \"mc_audit\": {}\n}}",
            upstream_bridge::slice1_claim_class_code(),
            upstream_bridge::slice1_evidence_regime_code(),
            self.range_m,
            self.est_range_m,
            self.eq_rate_hz,
            self.bins,
            self.pair_count,
            self.target_energy_j,
            self.v_ov_effective_v,
            self.anode_droop_v,
            self.pde,
            self.target_peak_bin,
            self.campbell_peak_mean_v,
            self.cf_clipped_mean_v,
            self.cf_clip_high_prob,
            self.afe_overdrive_samples,
            self.adc_clip_low,
            self.adc_clip_high,
            self.accum_peak_bin,
            self.accum_peak_code,
            self.bank_ab_max_abs_diff,
            self.mc_audit_json,
        )
    }
}

fn run_slice1_spine_json(opts: &RunOptions) -> Result<String, String> {
    let (vernier, scene, sipm, afe, adc) = default_specs(opts);
    vernier.validate().map_err(|e| e.to_string())?;
    let dt_s = vernier.equivalent_dt_s();

    let irradiance = scene.simulate().map_err(|e| e.to_string())?;
    let bg_w = scene
        .head
        .ambient_background_power_w(scene.ambient_radiance_w_sr_m2, scene.bg_oob_mult);
    let bg_photon_rate_hz = bg_w / irradiance.photon_energy().value();

    let op = sipm
        .solve_operating_point(opts.temp_c + 273.15, bg_photon_rate_hz)
        .map_err(|e| e.to_string())?;
    let primary_pe = primary_photoelectrons_per_bin(&irradiance, &op);
    let kernel = gaussian_impulse_kernel(op.v_1pe_v, sipm.fast_pulse_fwhm_s, dt_s)
        .map_err(|e| e.to_string())?;
    let peak_k = kernel.len() / 2;
    let camp = campbell_cumulants(&primary_pe, &kernel, peak_k, op.crosstalk_lambda, 0.15e-3)
        .map_err(|e| e.to_string())?;

    let search_start = 40.min(camp.mean_v.len().saturating_sub(1));
    let (target_peak_bin, _) = camp
        .mean_v
        .iter()
        .enumerate()
        .skip(search_start)
        .max_by(|(_, a), (_, b)| a.total_cmp(b))
        .unwrap_or((0, &0.0));

    let cf_dist = invert_bin_fft_cf(
        &primary_pe,
        &kernel,
        peak_k,
        target_peak_bin,
        op.crosstalk_lambda,
        0.15e-3,
        512,
    )
    .map_err(|e| e.to_string())?;
    let cf_clipped = cf_dist.clipped_moments(-adc.adc.full_scale_v, adc.adc.full_scale_v);
    let mc_audit_json = format_mc_audit_json(
        &primary_pe,
        &kernel,
        peak_k,
        target_peak_bin,
        &sipm,
        dt_s,
        op.crosstalk_lambda,
        adc.adc.full_scale_v,
        cf_clipped.mean_v,
        opts.mc_audit_shots,
    )?;

    let current_a: Vec<f64> = camp.mean_v.iter().map(|&v| v / 50.0).collect();
    let afe_out = process_wideband_afe(&current_a, dt_s, &afe, None).map_err(|e| e.to_string())?;
    let quantized =
        digitize_voltage(&afe_out.voltage_v, dt_s, &adc, None).map_err(|e| e.to_string())?;
    let clip_per_sf = (quantized.clip_low_count + quantized.clip_high_count) as u32;
    let snap = accumulate_vernier_pairs(vernier, &quantized.codes, opts.pairs, clip_per_sf)?;
    let sup = snap.supervision_summary();

    let (accum_peak_bin, accum_peak_code) = snap
        .bank_a
        .iter()
        .copied()
        .enumerate()
        .skip(search_start)
        .max_by_key(|&(_, v)| v)
        .unwrap_or((0, 0));
    let est_range_m =
        ((accum_peak_bin as f64) + 0.5) * dt_s * SPEED_OF_LIGHT_M_S / (2.0 * scene.air_group_index);

    Ok(RunSummary {
        range_m: opts.range_m,
        est_range_m,
        eq_rate_hz: vernier.equivalent_sample_rate_hz(),
        bins: opts.bins,
        pair_count: snap.pair_count,
        target_energy_j: scene.analytic_target_energy_j(),
        v_ov_effective_v: op.v_ov_effective_v,
        anode_droop_v: op.anode_droop_v,
        pde: op.pde,
        target_peak_bin,
        campbell_peak_mean_v: camp.mean_v[target_peak_bin],
        cf_clipped_mean_v: cf_clipped.mean_v,
        cf_clip_high_prob: cf_clipped.clip_high_prob,
        afe_overdrive_samples: afe_out.overdrive_sample_count,
        adc_clip_low: quantized.clip_low_count,
        adc_clip_high: quantized.clip_high_count,
        accum_peak_bin,
        accum_peak_code,
        bank_ab_max_abs_diff: sup.bank_ab_max_abs_diff,
        mc_audit_json,
    }
    .to_json())
}

fn run_rtl_vectors_json(args: &[String]) -> Result<String, String> {
    let mut opts = parse_run_options(args)?;
    if !args.iter().any(|a| a == "--bins") {
        opts.bins = 256;
    }
    let (vernier, scene, sipm, afe, adc) = default_specs(&opts);
    vernier.validate().map_err(|e| e.to_string())?;
    let dt_s = vernier.equivalent_dt_s();

    let irradiance = scene.simulate().map_err(|e| e.to_string())?;
    let op = sipm
        .solve_operating_point(opts.temp_c + 273.15, 0.0)
        .map_err(|e| e.to_string())?;
    let primary_pe = primary_photoelectrons_per_bin(&irradiance, &op);
    let kernel = gaussian_impulse_kernel(op.v_1pe_v, sipm.fast_pulse_fwhm_s, dt_s)
        .map_err(|e| e.to_string())?;
    let camp = campbell_cumulants(
        &primary_pe,
        &kernel,
        kernel.len() / 2,
        op.crosstalk_lambda,
        0.0,
    )
    .map_err(|e| e.to_string())?;
    let current_a: Vec<f64> = camp.mean_v.iter().map(|&v| v / 50.0).collect();
    let afe_out = process_wideband_afe(&current_a, dt_s, &afe, None).map_err(|e| e.to_string())?;
    let quantized =
        digitize_voltage(&afe_out.voltage_v, dt_s, &adc, None).map_err(|e| e.to_string())?;

    let mut acc = DualBankAccumulator::new(vernier).map_err(|e| e.to_string())?;
    let clip_per_sf = (quantized.clip_low_count + quantized.clip_high_count) as u32;
    let first_slip = 5u32;
    let first_sf = synthesize_vernier_superframe(&vernier, &quantized.codes, first_slip)
        .map_err(|e| e.to_string())?;
    for pair in 0..opts.pairs {
        let slip_a = (first_slip + pair * 3) % vernier.shots_per_superframe;
        let slip_b = (first_slip + pair * 3 + 1) % vernier.shots_per_superframe;
        let sf_a = synthesize_vernier_superframe(&vernier, &quantized.codes, slip_a)
            .map_err(|e| e.to_string())?;
        let sf_b = synthesize_vernier_superframe(&vernier, &quantized.codes, slip_b)
            .map_err(|e| e.to_string())?;
        acc.ingest_superframe(&sf_a, BankSelect::BankA, slip_a, clip_per_sf)
            .map_err(|e| e.to_string())?;
        acc.ingest_superframe(&sf_b, BankSelect::BankB, slip_b, clip_per_sf)
            .map_err(|e| e.to_string())?;
    }
    let snap = acc.atomic_pair_snapshot().map_err(|e| e.to_string())?;

    let preview: Vec<String> = first_sf
        .iter()
        .enumerate()
        .take(16)
        .map(|(sample_idx, code)| {
            let bin = vernier.sample_to_bin(sample_idx as u32, first_slip);
            format!(
                "    {{\"sample_idx\": {sample_idx}, \"phase_slip\": {first_slip}, \"mapped_bin\": {bin}, \
                 \"adc_code\": {}, \"bank_a\": {}, \"bank_b\": {}}}",
                code.0, snap.bank_a[bin], snap.bank_b[bin]
            )
        })
        .collect();

    Ok(format!(
        "{{\n  \"schema\": \"prismsim.rtl-vectors.v2\",\n  \
         \"quarantine\": \"ADPT-2026-07\",\n  \
         \"claim_class\": \"{}\",\n  \
         \"evidence_regime\": \"{}\",\n  \
         \"no_claim\": \"Quarantined file-artifact dual-bank Vernier vectors only; \
         external HDL comparison required out-of-process.\",\n  \
         \"shots_per_superframe\": {},\n  \
         \"bins_per_superframe\": {},\n  \
         \"pair_count\": {},\n  \
         \"clip_max\": {},\n  \
         \"vectors_preview\": [\n{}\n  ]\n}}",
        upstream_bridge::slice1_claim_class_code(),
        upstream_bridge::slice1_evidence_regime_code(),
        vernier.shots_per_superframe,
        vernier.bins_per_superframe,
        snap.pair_count,
        snap.clip_max,
        preview.join(",\n"),
    ))
}

fn print_help() {
    println!(
        "prism {} — PrismSim active optical sensor simulation CLI\n\n\
         USAGE:\n  prism <COMMAND> [OPTIONS]\n\n\
         COMMANDS:\n  \
         run              Run the Slice 1 deterministic photon-to-accumulator spine\n  \
         optics           Run the Slice 2 real-glass overlap, as-built, filter OOB & speckle audit\n  \
         safety           Run the Slice 3 fs-phs pulser, emitter aging & advisory IEC safety matrix\n  \
         transport        Run the Slice 4 granular BRDF, Mie-audited dust, StrayLedger & MC falsifier\n  \
         sensitivity      Run Slice 5 Owen-scrambled Sobol QMC sensitivity & SVD identifiability\n  \
         next-experiment  Run Slice 5 Value-of-Information bench experiment ranker\n  \
         toleralloc       Run Slice 5 fs-toleralloc + fs-fab GD&T tolerance allocation\n  \
         trade-space      Run Slice 5 Quality-TMC-Reliability CVaR Pareto trade-space\n  \
         monitor          Run Slice 5 fs-eproc 3-channel Mondrian lot-drift monitor\n  \
         blind-score      Run Slice 6 custody-sealed KO discrepancy, stratified coverage & Bernoulli CS\n  \
         verify-package   Build & independently re-verify a BLAKE3 EvidencePackage via zero-solver fs-checker\n  \
         rtl-vectors      Emit quarantined ADPT-2026-07 dual-bank Vernier RTL vectors\n  \
         version          Print PrismSim crate versions\n  \
         help             Show this help message\n\n\
         VALIDATION (SLICE 6) OPTIONS:\n  \
         blind-score [--confounded] [--miscalibrated-stratum]\n  \
         verify-package [--tamper]\n\n\
         TWIN (SLICE 5) OPTIONS:\n  \
         sensitivity --samples <usize>                   QMC Sobol base samples (default 512)\n  \
         next-experiment --samples <usize>               QMC Sobol base samples (default 512)\n  \
         toleralloc --k-sigma <f64>                      Tolerance-to-sigma factor (default 3.0)\n  \
         trade-space --lots <usize> --units-per-lot <n>  Population size (default 24 x 16)\n  \
         monitor --samples <usize>                       Stream observations per lot (default 60)\n\n\
         TRANSPORT OPTIONS:\n  \
         --material <grain|coal|wet-ore>  Granular surface preset (default coal)\n  \
         --range-m <f64>                  Target range in metres (default 30.0)\n  \
         --incidence-deg <f64>            Surface slope incidence angle deg (default 35.0)\n  \
         --curtain-kappa <f64>            1-5 m dust curtain extinction 1/m (default 0.06)\n  \
         --window-tau <f64>               Protective window fouling optical depth (default 0.10)\n  \
         --mc-packets <usize>             Control-variate MC photon packets (default 2000)\n\n\
         SAFETY OPTIONS:\n  \
         --diode <658nm|905nm>     Generic diode preset (default 658nm)\n  \
         --v-charge <f64>          Pulser capacitor charge voltage V (default 14.0)\n  \
         --prf-hz <f64>            Pulse repetition frequency Hz (default 25000.0)\n  \
         --temp-c <f64>            Ambient temperature °C (default 25.0)\n  \
         --mission-hours <f64>     Mission lifetime evaluation hours (default 5000.0)\n  \
         --cw-fault-mw <f64>       Stuck-on CW single-fault clamp mW (default 12.0)\n  \
         --ex-class <t4|t6>        IEC 60079-28 op-is temperature class (default t6)\n\n\
         OPTICS OPTIONS:\n  \
         --lens <achromat|zeonex>  Optical prescription (default achromat)\n  \
         --stop <circular|keyhole> Field stop geometry (default keyhole)\n  \
         --temp-c <f64>            Optics temperature °C (default 20.0)\n  \
         --baseline-mm <f64>       Biaxial TX-RX baseline mm; 0 = coaxial (default 25.0)\n  \
         --filter-nir-od <f64>     Filter NIR blocking OD >= 900 nm (default 0.7)\n  \
         --zero-order <f64>        Diffuser zero-order spike fraction in [0, 1) (default 0.08)\n\n\
         RUN OPTIONS:\n  \
         --range-m <f64>       Target range in metres (default 25.0)\n  \
         --reflectance <f64>   Lambertian target albedo in [0, 1] (default 0.20)\n  \
         --dust-kappa <f64>    Homogeneous dust extinction 1/m (default 0.0)\n  \
         --v-bias <f64>        SiPM reverse bias voltage V (default 27.5)\n  \
         --temp-c <f64>        Operating temperature °C (default 25.0)\n  \
         --pairs <u32>         Dual-bank superframe pairs (default 4)\n  \
         --bins <u32>          Vernier bins per superframe (default 2048; 256 for rtl-vectors)\n  \
         --mc-audit <u32>      Run independent [F] per-cell event-MC auditor for N shots (default 0)",
        env!("CARGO_PKG_VERSION")
    );
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(cmd) = args.first().map(String::as_str) else {
        print_help();
        return ExitCode::SUCCESS;
    };

    match cmd {
        "run" => run_json_subcommand(
            "run",
            parse_run_options(&args[1..]).and_then(|o| run_slice1_spine_json(&o)),
        ),
        "optics" => run_json_subcommand(
            "optics",
            optics_cmd::parse_optics_options(&args[1..])
                .and_then(|o| optics_cmd::run_slice2_optics_json(&o)),
        ),
        "safety" => run_json_subcommand(
            "safety",
            safety_cmd::parse_safety_options(&args[1..])
                .and_then(|o| safety_cmd::run_slice3_safety_json(&o)),
        ),
        "transport" => run_json_subcommand(
            "transport",
            transport_cmd::parse_transport_options(&args[1..])
                .and_then(|o| transport_cmd::run_slice4_transport_json(&o)),
        ),
        "sensitivity" => {
            run_json_subcommand("sensitivity", twin_cmd::run_sensitivity_json(&args[1..]))
        }
        "next-experiment" => run_json_subcommand(
            "next-experiment",
            twin_cmd::run_next_experiment_json(&args[1..]),
        ),
        "toleralloc" => {
            run_json_subcommand("toleralloc", twin_cmd::run_toleralloc_json(&args[1..]))
        }
        "trade-space" => {
            run_json_subcommand("trade-space", twin_cmd::run_trade_space_json(&args[1..]))
        }
        "monitor" => run_json_subcommand("monitor", twin_cmd::run_monitor_json(&args[1..])),
        "blind-score" => run_json_subcommand(
            "blind-score",
            validation_cmd::run_blind_score_json(&args[1..]),
        ),
        "verify-package" => run_json_subcommand(
            "verify-package",
            validation_cmd::run_verify_package_json(&args[1..]),
        ),
        "rtl-vectors" => run_json_subcommand("rtl-vectors", run_rtl_vectors_json(&args[1..])),
        "version" | "--version" | "-V" => {
            println!(
                "prism-cli {} (core={}, emit={}, optics={}, photodet={}, acq={}, twin={})",
                env!("CARGO_PKG_VERSION"),
                prism_core::VERSION,
                prism_emit::VERSION,
                prism_optics::VERSION,
                prism_photodet::VERSION,
                prism_acq::VERSION,
                prism_twin::VERSION,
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

fn run_json_subcommand(name: &str, result: Result<String, String>) -> ExitCode {
    match result {
        Ok(json) => {
            println!("{json}");
            ExitCode::SUCCESS
        }
        Err(err) => {
            eprintln!("prism {name} failed: {err}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slice1_spine_is_deterministic_recovers_range_and_agrees_with_mc_auditor() {
        let opts = RunOptions {
            range_m: 25.0,
            reflectance: 0.25,
            dust_kappa: 0.0,
            v_bias_v: 27.5,
            temp_c: 25.0,
            pairs: 4,
            bins: 2048,
            mc_audit_shots: 500,
        };
        let a = run_slice1_spine_json(&opts).expect("run a");
        let b = run_slice1_spine_json(&opts).expect("run b");
        assert_eq!(a, b);
        assert!(a.contains("\"claim_class\": \"conserved-quantity\""));
        assert!(a.contains("\"evidence_regime\": \"no-useful-bound\""));
        assert!(a.contains("\"no_claim\""));
        assert!(a.contains("\"bank_ab_max_abs_diff\": 0"));

        // Parse estimated_range_m from JSON and verify recovery within ~0.35 m (EMG tail + AFE group delay)
        let est_line = a
            .lines()
            .find(|l| l.contains("\"estimated_range_m\""))
            .expect("estimated_range_m line");
        let val_str = est_line
            .split(':')
            .nth(1)
            .expect("value")
            .trim()
            .trim_end_matches(',');
        let est_m: f64 = val_str.parse().expect("f64");
        assert!(
            (est_m - 25.0).abs() < 0.35,
            "estimated range {est_m} drifted too far from 25.0 m"
        );
    }

    #[test]
    fn rtl_vectors_are_deterministic_and_quarantined() {
        let a = run_rtl_vectors_json(&[]).expect("rtl a");
        let b = run_rtl_vectors_json(&[]).expect("rtl b");
        assert_eq!(a, b);
        assert!(a.contains("\"quarantine\": \"ADPT-2026-07\""));
        assert!(a.contains("\"shots_per_superframe\": 63"));
    }

    #[test]
    fn slice2_optics_command_is_deterministic_and_reports_all_subsystems() {
        let opts = optics_cmd::OpticsOptions::default();
        let a = optics_cmd::run_slice2_optics_json(&opts).expect("optics a");
        let b = optics_cmd::run_slice2_optics_json(&opts).expect("optics b");
        assert_eq!(a, b);
        assert!(a.contains("\"schema\": \"prismsim.slice2.optics.v1\""));
        assert!(a.contains("\"asbuilt_2d_r8_well_posed\": true"));
        assert!(a.contains("\"asbuilt_keyhole_within_clearance\": false"));
        assert!(a.contains("\"asbuilt_circular_within_clearance\": true"));
        assert!(a.contains("\"no_claim\""));
    }

    #[test]
    fn slice3_safety_command_is_deterministic_and_cross_crate_thermal_ablation_is_causal() {
        let opts = safety_cmd::SafetyOptions::default();
        let a = safety_cmd::run_slice3_safety_json(&opts).expect("safety a");
        let b = safety_cmd::run_slice3_safety_json(&opts).expect("safety b");
        assert_eq!(a, b);
        assert!(a.contains("\"schema\": \"prismsim.slice3.safety.v1\""));
        assert!(a.contains("\"evidence_regime\": \"no-useful-bound\""));
        assert!(a.contains("unmodeled-nanosecond-cod-empirical-wall"));
        assert!(a.contains("\"no_claim\""));

        // Causal cross-crate electro-thermal ablation: heating emitter + optics + SiPM
        // from 20 C to 65 C red-shifts the 658 nm diode line across a narrow 10 nm
        // bandpass filter (prism-emit -> prism-optics) AND shifts SiPM V_br(T) reducing
        // overvoltage & PDE (prism-photodet).
        let pulser = prism_emit::pulser::PulserCircuitSpec {
            storage_capacitance_f: 0.6e-9,
            loop_inductance_h: 1.5e-9,
            loop_resistance_ohm: 2.2,
            charge_voltage_v: 14.0,
            diode_forward_drop_v: 2.2,
            dt_s: 0.05e-9,
            step_count: 400,
        };
        let diode = prism_emit::pulser::LaserDiodeSpec::red_658nm_generic();
        let cold_pulse =
            prism_emit::pulser::simulate_emitted_pulse(&pulser, &diode, 293.15, 25_000.0, 0.0)
                .expect("cold pulse");
        let hot_pulse =
            prism_emit::pulser::simulate_emitted_pulse(&pulser, &diode, 338.15, 25_000.0, 0.0)
                .expect("hot pulse");

        let filter = prism_optics::filter::BandpassFilterCard {
            center_wavelength_m: 658.0e-9,
            fwhm_m: 10.0e-9,
            peak_transmittance: 0.88,
            effective_index: 1.95,
            super_gaussian_order: 2.5,
            blocking_od_vis: 4.0,
            blocking_od_nir: 4.0,
            blocking_cutoff_m: 900.0e-9,
        };
        let t_cold = filter.transmittance(cold_pulse.line_spectrum.effective_center_m(), 0.0);
        let t_hot = filter.transmittance(hot_pulse.line_spectrum.effective_center_m(), 0.0);
        assert!(
            t_hot < 0.25 * t_cold,
            "expected thermal diode red-shift to detune 10 nm bandpass filter: t_cold={t_cold:.4}, t_hot={t_hot:.4}"
        );

        let (_, _, sipm, _, _) = default_specs(&RunOptions::default());
        let op_cold = sipm.solve_operating_point(293.15, 0.0).expect("sipm cold");
        let op_hot = sipm.solve_operating_point(338.15, 0.0).expect("sipm hot");
        assert!(op_hot.v_ov_effective_v < op_cold.v_ov_effective_v);
        assert!(op_hot.pde < op_cold.pde);
    }

    #[test]
    fn slice4_transport_command_is_deterministic_and_reports_error_budget_pie() {
        let opts = transport_cmd::TransportOptions::default();
        let a = transport_cmd::run_slice4_transport_json(&opts).expect("transport a");
        let b = transport_cmd::run_slice4_transport_json(&opts).expect("transport b");
        assert_eq!(a, b);
        assert!(a.contains("\"schema\": \"prismsim.slice4.transport.v1\""));
        assert!(a.contains("\"error_budget_pie\""));
        assert!(a.contains("\"stray_dominant_channel\": \"window-glare\""));
        assert!(a.contains("\"no_claim\""));
    }

    #[test]
    fn slice5_twin_commands_are_deterministic_and_report_expected_verdicts() {
        let sens_a = twin_cmd::run_sensitivity_json(&[]).expect("sensitivity a");
        let sens_b = twin_cmd::run_sensitivity_json(&[]).expect("sensitivity b");
        assert_eq!(sens_a, sens_b);
        assert!(sens_a.contains("\"schema\": \"prismsim.slice5.sensitivity.v1\""));
        assert!(sens_a.contains("\"numerical_rank\": 1"));
        assert!(sens_a.contains("\"numerical_rank\": 5"));
        assert!(sens_a.contains("\"no_claim\""));

        let next_exp = twin_cmd::run_next_experiment_json(&[]).expect("next-experiment");
        assert!(next_exp.contains("\"schema\": \"prismsim.slice5.next_experiment.v1\""));
        assert!(next_exp.contains("\"recommended_next\""));

        let tol = twin_cmd::run_toleralloc_json(&[]).expect("toleralloc");
        assert!(tol.contains("\"schema\": \"prismsim.slice5.toleralloc.v1\""));
        assert!(tol.contains("\"robustness_confirmed\": true"));
        assert!(tol.contains("\"action\": \"loosen\""));

        let ts = twin_cmd::run_trade_space_json(&[]).expect("trade-space");
        assert!(ts.contains("\"schema\": \"prismsim.slice5.trade_space.v1\""));
        assert!(ts.contains("\"pareto_optimal\": true"));
        assert!(ts.contains("\"pareto_optimal\": false"));

        let mon = twin_cmd::run_monitor_json(&[]).expect("monitor");
        assert!(mon.contains("\"schema\": \"prismsim.slice5.monitor.v1\""));
        assert!(mon.contains("\"status\": \"stable\""));
        assert!(mon.contains("\"status\": \"drift\""));
        assert!(mon.contains("\"has_staleness_receipt\": true"));
    }

    #[test]
    fn slice6_blind_score_and_verify_package_are_deterministic_and_fail_closed_on_defects() {
        let bs_a = validation_cmd::run_blind_score_json(&[]).expect("blind-score a");
        let bs_b = validation_cmd::run_blind_score_json(&[]).expect("blind-score b");
        assert_eq!(bs_a, bs_b);
        assert!(bs_a.contains("\"schema\": \"prismsim.slice6.blind_score.v1\""));
        assert!(bs_a.contains("\"overall_validation_passed\": true"));
        assert!(bs_a.contains("\"overall_verdict\": \"calibrated\""));

        let conf = validation_cmd::run_blind_score_json(&["--confounded".into()])
            .expect("confounded blind-score");
        assert!(conf.contains("\"identifiability\": \"confounded\""));
        assert!(conf.contains("\"overall_validation_passed\": false"));

        let miscal = validation_cmd::run_blind_score_json(&["--miscalibrated-stratum".into()])
            .expect("miscalibrated blind-score");
        assert!(miscal.contains("\"overall_verdict\": \"miscalibrated\""));
        assert!(miscal.contains("\"demotion_triggered\": true"));
        assert!(miscal.contains("\"wet-ore-20m\""));

        let vp_a = validation_cmd::run_verify_package_json(&[]).expect("verify-package a");
        let vp_b = validation_cmd::run_verify_package_json(&[]).expect("verify-package b");
        assert_eq!(vp_a, vp_b);
        assert!(vp_a.contains("\"schema\": \"prismsim.slice6.verify_package.v1\""));
        assert!(vp_a.contains("\"verdict\": \"pass\""));
        assert!(vp_a.contains("\"decision_hash_valid\": true"));
    }
}
