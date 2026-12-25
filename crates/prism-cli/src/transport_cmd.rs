//! Slice 4 `prism transport` CLI subcommand — exercises Hapke granular BRDF +
//! wet-facet GGX + oblique pile broadening, layered `EmpiricalDust` audited
//! against upstream `fs-render` Lorenz–Mie, `WindowFoulingSpec` + `StrayLedger`,
//! and the control-variate multiple-scatter transient MC falsifier.

use prism_optics::dust_stray::{
    DustLayer, LayeredDustProfile, StrayChannelKind, StrayEntry, StrayLedger, WindowFoulingSpec,
    audit_dust_against_upstream_mie,
};
use prism_optics::granular::{HapkeGranularBrdf, oblique_depth_broadening_sigma_s};
use prism_optics::mc_falsifier::{McFalsifierConfig, run_multiple_scatter_falsifier};
use prism_optics::{PulseShape, STANDARD_AIR_GROUP_INDEX};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum MaterialChoice {
    Grain,
    Coal,
    WetOre,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct TransportOptions {
    pub(crate) material: MaterialChoice,
    pub(crate) range_m: f64,
    pub(crate) incidence_deg: f64,
    pub(crate) curtain_kappa: f64,
    pub(crate) window_tau: f64,
    pub(crate) mc_packets: usize,
}

impl Default for TransportOptions {
    fn default() -> Self {
        Self {
            material: MaterialChoice::Coal,
            range_m: 30.0,
            incidence_deg: 35.0,
            curtain_kappa: 0.06,
            window_tau: 0.10,
            mc_packets: 2_000,
        }
    }
}

pub(crate) fn parse_transport_options(args: &[String]) -> Result<TransportOptions, String> {
    let mut opts = TransportOptions::default();
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        let next = |idx: usize| -> Result<&str, String> {
            args.get(idx + 1)
                .map(String::as_str)
                .ok_or_else(|| format!("missing value for {flag}"))
        };
        match flag {
            "--material" => {
                opts.material = match next(i)? {
                    "grain" => MaterialChoice::Grain,
                    "coal" => MaterialChoice::Coal,
                    "wet-ore" => MaterialChoice::WetOre,
                    other => {
                        return Err(format!(
                            "invalid --material {other:?} (use grain|coal|wet-ore)"
                        ));
                    }
                };
                i += 2;
            }
            "--range-m" => {
                opts.range_m = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --range-m value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--incidence-deg" => {
                opts.incidence_deg = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --incidence-deg value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--curtain-kappa" => {
                opts.curtain_kappa = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --curtain-kappa value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--window-tau" => {
                opts.window_tau = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --window-tau value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--mc-packets" => {
                opts.mc_packets = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --mc-packets value {:?}", args[i + 1]))?;
                i += 2;
            }
            other => return Err(format!("unknown transport option {other:?}")),
        }
    }
    Ok(opts)
}

struct TransportReport {
    mat_label: &'static str,
    range_m: f64,
    incidence_deg: f64,
    f_r: f64,
    eq_albedo: f64,
    oblique_sigma_ps: f64,
    dust_tau: f64,
    dust_t2: f64,
    mie_size_param: f64,
    mie_lidar_ratio_sr: f64,
    mie_asymmetry_g: f64,
    window_t2: f64,
    target_e: f64,
    stray_total_e: f64,
    stray_dominant: &'static str,
    signal_to_stray: f64,
    mc: prism_optics::mc_falsifier::McFalsifierReport,
}

impl TransportReport {
    fn to_json(&self) -> String {
        format!(
            "{{\n  \"schema\": \"prismsim.slice4.transport.v1\",\n  \
             \"claim_class\": \"{}\",\n  \
             \"evidence_regime\": \"{}\",\n  \
             \"no_claim\": \"Slice 4 Hapke granular BRDF, Mie-audited layered EmpiricalDust, WindowFouling StrayLedger, \
             and control-variate multiple-scatter MC falsifier; real turbulent silo dust requires bench validation.\",\n  \
             \"material\": \"{}\",\n  \
             \"range_m\": {:.2},\n  \
             \"incidence_deg\": {:.1},\n  \
             \"monostatic_brdf_sr_inv\": {:.5},\n  \
             \"equivalent_lambertian_albedo\": {:.5},\n  \
             \"oblique_depth_sigma_ps\": {:.2},\n  \
             \"dust_one_way_tau\": {:.4},\n  \
             \"dust_two_way_transmission\": {:.5},\n  \
             \"mie_audit_size_parameter\": {:.2},\n  \
             \"mie_audit_lidar_ratio_sr\": {:.2},\n  \
             \"mie_audit_asymmetry_g\": {:.4},\n  \
             \"window_two_way_t\": {:.5},\n  \
             \"target_return_energy_j\": {:.5e},\n  \
             \"stray_total_energy_j\": {:.5e},\n  \
             \"stray_dominant_channel\": \"{}\",\n  \
             \"signal_to_stray_ratio\": {:.4},\n  \
             \"error_budget_pie\": {{\n    \
               \"mc_packets\": {},\n    \
               \"analytic_single_scatter_dust_j\": {:.5e},\n    \
               \"mc_single_scatter_dust_j\": {:.5e},\n    \
               \"mc_multiple_scatter_delta_j\": {:.5e},\n    \
               \"mc_multiple_scatter_se_j\": {:.5e},\n    \
               \"control_variate_total_dust_j\": {:.5e},\n    \
               \"multiple_scatter_share\": {:.4},\n    \
               \"anytime_e_value\": {:.3},\n    \
               \"falsifies_single_scatter\": {}\n  }}\n}}",
            self.mc.claim_class.code(),
            self.mc.evidence_regime.code(),
            self.mat_label,
            self.range_m,
            self.incidence_deg,
            self.f_r,
            self.eq_albedo,
            self.oblique_sigma_ps,
            self.dust_tau,
            self.dust_t2,
            self.mie_size_param,
            self.mie_lidar_ratio_sr,
            self.mie_asymmetry_g,
            self.window_t2,
            self.target_e,
            self.stray_total_e,
            self.stray_dominant,
            self.signal_to_stray,
            self.mc.packet_count,
            self.mc.analytic_single_scatter_j,
            self.mc.mc_single_scatter_j,
            self.mc.mc_multiple_scatter_delta_j,
            self.mc.mc_multiple_scatter_se_j,
            self.mc.control_variate_total_dust_j,
            self.mc.multiple_scatter_share,
            self.mc.anytime_e_value,
            self.mc.falsifies_single_scatter,
        )
    }
}

fn build_window_and_stray(
    window_tau: f64,
    pulse_e: f64,
    target_e_no_window: f64,
) -> Result<(f64, f64, prism_optics::dust_stray::StrayLedgerSummary), String> {
    let win = WindowFoulingSpec {
        window_z_m: 0.025,
        clean_transmittance: 0.985,
        fouling_optical_depth: window_tau,
        glare_coupling_fraction: 1.5e-6,
        clean_reflection_coupling: 1.0e-8,
    };
    win.validate().map_err(|e| e.to_string())?;
    let win_t2 = win.two_way_transmittance();
    let target_e = target_e_no_window * win_t2;

    let mut ledger = StrayLedger::new();
    let shape = PulseShape::Gaussian { fwhm_s: 2.2e-9 };
    ledger
        .record(StrayEntry {
            kind: StrayChannelKind::WindowGlare,
            label: "front window dust glare".to_string(),
            delay_s: win.glare_delay_s(),
            energy_j: win.glare_energy_j(pulse_e),
            pulse_shape: shape,
        })
        .map_err(|e| e.to_string())?;
    ledger
        .record(StrayEntry {
            kind: StrayChannelKind::InternalT0Tap,
            label: "internal t0 tap".to_string(),
            delay_s: 2.0e-9,
            energy_j: 3.1e-8 * pulse_e,
            pulse_shape: shape,
        })
        .map_err(|e| e.to_string())?;
    Ok((win_t2, target_e, ledger.summarize(target_e)))
}

pub(crate) fn run_slice4_transport_json(opts: &TransportOptions) -> Result<String, String> {
    let (mat_label, brdf) = match opts.material {
        MaterialChoice::Grain => ("dry-grain", HapkeGranularBrdf::dry_grain()),
        MaterialChoice::Coal => ("dry-coal", HapkeGranularBrdf::dry_coal()),
        MaterialChoice::WetOre => ("wet-mineral-ore", HapkeGranularBrdf::wet_mineral_ore()),
    };
    let inc_rad = opts.incidence_deg.to_radians();
    let f_r = brdf
        .eval_monostatic_brdf_sr_inv(inc_rad, 0.002)
        .map_err(|e| e.to_string())?;
    let eq_albedo = brdf
        .equivalent_lambertian_albedo(inc_rad, 0.002)
        .map_err(|e| e.to_string())?;
    let spot_diam_m = 0.002 + 2.0 * 0.0005 * opts.range_m;
    let oblique_sigma_ps =
        oblique_depth_broadening_sigma_s(spot_diam_m, inc_rad, STANDARD_AIR_GROUP_INDEX)
            .map_err(|e| e.to_string())?
            * 1.0e12;

    let curtain = DustLayer {
        z_start_m: 1.0,
        z_end_m: 5.0_f64.min(opts.range_m),
        extinction_m_inv: opts.curtain_kappa,
        lidar_ratio_sr: 30.0,
        asymmetry_g: 0.72,
    };
    let mut layers = vec![curtain];
    if opts.range_m > 5.0 {
        layers.push(DustLayer {
            z_start_m: 5.0,
            z_end_m: opts.range_m,
            extinction_m_inv: 0.004,
            lidar_ratio_sr: 25.0,
            asymmetry_g: 0.65,
        });
    }
    let dust = LayeredDustProfile::new(layers).map_err(|e| e.to_string())?;
    let dust_tau = dust.optical_depth_to(opts.range_m);
    let dust_t2 = dust.two_way_transmission(opts.range_m);
    let mie = audit_dust_against_upstream_mie(&curtain, 2.5e-6, 1.53, 0.005, 2600.0, 5.0e-5, 658.0)
        .map_err(|e| e.to_string())?;

    let (pulse_e, a_rx, opt_t) = (1.0e-9, 3.8e-4, 0.68);
    let target_e_no_window =
        pulse_e * opt_t * dust_t2 * f_r * (a_rx / (opts.range_m * opts.range_m));
    let (window_t2, target_e, stray) =
        build_window_and_stray(opts.window_tau, pulse_e, target_e_no_window)?;

    let mc = run_multiple_scatter_falsifier(&McFalsifierConfig {
        dust,
        dust_single_scattering_albedo: 0.88,
        target_range_m: opts.range_m,
        pulse_energy_j: pulse_e,
        rx_aperture_area_m2: a_rx,
        rx_fov_half_angle_rad: 0.008,
        optical_transmittance: opt_t * window_t2,
        overlap_start_range_m: 1.0,
        max_scatter_order: 6,
        packet_count: opts.mc_packets,
        dt_s: 1.0e-9,
        bin_count: 300,
        falsification_tolerance_fraction: 0.15,
        seed: 2026_0410,
    })
    .map_err(|e| e.to_string())?;

    Ok(TransportReport {
        mat_label,
        range_m: opts.range_m,
        incidence_deg: opts.incidence_deg,
        f_r,
        eq_albedo,
        oblique_sigma_ps,
        dust_tau,
        dust_t2,
        mie_size_param: mie.size_parameter,
        mie_lidar_ratio_sr: mie.mie_lidar_ratio_sr,
        mie_asymmetry_g: mie.mie_asymmetry_g,
        window_t2,
        target_e,
        stray_total_e: stray.total_stray_energy_j,
        stray_dominant: stray
            .dominant_channel
            .map_or("none", StrayChannelKind::code),
        signal_to_stray: stray.signal_to_stray_ratio,
        mc,
    }
    .to_json())
}
