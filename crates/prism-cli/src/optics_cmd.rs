//! Slice 2 `prism optics` CLI subcommand — exercises real-glass Sellmeier
//! dispersion, `SequentialLens` 3D overlap `O(R)`, `fs-asbuilt` 2D/3D carrier
//! alignment, filter `T(lambda, theta)` OOB NIR leakage, Airy Fresnel AR, and
//! frozen diffuser speckle microcell saturation.

use crate::upstream_bridge;
use prism_core::spectra::{
    LineSpectrum, SPECTRUM_MAX_M, SPECTRUM_MIN_M, SpectralCurve, blackbody_illuminant,
    uniform_wavelength_grid, warm_white_led,
};
use prism_optics::asbuilt::{
    CarrierAlignmentReport, OptomechPose3dReport, assess_carrier_remount_2d,
    assess_optomech_pose_3d,
};
use prism_optics::filter::{
    BandpassFilterCard, evaluate_filter_oob, invert_tilt_wavelength_m,
    single_layer_fresnel_reflectance,
};
use prism_optics::glass::OpticalGlassSpec;
use prism_optics::sequential_overlap::{
    ApertureObstruction, AstigmaticBeam, FieldStop, OverlapGeometryConfig, OverlapSample,
    SequentialLensPrescription,
};
use prism_optics::speckle::{DiffuserSpeckleSpec, SpeckleCellProfile};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum LensChoice {
    Achromat,
    Zeonex,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum StopChoice {
    Circular,
    Keyhole,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct OpticsOptions {
    pub(crate) lens: LensChoice,
    pub(crate) stop: StopChoice,
    pub(crate) temp_c: f64,
    pub(crate) baseline_mm: f64,
    pub(crate) filter_nir_od: f64,
    pub(crate) zero_order_fraction: f64,
}

impl Default for OpticsOptions {
    fn default() -> Self {
        Self {
            lens: LensChoice::Achromat,
            stop: StopChoice::Keyhole,
            temp_c: 20.0,
            baseline_mm: 25.0,
            filter_nir_od: 0.7,
            zero_order_fraction: 0.08,
        }
    }
}

pub(crate) fn parse_optics_options(args: &[String]) -> Result<OpticsOptions, String> {
    let mut opts = OpticsOptions::default();
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].as_str();
        let next = |idx: usize| -> Result<&str, String> {
            args.get(idx + 1)
                .map(String::as_str)
                .ok_or_else(|| format!("missing value for {flag}"))
        };
        match flag {
            "--lens" => {
                opts.lens = match next(i)? {
                    "achromat" => LensChoice::Achromat,
                    "zeonex" => LensChoice::Zeonex,
                    other => return Err(format!("invalid --lens {other:?} (use achromat|zeonex)")),
                };
                i += 2;
            }
            "--stop" => {
                opts.stop = match next(i)? {
                    "circular" => StopChoice::Circular,
                    "keyhole" => StopChoice::Keyhole,
                    other => {
                        return Err(format!("invalid --stop {other:?} (use circular|keyhole)"));
                    }
                };
                i += 2;
            }
            "--temp-c" => {
                opts.temp_c = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --temp-c value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--baseline-mm" => {
                opts.baseline_mm = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --baseline-mm value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--filter-nir-od" => {
                opts.filter_nir_od = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --filter-nir-od value {:?}", args[i + 1]))?;
                i += 2;
            }
            "--zero-order" => {
                opts.zero_order_fraction = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --zero-order value {:?}", args[i + 1]))?;
                i += 2;
            }
            other => return Err(format!("unknown optics option {other:?}")),
        }
    }
    Ok(opts)
}

fn default_sipm_pde() -> Result<SpectralCurve, String> {
    let wl = vec![
        300e-9, 420e-9, 500e-9, 658e-9, 800e-9, 905e-9, 1000e-9, 1100e-9, 1200e-9,
    ];
    let pde = vec![0.10, 0.45, 0.48, 0.28, 0.14, 0.06, 0.02, 0.003, 0.0];
    SpectralCurve::new(wl, pde).map_err(|e| e.to_string())
}

struct AsBuiltEval {
    remount_keyhole: CarrierAlignmentReport,
    remount_circular: CarrierAlignmentReport,
    pose_3d: OptomechPose3dReport,
}

fn eval_asbuilt(efl_658_m: f64) -> Result<AsBuiltEval, String> {
    let design_2d = [
        [-0.015, -0.010],
        [0.015, -0.010],
        [0.015, 0.010],
        [-0.015, 0.010],
    ];
    let corrs_2d: Vec<_> = design_2d
        .iter()
        .map(|&p| (p, [p[0] + 42.0e-6, p[1] - 27.0e-6]))
        .collect();
    let remount_keyhole =
        assess_carrier_remount_2d(&corrs_2d, [0.0, 0.0], 19.0e-6, 12.0e-6, 10.0e-6)
            .map_err(|e| e.to_string())?;
    let remount_circular =
        assess_carrier_remount_2d(&corrs_2d, [0.0, 0.0], 100.0e-6, 12.0e-6, 10.0e-6)
            .map_err(|e| e.to_string())?;

    let design_3d = [
        [-0.020, -0.020, 0.0],
        [0.020, -0.020, 0.0],
        [0.020, 0.020, 0.0],
        [-0.020, 0.020, 0.0],
        [0.0, 0.0, 0.030],
    ];
    let tilt = 1.5e-3_f64;
    let (st, ct) = (tilt.sin(), tilt.cos());
    let corrs_3d: Vec<_> = design_3d
        .iter()
        .map(|&p| {
            (
                p,
                [
                    ct * p[0] + st * p[2] + 20.0e-6,
                    p[1] - 10.0e-6,
                    -st * p[0] + ct * p[2] + 65.0e-6,
                ],
            )
        })
        .collect();
    let pose_3d = assess_optomech_pose_3d(&corrs_3d, [0.0, 0.0, 0.0], efl_658_m)
        .map_err(|e| e.to_string())?;
    Ok(AsBuiltEval {
        remount_keyhole,
        remount_circular,
        pose_3d,
    })
}

struct FilterEval {
    signal_t: f64,
    halogen_oob_mult: f64,
    halogen_nir_frac: f64,
    white_led_oob_mult: f64,
    wavemeter_nm: f64,
    r_uncoated: f64,
}

fn eval_filter(filter_nir_od: f64, n_658: f64) -> Result<FilterEval, String> {
    let filter = BandpassFilterCard {
        center_wavelength_m: 658.0e-9,
        fwhm_m: 10.0e-9,
        peak_transmittance: 0.88,
        effective_index: 1.95,
        super_gaussian_order: 2.5,
        blocking_od_vis: 4.0,
        blocking_od_nir: filter_nir_od,
        blocking_cutoff_m: 900.0e-9,
    };
    let laser = LineSpectrum {
        center_m: 658.0e-9,
        fwhm_m: 1.5e-9,
        shift_m: 0.0,
    };
    let grid =
        uniform_wavelength_grid(SPECTRUM_MIN_M, SPECTRUM_MAX_M, 901).map_err(|e| e.to_string())?;
    let halogen = blackbody_illuminant(&grid, 2850.0).map_err(|e| e.to_string())?;
    let white_led = warm_white_led(&grid).map_err(|e| e.to_string())?;
    let pde = default_sipm_pde()?;
    let oob_halogen =
        evaluate_filter_oob(&filter, 0.0, &laser, &halogen, &pde).map_err(|e| e.to_string())?;
    let oob_led =
        evaluate_filter_oob(&filter, 0.0, &laser, &white_led, &pde).map_err(|e| e.to_string())?;
    let wavemeter_nm =
        invert_tilt_wavelength_m(0.25, 670.0e-9, 2.0).map_err(|e| e.to_string())? * 1.0e9;
    let r_uncoated = single_layer_fresnel_reflectance(1.0, 1.38, n_658, 0.0, 658.0e-9)
        .map_err(|e| e.to_string())?;
    Ok(FilterEval {
        signal_t: oob_halogen.signal_transmittance,
        halogen_oob_mult: oob_halogen.bg_oob_mult,
        halogen_nir_frac: oob_halogen.nir_leakage_fraction,
        white_led_oob_mult: oob_led.bg_oob_mult,
        wavemeter_nm,
        r_uncoated,
    })
}

fn eval_speckle(
    zero_order_fraction: f64,
) -> Result<(SpeckleCellProfile, SpeckleCellProfile), String> {
    let spec = DiffuserSpeckleSpec {
        wavelength_m: 658.0e-9,
        diffuser_to_detector_m: 0.004,
        illuminated_diameter_m: 0.0002,
        diffuser_half_angle_rad: 0.14,
        zero_order_fraction,
        zero_order_sigma_m: 35.0e-6,
        grid_nx: 32,
        grid_ny: 32,
        cell_pitch_m: 35.0e-6,
        spot_offset_xy_m: [0.0, 0.0],
    };
    let smooth = spec.smooth_reference_profile().map_err(|e| e.to_string())?;
    let speckled = spec
        .sample_microcell_profile(0x5052_4953, 1)
        .map_err(|e| e.to_string())?;
    Ok((smooth, speckled))
}

struct OpticsReport {
    lens_name: String,
    glass_id: String,
    temp_c: f64,
    n_658: f64,
    ng_658: f64,
    efl_658_mm: f64,
    chromatic_shift_mm: f64,
    overlap: Vec<OverlapSample>,
    d99_5m: [f64; 2],
    slot_fresnel: f64,
    asbuilt: AsBuiltEval,
    filter: FilterEval,
    smooth: SpeckleCellProfile,
    speckled: SpeckleCellProfile,
}

impl OpticsReport {
    fn to_json(&self) -> String {
        let overlap_json: Vec<String> = self
            .overlap
            .iter()
            .map(|s| {
                format!(
                    "{{\"range_m\": {:.1}, \"overlap\": {:.4}, \"clear_pupil_fraction\": {:.4}, \"fresnel_t\": {:.4}}}",
                    s.range_m,
                    s.geometric_overlap,
                    s.clear_pupil_fraction,
                    s.mean_fresnel_transmittance
                )
            })
            .collect();
        format!(
            "{{\n  \"schema\": \"prismsim.slice2.optics.v1\",\n  \
             \"claim_class\": \"{}\",\n  \
             \"evidence_regime\": \"{}\",\n  \
             \"no_claim\": \"Slice 2 real-glass sequential optics, fs-asbuilt advisory pose screen, filter OOB leakage, \
             and frozen diffuser speckle; no physical bench calibration or diffuser microstructure certification.\",\n  \
             \"lens\": \"{}\",\n  \
             \"primary_glass\": \"{}\",\n  \
             \"temperature_c\": {:.2},\n  \
             \"phase_index_658nm\": {:.6},\n  \
             \"group_index_658nm\": {:.6},\n  \
             \"efl_658nm_mm\": {:.4},\n  \
             \"chromatic_efl_shift_486_658_mm\": {:.4},\n  \
             \"overlap_curve\": [{}],\n  \
             \"beam_d99_5m_mm\": [{:.3}, {:.3}],\n  \
             \"slot_38um_fresnel_number\": {:.5},\n  \
             \"asbuilt_2d_remount_decenter_um\": {:.2},\n  \
             \"asbuilt_2d_r8_well_posed\": {},\n  \
             \"asbuilt_keyhole_within_clearance\": {},\n  \
             \"asbuilt_circular_within_clearance\": {},\n  \
             \"asbuilt_3d_defocus_um\": {:.2},\n  \
             \"asbuilt_3d_tilt_walk_um\": {:.2},\n  \
             \"filter_signal_t\": {:.4},\n  \
             \"filter_halogen_bg_oob_mult\": {:.4},\n  \
             \"filter_halogen_nir_fraction\": {:.4},\n  \
             \"filter_white_led_bg_oob_mult\": {:.4},\n  \
             \"tilt_wavemeter_0p25rad_nm\": {:.3},\n  \
             \"uncoated_fresnel_reflectance\": {:.5},\n  \
             \"speckle_grain_um\": {:.2},\n  \
             \"speckle_modes_per_cell\": {:.2},\n  \
             \"smooth_n_eff\": {:.1},\n  \
             \"speckled_n_eff\": {:.1},\n  \
             \"speckled_hot_cell_prob_150pe\": {:.4},\n  \
             \"smooth_fired_cells_150pe\": {:.2},\n  \
             \"speckled_fired_cells_150pe\": {:.2}\n}}",
            upstream_bridge::slice1_claim_class_code(),
            upstream_bridge::slice1_evidence_regime_code(),
            self.lens_name,
            self.glass_id,
            self.temp_c,
            self.n_658,
            self.ng_658,
            self.efl_658_mm,
            self.chromatic_shift_mm,
            overlap_json.join(", "),
            self.d99_5m[0] * 1.0e3,
            self.d99_5m[1] * 1.0e3,
            self.slot_fresnel,
            self.asbuilt.remount_keyhole.lateral_decenter_m * 1.0e6,
            self.asbuilt.remount_keyhole.well_posed_r8,
            self.asbuilt.remount_keyhole.within_clearance,
            self.asbuilt.remount_circular.within_clearance,
            self.asbuilt.pose_3d.axial_defocus_m * 1.0e6,
            self.asbuilt.pose_3d.tilt_induced_spot_shift_m * 1.0e6,
            self.filter.signal_t,
            self.filter.halogen_oob_mult,
            self.filter.halogen_nir_frac,
            self.filter.white_led_oob_mult,
            self.filter.wavemeter_nm,
            self.filter.r_uncoated,
            self.speckled.speckle_grain_diameter_m * 1.0e6,
            self.speckled.speckle_modes_per_cell,
            self.smooth.n_eff,
            self.speckled.n_eff,
            self.speckled.brightest_cell_firing_prob(150.0),
            self.smooth.expected_fired_cells(150.0),
            self.speckled.expected_fired_cells(150.0),
        )
    }
}

pub(crate) fn run_slice2_optics_json(opts: &OpticsOptions) -> Result<String, String> {
    let (primary_glass, lens) = match opts.lens {
        LensChoice::Achromat => (
            OpticalGlassSpec::schott_nbk7(),
            SequentialLensPrescription::achromat_doublet_50mm(0.0).map_err(|e| e.to_string())?,
        ),
        LensChoice::Zeonex => (
            OpticalGlassSpec::zeonex_e48r(),
            SequentialLensPrescription::zeonex_asphere_50mm(0.0).map_err(|e| e.to_string())?,
        ),
    };
    let n_658 = primary_glass
        .phase_index_at(658.0, opts.temp_c + 273.15)
        .map_err(|e| e.to_string())?;
    let ng_658 = primary_glass
        .group_index(658.0)
        .map_err(|e| e.to_string())?;
    let (efl_658_m, _) = lens.paraxial_focus_at(658.0).map_err(|e| e.to_string())?;
    let (efl_486_m, _) = lens
        .paraxial_focus_at(486.1327)
        .map_err(|e| e.to_string())?;

    let field_stop = match opts.stop {
        StopChoice::Circular => FieldStop::Circular {
            radius_m: 100.0e-6,
            center_xy_m: [0.0, 0.0],
        },
        StopChoice::Keyhole => FieldStop::Keyhole {
            slot_width_m: 160.0e-6,
            slot_length_m: 1.0e-3,
            center_xy_m: [-0.50e-3, 0.0],
            orientation_rad: 0.0,
            far_end_radius_m: 100.0e-6,
        },
    };
    let obstruction = if opts.baseline_mm.abs() < 1.0e-9 {
        ApertureObstruction::CentralCircle { radius_m: 0.003 }
    } else {
        ApertureObstruction::None
    };
    let overlap_cfg = OverlapGeometryConfig {
        wavelength_nm: 658.0,
        field_stop,
        obstruction,
        tx_origin_xy_m: [opts.baseline_mm * 1.0e-3, 0.0],
        tx_pointing_rad_xy: [0.0, 0.0],
        tx_waist_radius_xy_m: [0.002, 0.002],
        tx_divergence_half_rad_xy: [0.0005, 0.0005],
        stop_grid_n: 15,
        pupil_grid_n: 7,
    };
    let overlap = lens
        .trace_overlap_curve(&overlap_cfg, &[2.5, 5.0, 25.0, 100.0])
        .map_err(|e| e.to_string())?;

    let beam = AstigmaticBeam {
        wavelength_m: 658.0e-9,
        waist_radius_xy_m: [1.0e-3, 1.0e-3],
        waist_z_xy_m: [0.0, 0.0],
        m2_xy: [1.2, 2.4],
    };
    let asbuilt = eval_asbuilt(efl_658_m)?;
    let filter = eval_filter(opts.filter_nir_od, n_658)?;
    let (smooth, speckled) = eval_speckle(opts.zero_order_fraction)?;

    Ok(OpticsReport {
        lens_name: lens.name,
        glass_id: primary_glass.id,
        temp_c: opts.temp_c,
        n_658,
        ng_658,
        efl_658_mm: efl_658_m * 1.0e3,
        chromatic_shift_mm: (efl_658_m - efl_486_m).abs() * 1.0e3,
        overlap,
        d99_5m: beam.d99_full_widths_at_m(5.0),
        slot_fresnel: beam.slot_fresnel_number(38.0e-6, 0.015),
        asbuilt,
        filter,
        smooth,
        speckled,
    }
    .to_json())
}
