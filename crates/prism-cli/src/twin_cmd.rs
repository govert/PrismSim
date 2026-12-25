//! Slice 5 `prism` CLI subcommands driven by L4 `prism-twin` callbacks wired to
//! real L3/L5 physics (`prism-emit`, `prism-optics`, `prism-photodet`):
//! - `prism sensitivity`
//! - `prism next-experiment`
//! - `prism toleralloc`
//! - `prism trade-space`
//! - `prism monitor`

use fs_evidence::{ClaimClass, ColorRank, EvidenceRegime};
use prism_core::imperfection::{ComponentImperfectionCard, ParameterSpread, WeibullArrheniusLaw};
use prism_optics::filter::BandpassFilterCard;
use prism_twin::monitor::{LotMonitor, SegmentVerdict};
use prism_twin::sensitivity::{
    CandidateExperiment, IdentifiabilityReport, ParameterDomain, SobolReport,
    analyze_jacobian_identifiability, compute_jansen_sobol, rank_experiments_voi,
};
use prism_twin::trade_space::{
    ArchitectureCandidate, ToleranceFeatureSpec, TradeSpaceReport, evaluate_trade_space,
    run_tolerance_allocation,
};

fn active_optics_domains() -> Vec<ParameterDomain> {
    vec![
        ParameterDomain {
            name: "diode_lambda_nm".into(),
            nominal: 658.0,
            prior_sigma: 2.0,
            min: 653.0,
            max: 663.0,
        },
        ParameterDomain {
            name: "filter_cwl_nm".into(),
            nominal: 658.0,
            prior_sigma: 1.5,
            min: 654.5,
            max: 661.5,
        },
        ParameterDomain {
            name: "ambient_temp_c".into(),
            nominal: 25.0,
            prior_sigma: 12.0,
            min: 0.0,
            max: 55.0,
        },
        ParameterDomain {
            name: "carrier_decenter_mm".into(),
            nominal: 0.0,
            prior_sigma: 0.04,
            min: -0.10,
            max: 0.10,
        },
        ParameterDomain {
            name: "optics_transmittance".into(),
            nominal: 0.68,
            prior_sigma: 0.04,
            min: 0.58,
            max: 0.78,
        },
    ]
}

/// Real coupled electro-optical throughput model connecting diode thermal
/// red-shift (`+0.25 nm/K`), bandpass filter transmission (`prism-optics`),
/// field-stop decenter coupling, and SiPM overvoltage thermal derating.
fn eval_active_optics_throughput(x: &[f64]) -> f64 {
    let lambda_nm = x[0] + 0.25 * (x[2] - 25.0);
    let filter = BandpassFilterCard {
        center_wavelength_m: x[1] * 1.0e-9,
        fwhm_m: 12.0e-9,
        peak_transmittance: 0.90,
        effective_index: 1.95,
        super_gaussian_order: 2.5,
        blocking_od_vis: 4.0,
        blocking_od_nir: 4.0,
        blocking_cutoff_m: 900.0e-9,
    };
    let t_filter = filter.transmittance(lambda_nm * 1.0e-9, 0.0);
    let stop_coupling = fs_math::det::exp(-(x[3] / 0.11).powi(2));
    // First-order SiPM PDE thermal derating from V_br(T) = +21.5 mV/K at 3 V nominal V_ov.
    let v_ov_eff = (3.0 - 0.0215 * (x[2] - 25.0)).max(0.4);
    let pde_rel = 1.0 - fs_math::det::exp(-v_ov_eff / 2.2);
    t_filter * stop_coupling * pde_rel * x[4]
}

fn parse_usize_flag(args: &[String], flag_name: &str, default: usize) -> Result<usize, String> {
    let mut val = default;
    let mut i = 0;
    while i < args.len() {
        if args[i] == flag_name {
            let raw = args
                .get(i + 1)
                .ok_or_else(|| format!("missing value for {flag_name}"))?;
            val = raw
                .parse()
                .map_err(|_| format!("invalid {flag_name} value {raw:?}"))?;
            i += 2;
        } else {
            return Err(format!("unknown option {:?}", args[i]));
        }
    }
    Ok(val)
}

fn format_sobol_indices_json(sobol: &SobolReport) -> String {
    sobol
        .indices
        .iter()
        .map(|idx| {
            format!(
                "    {{\"name\": {:?}, \"s1\": {:.5}, \"st\": {:.5}, \"interaction\": {:.5}}}",
                idx.name, idx.first_order_s1, idx.total_order_st, idx.interaction_share
            )
        })
        .collect::<Vec<_>>()
        .join(",\n")
}

fn format_ident_json(id: &IdentifiabilityReport) -> String {
    let sv: Vec<String> = id
        .singular_values
        .iter()
        .map(|s| format!("{s:.5e}"))
        .collect();
    let cond = if id.condition_number.is_finite() {
        format!("{:.3}", id.condition_number)
    } else {
        "null".into()
    };
    let weak: Vec<String> = id
        .weakest_direction
        .iter()
        .map(|(n, w)| format!("{{\"name\": {n:?}, \"loading\": {w:.4}}}"))
        .collect();
    format!(
        "{{\"observables\": {}, \"parameters\": {}, \"numerical_rank\": {}, \
         \"condition_number\": {cond}, \"singular_values\": [{}], \"weakest_direction\": [{}]}}",
        id.observable_count,
        id.parameter_count,
        id.numerical_rank,
        sv.join(", "),
        weak.join(", ")
    )
}

/// Run `prism sensitivity [--samples N]`.
pub(crate) fn run_sensitivity_json(args: &[String]) -> Result<String, String> {
    let base_samples = parse_usize_flag(args, "--samples", 512)?;
    let domains = active_optics_domains();
    let sobol = compute_jansen_sobol(&domains, base_samples, 2026_0505, |x| {
        eval_active_optics_throughput(x)
    })
    .map_err(|e| e.to_string())?;

    // End-to-end scalar observable is rank-deficient; bench sensor vector restores full rank.
    let single_obs =
        analyze_jacobian_identifiability(&domains, |x| vec![eval_active_optics_throughput(x)])
            .map_err(|e| e.to_string())?;
    let bench_obs = analyze_jacobian_identifiability(&domains, |x| {
        vec![
            eval_active_optics_throughput(x),
            x[0] + 0.25 * (x[2] - 25.0),
            x[1],
            x[2],
            x[3] * 10.0,
            x[4],
        ]
    })
    .map_err(|e| e.to_string())?;

    Ok(format!(
        "{{\n  \"schema\": \"prismsim.slice5.sensitivity.v1\",\n  \
         \"claim_class\": \"{}\",\n  \
         \"evidence_regime\": \"{}\",\n  \
         \"no_claim\": \"Prior-domain Owen-scrambled Sobol QMC sensitivity & SVD identifiability; \
         reflects modeled parameter priors until anchored by bench experiments.\",\n  \
         \"base_samples\": {},\n  \
         \"total_evaluations\": {},\n  \
         \"output_mean_throughput\": {:.5},\n  \
         \"output_variance\": {:.6e},\n  \
         \"sobol_indices\": [\n{}\n  ],\n  \
         \"identifiability_single_return\": {},\n  \
         \"identifiability_bench_suite\": {}\n}}",
        sobol.claim_class.code(),
        sobol.evidence_regime.code(),
        sobol.base_samples,
        sobol.total_evaluations,
        sobol.output_mean,
        sobol.output_variance,
        format_sobol_indices_json(&sobol),
        format_ident_json(&single_obs),
        format_ident_json(&bench_obs),
    ))
}

/// Run `prism next-experiment [--samples N]`.
pub(crate) fn run_next_experiment_json(args: &[String]) -> Result<String, String> {
    let base_samples = parse_usize_flag(args, "--samples", 512)?;
    let domains = active_optics_domains();
    let sobol = compute_jansen_sobol(&domains, base_samples, 2026_0505, |x| {
        eval_active_optics_throughput(x)
    })
    .map_err(|e| e.to_string())?;

    let candidates = vec![
        CandidateExperiment {
            id: "E1-E6-diode-filter".into(),
            description: "Measure diode lambda(T) + bandpass tilt-wavemeter CWL".into(),
            target_parameters: vec!["diode_lambda_nm".into(), "filter_cwl_nm".into()],
            measurement_precision_fraction: 0.85,
            lab_cost_units: 2.0,
        },
        CandidateExperiment {
            id: "E10-thermal-chamber".into(),
            description: "Sweep operating temperature 0..55 C for diode & SiPM V_br(T)".into(),
            target_parameters: vec!["ambient_temp_c".into()],
            measurement_precision_fraction: 0.90,
            lab_cost_units: 3.5,
        },
        CandidateExperiment {
            id: "E7-carrier-reseat".into(),
            description: "Repeatability remount test for carrier decenter on field stop".into(),
            target_parameters: vec!["carrier_decenter_mm".into()],
            measurement_precision_fraction: 0.80,
            lab_cost_units: 1.5,
        },
        CandidateExperiment {
            id: "E5-optics-transmittance".into(),
            description: "Bench transmission audit of lens & protective window".into(),
            target_parameters: vec!["optics_transmittance".into()],
            measurement_precision_fraction: 0.75,
            lab_cost_units: 2.5,
        },
    ];
    let ranked = rank_experiments_voi(&sobol, &candidates).map_err(|e| e.to_string())?;
    let items: Vec<String> = ranked
        .iter()
        .enumerate()
        .map(|(rank, r)| {
            format!(
                "    {{\"rank\": {}, \"id\": {:?}, \"description\": {:?}, \
                 \"expected_variance_reduction\": {:.5}, \"lab_cost_units\": {:.2}, \
                 \"voi_per_cost\": {:.5}}}",
                rank + 1,
                r.id,
                r.description,
                r.expected_variance_reduction_fraction,
                r.lab_cost_units,
                r.voi_per_cost
            )
        })
        .collect();

    Ok(format!(
        "{{\n  \"schema\": \"prismsim.slice5.next_experiment.v1\",\n  \
         \"claim_class\": \"{}\",\n  \
         \"evidence_regime\": \"{}\",\n  \
         \"no_claim\": \"Advisory Value-of-Information bench planner over modeled priors; \
         update priors with measured data after executing top-ranked test.\",\n  \
         \"recommended_next\": {:?},\n  \
         \"ranked_experiments\": [\n{}\n  ]\n}}",
        sobol.claim_class.code(),
        sobol.evidence_regime.code(),
        ranked[0].id,
        items.join(",\n"),
    ))
}

/// Run `prism toleralloc [--k-sigma F]`.
pub(crate) fn run_toleralloc_json(args: &[String]) -> Result<String, String> {
    let mut k_sigma = 3.0_f64;
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--k-sigma" {
            let raw = args
                .get(i + 1)
                .ok_or_else(|| "missing value for --k-sigma".to_string())?;
            k_sigma = raw
                .parse()
                .map_err(|_| format!("invalid --k-sigma value {raw:?}"))?;
            i += 2;
        } else {
            return Err(format!("unknown option {:?}", args[i]));
        }
    }

    let features = vec![
        ToleranceFeatureSpec {
            name: "carrier_decenter_mm".into(),
            nominal: 0.02,
            baseline_tolerance: 0.04,
            cost_coeff: 2.0,
            min_machinable_tolerance: Some(0.005),
            sensitivity_color: ColorRank::Estimated,
        },
        ToleranceFeatureSpec {
            name: "lens_axial_defocus_mm".into(),
            nominal: 0.05,
            baseline_tolerance: 0.04,
            cost_coeff: 1.5,
            min_machinable_tolerance: Some(0.010),
            sensitivity_color: ColorRank::Estimated,
        },
        ToleranceFeatureSpec {
            name: "window_tilt_mrad".into(),
            nominal: 1.0,
            baseline_tolerance: 0.04,
            cost_coeff: 1.0,
            min_machinable_tolerance: Some(0.010),
            sensitivity_color: ColorRank::Estimated,
        },
    ];

    // Linearized throughput-loss QoI (fraction lost per feature displacement) around nominal.
    let eval_loss = |x: &[f64]| 2.8 * x[0] + 0.45 * x[1] + 0.06 * x[2];
    let baseline_var = (2.8 * 0.04 / k_sigma).powi(2)
        + (0.45 * 0.04 / k_sigma).powi(2)
        + (0.06 * 0.04 / k_sigma).powi(2);

    let rep = run_tolerance_allocation(&features, baseline_var, k_sigma, 0.20, eval_loss)
        .map_err(|e| e.to_string())?;
    let rows: Vec<String> = rep
        .items
        .iter()
        .map(|it| {
            format!(
                "    {{\"name\": {:?}, \"sensitivity\": {:.5}, \"baseline_tol\": {:.5}, \
                 \"allocated_tol\": {:.5}, \"action\": {:?}, \"fab_feasible\": {}}}",
                it.name,
                it.sensitivity,
                it.baseline_tolerance,
                it.allocated_tolerance,
                it.action,
                it.fab_feasible
            )
        })
        .collect();

    Ok(format!(
        "{{\n  \"schema\": \"prismsim.slice5.toleralloc.v1\",\n  \
         \"claim_class\": \"{}\",\n  \
         \"evidence_regime\": \"{}\",\n  \
         \"no_claim\": \"First-order fs-toleralloc GD&T allocation with ellipsoid extreme check and \
         fs-fab floor check; verify final CAD stackup on hardware.\",\n  \
         \"k_sigma\": {:.2},\n  \
         \"baseline_cost_units\": {:.3},\n  \
         \"optimized_cost_units\": {:.3},\n  \
         \"cost_savings_fraction\": {:.4},\n  \
         \"linearized_std\": {:.5},\n  \
         \"extreme_max_deviation\": {:.5},\n  \
         \"robustness_confirmed\": {},\n  \
         \"fab_violation_count\": {},\n  \
         \"allocations\": [\n{}\n  ]\n}}",
        rep.claim_class.code(),
        rep.evidence_regime.code(),
        k_sigma,
        rep.baseline_cost,
        rep.optimized_cost,
        rep.cost_savings_fraction,
        rep.linearized_std,
        rep.extreme_max_deviation,
        rep.robustness_confirmed,
        rep.fab_violations.len(),
        rows.join(",\n"),
    ))
}

struct HeadPreset {
    id: &'static str,
    description: &'static str,
    lambda_lot_nm: f64,
    decenter_lot_mm: f64,
    bom_usd: f64,
    screen_usd: f64,
    cal_s: f64,
    eta_ref_hours: f64,
}

fn generic_head_candidate(preset: &HeadPreset) -> ArchitectureCandidate {
    let card = ComponentImperfectionCard {
        component_id: format!("{}-optical-head", preset.id),
        category: "optical-head".into(),
        lot_id: None,
        parameters: vec![
            ParameterSpread {
                name: "diode_lambda_nm".into(),
                unit: "nm".into(),
                nominal: 658.0,
                sigma_unit: 0.8,
                sigma_lot: preset.lambda_lot_nm,
                temp_coeff_per_k: 0.25,
                ref_temp_k: 298.15,
                valid_min: 645.0,
                valid_max: 675.0,
            },
            ParameterSpread {
                name: "carrier_decenter_mm".into(),
                unit: "mm".into(),
                nominal: 0.0,
                sigma_unit: 0.015,
                sigma_lot: preset.decenter_lot_mm,
                temp_coeff_per_k: 0.0002,
                ref_temp_k: 298.15,
                valid_min: -0.25,
                valid_max: 0.25,
            },
        ],
        unit_cost_usd: preset.bom_usd,
        incoming_screen_cost_usd: preset.screen_usd,
        calibration_time_s: preset.cal_s,
        validity_note: "generic public optical-head trade-space prior".into(),
    };
    ArchitectureCandidate {
        id: preset.id.into(),
        description: preset.description.into(),
        components: vec![card],
        reliability_law: WeibullArrheniusLaw {
            beta_shape: 1.5,
            eta_ref_hours: preset.eta_ref_hours,
            activation_energy_ev: 0.45,
            ref_temp_k: 298.15,
            stress_exponent: 1.5,
            empirical_wall_note: "advisory Weibull-Arrhenius; excludes nanosecond COD".into(),
        },
        operating_temp_k: 313.15,
        operating_stress_ratio: 1.0,
        mission_hours: 5_000.0,
        cal_cost_usd_per_s: 0.06,
        scrap_cost_usd: 35.0,
        quality_spec_limit: 8.0,
        weakest_input_color: ColorRank::Estimated,
    }
}

fn format_trade_space_json(rep: &TradeSpaceReport) -> String {
    let rows: Vec<String> = rep
        .evaluations
        .iter()
        .map(|ev| {
            format!(
                "    {{\"id\": {:?}, \"description\": {:?}, \"mean_range_noise_mm\": {:.3}, \
                 \"var_range_noise_mm\": {:.3}, \"cvar_range_noise_mm\": {:.3}, \
                 \"yield_fraction\": {:.4}, \"tmc_usd\": {:.2}, \
                 \"mission_survival_prob\": {:.4}, \"pareto_optimal\": {}, \
                 \"headline_color\": {:?}}}",
                ev.id,
                ev.description,
                ev.mean_quality_loss,
                ev.var_quality_loss,
                ev.cvar_quality_loss,
                ev.yield_fraction,
                ev.total_manufactured_cost_usd,
                ev.mission_survival_prob,
                ev.pareto_optimal,
                format!("{:?}", ev.headline_color),
            )
        })
        .collect();
    format!(
        "{{\n  \"schema\": \"prismsim.slice5.trade_space.v1\",\n  \
         \"claim_class\": \"{}\",\n  \
         \"evidence_regime\": \"{}\",\n  \
         \"no_claim\": \"Generic public optical-head CVaR Pareto study over modeled lot/unit priors; \
         not a vendor quote or certified reliability guarantee.\",\n  \
         \"cvar_alpha\": {:.2},\n  \
         \"lots\": {},\n  \
         \"units_per_lot\": {},\n  \
         \"architectures\": [\n{}\n  ]\n}}",
        rep.claim_class.code(),
        rep.evidence_regime.code(),
        rep.cvar_alpha,
        rep.lots,
        rep.units_per_lot,
        rows.join(",\n"),
    )
}

/// Run `prism trade-space [--lots N] [--units-per-lot N]`.
pub(crate) fn run_trade_space_json(args: &[String]) -> Result<String, String> {
    let mut lots = 24_usize;
    let mut units = 16_usize;
    let mut i = 0;
    while i < args.len() {
        let next = |idx: usize| -> Result<&str, String> {
            args.get(idx + 1)
                .map(String::as_str)
                .ok_or_else(|| format!("missing value for {}", args[idx]))
        };
        match args[i].as_str() {
            "--lots" => {
                lots = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --lots {:?}", args[i + 1]))?;
                i += 2;
            }
            "--units-per-lot" => {
                units = next(i)?
                    .parse()
                    .map_err(|_| format!("invalid --units-per-lot {:?}", args[i + 1]))?;
                i += 2;
            }
            other => return Err(format!("unknown option {other:?}")),
        }
    }

    let candidates = vec![
        generic_head_candidate(&HeadPreset {
            id: "economy-molded-asphere",
            description: "Low-BOM molded asphere with unscreened diode lot spread",
            lambda_lot_nm: 2.4,
            decenter_lot_mm: 0.055,
            bom_usd: 18.0,
            screen_usd: 0.5,
            cal_s: 25.0,
            eta_ref_hours: 18_000.0,
        }),
        generic_head_candidate(&HeadPreset {
            id: "precision-achromat-screened",
            description: "Screened diode + precision doublet + tight carrier seat",
            lambda_lot_nm: 0.5,
            decenter_lot_mm: 0.015,
            bom_usd: 58.0,
            screen_usd: 4.0,
            cal_s: 35.0,
            eta_ref_hours: 45_000.0,
        }),
        generic_head_candidate(&HeadPreset {
            id: "unscreened-legacy-heavy",
            description: "High-BOM unscreened legacy stack (dominated baseline)",
            lambda_lot_nm: 2.6,
            decenter_lot_mm: 0.060,
            bom_usd: 72.0,
            screen_usd: 1.0,
            cal_s: 45.0,
            eta_ref_hours: 16_000.0,
        }),
    ];

    let filter = BandpassFilterCard {
        center_wavelength_m: 658.0e-9,
        fwhm_m: 12.0e-9,
        peak_transmittance: 0.90,
        effective_index: 1.95,
        super_gaussian_order: 2.5,
        blocking_od_vis: 4.0,
        blocking_od_nir: 4.0,
        blocking_cutoff_m: 900.0e-9,
    };

    let rep = evaluate_trade_space(&candidates, lots, units, 0.95, 2026_0506, |_id, x| {
        let t_f = filter.transmittance(x[0] * 1.0e-9, 0.0);
        let coupling = fs_math::det::exp(-(x[1] / 0.11).powi(2));
        let eff = (t_f * coupling).max(0.05);
        // Range noise scales inversely with SNR (~ 1 / eff), nominal 2.2 mm at eff=0.90.
        2.0 / eff
    })
    .map_err(|e| e.to_string())?;

    Ok(format_trade_space_json(&rep))
}

fn format_segment_verdict(v: &SegmentVerdict) -> String {
    let cause = v
        .staleness_receipt
        .as_ref()
        .map_or("null".to_string(), |r| format!("{:?}", r.demotion_cause));
    let no_claim = v
        .staleness_receipt
        .as_ref()
        .map_or("null".to_string(), |r| format!("{:?}", r.no_claim));
    format!(
        "{{\"lot_id\": {:?}, \"regime_id\": {:?}, \"status\": {:?}, \
         \"valid_samples\": {}, \"residual_log_e\": {:.3}, \"input_log_e\": {:.3}, \
         \"coverage_log_e\": {:.3}, \"has_staleness_receipt\": {}, \
         \"demotion_cause\": {cause}, \"receipt_no_claim\": {no_claim}}}",
        v.segment.lot_id,
        v.segment.regime_id,
        v.status.as_str(),
        v.valid_samples,
        v.residual_log_e,
        v.input_log_e,
        v.coverage_log_e,
        v.staleness_receipt.is_some(),
    )
}

/// Run `prism monitor [--samples N]`.
pub(crate) fn run_monitor_json(args: &[String]) -> Result<String, String> {
    let samples = parse_usize_flag(args, "--samples", 60)?;
    let mut mon = LotMonitor::try_new(LotMonitor::default_config(2)).map_err(|e| e.to_string())?;
    let ref_res: Vec<f64> = (0..120)
        .map(|k| if k % 2 == 0 { 0.30 } else { -0.30 })
        .collect();
    let ref_inp: Vec<f64> = (0..120)
        .map(|k| 658.0 + if k % 2 == 0 { 0.40 } else { -0.40 })
        .collect();
    mon.register_segment("LOT-A", "dry-25m", ref_res.clone(), ref_inp.clone())
        .map_err(|e| e.to_string())?;
    mon.register_segment("LOT-B", "dry-25m", ref_res, ref_inp)
        .map_err(|e| e.to_string())?;

    let mut last_a = None;
    let mut last_b = None;
    for k in 0..samples {
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        last_a = Some(
            mon.observe(
                "LOT-A",
                "dry-25m",
                k as f64,
                Some(0.28 * sign),
                Some(658.0 + 0.35 * sign),
                Some(k % 20 != 0),
            )
            .map_err(|e| e.to_string())?,
        );
        last_b = Some(
            mon.observe(
                "LOT-B",
                "dry-25m",
                k as f64,
                Some(2.6 + 0.25 * sign),
                Some(661.2 + 0.35 * sign),
                Some(k % 3 == 0),
            )
            .map_err(|e| e.to_string())?,
        );
    }

    let a = last_a.ok_or_else(|| "samples must be >= 1".to_string())?;
    let b = last_b.ok_or_else(|| "samples must be >= 1".to_string())?;

    Ok(format!(
        "{{\n  \"schema\": \"prismsim.slice5.monitor.v1\",\n  \
         \"claim_class\": \"{}\",\n  \
         \"evidence_regime\": \"{}\",\n  \
         \"no_claim\": \"Anytime-valid fs-eproc Mondrian lot-drift monitor over synthetic \
         reference/production streams; feed real production telemetry for shop-floor SPC.\",\n  \
         \"drift_log_threshold\": {:.4},\n  \
         \"segments\": [\n    {},\n    {}\n  ]\n}}",
        ClaimClass::LongHorizonMeanLoad.code(),
        EvidenceRegime::NoUsefulBound.code(),
        mon.drift_log_threshold(),
        format_segment_verdict(&a),
        format_segment_verdict(&b),
    ))
}
