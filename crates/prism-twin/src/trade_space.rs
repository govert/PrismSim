//! Sensitivity-driven GD&T tolerance allocation (via upstream `fs-toleralloc`)
//! and Quality × Total Manufactured Cost × Reliability colored CVaR Pareto
//! trade-space evaluation (via upstream `fs-robust::empirical_cvar`).

use crate::TwinError;
use crate::upstream_bridge::{
    allocate_tolerances, check_min_machinable_tolerance, check_tolerance_robustness,
    compute_empirical_cvar,
};
use fs_evidence::{ClaimClass, ColorRank, EvidenceRegime};
use fs_rand::StreamKey;
use fs_toleralloc::{Action, Feature as TolFeature};
use prism_core::imperfection::{ComponentImperfectionCard, WeibullArrheniusLaw};

/// One geometric or component feature whose tolerance is to be allocated.
#[derive(Debug, Clone, PartialEq)]
pub struct ToleranceFeatureSpec {
    /// Feature name.
    pub name: String,
    /// Nominal feature coordinate / value.
    pub nominal: f64,
    /// Baseline (convention-assigned) half-tolerance (`> 0`).
    pub baseline_tolerance: f64,
    /// Cost coefficient `c_i` where manufacturing cost scales as `c_i / tol_i` (`> 0`).
    pub cost_coeff: f64,
    /// Optional shop-floor minimum machinable tolerance floor checked via `fs-fab`.
    pub min_machinable_tolerance: Option<f64>,
    /// Epistemic color rank of the sensitivity source.
    pub sensitivity_color: ColorRank,
}

/// Allocated tolerance recommendation for one feature.
#[derive(Debug, Clone, PartialEq)]
pub struct AllocatedFeatureResult {
    /// Feature name.
    pub name: String,
    /// Estimated `|∂QoI/∂feature|` sensitivity magnitude.
    pub sensitivity: f64,
    /// Original baseline tolerance.
    pub baseline_tolerance: f64,
    /// Cost-optimal allocated tolerance.
    pub allocated_tolerance: f64,
    /// Recommended action (`"tighten"`, `"loosen"`, or `"unchanged"`).
    pub action: &'static str,
    /// Whether the allocated tolerance satisfies the `fs-fab` capability floor.
    pub fab_feasible: bool,
}

/// Complete tolerance allocation and nonlinear extreme-corner robustness report.
#[derive(Debug, Clone, PartialEq)]
pub struct ToleranceStudyReport {
    /// Allocated per-feature tolerances.
    pub items: Vec<AllocatedFeatureResult>,
    /// Total baseline manufacturing cost `Σ c_i / baseline_tol_i`.
    pub baseline_cost: f64,
    /// Total optimized manufacturing cost `Σ c_i / allocated_tol_i`.
    pub optimized_cost: f64,
    /// Fractional cost reduction `(baseline - optimized) / baseline`.
    pub cost_savings_fraction: f64,
    /// Achieved linearized QoI standard deviation `sqrt(variance_budget)`.
    pub linearized_std: f64,
    /// Largest `|QoI - nominal|` across `kσ` ellipsoid tolerance extremes.
    pub extreme_max_deviation: f64,
    /// Whether `fs-toleralloc::robustness_check` confirmed linearity held.
    pub robustness_confirmed: bool,
    /// Human-readable `fs-fab` capability violations (empty when all feasible).
    pub fab_violations: Vec<String>,
    /// Explicit evidence claim class.
    pub claim_class: ClaimClass,
    /// Explicit evidence regime.
    pub evidence_regime: EvidenceRegime,
}

fn sample_ellipsoid_extremes<F>(
    features: &[ToleranceFeatureSpec],
    nominal: &[f64],
    items: &[fs_toleralloc::TolItem],
    eval_qoi: &F,
) -> Vec<f64>
where
    F: Fn(&[f64]) -> f64,
{
    let mut x = nominal.to_vec();
    let mut extremes = Vec::with_capacity(2 * features.len() + 2);
    let mut signed_grads = Vec::with_capacity(features.len());
    for (idx, item) in items.iter().enumerate() {
        x[idx] = features[idx].nominal + item.tolerance;
        let qp = eval_qoi(&x);
        x[idx] = features[idx].nominal - item.tolerance;
        let qm = eval_qoi(&x);
        x[idx] = features[idx].nominal;
        extremes.push(qp);
        extremes.push(qm);
        let sign = if qp >= qm { 1.0 } else { -1.0 };
        signed_grads.push(sign * item.sensitivity * item.tolerance);
    }
    let rss_norm = signed_grads
        .iter()
        .map(|g| g * g)
        .sum::<f64>()
        .sqrt()
        .max(1.0e-30);
    let mut ellip_pos = nominal.to_vec();
    let mut ellip_neg = nominal.to_vec();
    for (idx, item) in items.iter().enumerate() {
        let delta = item.tolerance * (signed_grads[idx] / rss_norm);
        ellip_pos[idx] = features[idx].nominal + delta;
        ellip_neg[idx] = features[idx].nominal - delta;
    }
    extremes.push(eval_qoi(&ellip_pos));
    extremes.push(eval_qoi(&ellip_neg));
    extremes
}

/// Compute local sensitivities of `eval_qoi`, run upstream `fs-toleralloc::allocate`,
/// and validate the linearization against `kσ` ellipsoid extremes via
/// `fs-toleralloc::robustness_check` and `fs-fab` capability checks.
pub fn run_tolerance_allocation<F>(
    features: &[ToleranceFeatureSpec],
    variance_budget: f64,
    k_sigma: f64,
    robustness_margin: f64,
    eval_qoi: F,
) -> Result<ToleranceStudyReport, TwinError>
where
    F: Fn(&[f64]) -> f64,
{
    if features.is_empty() {
        return Err(TwinError::InvalidInput("features must be non-empty".into()));
    }
    let nominal: Vec<f64> = features.iter().map(|f| f.nominal).collect();
    let qoi_nom = eval_qoi(&nominal);
    if !qoi_nom.is_finite() {
        return Err(TwinError::InvalidParameter {
            field: "nominal_qoi",
            value: qoi_nom,
        });
    }

    let mut tol_features = Vec::with_capacity(features.len());
    let mut baseline_cost = 0.0;
    let mut x = nominal.clone();
    for (idx, f) in features.iter().enumerate() {
        if !f.baseline_tolerance.is_finite() || f.baseline_tolerance <= 0.0 {
            return Err(TwinError::InvalidParameter {
                field: "baseline_tolerance",
                value: f.baseline_tolerance,
            });
        }
        if !f.cost_coeff.is_finite() || f.cost_coeff <= 0.0 {
            return Err(TwinError::InvalidParameter {
                field: "cost_coeff",
                value: f.cost_coeff,
            });
        }
        baseline_cost += f.cost_coeff / f.baseline_tolerance;
        let h = 0.1 * f.baseline_tolerance;
        x[idx] = f.nominal + h;
        let qp = eval_qoi(&x);
        x[idx] = f.nominal - h;
        let qm = eval_qoi(&x);
        x[idx] = f.nominal;
        let sens = ((qp - qm) / (2.0 * h)).abs().max(1.0e-12);
        tol_features.push(TolFeature {
            name: f.name.clone(),
            sensitivity: sens,
            sensitivity_color: f.sensitivity_color,
            cost_coeff: f.cost_coeff,
            baseline_tolerance: f.baseline_tolerance,
        });
    }

    let alloc = allocate_tolerances(&tol_features, variance_budget, k_sigma)?;
    let extremes = sample_ellipsoid_extremes(features, &nominal, &alloc.items, &eval_qoi);
    let verdict =
        check_tolerance_robustness(&alloc, &extremes, qoi_nom, k_sigma, robustness_margin)?;

    let mut fab_violations = Vec::new();
    let items = alloc
        .items
        .iter()
        .zip(features)
        .map(|(it, f)| {
            let fab_feasible = if let Some(floor) = f.min_machinable_tolerance {
                if let Some(delta) = check_min_machinable_tolerance(it.tolerance, floor) {
                    fab_violations.push(format!(
                        "{}: allocated {:.5} tighter than shop floor {:.5} (needs +{:.5})",
                        it.name, it.tolerance, floor, delta
                    ));
                    false
                } else {
                    true
                }
            } else {
                true
            };
            AllocatedFeatureResult {
                name: it.name.clone(),
                sensitivity: it.sensitivity,
                baseline_tolerance: f.baseline_tolerance,
                allocated_tolerance: it.tolerance,
                action: match it.action {
                    Action::Tighten => "tighten",
                    Action::Loosen => "loosen",
                    Action::Unchanged => "unchanged",
                },
                fab_feasible,
            }
        })
        .collect();

    Ok(ToleranceStudyReport {
        items,
        baseline_cost,
        optimized_cost: alloc.total_cost,
        cost_savings_fraction: (baseline_cost - alloc.total_cost) / baseline_cost.max(1.0e-30),
        linearized_std: verdict.linearized_std,
        extreme_max_deviation: verdict.sampled_max_deviation,
        robustness_confirmed: verdict.confirmed,
        fab_violations,
        claim_class: ClaimClass::ShortHorizonReachability,
        evidence_regime: EvidenceRegime::NoUsefulBound,
    })
}

/// Candidate hardware architecture for Quality × TMC × Reliability trade-space evaluation.
#[derive(Debug, Clone, PartialEq)]
pub struct ArchitectureCandidate {
    /// Stable architecture identifier (e.g. `"premium-achromat-200um"`).
    pub id: String,
    /// Human-readable summary.
    pub description: String,
    /// Imperfect BOM component cards belonging to this architecture.
    pub components: Vec<ComponentImperfectionCard>,
    /// Multi-stress mission reliability law.
    pub reliability_law: WeibullArrheniusLaw,
    /// Operating temperature in kelvin for reliability & population sampling.
    pub operating_temp_k: f64,
    /// Stress ratio (`>= 0.01`) fed into `reliability_law`.
    pub operating_stress_ratio: f64,
    /// Mission lifetime horizon in hours.
    pub mission_hours: f64,
    /// Factory calibration labor/station cost rate in USD per second (`>= 0`).
    pub cal_cost_usd_per_s: f64,
    /// Cost of reworking or scrapping one out-of-spec unit in USD (`>= 0`).
    pub scrap_cost_usd: f64,
    /// Maximum acceptable quality loss (e.g. range error mm) defining spec pass.
    pub quality_spec_limit: f64,
    /// Weakest input epistemic color rank.
    pub weakest_input_color: ColorRank,
}

/// Evaluated Quality (CVaR), Total Manufactured Cost, and Reliability metrics
/// for one [`ArchitectureCandidate`].
#[derive(Debug, Clone, PartialEq)]
pub struct TradeSpaceEvaluation {
    /// Candidate identifier.
    pub id: String,
    /// Description.
    pub description: String,
    /// Nominal mean quality loss across simulated lot/unit population.
    pub mean_quality_loss: f64,
    /// Tail-risk `CVaR_alpha` quality loss via upstream `fs-robust::empirical_cvar`.
    pub cvar_quality_loss: f64,
    /// Empirical `VaR_alpha` quality loss.
    pub var_quality_loss: f64,
    /// Fraction of simulated units meeting `quality_spec_limit` in `[0, 1]`.
    pub yield_fraction: f64,
    /// Direct BOM + incoming screen + factory calibration + expected scrap cost (USD).
    pub total_manufactured_cost_usd: f64,
    /// Mission survival probability `S(mission_hours)` in `[0, 1]`.
    pub mission_survival_prob: f64,
    /// Whether this candidate lies on the non-dominated `(min CVaR, min TMC, max survival)`
    /// Pareto frontier.
    pub pareto_optimal: bool,
    /// Weakest input color rank inherited by this evaluation.
    pub headline_color: ColorRank,
}

/// Complete Quality × TMC × Reliability colored trade-space report.
#[derive(Debug, Clone, PartialEq)]
pub struct TradeSpaceReport {
    /// CVaR confidence level `α` (e.g. `0.95`).
    pub cvar_alpha: f64,
    /// Number of simulated lots per candidate.
    pub lots: usize,
    /// Number of units per lot.
    pub units_per_lot: usize,
    /// All evaluated candidates with Pareto flags.
    pub evaluations: Vec<TradeSpaceEvaluation>,
    /// Explicit evidence claim class.
    pub claim_class: ClaimClass,
    /// Explicit evidence regime.
    pub evidence_regime: EvidenceRegime,
}

/// Evaluate multiple [`ArchitectureCandidate`]s across hierarchical `(lot, unit)`
/// imperfect-component populations using caller-supplied quality-loss evaluator
/// `eval_loss(candidate_id, &[sampled_param_values]) -> f64`.
pub fn evaluate_trade_space<F>(
    candidates: &[ArchitectureCandidate],
    lots: usize,
    units_per_lot: usize,
    cvar_alpha: f64,
    seed: u64,
    eval_loss: F,
) -> Result<TradeSpaceReport, TwinError>
where
    F: Fn(&str, &[f64]) -> f64,
{
    if candidates.is_empty() {
        return Err(TwinError::InvalidInput(
            "candidates must be non-empty".into(),
        ));
    }
    if lots == 0 || units_per_lot == 0 {
        return Err(TwinError::InvalidParameter {
            field: "population_size",
            value: 0.0,
        });
    }

    let mut evals = Vec::with_capacity(candidates.len());
    for (c_idx, cand) in candidates.iter().enumerate() {
        for card in &cand.components {
            card.validate()?;
        }
        cand.reliability_law.validate()?;

        let all_params: Vec<_> = cand
            .components
            .iter()
            .flat_map(|c| c.parameters.iter())
            .collect();
        let mut losses = Vec::with_capacity(lots * units_per_lot);
        let mut passed = 0_usize;

        for lot in 0..lots {
            let mut lot_stream =
                StreamKey::from_exec_parts(seed, 0x5452_4144 + c_idx as u64, lot as u64, 0)
                    .map_err(|e| TwinError::Upstream(format!("lot stream: {e:?}")))?
                    .stream();
            let lot_offsets: Vec<f64> = all_params
                .iter()
                .map(|p| p.sample_lot_offset(&mut lot_stream))
                .collect();

            for _ in 0..units_per_lot {
                let sample: Vec<f64> = all_params
                    .iter()
                    .zip(&lot_offsets)
                    .map(|(p, &lo)| {
                        p.sample_unit_given_lot(&mut lot_stream, lo, cand.operating_temp_k)
                    })
                    .collect();
                let loss = eval_loss(&cand.id, &sample);
                if !loss.is_finite() {
                    return Err(TwinError::InvalidParameter {
                        field: "quality_loss",
                        value: loss,
                    });
                }
                if loss <= cand.quality_spec_limit {
                    passed += 1;
                }
                losses.push(loss);
            }
        }

        let cvar_rep = compute_empirical_cvar(&losses, cvar_alpha)?;
        let mean_loss = losses.iter().sum::<f64>() / losses.len() as f64;
        let yield_frac = passed as f64 / losses.len() as f64;
        let direct_bom: f64 = cand.components.iter().map(|c| c.unit_cost_usd).sum();
        let screen_cost: f64 = cand
            .components
            .iter()
            .map(|c| c.incoming_screen_cost_usd)
            .sum();
        let cal_time: f64 = cand.components.iter().map(|c| c.calibration_time_s).sum();
        let tmc = direct_bom
            + screen_cost
            + cand.cal_cost_usd_per_s * cal_time
            + (1.0 - yield_frac) * cand.scrap_cost_usd;

        let survival = cand.reliability_law.survival_prob(
            cand.mission_hours,
            cand.operating_temp_k,
            cand.operating_stress_ratio,
        )?;

        evals.push(TradeSpaceEvaluation {
            id: cand.id.clone(),
            description: cand.description.clone(),
            mean_quality_loss: mean_loss,
            cvar_quality_loss: cvar_rep.cvar(),
            var_quality_loss: cvar_rep.var(),
            yield_fraction: yield_frac,
            total_manufactured_cost_usd: tmc,
            mission_survival_prob: survival,
            pareto_optimal: true,
            headline_color: cand.weakest_input_color,
        });
    }

    mark_pareto_frontier(&mut evals);

    Ok(TradeSpaceReport {
        cvar_alpha,
        lots,
        units_per_lot,
        evaluations: evals,
        claim_class: ClaimClass::LongHorizonMeanLoad,
        evidence_regime: EvidenceRegime::NoUsefulBound,
    })
}

fn mark_pareto_frontier(evals: &mut [TradeSpaceEvaluation]) {
    for i in 0..evals.len() {
        for j in 0..evals.len() {
            if i == j {
                continue;
            }
            let a = &evals[i];
            let b = &evals[j];
            let no_worse = b.cvar_quality_loss <= a.cvar_quality_loss
                && b.total_manufactured_cost_usd <= a.total_manufactured_cost_usd
                && b.mission_survival_prob >= a.mission_survival_prob;
            let strictly_better = b.cvar_quality_loss < a.cvar_quality_loss
                || b.total_manufactured_cost_usd < a.total_manufactured_cost_usd
                || b.mission_survival_prob > a.mission_survival_prob;
            if no_worse && strictly_better {
                evals[i].pareto_optimal = false;
                break;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use prism_core::imperfection::ParameterSpread;

    #[test]
    fn tolerance_allocation_tightens_sensitive_feature_and_cuts_total_cost() {
        // QoI = 10 * x0 + 0.5 * x1 -> x0 is 20x more sensitive than x1!
        let features = vec![
            ToleranceFeatureSpec {
                name: "carrier_decenter_mm".into(),
                nominal: 0.0,
                baseline_tolerance: 0.05,
                cost_coeff: 1.0,
                min_machinable_tolerance: Some(0.01),
                sensitivity_color: ColorRank::Estimated,
            },
            ToleranceFeatureSpec {
                name: "window_tilt_mrad".into(),
                nominal: 0.0,
                baseline_tolerance: 0.05,
                cost_coeff: 1.0,
                min_machinable_tolerance: Some(0.01),
                sensitivity_color: ColorRank::Estimated,
            },
        ];
        // Variance budget matching baseline at k = 3:
        // (10 * 0.05 / 3)^2 + (0.5 * 0.05 / 3)^2 = 0.027778 + 0.0000694 = 0.02785
        let budget = (10.0_f64 * 0.05 / 3.0).powi(2) + (0.5_f64 * 0.05 / 3.0).powi(2);
        let rep =
            run_tolerance_allocation(&features, budget, 3.0, 0.25, |x| 10.0 * x[0] + 0.5 * x[1])
                .expect("toleralloc");

        assert!(rep.optimized_cost < rep.baseline_cost);
        assert!(rep.cost_savings_fraction > 0.20);
        assert!(rep.items[1].allocated_tolerance > rep.items[1].baseline_tolerance);
        assert_eq!(rep.items[1].action, "loosen");
        assert!(rep.robustness_confirmed);
    }

    #[test]
    fn trade_space_cvar_pareto_identifies_dominated_and_frontier_architectures() {
        let make_card = |name: &str, sigma_lot: f64, cost: f64| ComponentImperfectionCard {
            component_id: name.into(),
            category: "optics".into(),
            lot_id: None,
            parameters: vec![ParameterSpread {
                name: "error_mm".into(),
                unit: "mm".into(),
                nominal: 1.0,
                sigma_unit: 0.4,
                sigma_lot,
                temp_coeff_per_k: 0.0,
                ref_temp_k: 298.15,
                valid_min: 0.0,
                valid_max: 20.0,
            }],
            unit_cost_usd: cost,
            incoming_screen_cost_usd: 1.0,
            calibration_time_s: 10.0,
            validity_note: "generic prior".into(),
        };
        let law = WeibullArrheniusLaw {
            beta_shape: 1.5,
            eta_ref_hours: 20_000.0,
            activation_energy_ev: 0.45,
            ref_temp_k: 298.15,
            stress_exponent: 1.5,
            empirical_wall_note: "advisory".into(),
        };

        let candidates = vec![
            ArchitectureCandidate {
                id: "low-cost".into(),
                description: "Low-cost optics, wider lot spread".into(),
                components: vec![make_card("cheap-lens", 1.2, 7.0)],
                reliability_law: law.clone(),
                operating_temp_k: 308.15,
                operating_stress_ratio: 1.0,
                mission_hours: 5_000.0,
                cal_cost_usd_per_s: 0.05,
                scrap_cost_usd: 20.0,
                quality_spec_limit: 5.0,
                weakest_input_color: ColorRank::Estimated,
            },
            ArchitectureCandidate {
                id: "precision".into(),
                description: "Precision optics, tight lot spread".into(),
                components: vec![make_card("prec-lens", 0.2, 45.0)],
                reliability_law: law.clone(),
                operating_temp_k: 308.15,
                operating_stress_ratio: 1.0,
                mission_hours: 5_000.0,
                cal_cost_usd_per_s: 0.05,
                scrap_cost_usd: 20.0,
                quality_spec_limit: 5.0,
                weakest_input_color: ColorRank::Estimated,
            },
            ArchitectureCandidate {
                id: "dominated".into(),
                description: "Expensive AND sloppy".into(),
                components: vec![make_card("bad-lens", 1.5, 55.0)],
                reliability_law: law,
                operating_temp_k: 308.15,
                operating_stress_ratio: 1.0,
                mission_hours: 5_000.0,
                cal_cost_usd_per_s: 0.05,
                scrap_cost_usd: 20.0,
                quality_spec_limit: 5.0,
                weakest_input_color: ColorRank::Estimated,
            },
        ];

        let rep = evaluate_trade_space(&candidates, 25, 16, 0.95, 2026_0502, |_id, x| x[0].abs())
            .expect("trade space");
        assert!(
            rep.evaluations[0].pareto_optimal,
            "low-cost should be Pareto"
        );
        assert!(
            rep.evaluations[1].pareto_optimal,
            "precision should be Pareto"
        );
        assert!(
            !rep.evaluations[2].pareto_optimal,
            "dominated must be flagged false"
        );
        assert!(rep.evaluations[1].cvar_quality_loss < rep.evaluations[0].cvar_quality_loss);
        assert!(
            rep.evaluations[0].total_manufactured_cost_usd
                < rep.evaluations[1].total_manufactured_cost_usd
        );
    }
}
