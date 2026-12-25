//! Global Jansen Sobol sensitivity (`S_1` main effect, `S_T` total effect),
//! SVD Jacobian identifiability analysis (`fs-la`), and Value-of-Information
//! (VoI) experimental campaign ranking.

use crate::TwinError;
use crate::upstream_bridge::compute_svd;
use fs_evidence::{ClaimClass, EvidenceRegime};
use fs_math::det;
use fs_rand::StreamKey;
use fs_rand::qmc::{MAX_SOBOL_DIM, Sobol};

/// Uncertain model parameter domain for sensitivity and identifiability studies.
#[derive(Debug, Clone, PartialEq)]
pub struct ParameterDomain {
    /// Stable parameter identifier.
    pub name: String,
    /// Nominal operating value.
    pub nominal: f64,
    /// Prior `1σ` standard deviation (`> 0`).
    pub prior_sigma: f64,
    /// Lower sampling bound (`< max`).
    pub min: f64,
    /// Upper sampling bound (`> min`).
    pub max: f64,
}

impl ParameterDomain {
    /// Validate domain finiteness and ordering.
    pub fn validate(&self) -> Result<(), TwinError> {
        if self.name.trim().is_empty() {
            return Err(TwinError::InvalidInput(
                "parameter name must be non-empty".into(),
            ));
        }
        if !self.nominal.is_finite()
            || !self.prior_sigma.is_finite()
            || self.prior_sigma <= 0.0
            || !self.min.is_finite()
            || !self.max.is_finite()
            || self.min >= self.max
        {
            return Err(TwinError::InvalidParameter {
                field: "parameter_domain",
                value: self.prior_sigma,
            });
        }
        Ok(())
    }
}

/// First-order (`S_1`), total-order (`S_T`), and pure interaction (`S_T - S_1`)
/// Sobol sensitivity indices for one parameter.
#[derive(Debug, Clone, PartialEq)]
pub struct SobolIndex {
    /// Parameter name.
    pub name: String,
    /// First-order main-effect variance share `S_1` in `[0, 1]`.
    pub first_order_s1: f64,
    /// Total-order variance share `S_T` (main + all interactions) in `[0, 1]`.
    pub total_order_st: f64,
    /// Pure interaction share `(S_T - S_1).max(0.0)`.
    pub interaction_share: f64,
}

/// Complete Jansen Sobol global sensitivity report.
#[derive(Debug, Clone, PartialEq)]
pub struct SobolReport {
    /// Base sample count `N` (total model evaluations = `N * (d + 2)`).
    pub base_samples: usize,
    /// Total scalar model evaluations performed.
    pub total_evaluations: usize,
    /// Sample mean of the scalar output `Y`.
    pub output_mean: f64,
    /// Sample variance `Var(Y)` of the scalar output.
    pub output_variance: f64,
    /// Per-parameter Sobol indices ordered by input parameter order.
    pub indices: Vec<SobolIndex>,
    /// Explicit evidence claim class.
    pub claim_class: ClaimClass,
    /// Explicit evidence regime.
    pub evidence_regime: EvidenceRegime,
}

fn sample_saltelli_matrices(
    domains: &[ParameterDomain],
    base_samples: usize,
    seed: u64,
) -> Result<(Vec<f64>, Vec<f64>), TwinError> {
    let dim = domains.len();
    let mut mat_a = vec![0.0; base_samples * dim];
    let mut mat_b = vec![0.0; base_samples * dim];
    if 2 * dim <= MAX_SOBOL_DIM {
        // True 2d-dimensional Owen-scrambled Sobol' QMC net via upstream fs-rand::qmc.
        let sobol = Sobol::scrambled(2 * dim, seed);
        let mut u = vec![0.0; 2 * dim];
        for s in 0..base_samples {
            sobol.point(s as u32, &mut u);
            for (j, dom) in domains.iter().enumerate() {
                let span = dom.max - dom.min;
                mat_a[s * dim + j] = dom.min + u[j] * span;
                mat_b[s * dim + j] = dom.min + u[dim + j] * span;
            }
        }
    } else {
        let mut stream_a = StreamKey::from_exec_parts(seed, 0x534F_424F, 0, 0)
            .map_err(|e| TwinError::Upstream(format!("stream key A: {e:?}")))?
            .stream();
        let mut stream_b = StreamKey::from_exec_parts(seed, 0x534F_424F, 1, 0)
            .map_err(|e| TwinError::Upstream(format!("stream key B: {e:?}")))?
            .stream();
        for s in 0..base_samples {
            for (j, dom) in domains.iter().enumerate() {
                let span = dom.max - dom.min;
                mat_a[s * dim + j] = dom.min + stream_a.next_f64() * span;
                mat_b[s * dim + j] = dom.min + stream_b.next_f64() * span;
            }
        }
    }
    Ok((mat_a, mat_b))
}

/// Compute global Saltelli/Jansen first-order (`S_1`) and total-order (`S_T`)
/// Sobol sensitivity indices over uniform `[min, max]` domains using
/// Owen-scrambled Sobol' QMC nets (`fs-rand::qmc`) or Philox streams.
pub fn compute_jansen_sobol<F>(
    domains: &[ParameterDomain],
    base_samples: usize,
    seed: u64,
    eval: F,
) -> Result<SobolReport, TwinError>
where
    F: Fn(&[f64]) -> f64,
{
    if domains.is_empty() {
        return Err(TwinError::InvalidInput("domains must be non-empty".into()));
    }
    if base_samples < 32 {
        return Err(TwinError::InvalidParameter {
            field: "base_samples",
            value: base_samples as f64,
        });
    }
    for d in domains {
        d.validate()?;
    }

    let dim = domains.len();
    let (mat_a, mat_b) = sample_saltelli_matrices(domains, base_samples, seed)?;

    let mut y_a = Vec::with_capacity(base_samples);
    let mut y_b = Vec::with_capacity(base_samples);
    for s in 0..base_samples {
        let va = eval(&mat_a[s * dim..(s + 1) * dim]);
        let vb = eval(&mat_b[s * dim..(s + 1) * dim]);
        if !va.is_finite() || !vb.is_finite() {
            return Err(TwinError::InvalidParameter {
                field: "model_output",
                value: va,
            });
        }
        y_a.push(va);
        y_b.push(vb);
    }

    // Combined mean & variance over A ∪ B for low-variance denominator.
    let n_ab = (2 * base_samples) as f64;
    let mean_ab = (y_a.iter().sum::<f64>() + y_b.iter().sum::<f64>()) / n_ab;
    let var_ab = (y_a.iter().map(|&y| (y - mean_ab).powi(2)).sum::<f64>()
        + y_b.iter().map(|&y| (y - mean_ab).powi(2)).sum::<f64>())
        / (n_ab - 1.0);

    let mut indices = Vec::with_capacity(dim);
    let mut point = vec![0.0; dim];
    for (j, dom) in domains.iter().enumerate() {
        let mut sum_saltelli_s1 = 0.0;
        let mut sum_sq_a_ab = 0.0;
        for s in 0..base_samples {
            point.copy_from_slice(&mat_a[s * dim..(s + 1) * dim]);
            point[j] = mat_b[s * dim + j];
            let y_ab_j = eval(&point);
            if !y_ab_j.is_finite() {
                return Err(TwinError::InvalidParameter {
                    field: "model_output",
                    value: y_ab_j,
                });
            }
            let diff_a = y_ab_j - y_a[s];
            sum_saltelli_s1 += (y_b[s] - mean_ab) * diff_a;
            sum_sq_a_ab += diff_a * diff_a;
        }
        let denom_s1 = (base_samples as f64) * var_ab.max(1.0e-30);
        let denom_st = 2.0 * denom_s1;
        // Saltelli et al. (2010) recommended pairing:
        // S_1(j) = (1 / (N Var(Y))) * sum (f(B) - mean) * (f(A_B^(j)) - f(A))
        // S_T(j) = (1 / (2 N Var(Y))) * sum (f(A) - f(A_B^(j)))^2  [Jansen 1999]
        let s1 = if var_ab > 1.0e-30 {
            (sum_saltelli_s1 / denom_s1).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let st = if var_ab > 1.0e-30 {
            (sum_sq_a_ab / denom_st).clamp(0.0, 1.0)
        } else {
            0.0
        };
        indices.push(SobolIndex {
            name: dom.name.clone(),
            first_order_s1: s1,
            total_order_st: st.max(s1),
            interaction_share: (st - s1).max(0.0),
        });
    }

    Ok(SobolReport {
        base_samples,
        total_evaluations: base_samples * (dim + 2),
        output_mean: mean_ab,
        output_variance: var_ab,
        indices,
        claim_class: ClaimClass::LongHorizonMeanLoad,
        evidence_regime: EvidenceRegime::NoUsefulBound,
    })
}

/// SVD Jacobian identifiability report exposing observable rank and collinear
/// (unidentifiable) parameter directions.
#[derive(Debug, Clone, PartialEq)]
pub struct IdentifiabilityReport {
    /// Number of scalar observables (Jacobian rows).
    pub observable_count: usize,
    /// Number of parameters (Jacobian columns).
    pub parameter_count: usize,
    /// Descending singular values of the prior-scaled Jacobian `J · diag(σ_prior)`.
    pub singular_values: Vec<f64>,
    /// Effective numerical rank at relative threshold `1e-6 * σ_max`.
    pub numerical_rank: usize,
    /// Condition number `σ_max / σ_min` (`INFINITY` when rank-deficient).
    pub condition_number: f64,
    /// Parameter loadings of the weakest right-singular direction `v_min`
    /// (identifies which parameter combination is collinear / least observable).
    pub weakest_direction: Vec<(String, f64)>,
}

/// Evaluate central-difference prior-scaled Jacobian identifiability via
/// upstream `fs-la::factor::svd_jacobi`.
pub fn analyze_jacobian_identifiability<F>(
    domains: &[ParameterDomain],
    eval_observables: F,
) -> Result<IdentifiabilityReport, TwinError>
where
    F: Fn(&[f64]) -> Vec<f64>,
{
    if domains.is_empty() {
        return Err(TwinError::InvalidInput("domains must be non-empty".into()));
    }
    for d in domains {
        d.validate()?;
    }
    let nominal: Vec<f64> = domains.iter().map(|d| d.nominal).collect();
    let y0 = eval_observables(&nominal);
    let m = y0.len();
    let n = domains.len();
    if m == 0 {
        return Err(TwinError::InvalidInput(
            "observables callback returned empty vector".into(),
        ));
    }

    // Pad with zero rows if m < n so Jacobi SVD receives rows >= cols cleanly.
    let rows = m.max(n);
    let mut jac = vec![0.0; rows * n];
    let mut x_plus = nominal.clone();
    let mut x_minus = nominal;

    for (j, dom) in domains.iter().enumerate() {
        let h = (0.01 * dom.prior_sigma).max(1.0e-9 * dom.nominal.abs().max(1.0));
        x_plus[j] = dom.nominal + h;
        x_minus[j] = dom.nominal - h;
        let yp = eval_observables(&x_plus);
        let ym = eval_observables(&x_minus);
        if yp.len() != m || ym.len() != m {
            return Err(TwinError::InvalidInput(
                "observables vector length changed during finite difference".into(),
            ));
        }
        for i in 0..m {
            // Prior-scaled derivative: (∂y_i / ∂x_j) * σ_prior_j
            let deriv = (yp[i] - ym[i]) / (2.0 * h);
            jac[i * n + j] = deriv * dom.prior_sigma;
        }
        x_plus[j] = dom.nominal;
        x_minus[j] = dom.nominal;
    }

    let (sigma, v_mat) = compute_svd(&jac, rows, n);
    let s_max = sigma.first().copied().unwrap_or(0.0);
    let tol = 1.0e-6 * s_max.max(1.0e-30);
    let numerical_rank = sigma.iter().filter(|&&s| s > tol).count();
    let s_min = sigma.last().copied().unwrap_or(0.0);
    let condition_number = if s_min > tol {
        s_max / s_min
    } else {
        f64::INFINITY
    };

    // Last column of V (n x n row-major) is the weakest singular vector.
    let last_col = n - 1;
    let weakest_direction: Vec<(String, f64)> = domains
        .iter()
        .enumerate()
        .map(|(j, d)| (d.name.clone(), v_mat[j * n + last_col]))
        .collect();

    Ok(IdentifiabilityReport {
        observable_count: m,
        parameter_count: n,
        singular_values: sigma,
        numerical_rank,
        condition_number,
        weakest_direction,
    })
}

/// Candidate bench experiment evaluated for Value of Information (VoI).
#[derive(Debug, Clone, PartialEq)]
pub struct CandidateExperiment {
    /// Experiment identifier (e.g. `"E6-filter-nir"`, `"E7-reseat"`).
    pub id: String,
    /// Human-readable description.
    pub description: String,
    /// Names of parameters directly measured by this experiment.
    pub target_parameters: Vec<String>,
    /// Expected fractional variance reduction on each targeted parameter in `(0, 1]`.
    pub measurement_precision_fraction: f64,
    /// Lab effort or monetary cost in consistent positive units (`> 0`, e.g. hours).
    pub lab_cost_units: f64,
}

/// Ranked Value-of-Information score for one candidate experiment.
#[derive(Debug, Clone, PartialEq)]
pub struct ExperimentVoi {
    /// Experiment identifier.
    pub id: String,
    /// Description.
    pub description: String,
    /// Expected fractional reduction in total output variance `ΔVar / Var(Y)`.
    pub expected_variance_reduction_fraction: f64,
    /// Lab cost in caller units.
    pub lab_cost_units: f64,
    /// Value of Information per unit cost (`variance_reduction / lab_cost_units`).
    pub voi_per_cost: f64,
}

/// Rank candidate bench experiments by Value of Information per unit lab cost
/// using a [`SobolReport`] total-order variance budget.
pub fn rank_experiments_voi(
    sobol: &SobolReport,
    experiments: &[CandidateExperiment],
) -> Result<Vec<ExperimentVoi>, TwinError> {
    if experiments.is_empty() {
        return Err(TwinError::InvalidInput(
            "experiments list must be non-empty".into(),
        ));
    }
    let mut ranked = Vec::with_capacity(experiments.len());
    for exp in experiments {
        if !exp.lab_cost_units.is_finite() || exp.lab_cost_units <= 0.0 {
            return Err(TwinError::InvalidParameter {
                field: "lab_cost_units",
                value: exp.lab_cost_units,
            });
        }
        if !exp.measurement_precision_fraction.is_finite()
            || exp.measurement_precision_fraction <= 0.0
            || exp.measurement_precision_fraction > 1.0
        {
            return Err(TwinError::InvalidParameter {
                field: "measurement_precision_fraction",
                value: exp.measurement_precision_fraction,
            });
        }
        let mut st_sum = 0.0;
        for name in &exp.target_parameters {
            if let Some(idx) = sobol.indices.iter().find(|i| &i.name == name) {
                st_sum += idx.total_order_st;
            }
        }
        // Saturate smoothly so overlapping interactions never exceed 1.0.
        let red = (1.0 - det::exp(-st_sum * exp.measurement_precision_fraction)).clamp(0.0, 1.0);
        ranked.push(ExperimentVoi {
            id: exp.id.clone(),
            description: exp.description.clone(),
            expected_variance_reduction_fraction: red,
            lab_cost_units: exp.lab_cost_units,
            voi_per_cost: red / exp.lab_cost_units,
        });
    }
    ranked.sort_by(|a, b| b.voi_per_cost.total_cmp(&a.voi_per_cost));
    Ok(ranked)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jansen_sobol_separates_main_effects_from_pure_coupling_interactions() {
        // Y = 2*x0 + 3*x0*x1 + 0.1*x2 on [-1, 1]^3:
        // E[x_i] = 0, Var(x_i) = 1/3.
        // Var(2*x0) = 4/3; Var(3*x0*x1) = 9*(1/9) = 1; Var(0.1*x2) = 0.01/3 ≈ 0.00333.
        // Total Var(Y) = 7/3 + 0.00333 = 2.3367.
        // Exact analytical indices:
        // x0: S1 = (4/3)/2.3367 = 0.5706, ST = (4/3 + 1)/2.3367 = 0.9986 (inter = 0.428)
        // x1: S1 = 0.0,                   ST = 1/2.3367 = 0.4279         (pure interaction!)
        // x2: S1 ≈ 0.0014,                ST ≈ 0.0014
        let domains = vec![
            ParameterDomain {
                name: "x0".into(),
                nominal: 0.0,
                prior_sigma: 0.5,
                min: -1.0,
                max: 1.0,
            },
            ParameterDomain {
                name: "x1".into(),
                nominal: 0.0,
                prior_sigma: 0.5,
                min: -1.0,
                max: 1.0,
            },
            ParameterDomain {
                name: "x2".into(),
                nominal: 0.0,
                prior_sigma: 0.5,
                min: -1.0,
                max: 1.0,
            },
        ];
        let rep = compute_jansen_sobol(&domains, 4_096, 2026_0501, |x| {
            2.0 * x[0] + 3.0 * x[0] * x[1] + 0.1 * x[2]
        })
        .expect("sobol");

        let s_x0 = &rep.indices[0];
        let s_x1 = &rep.indices[1];
        let s_x2 = &rep.indices[2];

        assert!((s_x0.first_order_s1 - 0.571).abs() < 0.04, "x0={s_x0:?}");
        assert!((s_x0.total_order_st - 0.999).abs() < 0.04, "x0={s_x0:?}");
        assert!(s_x1.first_order_s1 < 0.04, "x1 main should be ~0: {s_x1:?}");
        assert!((s_x1.total_order_st - 0.428).abs() < 0.04, "x1={s_x1:?}");
        assert!(s_x1.interaction_share > 0.35);
        assert!(s_x2.total_order_st < 0.02);

        // VoI should rank measuring x0 far above measuring x2!
        let exps = vec![
            CandidateExperiment {
                id: "exp-x2".into(),
                description: "Measure low-impact x2".into(),
                target_parameters: vec!["x2".into()],
                measurement_precision_fraction: 0.9,
                lab_cost_units: 1.0,
            },
            CandidateExperiment {
                id: "exp-x0".into(),
                description: "Measure dominant x0".into(),
                target_parameters: vec!["x0".into()],
                measurement_precision_fraction: 0.8,
                lab_cost_units: 2.0,
            },
        ];
        let ranked = rank_experiments_voi(&rep, &exps).expect("voi");
        assert_eq!(ranked[0].id, "exp-x0");
        assert!(ranked[0].voi_per_cost > 10.0 * ranked[1].voi_per_cost);
    }

    #[test]
    fn svd_jacobian_detects_collinear_product_observables_and_breaks_tie_with_direct_sensor() {
        let domains = vec![
            ParameterDomain {
                name: "e_tx".into(),
                nominal: 1.0,
                prior_sigma: 0.1,
                min: 0.7,
                max: 1.3,
            },
            ParameterDomain {
                name: "t_opt".into(),
                nominal: 0.7,
                prior_sigma: 0.07,
                min: 0.5,
                max: 0.9,
            },
            ParameterDomain {
                name: "pde".into(),
                nominal: 0.25,
                prior_sigma: 0.025,
                min: 0.15,
                max: 0.35,
            },
        ];

        // Single end-to-end signal observable E_tx * T_opt * PDE has rank 1 (< 3)!
        let col_rep = analyze_jacobian_identifiability(&domains, |x| vec![x[0] * x[1] * x[2]])
            .expect("collinear svd");
        assert_eq!(col_rep.numerical_rank, 1);
        assert!(col_rep.condition_number.is_infinite());

        // Adding direct E1 photodiode (x[0]) and optical transmission (x[1]) restores full rank 3!
        let full_rep =
            analyze_jacobian_identifiability(&domains, |x| vec![x[0] * x[1] * x[2], x[0], x[1]])
                .expect("full svd");
        assert_eq!(full_rep.numerical_rank, 3);
        assert!(full_rep.condition_number.is_finite());
    }
}
