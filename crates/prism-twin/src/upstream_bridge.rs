//! Isolated bridge to upstream `fs-la`, `fs-fab`, `fs-toleralloc`,
//! `fs-robust`, `fs-evidence::{discrepancy_models, coverage}`, and
//! `fs-eproc::{lot_drift, bernoulli}` kernels.

use crate::TwinError;
use fs_eproc::bernoulli::{BernoulliInterval, BernoulliMixtureCs};
use fs_eproc::lot_drift::{
    LotDriftConfig, LotDriftSuite, LotObservation, SegmentKey, SegmentVerdict,
};
use fs_evidence::coverage::{
    CoverageConfig, CoverageObservation, CoverageReport, verify_empirical_coverage,
};
use fs_evidence::discrepancy_models::{
    AuditedDiscrepancyFit, DiscrepancyFamily, DiscrepancyFitConfig, DiscrepancyObservation,
    fit_and_validate_discrepancy,
};
use fs_fab::{CertAvailability, ConstraintKind, Differentiability, FabConstraint, Process, Sense};
use fs_la::factor::svd_jacobi;
use fs_robust::{EmpiricalCvarReport, empirical_cvar};
use fs_toleralloc::{
    Allocation, Feature as TolFeature, RobustnessVerdict, allocate, robustness_check,
};

/// Fit a candidate discrepancy model on `Calibration` rows, check Kennedy–O'Hagan
/// parameter/discrepancy collinearity, and validate on disjoint `HeldOutValidation` rows.
pub(crate) fn run_discrepancy_fit(
    calibration: &[DiscrepancyObservation],
    held_out: &[DiscrepancyObservation],
    family: DiscrepancyFamily,
    cfg: DiscrepancyFitConfig,
) -> Result<AuditedDiscrepancyFit, TwinError> {
    fit_and_validate_discrepancy(calibration, held_out, family, cfg)
        .map_err(|err| TwinError::Upstream(format!("fs-evidence discrepancy_models: {err}")))
}

/// Evaluate stratified empirical coverage (Clopper–Pearson & Wilson CIs) over
/// strictly held-out observations via upstream `fs-evidence::coverage`.
pub(crate) fn run_empirical_coverage(
    observations: &[CoverageObservation],
    cfg: CoverageConfig,
) -> Result<CoverageReport, TwinError> {
    verify_empirical_coverage(observations, cfg)
        .map_err(|err| TwinError::Upstream(format!("fs-evidence coverage: {err}")))
}

/// Compute a Howard et al. (2021) Beta(1/2, 1/2) time-uniform Bernoulli
/// confidence sequence over binary pass/fail outcomes via `fs-eproc::bernoulli`.
pub(crate) fn compute_bernoulli_cs(
    outcomes: &[bool],
    alpha: f64,
) -> Result<BernoulliInterval, TwinError> {
    if outcomes.is_empty() {
        return Err(TwinError::InvalidInput(
            "bernoulli outcomes must be non-empty".into(),
        ));
    }
    let mut cs = BernoulliMixtureCs::new(alpha)
        .map_err(|err| TwinError::Upstream(format!("fs-eproc bernoulli: {err}")))?;
    for &ok in outcomes {
        cs.observe(ok)
            .map_err(|err| TwinError::Upstream(format!("fs-eproc bernoulli observe: {err}")))?;
    }
    cs.interval()
        .map_err(|err| TwinError::Upstream(format!("fs-eproc bernoulli interval: {err}")))?
        .ok_or_else(|| TwinError::InvalidInput("bernoulli interval unavailable".into()))
}

/// Check whether an allocated machining/assembly tolerance respects a
/// subtractive shop-floor capability floor via upstream `fs-fab::FabConstraint`.
/// Returns `None` when feasible, or `Some(required_delta)` when the tolerance
/// is tighter than the machineable floor.
pub(crate) fn check_min_machinable_tolerance(allocated: f64, min_floor: f64) -> Option<f64> {
    let constraint = FabConstraint {
        name: "subtractive-min-tolerance",
        kind: ConstraintKind::Fabrication(Process::Subtractive),
        differentiability: Differentiability::Differentiable,
        cert: CertAvailability::Heuristic,
        sense: Sense::AtLeast,
        limit: min_floor,
        units: "feature-units",
    };
    constraint.repair(allocated).map(|r| r.delta)
}

/// Compute singular values and right singular vectors (`V`, row-major `cols x cols`)
/// of an `m x n` row-major matrix via upstream `fs-la::factor::svd_jacobi`.
pub(crate) fn compute_svd(matrix: &[f64], rows: usize, cols: usize) -> (Vec<f64>, Vec<f64>) {
    let svd = svd_jacobi(matrix, rows, cols);
    (svd.sigma, svd.v)
}

/// Allocate cost-optimal tolerances via upstream `fs-toleralloc::allocate`.
pub(crate) fn allocate_tolerances(
    features: &[TolFeature],
    variance_budget: f64,
    k_sigma: f64,
) -> Result<Allocation, TwinError> {
    allocate(features, variance_budget, k_sigma)
        .map_err(|err| TwinError::Upstream(format!("fs-toleralloc allocate: {err:?}")))
}

/// Check tolerance-allocation linearization against sampled `±t` corner QoIs
/// via upstream `fs-toleralloc::robustness_check`.
pub(crate) fn check_tolerance_robustness(
    allocation: &Allocation,
    extreme_qois: &[f64],
    nominal_qoi: f64,
    k_sigma: f64,
    margin: f64,
) -> Result<RobustnessVerdict, TwinError> {
    robustness_check(allocation, extreme_qois, nominal_qoi, k_sigma, margin)
        .map_err(|err| TwinError::Upstream(format!("fs-toleralloc robustness_check: {err:?}")))
}

/// Compute exact finite-sample Rockafellar–Uryasev CVaR via upstream
/// `fs-robust::empirical_cvar`.
pub(crate) fn compute_empirical_cvar(
    samples: &[f64],
    alpha: f64,
) -> Result<EmpiricalCvarReport, TwinError> {
    empirical_cvar(samples, alpha)
        .map_err(|err| TwinError::Upstream(format!("fs-robust empirical_cvar: {err:?}")))
}

/// Thin wrapper around upstream `fs-eproc::lot_drift::LotDriftSuite`.
pub(crate) struct BridgedLotDriftSuite {
    inner: LotDriftSuite,
}

impl BridgedLotDriftSuite {
    pub(crate) fn try_new(config: LotDriftConfig) -> Result<Self, TwinError> {
        let inner = LotDriftSuite::try_new(config)
            .map_err(|err| TwinError::Upstream(format!("fs-eproc LotDriftSuite: {err}")))?;
        Ok(Self { inner })
    }

    pub(crate) fn register_segment(
        &mut self,
        lot_id: &str,
        regime_id: &str,
        reference_residuals: Vec<f64>,
        reference_inputs: Vec<f64>,
    ) -> Result<(), TwinError> {
        let key = SegmentKey::try_new(lot_id, regime_id)
            .map_err(|err| TwinError::Upstream(format!("fs-eproc SegmentKey: {err}")))?;
        self.inner
            .register_segment(key, reference_residuals, reference_inputs)
            .map_err(|err| TwinError::Upstream(format!("fs-eproc register_segment: {err}")))
    }

    pub(crate) fn observe(
        &mut self,
        lot_id: &str,
        regime_id: &str,
        timestamp_s: f64,
        prediction_residual: Option<f64>,
        input_feature: Option<f64>,
        interval_covered: Option<bool>,
    ) -> Result<SegmentVerdict, TwinError> {
        let segment = SegmentKey::try_new(lot_id, regime_id)
            .map_err(|err| TwinError::Upstream(format!("fs-eproc SegmentKey: {err}")))?;
        let obs = LotObservation {
            segment,
            timestamp_s,
            prediction_residual,
            input_feature,
            interval_covered,
        };
        self.inner
            .observe(&obs)
            .map_err(|err| TwinError::Upstream(format!("fs-eproc observe: {err}")))
    }

    #[must_use]
    pub(crate) fn drift_log_threshold(&self) -> f64 {
        self.inner.drift_log_threshold()
    }
}
