//! Custody-sealed out-of-sample predictive validation combining:
//! - Multi-family discrepancy estimation & Kennedy–O'Hagan confounding checks
//!   (`fs-evidence::discrepancy_models`),
//! - Stratified finite-sample empirical coverage (Clopper–Pearson & Wilson CIs
//!   with Bonferroni multiplicity control & subgroup demotion via
//!   `fs-evidence::coverage`), and
//! - Time-uniform anytime-valid Bernoulli compliance confidence sequences
//!   (`fs-eproc::bernoulli`).

use crate::TwinError;
use crate::upstream_bridge::{compute_bernoulli_cs, run_discrepancy_fit, run_empirical_coverage};
pub use fs_eproc::bernoulli::BernoulliInterval;
pub use fs_evidence::coverage::{
    CoverageConfig, CoverageObservation, CoveragePartition, CoverageReport, CoverageVerdict,
    StratumCoverageSummary,
};
pub use fs_evidence::discrepancy_models::{
    AuditedDiscrepancyFit, DiscrepancyFamily, DiscrepancyFitConfig, DiscrepancyObservation,
    DiscrepancyPartition, IdentifiabilityOutcome,
};
use fs_evidence::{ClaimClass, EvidenceRegime};

/// Configuration frozen prior to unsealing the blind-holdout evaluation set.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BlindValidationConfig {
    /// Candidate discrepancy model family frozen before held-out scoring.
    pub discrepancy_family: DiscrepancyFamily,
    /// Discrepancy fitting & Kennedy–O'Hagan identifiability thresholds.
    pub discrepancy_cfg: DiscrepancyFitConfig,
    /// Stratified empirical coverage configuration.
    pub coverage_cfg: CoverageConfig,
    /// Significance level `alpha` in `(0, 1)` for the anytime-valid Bernoulli
    /// compliance confidence sequence (`1 - alpha` simultaneous confidence).
    pub compliance_cs_alpha: f64,
}

impl Default for BlindValidationConfig {
    fn default() -> Self {
        Self {
            discrepancy_family: DiscrepancyFamily::LinearPiTrend {
                ridge: 1.0e-6,
                predictive_z: 2.0,
            },
            discrepancy_cfg: DiscrepancyFitConfig {
                separable_calibration: false,
                required_held_out_coverage: 0.90,
                ..DiscrepancyFitConfig::default()
            },
            coverage_cfg: CoverageConfig::default(),
            compliance_cs_alpha: 0.05,
        }
    }
}

/// Complete custody-sealed predictive validation report over strictly disjoint
/// calibration and blind-holdout partitions.
#[derive(Debug, Clone, PartialEq)]
pub struct BlindValidationReport {
    /// Audited Kennedy–O'Hagan discrepancy fit & held-out band check.
    pub discrepancy: AuditedDiscrepancyFit,
    /// Stratified empirical coverage report across blind-holdout strata.
    pub coverage: CoverageReport,
    /// Time-uniform Bernoulli confidence sequence over blind-holdout spec passes.
    pub compliance_cs: BernoulliInterval,
    /// True iff discrepancy was admitted (not confounded + held-out band passed)
    /// AND stratified coverage was `Calibrated` with no subgroup demotion.
    pub overall_validation_passed: bool,
    /// Explicit evidence claim class.
    pub claim_class: ClaimClass,
    /// Explicit evidence regime.
    pub evidence_regime: EvidenceRegime,
}

/// Execute custody-sealed out-of-sample predictive validation.
///
/// Fails closed on any partition leakage (`Calibration` rows inside held-out or
/// coverage slices), duplicate observation IDs, or invalid thresholds.
pub fn run_blind_validation(
    calibration_rows: &[DiscrepancyObservation],
    held_out_rows: &[DiscrepancyObservation],
    coverage_rows: &[CoverageObservation],
    compliance_passes: &[bool],
    cfg: BlindValidationConfig,
) -> Result<BlindValidationReport, TwinError> {
    let discrepancy = run_discrepancy_fit(
        calibration_rows,
        held_out_rows,
        cfg.discrepancy_family,
        cfg.discrepancy_cfg,
    )?;
    let coverage = run_empirical_coverage(coverage_rows, cfg.coverage_cfg)?;
    let compliance_cs = compute_bernoulli_cs(compliance_passes, cfg.compliance_cs_alpha)?;

    let overall_validation_passed = discrepancy.admitted
        && !coverage.demotion_triggered
        && coverage.overall_verdict == CoverageVerdict::Calibrated;

    Ok(BlindValidationReport {
        discrepancy,
        coverage,
        compliance_cs,
        overall_validation_passed,
        claim_class: ClaimClass::LongHorizonMeanLoad,
        evidence_regime: EvidenceRegime::NoUsefulBound,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn make_obs(
        id: &str,
        partition: DiscrepancyPartition,
        regime: &str,
        range_pi: f64,
        model_pred: f64,
        ref_obs: f64,
        sens: Vec<f64>,
    ) -> DiscrepancyObservation {
        let mut pi_groups = BTreeMap::new();
        pi_groups.insert("range_norm".into(), range_pi);
        DiscrepancyObservation {
            observation_id: id.into(),
            partition,
            regime: regime.into(),
            pi_groups,
            model_pred,
            reference_obs: ref_obs,
            obs_sigma: 0.5,
            unit: "mm".into(),
            param_sensitivities: sens,
        }
    }

    fn make_cov(id: &str, stratum: &str, hit: bool) -> CoverageObservation {
        CoverageObservation {
            observation_id: id.into(),
            partition: CoveragePartition::BlindHoldout,
            stratum: stratum.into(),
            qoi_name: "range_error_mm".into(),
            unit: "mm".into(),
            interval_lo: -5.0,
            interval_hi: 5.0,
            observed_truth: if hit { 1.5 } else { 9.5 },
            weight: 1.0,
        }
    }

    #[test]
    fn clean_separable_blind_holdout_passes_discrepancy_coverage_and_bernoulli_cs() {
        // True additive discrepancy is 0.4 + 1.2 * range_pi; parameter sensitivity
        // alternates sign (orthogonal to intercept & linear trend -> well identified!).
        let mut cal = Vec::new();
        for i in 0..12 {
            let x = 0.2 + 0.07 * f64::from(i);
            let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
            let noise = 0.1 * sign;
            let pred = 20.0 * x;
            let obs = pred + 0.4 + 1.2 * x + noise;
            cal.push(make_obs(
                &format!("cal-{i:02}"),
                DiscrepancyPartition::Calibration,
                "dry-25m",
                x,
                pred,
                obs,
                vec![sign * (1.0 - (x - 0.58).abs())],
            ));
        }

        let mut held = Vec::new();
        let mut cov = Vec::new();
        let mut passes = Vec::new();
        for i in 0..16 {
            let x = 0.25 + 0.04 * f64::from(i);
            let pred = 20.0 * x;
            let obs = pred + 0.4 + 1.2 * x + if i % 2 == 0 { 0.08 } else { -0.08 };
            held.push(make_obs(
                &format!("val-{i:02}"),
                DiscrepancyPartition::HeldOutValidation,
                "dry-25m",
                x,
                pred,
                obs,
                vec![],
            ));
            let stratum = if i < 8 { "dry-25m" } else { "dust-30m" };
            cov.push(make_cov(&format!("cov-{i:02}"), stratum, true));
            passes.push(true);
        }

        let rep =
            run_blind_validation(&cal, &held, &cov, &passes, BlindValidationConfig::default())
                .expect("clean blind validation");
        assert!(rep.discrepancy.admitted, "fit={:?}", rep.discrepancy);
        assert_eq!(rep.coverage.overall_verdict, CoverageVerdict::Calibrated);
        assert!(!rep.coverage.demotion_triggered);
        assert!(rep.overall_validation_passed);
        assert!((rep.compliance_cs.mean - 1.0).abs() < 1.0e-12);
        assert!(rep.compliance_cs.lo > 0.65 && rep.compliance_cs.lo < 1.0);
    }

    #[test]
    fn kennedy_ohagan_collinear_sensitivity_demotes_confounded_fit() {
        // Parameter sensitivity equals [1.0, range_pi] — exact collinearity with
        // LinearPiTrend basis! Must be flagged Confounded and NOT admitted.
        let mut cal = Vec::new();
        for i in 0..10 {
            let x = 0.1 + 0.1 * f64::from(i);
            let pred = 10.0 * x;
            let obs = pred + 0.5 + 1.0 * x;
            cal.push(make_obs(
                &format!("cal-c-{i:02}"),
                DiscrepancyPartition::Calibration,
                "dry-25m",
                x,
                pred,
                obs,
                vec![x],
            ));
        }
        let mut held = Vec::new();
        let mut cov = Vec::new();
        for i in 0..8 {
            let x = 0.2 + 0.08 * f64::from(i);
            let pred = 10.0 * x;
            held.push(make_obs(
                &format!("val-c-{i:02}"),
                DiscrepancyPartition::HeldOutValidation,
                "dry-25m",
                x,
                pred,
                pred + 0.5 + 1.0 * x,
                vec![],
            ));
            cov.push(make_cov(&format!("cov-c-{i:02}"), "dry-25m", true));
        }

        let rep = run_blind_validation(
            &cal,
            &held,
            &cov,
            &[true; 8],
            BlindValidationConfig::default(),
        )
        .expect("confounded validation runs and demotes");
        assert_eq!(rep.discrepancy.identifiability.as_str(), "confounded");
        assert!(!rep.discrepancy.admitted);
        assert!(!rep.overall_validation_passed);
    }

    #[test]
    fn calibration_leakage_refuses_and_miscalibrated_subgroup_cannot_be_masked() {
        // 1. Calibration row leaked into coverage slice must refuse fail-closed.
        let leaked = vec![CoverageObservation {
            observation_id: "leak-1".into(),
            partition: CoveragePartition::Calibration,
            stratum: "dry-25m".into(),
            qoi_name: "range_error_mm".into(),
            unit: "mm".into(),
            interval_lo: -5.0,
            interval_hi: 5.0,
            observed_truth: 0.0,
            weight: 1.0,
        }];
        let err = run_empirical_coverage(&leaked, CoverageConfig::default())
            .expect_err("calibration leakage must fail closed");
        assert!(err.to_string().contains("leak-1") || err.to_string().contains("calibration"));

        // 2. High aggregate coverage (40/40 in dry-25m) MUST NOT mask a miscalibrated
        //    wet-ore subgroup (2/10 hits = 20% << 90%).
        let mut cov = Vec::new();
        for i in 0..40 {
            cov.push(make_cov(&format!("dry-{i:02}"), "dry-25m", true));
        }
        for i in 0..10 {
            cov.push(make_cov(&format!("wet-{i:02}"), "wet-ore", i < 2));
        }
        let report = run_empirical_coverage(&cov, CoverageConfig::default()).expect("coverage");
        assert_eq!(report.overall_verdict, CoverageVerdict::Miscalibrated);
        assert!(report.demotion_triggered);
        assert_eq!(report.failed_strata, vec!["wet-ore".to_string()]);
    }
}
