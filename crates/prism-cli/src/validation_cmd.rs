//! Slice 6 `prism` CLI subcommands:
//! - `prism blind-score [--confounded] [--miscalibrated-stratum]`: custody-sealed
//!   out-of-sample predictive validation (`fs-evidence::{discrepancy_models, coverage}`
//!   + `fs-eproc::bernoulli`).
//! - `prism verify-package [--tamper]`: constructs a content-addressed BLAKE3
//!   Merkle `fs_package::EvidencePackage`, serializes canonical schema-v9 JSON,
//!   and re-verifies it independently through the zero-solver `fs_checker::check_json`.

use fs_checker::{CheckReport, check_json};
use fs_evidence::{ClaimClass, EvidenceRegime};
use fs_package::{Claim, EvidencePackage, Provenance};
use prism_twin::validation::{
    BlindValidationConfig, CoverageObservation, CoveragePartition, DiscrepancyObservation,
    DiscrepancyPartition, run_blind_validation,
};
use std::collections::BTreeMap;

fn make_discrepancy_row(
    id: &str,
    partition: DiscrepancyPartition,
    regime: &str,
    range_norm: f64,
    model_pred: f64,
    reference_obs: f64,
    sens: Vec<f64>,
) -> DiscrepancyObservation {
    let mut pi_groups = BTreeMap::new();
    pi_groups.insert("range_norm".into(), range_norm);
    DiscrepancyObservation {
        observation_id: id.into(),
        partition,
        regime: regime.into(),
        pi_groups,
        model_pred,
        reference_obs,
        obs_sigma: 0.5,
        unit: "mm".into(),
        param_sensitivities: sens,
    }
}

fn make_coverage_row(id: &str, stratum: &str, covered: bool) -> CoverageObservation {
    CoverageObservation {
        observation_id: id.into(),
        partition: CoveragePartition::BlindHoldout,
        stratum: stratum.into(),
        qoi_name: "range_error_mm".into(),
        unit: "mm".into(),
        interval_lo: -4.5,
        interval_hi: 4.5,
        observed_truth: if covered { 1.4 } else { 8.8 },
        weight: 1.0,
    }
}

/// Run `prism blind-score [--confounded] [--miscalibrated-stratum]`.
pub(crate) fn run_blind_score_json(args: &[String]) -> Result<String, String> {
    let mut confounded = false;
    let mut miscalibrated_stratum = false;
    for arg in args {
        match arg.as_str() {
            "--confounded" => confounded = true,
            "--miscalibrated-stratum" => miscalibrated_stratum = true,
            other => return Err(format!("unknown option {other:?}")),
        }
    }

    let mut cal = Vec::new();
    for i in 0_u32..12 {
        let x = 0.2 + 0.07 * f64::from(i);
        let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
        let pred = 25.0 * x;
        let obs = pred + 0.35 + 1.15 * x + 0.09 * sign;
        let sens = if confounded {
            vec![x]
        } else {
            vec![sign * (1.0 - (x - 0.58).abs())]
        };
        cal.push(make_discrepancy_row(
            &format!("cal-{i:02}"),
            DiscrepancyPartition::Calibration,
            "dry-25m",
            x,
            pred,
            obs,
            sens,
        ));
    }

    let mut held = Vec::new();
    let mut cov = Vec::new();
    let mut passes = Vec::new();
    for i in 0_u32..24 {
        let x = 0.22 + 0.03 * f64::from(i);
        let sign = if i % 2 == 0 { 1.0 } else { -1.0 };
        let pred = 25.0 * x;
        let obs = pred + 0.35 + 1.15 * x + 0.08 * sign;
        let stratum = match i / 8 {
            0 => "dry-25m",
            1 => "dust-30m",
            _ => "wet-ore-20m",
        };
        held.push(make_discrepancy_row(
            &format!("blind-{i:02}"),
            DiscrepancyPartition::HeldOutValidation,
            stratum,
            x,
            pred,
            obs,
            vec![],
        ));
        let hit = !(miscalibrated_stratum && stratum == "wet-ore-20m" && i >= 18);
        cov.push(make_coverage_row(&format!("cov-{i:02}"), stratum, hit));
        passes.push(hit);
    }

    let rep = run_blind_validation(&cal, &held, &cov, &passes, BlindValidationConfig::default())
        .map_err(|e| e.to_string())?;
    Ok(format_blind_score_json(&rep))
}

fn format_blind_score_json(rep: &prism_twin::validation::BlindValidationReport) -> String {
    let strata_json: Vec<String> = rep
        .coverage
        .strata
        .iter()
        .map(|s| {
            format!(
                "    {{\"stratum\": {:?}, \"n\": {}, \"covered\": {}, \"empirical_rate\": {:.4}, \
                 \"clopper_pearson_ci\": [{:.4}, {:.4}], \"wilson_ci\": [{:.4}, {:.4}], \
                 \"verdict\": {:?}}}",
                s.stratum,
                s.n,
                s.covered,
                s.empirical_rate,
                s.clopper_pearson_lo,
                s.clopper_pearson_hi,
                s.wilson_lo,
                s.wilson_hi,
                s.verdict.as_str(),
            )
        })
        .collect();

    format!(
        "{{\n  \"schema\": \"prismsim.slice6.blind_score.v1\",\n  \
         \"claim_class\": \"{}\",\n  \
         \"evidence_regime\": \"{}\",\n  \
         \"no_claim\": \"Custody-sealed out-of-sample predictive validation over disjoint \
         Calibration and BlindHoldout rows; demonstrates KO confounding refusal and subgroup \
         coverage checks without claiming field certification.\",\n  \
         \"overall_validation_passed\": {},\n  \
         \"discrepancy\": {{\n    \
           \"calibration_count\": {},\n    \
           \"held_out_count\": {},\n    \
           \"identifiability\": {:?},\n    \
           \"held_out_empirical_coverage\": {:.4},\n    \
           \"band_passed\": {},\n    \
           \"admitted\": {},\n    \
           \"fit_digest\": {:?}\n  }},\n  \
         \"coverage\": {{\n    \
           \"nominal_coverage\": {:.2},\n    \
           \"multiplicity_policy\": {:?},\n    \
           \"overall_verdict\": {:?},\n    \
           \"demotion_triggered\": {},\n    \
           \"failed_strata\": {:?},\n    \
           \"thin_strata\": {:?},\n    \
           \"report_digest\": {:?},\n    \
           \"strata\": [\n{}\n    ]\n  }},\n  \
         \"bernoulli_compliance_cs\": {{\n    \
           \"n\": {},\n    \
           \"empirical_mean\": {:.4},\n    \
           \"time_uniform_lo\": {:.4},\n    \
           \"time_uniform_hi\": {:.4}\n  }}\n}}",
        rep.claim_class.code(),
        rep.evidence_regime.code(),
        rep.overall_validation_passed,
        rep.discrepancy.calibration_count,
        rep.discrepancy.held_out.held_out_count,
        rep.discrepancy.identifiability.as_str(),
        rep.discrepancy.held_out.empirical_coverage,
        rep.discrepancy.held_out.band_passed,
        rep.discrepancy.admitted,
        format!("{:016x}", rep.discrepancy.fit_digest.0),
        rep.coverage.nominal_coverage,
        rep.coverage.multiplicity_policy,
        rep.coverage.overall_verdict.as_str(),
        rep.coverage.demotion_triggered,
        rep.coverage.failed_strata,
        rep.coverage.thin_strata,
        format!("{:016x}", rep.coverage.report_digest.0),
        strata_json.join(",\n"),
        rep.compliance_cs.n,
        rep.compliance_cs.mean,
        rep.compliance_cs.lo,
        rep.compliance_cs.hi,
    )
}

fn verdict_label(report: &CheckReport) -> &'static str {
    if report.passed() { "pass" } else { "fail" }
}

/// Run `prism verify-package [--tamper]`.
pub(crate) fn run_verify_package_json(args: &[String]) -> Result<String, String> {
    let mut tamper = false;
    for arg in args {
        match arg.as_str() {
            "--tamper" => tamper = true,
            other => return Err(format!("unknown option {other:?}")),
        }
    }

    let prov = Provenance::new(
        format!("prismsim-{}", env!("CARGO_PKG_VERSION")),
        "frankensim.lock:2bfd90e021",
    );
    let pkg = EvidencePackage::new(prov)
        .with_claim(Claim::estimated(
            "prism-slice1-range-bias-mm",
            "Slice 1 thin-lens + SiPM + Vernier range recovery error < 0.35 m at 25 m",
            "prism-cli::run_slice1_spine",
            0.12,
        ))
        .with_claim(Claim::estimated(
            "prism-slice4-mc-parity",
            "Slice 4 forced-first-collision multiple-scatter MC parity vs single-scatter",
            "prism-optics::mc_falsifier",
            0.0026,
        ))
        .with_claim(Claim::estimated(
            "prism-slice5-toleralloc-savings",
            "Slice 5 fs-toleralloc GD&T cost reduction at preserved 3-sigma QoI budget",
            "prism-twin::run_tolerance_allocation",
            0.038,
        ))
        .with_claim(Claim::estimated(
            "prism-slice6-blind-coverage",
            "Slice 6 custody-sealed blind-holdout coverage across dry/dust/wet-ore strata",
            "prism-twin::run_blind_validation",
            0.05,
        ));

    let expected_root = pkg
        .try_merkle_root()
        .map_err(|e| format!("merkle root: {e:?}"))?;
    let mut serialized = pkg.to_json().map_err(|e| format!("to_json: {e:?}"))?;
    if tamper {
        let mutated = serialized.replacen("Slice 1 thin-lens", "Slice 1 TAMPERED", 1);
        if mutated == serialized {
            return Err("tamper injection failed to mutate serialized package".into());
        }
        serialized = mutated;
    }

    // Independently re-verify canonical schema-v9 JSON via zero-solver fs-checker.
    let report = check_json(&serialized, Some(expected_root), None);
    let findings_json: Vec<String> = report
        .findings()
        .iter()
        .map(|f| format!("{{\"kind\": {:?}, \"detail\": {:?}}}", f.kind, f.detail))
        .collect();
    let b = report.breakdown();

    Ok(format!(
        "{{\n  \"schema\": \"prismsim.slice6.verify_package.v1\",\n  \
         \"claim_class\": \"{}\",\n  \
         \"evidence_regime\": \"{}\",\n  \
         \"no_claim\": \"Zero-solver fs-checker re-verification of a content-addressed BLAKE3 \
         schema-v9 EvidencePackage; verifies structural integrity and root binding without \
         asserting third-party physical certification.\",\n  \
         \"checker_protocol_version\": {},\n  \
         \"package_format_version\": {},\n  \
         \"tamper_injected\": {},\n  \
         \"expected_merkle_root\": {:?},\n  \
         \"recomputed_merkle_root\": {:?},\n  \
         \"checker_decision_hash\": {:?},\n  \
         \"verdict\": {:?},\n  \
         \"decision_hash_valid\": {},\n  \
         \"color_breakdown\": {{\"verified\": {}, \"validated\": {}, \"estimated\": {}, \"waived\": {}}},\n  \
         \"findings\": [{}],\n  \
         \"package_json_bytes\": {}\n}}",
        ClaimClass::ConservedQuantity.code(),
        EvidenceRegime::NoUsefulBound.code(),
        fs_checker::CHECKER_PROTOCOL_VERSION,
        fs_checker::CHECKER_SUPPORTED_PACKAGE_FORMAT,
        tamper,
        expected_root.to_hex(),
        report.merkle_root().to_hex(),
        report.decision_hash().to_hex(),
        verdict_label(&report),
        report.validate_decision_hash(),
        b.verified,
        b.validated,
        b.estimated,
        b.waived,
        findings_json.join(", "),
        serialized.len(),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn verify_package_passes_clean_and_catches_single_value_tamper() {
        let clean = run_verify_package_json(&[]).expect("clean verify");
        assert!(clean.contains("\"verdict\": \"pass\""));
        assert!(clean.contains("\"decision_hash_valid\": true"));
        assert!(clean.contains("\"estimated\": 4"));

        let tampered = run_verify_package_json(&["--tamper".into()]).expect("tampered verify");
        assert!(tampered.contains("\"verdict\": \"fail\""));
        assert!(tampered.contains("\"tamper_injected\": true"));
        assert_ne!(clean, tampered);
    }
}
