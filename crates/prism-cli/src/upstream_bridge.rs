//! Isolated bridge to medium-velocity upstream `fs-evidence` / `fs-io`
//! metadata helpers for `prism-cli`.

use fs_evidence::{ClaimClass, EvidenceRegime};

/// Return the honest Slice 1 doctrine claim-class code for scaffold reports.
#[must_use]
pub(crate) fn slice1_claim_class_code() -> &'static str {
    ClaimClass::ConservedQuantity.code()
}

/// Return the honest Slice 1 evidence-regime code (scaffold carries no
/// external validation or calibration bound yet).
#[must_use]
pub(crate) fn slice1_evidence_regime_code() -> &'static str {
    EvidenceRegime::NoUsefulBound.code()
}
