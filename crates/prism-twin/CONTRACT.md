# CONTRACT: prism-twin

## Purpose and layer
Callback-driven digital-twin orchestration, uncertainty quantification,
imperfect-component trade-space engineering, tolerance allocation, and
anytime-valid multi-lot drift monitoring for PrismSim. Sits strictly at
layer `L4` (ASCENT), sibling to `L5` (`prism-optics`) — must NEVER depend on
`prism-optics` or `fs-render`. Downstream `L6` drivers (`prism-cli` or product
vertical repos) supply forward-model callbacks (`Fn(&[f64]) -> f64`) wired
across `prism-emit`, `prism-optics`, `prism-photodet`, and `prism-acq`.

Layer: `L4` (ASCENT, sibling to L5 LUMEN — must never depend on L5).
Runtime dependencies: `prism-core` (`L1`), `fs-math` (`L0`), `fs-la` (`L1`),
`fs-rand` (`L1`), `fs-evidence` (`UTIL`), `fs-eproc` (`L4`), `fs-fab` (`L4`),
`fs-robust` (`L4`), `fs-toleralloc` (`L4`).

## Public types and semantics
- `VERSION`, `TwinError`.
- `sensitivity`: `ParameterDomain`, `SobolIndex`, `SobolReport`,
  `compute_jansen_sobol`, `IdentifiabilityReport`,
  `analyze_jacobian_identifiability`, `CandidateExperiment`, `ExperimentVoi`,
  `rank_experiments_voi`.
- `trade_space`: `ToleranceFeatureSpec`, `ToleranceStudyReport`,
  `run_tolerance_allocation` (wrapping `fs-toleralloc`), `ArchitectureCandidate`,
  `TradeSpaceEvaluation`, `TradeSpaceReport`, `evaluate_trade_space` (wrapping
  `fs-robust::empirical_cvar` + Pareto frontier extraction).
- `monitor`: `LotMonitor` wrapping `fs-eproc::lot_drift::LotDriftSuite` for
  3-channel Mondrian `(lot_id, regime_id)` drift detection (`prediction_residual`,
  `input_feature`, `interval_covered`) emitting `DriftStatus` and
  `CalibrationStalenessReceipt`.
- `validation`: `BlindValidationConfig`, `BlindValidationReport`,
  `run_blind_validation` wrapping `fs-evidence::discrepancy_models`
  (Kennedy–O'Hagan confounding checks), `fs-evidence::coverage` (stratified
  Clopper–Pearson & Wilson empirical coverage with `Calibration` leakage
  refusal and subgroup demotion), and `fs-eproc::bernoulli` (Howard et al.
  2021 Beta(1/2, 1/2) time-uniform compliance confidence sequences).
- `upstream_bridge` (internal module) — isolates `fs-la`, `fs-fab`,
  `fs-toleralloc`, `fs-robust`, `fs-evidence::{discrepancy_models, coverage}`,
  and `fs-eproc::{lot_drift, bernoulli}` touchpoints.

## Invariants
- Never imports `prism-optics`, `fs-render`, or any `L5`/`L6` crate (enforced
  by `cargo xtask check-layers`).
- Jansen Sobol first-order (`S_1`) and total-order (`S_T`) indices satisfy
  `0 <= S_1 <= S_T <= 1` (up to MC sampling noise) and reproduce analytic
  Sobol benchmarks (Ishigami / additive-interaction functions).
- Tolerance allocations satisfy the exact variance budget via `fs-toleralloc`
  and check nonlinear extremes via `robustness_check`.
- CVaR tail-risk computations delegate directly to `fs-robust::empirical_cvar`.
- Lot-drift monitoring delegates directly to `fs-eproc::lot_drift::LotDriftSuite`
  with strict timestamp monotonicity and zero silent resets.

## Error model
Fallible APIs return `Result<_, TwinError>` without panicking on invalid
domains, singular budgets, non-finite callback outputs, or upstream refusals.

## Determinism class
Strict deterministic (`D0`) using `fs-math::det`, `fs-la::factor::svd_jacobi`,
and `fs-rand::StreamKey` keyed Philox streams.

## Cancellation behavior
Synchronous and bounded by caller-specified sample counts and candidate counts.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None.

## Conformance tests
- `sensitivity`: exact analytic Sobol `S_1`/`S_T` match on a nonlinear
  coupling benchmark (separating main effects from pure interactions), exact
  rank-deficiency detection on collinear product observables (`E_tx * T_opt * PDE`),
  and VoI experiment prioritization.
- `trade_space`: `fs-toleralloc` cost-optimal allocation tightening high-
  sensitivity features and loosening low-sensitivity features with net cost
  savings, plus `fs-robust::empirical_cvar` Pareto frontier identification.
- `monitor`: Mondrian `(lot_id, regime_id)` isolation — stable Lot A remains
  `Stable` while drifted Lot B triggers `Drift` with a non-empty
  `CalibrationStalenessReceipt`.
- `validation`: clean separable blind-holdout pass, Kennedy–O'Hagan collinear
  confounding demotion (`admitted = false`), fail-closed `Calibration` row
  leakage refusal, and unmasked miscalibrated subgroup demotion.

## No-claim boundaries
- Sensitivity, VoI, tolerance, and CVaR trade-space outputs inherit the
  weakest epistemic color of their inputs (`no-useful-bound` on uncalibrated
  priors) and never certify physical yield or regulatory compliance.
