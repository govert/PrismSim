# CONTRACT: prism-cli

## Purpose and layer
Top-level runnable `prism` command-line driver for PrismSim. Orchestrates
L5 optical transport (`prism-optics`), L1 data contracts (`prism-core`), L3
imperfect emitters & advisory safety (`prism-emit`), L3 photodetection
(`prism-photodet` Campbell/FFT-CF + optional event-MC auditor), and L3
acquisition (`prism-acq` wideband AFE + imperfect ADC + bit-exact dual-bank
Vernier accumulator), and L4 imperfect-component trade-space, tolerance
allocation, sensitivity/VoI, and Mondrian lot-drift monitoring (`prism-twin`)
via `prism run`, `prism optics`, `prism safety`, `prism transport`,
`prism sensitivity`, `prism next-experiment`, `prism toleralloc`,
`prism trade-space`, `prism monitor`, `prism blind-score`,
`prism verify-package`, and `prism rtl-vectors`.

Layer: `L6` (HELM). Runtime dependencies: `prism-core` (`L1`), `prism-emit`
(`L3`), `prism-photodet` (`L3`), `prism-acq` (`L3`), `prism-twin` (`L4`),
`prism-optics` (`L5`), `fs-math` (`L1`), `fs-qty` (`UTIL`),
`fs-evidence` (`UTIL`), `fs-io` (`L2`), `fs-package` (`L6`), `fs-checker` (`L6`).

## Public types and semantics
- Binary `prism` with subcommands:
  - `prism run [OPTIONS]` — executes the Slice 1 deterministic
    photon-to-accumulator spine (including optional `--mc-audit <N>` per-cell
    event-MC cross-check) and prints a structured JSON summary carrying
    explicit `claim_class`, `evidence_regime`, and `no_claim` disclosures.
  - `prism optics [OPTIONS]` — executes the Slice 2 real-glass dispersion,
    `SequentialLens` 3D overlap `O(R)`, `fs-asbuilt` 2D/3D carrier alignment,
    bandpass filter OOB NIR leakage & Airy Fresnel, and frozen diffuser speckle
    audit, emitting a deterministic JSON report with explicit `no_claim` framing.
  - `prism safety [OPTIONS]` — executes the Slice 3 `fs-phs` passive RLC pulser
    discharge, electro-thermal/chirp diode emission, multi-stress Weibull wear-out
    + COD empirical-wall check, and advisory IEC 60825-1:2014 & IEC 60079-28
    single-fault safety matrix.
  - `prism transport [OPTIONS]` — executes the Slice 4 Hapke granular BRDF,
    layered `EmpiricalDust` audited against upstream Lorenz–Mie, `WindowFouling`
    + `StrayLedger`, and control-variate multiple-scatter MC falsifier emitting
    the Error Budget Pie JSON.
  - `prism sensitivity`, `prism next-experiment`, `prism toleralloc`,
    `prism trade-space`, `prism monitor` — execute the Slice 5 L4 `prism-twin`
    Owen-scrambled Sobol QMC sensitivity & SVD identifiability, VoI bench
    planner, `fs-toleralloc` + `fs-fab` tolerance allocation, `fs-robust`
    Quality–TMC–Reliability CVaR Pareto trade-space, and `fs-eproc` 3-channel
    Mondrian lot-drift monitor over coupled L3/L5 physics callbacks.
  - `prism blind-score` — executes Slice 6 custody-sealed out-of-sample
    predictive validation (`fs-evidence::discrepancy_models` KO confounding,
    `fs-evidence::coverage` stratified Clopper–Pearson/Wilson empirical
    coverage, and `fs-eproc::bernoulli` compliance confidence sequences).
  - `prism verify-package` — constructs a content-addressed BLAKE3 schema-v9
    `fs-package::EvidencePackage`, serializes canonical JSON, and re-verifies
    it independently via zero-solver `fs-checker::check_json` (including
    `--tamper` verification).
  - `prism rtl-vectors [OPTIONS]` — emits deterministic quarantined
    (`ADPT-2026-07`) dual-bank Vernier verification vectors for out-of-process
    HDL cross-checks.
  - `prism version` / `prism --help` — reports workspace crate versions and
    usage.
- `upstream_bridge` (internal module) — isolates medium-velocity upstream
  `fs-evidence` / `fs-io` touchpoints.

## Invariants
- Every user-facing report explicitly emits `claim_class`, `evidence_regime`,
  and `no_claim` boundaries; never emits hardcoded `verified: true` or
  `certified: true` verdicts.
- Zero third-party CLI dependencies (`std::env::args` only, honoring Decalogue
  P1).
- Every non-`TOOL` PrismSim library crate is reachable from `prism-cli`.

## Error model
Returns non-zero `ExitCode` with a clear diagnostic on `stderr` for invalid
subcommands, flags, or physics/acquisition validation errors; never panics on
bad CLI arguments.

## Determinism class
Strict deterministic (`D0`): identical CLI invocations (including `--mc-audit`
and `prism optics`) emit bit-identical `stdout` JSON payloads.

## Cancellation behavior
Synchronous, bounded execution.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None.

## Conformance tests
- End-to-end deterministic `prism run` test verifying range recovery within
  physical EMG+AFE group-delay bounds, zero A/B divergence, optional event-MC
  audit execution, and explicit `no_claim` framing.
- End-to-end deterministic `prism optics` test verifying Slice 2 schema,
  `fs-asbuilt` R8 noise-screen & clearance reporting, and explicit `no_claim`.
- End-to-end deterministic `prism safety` test + cross-crate electro-thermal
  causal ablation test (`prism-emit` -> `prism-optics` filter detuning +
  `prism-photodet` `V_br(T)` shift).
- End-to-end deterministic `prism transport` test verifying Slice 4 schema,
  window-glare `StrayLedger` dominance, and Error Budget Pie output.
- End-to-end deterministic Slice 5 `prism-twin` CLI tests verifying Sobol/SVD
  rank-1 vs. rank-5 identifiability, VoI experiment ranking, `fs-toleralloc`
  robustness confirmation, CVaR Pareto dominance flagging, and Mondrian
  `LOT-A` stable vs. `LOT-B` drifted `CalibrationStalenessReceipt`.
- Deterministic `prism rtl-vectors` test verifying `ADPT-2026-07` quarantine
  framing and exact `63`-shot Vernier metadata.
- End-to-end deterministic Slice 6 `prism blind-score` and `prism verify-package`
  tests verifying clean pass, KO confounding refusal, subgroup miscalibration
  demotion, and zero-solver `fs-checker` Merkle-root tamper detection.

## No-claim boundaries
- All `prism` CLI outputs represent modeled, verification, or advisory results
  carrying explicit `claim_class`, `evidence_regime`, and `no_claim` boundaries,
  and never assert third-party regulatory sign-off or uncalibrated field
  certification.
