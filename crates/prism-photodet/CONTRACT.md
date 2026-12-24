# CONTRACT: prism-photodet

## Purpose and layer
Photodetector forward and auditing models for active optical instruments:
2D microcell SiPM/SPAD/APD/PIN physics (`V_br(T)`, `V_ov` laws, series-resistor
anode droop, microcell saturation and first-arrival timing walk), exact `[S]`
Campbell cumulants and `fs-fft`-backed FFT characteristic-function (`FFT-CF`)
propagation near clipping rails, and an independent `[F]` Philox-keyed per-cell
event Monte Carlo auditor with microcell recovery memory, Borel prompt optical
crosstalk, and Hawkes delayed afterpulsing. In Slice 3, exposes
`SipmBiasThermalComponent` implementing FrankenSim's `COMPONENT_CONTRACT_V1`.

Layer: `L3` (FLUX). Runtime dependencies: `prism-core` (`L1`), `fs-qty`
(`UTIL`), `fs-evidence` (`UTIL`), `fs-math` (`L0`), `fs-rand` (`L1`), `fs-fft`
(`L1`).

## Public types and semantics
- `VERSION` — crate version string for provenance stamping.
- `model::{SipmSpec, SipmOperatingPoint, saturate_short_pulse_bins}` — physical
  SiPM parameter card, self-consistent steady-state operating-point solver with
  series-resistor anode droop, and exact spatial-weight short-pulse saturation
  with leading-edge first-arrival walk.
- `campbell::{CampbellMoments, FftCfDistribution, ClippedMoments, borel_raw_moments,
  borel_pmf_table, gaussian_impulse_kernel, campbell_cumulants, invert_bin_fft_cf}`
  — exact `[S]` marked inhomogeneous compound-Poisson cumulants (`κ_1, κ_2, κ_3`)
  and `fs-fft` characteristic-function inversion with exact rail-clipped moments.
- `mc_auditor::{EventMcConfig, EventMcAuditReport, run_event_mc_audit}` —
  independent `[F]` per-cell event-MC auditor keyed by `fs_rand::StreamKey`.
- `DetectorSpec`, `DetectorCurrentTrace`, `simulate_expected_current`,
  `primary_photoelectrons_per_bin` — linear-spine helpers and `TimeResolvedIrradiance`
  bridge.
- `PhotodetError` — structured refusal for out-of-range detector parameters.

## Invariants
- Self-consistent operating point satisfies
  `v_ov_effective_v + dc_current_a * anode_series_ohm == v_ov_unloaded_v` to
  `< 1e-12 V` above breakdown.
- Short-pulse saturation conserves exact total fired microcells
  `sum_c (1 - exp(-w_c * mu_total))`.
- Unclipped `FFT-CF` mean and variance agree with exact Campbell cumulants to
  `< 1e-4` relative error, and clipped `FFT-CF` moments agree with independent
  per-cell event-MC within Monte Carlo sampling error.
- All transcendentals use `fs_math::det`; all MC streams use `fs_rand::StreamKey`.

## Error model
Fallible APIs return `Result<_, PhotodetError>` without panicking on invalid
specifications, zero microcells, invalid FFT sizes, or non-finite inputs.

## Determinism class
Strict deterministic (`D0`) for operating-point, saturation, Campbell, and
`FFT-CF` paths; bit-replayable deterministic (`D0` per `StreamKey`) for the
per-cell event-MC auditor.

## Cancellation behavior
Synchronous and bounded by `bin_count`, `fft_len`, and `shots`; no blocking I/O.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None in Slice 1.

## Conformance tests
- Anode-shunt droop self-consistency and bright-glare reduction test.
- Short-pulse saturation closed-form conservation and leading-edge timing-walk test.
- `FFT-CF` vs. exact Campbell cumulants agreement test (`< 1e-5` mean, `< 1e-4` var).
- Per-cell event-MC auditor cross-check against Campbell (unclipped) and `FFT-CF`
  (rail-clipped mean and clip probability).
- Linear mean-field charge conservation and parameter-rejection tests.

## No-claim boundaries
- Slice 1 models represent calibrated/modeled physics (`Estimated` authority)
  and require bench `V_ov × T` characterization (`E9`) before claiming hardware
  device fidelity; spatial crosstalk is modeled as prompt Borel branching rather
  than full 2D nearest-neighbor geometry until Slice 2/3 extensions land.
