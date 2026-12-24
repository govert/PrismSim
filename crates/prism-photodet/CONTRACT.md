# CONTRACT: prism-photodet

## Purpose and layer
Photodetector forward and auditing models for active optical instruments:
2D microcell SiPM/SPAD/APD/PIN response, exact Campbell cumulants and FFT
characteristic-function propagation (`[S]`), and per-cell event Monte Carlo
auditing (`[F]`). In Slice 3, exposes `SipmBiasThermalComponent` implementing
FrankenSim's `COMPONENT_CONTRACT_V1`.

Layer: `L3` (FLUX). Runtime dependencies: `prism-core` (`L1`), `fs-qty`
(`UTIL`), `fs-evidence` (`UTIL`), `fs-math` (`L0`), `fs-rand` (`L1`), `fs-fft`
(`L1`).

## Public types and semantics
- `VERSION` — crate version string for provenance stamping.
- `DetectorSpec` — validated Slice 1 photodetector parameter card (PDE in
  `[0, 1]`, microcell count `>= 1`, dark count rate `>= 0` in Hz, single-cell
  charge gain in coulombs).
- `DetectorCurrentTrace` — time-binned expected photocurrent and expected
  triggered avalanche counts aligned to the input `TimeResolvedIrradiance` grid.
- `PhotodetError` — structured refusal for out-of-range detector parameters.
- `simulate_expected_current` — deterministic Slice 1 baseline mapping
  `TimeResolvedIrradiance -> DetectorCurrentTrace` (linear mean-field scaffold;
  full Campbell/FFT-CF + microcell saturation & event-MC auditor land in
  Slice 1 implementation).

## Invariants
- `0.0 <= pde <= 1.0`, `microcell_count >= 1`, `dark_count_rate_hz >= 0.0`, and
  `single_cell_charge_c > 0.0` (all finite).
- Output current trace preserves `t0`, `dt`, and bin count identically to the
  input `TimeResolvedIrradiance`.
- Non-negative incident power and non-negative dark count rate always yield
  non-negative expected current and avalanche counts.

## Error model
Fallible APIs return `Result<_, PhotodetError>` without panicking on invalid
specifications or non-finite parameters.

## Determinism class
Strict deterministic (`D0`) for mean-field / Campbell / FFT-CF paths;
stream-keyed deterministic (`D0` per `fs_rand::StreamKey`) for event-MC
auditors.

## Cancellation behavior
Synchronous and bounded by waveform length and microcell/event budget; no I/O.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None in Slice 1.

## Conformance tests
- Validation rejection tests for invalid PDE, zero microcells, negative DCR,
  and non-positive gain.
- Mean-field charge conservation check: integrated charge equals
  `(pde * total_mean_photons + dcr * total_duration) * single_cell_charge_c`.

## No-claim boundaries
- The Slice 1 scaffold computes linear expected photocurrent only and does NOT
  yet claim microcell saturation, optical crosstalk, Hawkes afterpulsing, or
  thermal bias droop until those kernels and their MC auditors land.
