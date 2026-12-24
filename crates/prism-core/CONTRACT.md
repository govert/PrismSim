# CONTRACT: prism-core

## Purpose and layer
Bedrock types and deterministic primitives for active electro-optical sensor
simulation in PrismSim: solid-angle and detection-stage count tags over
FrankenSim's 6-base `fs-qty`, 300–1200 nm spectral illuminants and laser line
spectra, discrete photon-counting RNG samplers built directly over
`fs_rand::Stream`, and the pure `TimeResolvedIrradiance` data contract exchanged
between L5 optical transport (`prism-optics`) and L3 detection (`prism-photodet`).

Layer: `L1` (BEDROCK). Runtime dependencies: `fs-qty` (`UTIL`),
`fs-evidence` (`UTIL`), `fs-math` (`L0`), `fs-rand` (`L1`).

## Public types and semantics
- `VERSION` — crate version string for provenance stamping.
- `Photons(f64)`, `PhotoElectrons(f64)`, `Avalanches(f64)`, `AdcCodes(i32)` —
  typed detection-stage count wrappers preventing silent mixing of optical,
  quantum-detection, avalanche, and quantized digital domains.
- `SolidAngle(f64)` — steradian wrapper with finite non-negative validation.
- `TimeResolvedIrradiance` — pure, immutable time-binned radiometric waveform
  carrying `t0_s: Time`, `dt_s: Time`, `wavelength_m: Length`, and power-per-bin
  samples (`watts: Vec<f64>`). Exposes exact total energy (`Energy`), total
  mean photon count (`Photons`, using CODATA `h*c/lambda`), and bin-center
  timestamps.
- `CoreError` — structured, non-panicking validation errors for non-finite,
  non-positive, or empty radiometric inputs.
- `rng` — deterministic counting-RNG helpers keyed by `fs_rand::StreamKey`
  (Slice 1 scaffold; Poisson PTRS/inversion, Binomial BTPE, Borel, and Gamma
  samplers land here).

## Invariants
- All physical quantities stored in `TimeResolvedIrradiance` use coherent SI
  base units via `fs-qty` (`Time` in seconds, `Length` in metres, `Energy` in
  joules).
- `dt_s > 0`, `wavelength_m > 0`, `t0_s` is finite, `watts` is non-empty, and
  every sample in `watts` is finite and non-negative.
- Energy conservation: `total_energy().value() == dt_s.value() * sum(watts)` to
  floating-point summation accuracy; `mean_photons()` divides `total_energy` by
  `H_PLANCK * C_LIGHT / wavelength_m`.
- All RNG draws are pure functions of `fs_rand::Stream` state (zero ambient
  entropy, zero thread-scheduling dependence).

## Error model
Fallible constructors return `Result<_, CoreError>` without panicking on
malformed, non-finite, negative, or empty inputs.

## Determinism class
Strict deterministic (`D0`): identical inputs and `fs_rand::StreamKey` produce
bit-identical outputs across runs on the same architecture, using `fs-math` and
`fs-rand` deterministic primitives.

## Cancellation behavior
All Slice 1 operations are synchronous, bounded by input slice length, and
perform no blocking I/O or unbounded loops. Long-running samplers check caller
budgets before allocation.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None in Slice 1.

## Conformance tests
- Unit tests validating `TimeResolvedIrradiance` rejection of NaN, negative
  power, non-positive `dt_s`, non-positive `wavelength_m`, and empty grids.
- Energy and photon-count identity test against closed-form `E / (h c / lambda)`.
- Deterministic stream identity check via `fs_rand::Stream::at`.

## No-claim boundaries
- `prism-core` defines data contracts and statistical primitives only; it makes
  no physical transport, detector saturation, or calibration claims.
- Mean photon conversion uses vacuum `h * c / lambda` and does not model air
  dispersion or broadband polychromatic integration until spectral bundles are
  explicitly supplied.
