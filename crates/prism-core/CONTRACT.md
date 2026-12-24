# CONTRACT: prism-core

## Purpose and layer
Bedrock types and deterministic primitives for active electro-optical sensor
simulation in PrismSim: solid-angle and detection-stage count tags over
FrankenSim's 6-base `fs-qty`, 300–1200 nm spectral illuminants and laser line
spectra, discrete photon-counting and speckle RNG samplers built directly over
`fs_rand::Stream`, pure `ComponentImperfectionCard` and `WeibullArrheniusLaw`
data contracts, and the pure `TimeResolvedIrradiance` waveform exchanged
between L5 optical transport (`prism-optics`) and L3 detection (`prism-photodet`).

Layer: `L1` (BEDROCK). Runtime dependencies: `fs-qty` (`UTIL`),
`fs-evidence` (`UTIL`), `fs-math` (`L0`), `fs-rand` (`L1`).

## Public types and semantics
- `VERSION`, `PLANCK_H_J_S`, `SPEED_OF_LIGHT_M_S`, `BOLTZMANN_K_J_K` — SI 2019
  exact constants and provenance version.
- `Photons(f64)`, `PhotoElectrons(f64)`, `Avalanches(f64)`, `AdcCodes(i32)`,
  `SolidAngle` — typed radiometric and detection-stage count wrappers.
- `TimeResolvedIrradiance` — pure, immutable time-binned radiometric waveform
  with `total_energy`, `total_mean_photons`, `bin_mean_photons`,
  `with_constant_background_w`, and grid-checked `superpose`.
- `spectra` — `SpectralCurve` (monotonic non-negative grid, interpolation,
  trapezoidal integration, merged-grid `integrate_product`, normalization),
  `LineSpectrum` (Gaussian line + chirp shift), exact SI
  `planck_spectral_radiance`, `blackbody_illuminant`, `narrowband_led`, and
  `warm_white_led`.
- `rng` — deterministic counting & speckle samplers over `fs_rand::Stream`
  using `fs_math::det` exclusively: `ln_factorial`, `poisson` (Knuth + Hörmann
  PTRS), `binomial` (BINV + Kachitvichyanukul–Schmeiser BTPE), `gamma`
  (Marsaglia–Tsang + `<1` boost), `speckle_intensity`, `borel`,
  `borel_tanner`, and `compound_poisson_borel`.
- `imperfection` — `ParameterSpread` (unit/lot/thermal hierarchy + validity
  clamping), `ComponentImperfectionCard`, and `WeibullArrheniusLaw`
  (multi-stress survival & B-life inversion with mandatory empirical-wall note).
- `CoreError` — structured, non-panicking validation errors.

## Invariants
- All physical quantities use coherent SI base units via `fs-qty` (`m`, `s`,
  `J`, `K`, `W`).
- `TimeResolvedIrradiance` requires `dt_s > 0`, `wavelength_m > 0`, non-empty
  bins, and finite non-negative power samples; `superpose` refuses mismatched
  grids or wavelengths.
- `SpectralCurve` enforces strictly increasing positive wavelengths and
  non-negative finite values.
- All RNG draws are pure functions of `fs_rand::Stream` state and
  `fs_math::det` transcendentals (cross-ISA deterministic, zero ambient
  entropy).
- `borel` and `borel_tanner` enforce subcritical `0 <= lambda < 1` so branching
  terminates almost surely.

## Error model
Fallible constructors and samplers return `Result<_, CoreError>` without
panicking on NaN, negative, out-of-domain, or incompatible inputs.

## Determinism class
Strict deterministic (`D0`): identical inputs and `fs_rand::StreamKey` produce
bit-identical outputs using `fs-math::det` and `fs-rand`.

## Cancellation behavior
All Slice 1 operations are synchronous and bounded; `poisson`, `binomial`, and
`gamma` run in `O(1)` expected draws across arbitrarily large means.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None in Slice 1.

## Conformance tests
- `TimeResolvedIrradiance` energy, photon-count, background superposition, and
  invalid-input rejection tests.
- `ln_factorial` verified against exact log-recurrence to `< 1e-12` relative error.
- `poisson` (Knuth & PTRS across `lambda ∈ [0, 10^4]`), `binomial` (BINV &
  BTPE up to `n = 5676`), `gamma` (`shape ∈ [0.5, 12.5]`), `borel` (exact PMF
  for `k = 1..=3`), and `compound_poisson_borel` verified against closed-form
  moments and PMFs.
- `planck_spectral_radiance` verified against the exact SI Stefan–Boltzmann
  law; halogen vs. warm-white LED NIR (`>900 nm`) separation test.
- `ParameterSpread` hierarchical variance and `WeibullArrheniusLaw` B10-life
  survival inversion and stress monotonicity tests.

## No-claim boundaries
- `prism-core` defines data contracts, illuminants, and statistical primitives
  only; it makes no optical transport, detector saturation, or physical
  reliability certification claims.
- `WeibullArrheniusLaw` carries `Estimated` authority only and requires
  physical multi-unit test cohorts; it does not extrapolate unmodeled
  catastrophic optical damage (COD).
