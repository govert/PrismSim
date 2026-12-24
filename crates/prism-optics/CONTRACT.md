# CONTRACT: prism-optics

## Purpose and layer
Active electro-optical transport for PrismSim built directly on upstream
FrankenSim's `fs-render` (with minimal features `["chart-backends", "tracer",
"volumes"]`), without duplicating lens geometry, raytracing, or dispersion
owners. Slice 1 scaffolds the thin-lens + semi-analytic single-scatter
time-of-flight lidar equation emitting `prism_core::TimeResolvedIrradiance`.
Slices 2 and 4 extend this crate with real-glass sequential overlap, filter
out-of-band leakage, coherent diffuser speckle, Hapke granular BRDF,
`EmpiricalDust`, `StrayLedger`, and a control-variate multiple-scatter MC
falsifier.

Layer: `L5` (LUMEN, sibling to L4 ASCENT — must never depend on L4).
Runtime dependencies: `prism-core` (`L1`), `fs-qty` (`UTIL`), `fs-evidence`
(`UTIL`), `fs-math` (`L0`), `fs-rand` (`L1`), `fs-render` (`L5`, minimal
features).

## Public types and semantics
- `VERSION` — crate version string for provenance stamping.
- `SingleScatterSpec` — validated Slice 1 thin-lens + diffuse-target
  time-of-flight lidar equation inputs (pulse energy, pulse FWHM, wavelength,
  target range, Lambertian reflectance, receiver aperture area, optical
  transmittance, and time grid).
- `OpticsError` — structured refusal for non-physical or non-finite inputs.
- `simulate_single_scatter_return` — evaluates the closed-form time-resolved
  return waveform `P_rx(t) = P_tx(t - 2R/c) * T_opt * (rho / pi) * (A_rx / R^2)`
  over a discrete uniform grid, returning `prism_core::TimeResolvedIrradiance`.
- `upstream_bridge` (internal module) — isolates medium-velocity `fs-render`
  touchpoints so upstream API evolution stays localized.

## Invariants
- All physical inputs are finite and within domain (`pulse_energy_j > 0`,
  `pulse_fwhm_s > 0`, `wavelength_m > 0`, `target_range_m > 0`,
  `0 <= target_reflectance <= 1`, `rx_aperture_area_m2 > 0`,
  `0 <= optical_transmittance <= 1`, `dt_s > 0`, `bin_count >= 1`).
- Energy conservation: when the time window fully brackets the delayed Gaussian
  pulse (`t_peak = 2R/c`), integrated received energy matches the analytic
  radiometric lidar equation `E_tx * T_opt * (rho / pi) * (A_rx / R^2)`.
- All upstream `fs-render` calls pass through `upstream_bridge`.

## Error model
Fallible APIs return `Result<_, OpticsError>` without panicking on invalid
optical parameters or `prism_core::CoreError` propagation.

## Determinism class
Strict deterministic (`D0`) for the semi-analytic single-scatter transport
mode using `fs-math` deterministic transcendental functions.

## Cancellation behavior
Synchronous and linear in `bin_count`; no blocking I/O.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None in Slice 1 (`fs-render` is consumed with `default-features = false` and
minimal features `["chart-backends", "tracer", "volumes"]`).

## Conformance tests
- Closed-form radiometric lidar-equation energy conservation test (analytic
  `E_rx = E_tx * T_opt * (rho / pi) * (A_rx / R^2)` vs integrated waveform).
- Round-trip time-of-flight peak arrival check (`t_peak == 2R / c` within one
  time bin).
- Upstream `fs-render` bridge smoke test confirming Lambertian hemispherical
  furnace invariant via `upstream_bridge`.

## No-claim boundaries
- Slice 1 thin-lens single-scatter mode assumes coaxial unity overlap
  (`O(R) = 1`), clear atmosphere (`kappa = 0`), Lambertian flat target, and no
  stray light; non-axisymmetric overlap, dust extinction, multiple scattering,
  and speckle are explicitly excluded until Slices 2 and 4.
