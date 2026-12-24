# CONTRACT: prism-optics

## Purpose and layer
Active electro-optical transport for PrismSim built directly on upstream
FrankenSim's `fs-render` (with minimal features `["chart-backends", "tracer",
"volumes"]`), without duplicating lens geometry, raytracing, or dispersion
owners. Slice 1 implements paraxial thin-lens receiver radiometry (effective
aperture minus central obscuration, field-stop FOV solid angle, encircled
energy), symmetric Gaussian and asymmetric Exponentially-Modified Gaussian
(EMG) TX pulse shapes, air group-index round-trip timing, two-way Beer–Lambert
extinction and homogeneous single-scatter foreground dust, internal `t_0`
reference tap superposition, and ambient background flux into
`prism_core::TimeResolvedIrradiance`. Slices 2 and 4 extend this crate with
real-glass sequential overlap, `fs-asbuilt` pose covariance, measured PSF
stack synthesis, filter OOB leakage, coherent diffuser speckle, Hapke granular
BRDF, `StrayLedger`, and control-variate multiple-scatter MC falsifiers.

Layer: `L5` (LUMEN, sibling to L4 ASCENT — must never depend on L4).
Runtime dependencies: `prism-core` (`L1`), `fs-qty` (`UTIL`), `fs-evidence`
(`UTIL`), `fs-math` (`L0`), `fs-rand` (`L1`), `fs-render` (`L5`, minimal
features).

## Public types and semantics
- `VERSION`, `STANDARD_AIR_GROUP_INDEX` — crate version and standard air group index.
- `PulseShape` (`Gaussian`, `Emg`) — exact unit-integral temporal pulse density
  evaluated via `fs_math::det`.
- `ThinLensHead` — paraxial receiver aperture, optional central obscuration,
  field-stop solid angle, encircled energy, and continuous ambient background
  radiometry (`ambient_background_power_w`).
- `ActiveLidarScene` — complete Slice 1 transient ToF scene combining target
  return, `t_0` tap, Beer–Lambert extinction + homogeneous single-scatter dust,
  and ambient background.
- `SingleScatterSpec`, `simulate_single_scatter_return` — minimal clear-air
  single-scatter lidar helper.
- `OpticsError` — structured refusal for non-physical or non-finite inputs.
- `upstream_bridge` (internal module) — isolates medium-velocity `fs-render`
  touchpoints so upstream API evolution stays localized.

## Invariants
- All physical inputs are validated finite and within physical bounds; central
  obscuration diameter must be strictly less than receiver aperture diameter.
- `PulseShape::Gaussian` and `PulseShape::Emg` integrate to `1.0`; EMG mean
  shift equals `+tail_tau_s`.
- Clear-air integrated target energy matches the closed-form radiometric lidar
  equation `E_tx * T_opt * EE * (rho / pi) * (A_rx / R^2) * exp(-2 kappa R)`.
- Round-trip target arrival equals `2 * n_group * R / c`.
- All upstream `fs-render` calls pass through `upstream_bridge`.

## Error model
Fallible APIs return `Result<_, OpticsError>` without panicking on invalid
optical parameters, invalid obscuration geometry, or `prism_core::CoreError`
propagation.

## Determinism class
Strict deterministic (`D0`) using `fs-math::det` transcendentals.

## Cancellation behavior
Synchronous and linear in `bin_count`; no blocking I/O.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None in Slice 1 (`fs-render` is consumed with `default-features = false` and
minimal features `["chart-backends", "tracer", "volumes"]`).

## Conformance tests
- Closed-form radiometric lidar-equation energy conservation (`rel_err < 1e-6`)
  and round-trip ToF peak arrival check.
- EMG pulse unit-area conservation (`< 1e-5`) and exact `+tail_tau_s` mean shift.
- Air group-index delay delta (`92.06 ps` at `50 m`), Beer–Lambert extinction,
  `t_0` tap, and ambient background superposition check.
- Upstream `fs-render` bridge test confirming `Lambertian::furnace_radiance`
  conservation.

## No-claim boundaries
- Slice 1 single-scatter transport uses paraxial thin-lens geometry and
  homogeneous single-scatter dust only; non-axisymmetric obstruction/keyhole
  overlap, lens aberrations, coherent speckle, granular Hapke BRDF, and
  multiple-scatter MC falsifiers arrive in Slices 2 and 4.
