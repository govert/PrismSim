# CONTRACT: prism-optics

## Purpose and layer
Active electro-optical transport for PrismSim built directly on upstream
FrankenSim's `fs-render` (with minimal features `["chart-backends", "tracer",
"volumes"]`) and `fs-asbuilt`, without duplicating lens geometry, raytracing,
dispersion, or rigid-registration owners. Slice 1 implements paraxial thin-lens
receiver radiometry, Gaussian/EMG pulse profiles, air group-index round-trip
timing, Beer–Lambert extinction + homogeneous single-scatter dust, internal
`t_0` tap superposition, and ambient background flux into
`prism_core::TimeResolvedIrradiance`. Slice 2 adds real-glass `data/matdb/`
Sellmeier + thermo-optic prescriptions (`schott-nbk7`, `schott-b270`,
`schott-nsf11`, `zeonex-e48r`), `SequentialLens` 3D non-axisymmetric overlap
`O(R)` with `Circular`/`Keyhole` field stops and pupil obstructions, astigmatic
`M^2` Gaussian `D99` beam clipping and slot Fresnel numbers, measured
through-focus `PsfStack` virtual-stop integration, `fs-asbuilt` 2D/3D carrier
alignment & barrel-tilt walk assessment, bandpass filter `T(lambda, theta)`
tilt-wavemeter inversion & OOB NIR leakage auditing, normal-incidence thin-film
Airy Fresnel reflectance, and deterministic frozen diffuser speckle + zero-order
hot-spot microcell weighting. Slice 4 completes `prism-optics` with Hapke
(2012) opposition-surge granular BRDF + wet-facet GGX + oblique `D tan θ`
broadening (`granular`), layered `EmpiricalDust` audited directly against
upstream `fs-render` Lorenz–Mie (`MieSphere`) + `WindowFoulingSpec` +
time-binned `StrayLedger` (`dust_stray`), and a forced-first-collision
control-variate multiple-scatter transient MC falsifier emitting an Error
Budget Pie & anytime-valid discrepancy e-value (`mc_falsifier`).

Layer: `L5` (LUMEN, sibling to L4 ASCENT — must never depend on L4).
Runtime dependencies: `prism-core` (`L1`), `fs-alloc` (`L0`), `fs-exec` (`L0`),
`fs-math` (`L0`), `fs-geom` (`L1`), `fs-rand` (`L1`), `fs-asbuilt` (`L2`),
`fs-qty` (`UTIL`), `fs-evidence` (`UTIL`), `fs-render` (`L5`, minimal
features).

## Public types and semantics
- `VERSION`, `STANDARD_AIR_GROUP_INDEX`, `OpticsError`.
- Slice 1 thin-lens spine: `PulseShape` (`Gaussian`, `Emg`), `ThinLensHead`,
  `ActiveLidarScene`, `SingleScatterSpec`, `simulate_single_scatter_return`.
- `glass`: `OpticalGlassSpec` (built-in SCHOTT N-BK7 / B 270 i / N-SF11 &
  Zeonex E48R + `load_from_matdb_dir` parser for `data/matdb/*/properties.tsv`,
  Sellmeier phase/group index and thermo-optic `dn/dT`).
- `sequential_overlap`: `FieldStop` (`Circular`, `Keyhole`),
  `ApertureObstruction`, `SequentialLensPrescription` (`achromat_doublet_50mm`,
  `zeonex_asphere_50mm`, `trace_overlap_curve`), `OverlapGeometryConfig`,
  `OverlapSample`, `AstigmaticBeam`, `PsfSlice`, `PsfStack`.
- `asbuilt`: `CarrierAlignmentReport`, `assess_carrier_remount_2d`,
  `OptomechPose3dReport`, `assess_optomech_pose_3d`, `RemountEnvelopeSummary`,
  `summarize_remount_envelope`.
- `filter`: `BandpassFilterCard`, `invert_tilt_wavelength_m`, `FilterOobReport`,
  `evaluate_filter_oob`, `single_layer_fresnel_reflectance`.
- `speckle`: `DiffuserSpeckleSpec`, `SpeckleCellProfile`.
- `granular`: `HapkeGranularBrdf` (`dry_grain`, `dry_coal`, `wet_mineral_ore`),
  `oblique_depth_broadening_sigma_s`.
- `dust_stray`: `DustLayer`, `LayeredDustProfile`, `MieDustAuditReport`,
  `audit_dust_against_upstream_mie`, `WindowFoulingSpec`, `StrayChannelKind`,
  `StrayEntry`, `StrayLedger`, `StrayLedgerSummary`.
- `mc_falsifier`: `McFalsifierConfig`, `McFalsifierReport`,
  `run_multiple_scatter_falsifier`.
- `upstream_bridge` (internal module) — isolates medium-velocity `fs-render`
  (including `MieSphere`) and `fs-asbuilt` touchpoints.

## Invariants
- All physical inputs are validated finite and within physical bounds; central
  obscuration diameter must be strictly less than receiver aperture diameter.
- `PulseShape::Gaussian` and `PulseShape::Emg` integrate to `1.0`; EMG mean
  shift equals `+tail_tau_s`.
- Clear-air integrated target energy matches the closed-form radiometric lidar
  equation `E_tx * T_opt * EE * (rho / pi) * (A_rx / R^2) * exp(-2 kappa R)`.
- Every `data/matdb/` glass/polymer bundle carries explicit catalog
  uncertainties and matches published `n_d`, `V_d`, and normal dispersion
  (`n_g > n`).
- Microcell speckle weights sum to `1.0`, are bit-reproducible for a given
  `(seed, realization_id)`, and obey `n_eff = 1 / sum(w_i^2)`.
- All upstream `fs-render` and `fs-asbuilt` calls pass through `upstream_bridge`.

## Error model
Fallible APIs return `Result<_, OpticsError>` without panicking on invalid
optical parameters, invalid obscuration geometry, upstream refusal, or
`prism_core::CoreError` propagation.

## Determinism class
Strict deterministic (`D0`) using `fs-math::det` transcendentals, clock-free
`fs-exec::Cx`, and `fs-rand::StreamKey` keyed Philox streams.

## Cancellation behavior
Synchronous and bounded; `fs-render` and `fs-asbuilt` kernels execute under an
explicit clock-free `fs_exec::Cx` checkpoint context.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None (`fs-render` is consumed with `default-features = false` and minimal
features `["chart-backends", "tracer", "volumes"]`).

## Conformance tests
- Slice 1 radiometric lidar energy conservation, EMG area/mean shift, air group
  index delay, and `fs-render` Lambertian furnace conservation.
- `glass`: exact `n_d`, `V_d`, `n_g > n`, `data/matdb/` TSV parity, and
  Zeonex-vs-NBK7 thermo-optic sensitivity ratio.
- `sequential_overlap`: doublet achromaticity vs. Zeonex singlet, biaxial
  keyhole near-range overlap recovery vs. circular pinhole, coaxial central
  shadow pupil fraction, closed-form `M^2`/`D99` clipping, and `PsfStack`
  virtual-stop integration.
- `asbuilt`: exact 2D pose recovery, R8 `well_posed` noise-screen rejection,
  keyhole vs. circular remount clearance margin, and 3D barrel-tilt boresight
  walk recovery.
- `filter`: machine-precision tilt-wavemeter inversion, halogen vs. white-LED
  OOB NIR leakage split, and Airy Fresnel uncoated / quarter-wave AR / half-wave
  absentee oracles.
- `speckle`: frozen speckle + `f_0` hot-spot `n_eff` reduction, brightest-cell
  firing increase, saturation compression, and bit determinism.
- `granular`: Hapke reciprocity, opposition surge, wet-facet GGX normal glint &
  oblique darkening, and exact `D tan θ` pulse broadening.
- `dust_stray`: piecewise optical depth, upstream `fs-render` Lorenz–Mie
  sphere audit, window-fouling transmittance, and `StrayLedger` energy
  conservation.
- `mc_falsifier`: thin-dust forced-first-collision MC single-scatter parity
  against analytic integral, and dense-dust wide-FOV multiple-scatter
  falsification (`anytime_e_value >= 20`).

## No-claim boundaries
- As-built registration and R8 `well_posed` outputs are advisory modeled noise
  screens (`no-useful-bound`), never metrology or calibration certification.
- Diffuser speckle models stationary Gamma/exponential statistics and parametric
  zero-order spikes, not micro-topographic diffuser surface certification.
- Layered `EmpiricalDust` and the MC falsifier model piecewise slabs with
  Henyey–Greenstein phase; real turbulent industrial dust plumes remain an
  empirical wall requiring bench/field calibration.
