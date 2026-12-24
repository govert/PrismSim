# CONTRACT: prism-emit

## Purpose and layer
Imperfect pulsed electro-optical emitter modeling for PrismSim. Composes
upstream FrankenSim's structurally passive port-Hamiltonian circuit solver
(`fs-phs`, Gonzalez discrete-gradient integrator) to simulate RLC capacitor-
discharge laser diode pulsers with exact discrete energy accounting, coupled to
temperature- and current-dependent diode threshold, slope efficiency, spectral
wavelength shift + chirp, idle-time recovery uplift, multi-stress
Weibull/Arrhenius-Eyring degradation kinetics (with an explicit nanosecond COD
empirical wall), and an advisory-only IEC 60825-1:2014 & IEC 60079-28
fault-matrix laser safety margin evaluator.

Layer: `L3` (PHYSICS).
Runtime dependencies: `prism-core` (`L1`), `fs-math` (`L0`), `fs-rand` (`L1`),
`fs-phs` (`L2`), `fs-qty` (`UTIL`), `fs-evidence` (`UTIL`).

## Public types and semantics
- `VERSION` — crate version string for provenance stamping.
- `EmitError` — structured refusal for non-physical inputs, invalid `fs-phs`
  circuit assembly, or propagated `prism_core::CoreError`.
- `upstream_bridge` (internal module) — isolates medium-velocity `fs-phs`
  port-Hamiltonian construction and discrete-gradient stepping.
- Modules added across Slice 3:
  - `pulser`: passive RLC pulser discharge via `fs-phs` with discrete energy
    balance & passivity audit, coupled laser-diode optical pulse & chirp
    emission, and hierarchical unit/lot sampling.
  - `degradation`: multi-stress Weibull/Arrhenius-Eyring wear-out kinetics and
    explicit nanosecond COD empirical-wall flagging.
  - `safety`: advisory IEC 60825-1:2014 (`C_4`, `C_5`, `C_6`, `T_2`, 7 mm pupil
    aperture) and IEC 60079-28 (`op is`) single-fault matrix evaluator.

## Invariants
- Every `fs-phs` RLC pulser system satisfies structural passivity (`J` skew-
  symmetric, `R` symmetric PSD) and per-step Gonzalez discrete energy balance
  `|delta_h + dissipated - supplied| <= 1e-10` with `supply_defect <= 1e-10`.
- Optical power is strictly zero below diode threshold current `I_th(T_j)`.
- Degradation models never extrapolate nanosecond COD from CW ratings; COD
  checks emit an explicit empirical-wall status and mandatory `no_claim`.
- Safety evaluators emit `ClaimClass::ShortHorizonReachability` /
  `EvidenceRegime::NoUsefulBound` and explicit advisory-only disclosures; never
  emit `certified: true` or `verified: true`.

## Error model
Fallible APIs return `Result<_, EmitError>` without panicking on non-finite,
negative, or out-of-range parameters, or upstream `fs-phs` / `prism-core`
refusals.

## Determinism class
Strict deterministic (`D0`) using `fs-math::det` transcendentals, deterministic
`fs-phs` Gonzalez stepping, and `fs-rand::Stream` keyed draws.

## Cancellation behavior
Synchronous and bounded by caller-specified `step_count` and fault-matrix size.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None.

## Conformance tests
- `fs-phs` passive RLC pulser conservation oracle (initial stored energy equals
  final stored energy + Joule dissipation + diode forward work to `< 1e-10`,
  matching analytical underdamped RLC ring frequency and decay envelope).
- Diode electro-thermal causal oracle (temperature rise increases `I_th(T)`,
  red-shifts `lambda_0(T)`, reduces slope efficiency, and idle-time recovery
  monotonically uplifts pulse energy).
- Multi-stress Weibull/Arrhenius survival monotonicity and explicit nanosecond
  COD wall tagging.
- IEC 60825-1 & IEC 60079-28 analytical AEL/power-limit oracles and fault-matrix
  degradation checks (stuck-on CW, PRF double, diffuser detachment).

## No-claim boundaries
- Nanosecond Catastrophic Optical Damage (COD) is an empirical wall: this crate
  does not predict facet damage from first-principles physics.
- IEC 60825-1 and IEC 60079-28 outputs are advisory engineering estimates only
  and never constitute regulatory laser-safety or explosive-atmosphere
  certification.
