# PrismSim Architecture & FrankenSim Alignment Plan

**PRISM — Photon-Resolved Instrument and Sensor Modelling.**
**Status:** Architecture v2 ratified, December 2026 — **all 6 core vertical slices complete and verified green** across 7 public crates (`prism-core`, `prism-emit`, `prism-photodet`, `prism-acq`, `prism-twin`, `prism-optics`, `prism-cli`) + `prism-xtask`. See [`docs/UPSTREAM_COEVOLUTION.md`](UPSTREAM_COEVOLUTION.md) for the FrankenSim co-evolution workflow.
**Upstream stance:** Out-of-tree extension pack (`govert/PrismSim`); upstream FrankenSim stays untouched locally, and PrismSim evolves alongside it pragmatically while serving as a demanding real-world proof and clean upstream contributor.

---

## 1. Mission, Engineering Thesis & Explicit Scope

PrismSim extends FrankenSim so that active optical instruments and electro-optical sensors — such as pulsed visible/NIR time-of-flight rangefinders operating through airborne dust against dark, rough, sloping bulk surfaces, coaxial/biaxial lidar heads with aspheric or cemented-achromat optics, slotted field stops, holographic diffusers, SiPM/APD microcell detectors, wideband analog front ends, and equivalent-time Vernier digitizers — can be **modeled, calibrated, statistically monitored, and traded off across quality, total manufactured cost, and reliability** end-to-end on FrankenSim's epistemic and provenance substrate.

### Core Engineering Thesis: Designing Reliable Performance from Imperfect, Low-Cost Parts

Conventional precision instruments buy predictability from expensive catalogues. PrismSim is engineered around a more demanding thesis: **treating lower-cost, under-specified, or edge-of-spec optical and electronic components as physically modelable, statistically monitored building blocks rather than black-box risks.**

A commodity cemented achromat, a wide-tolerance catalog bandpass filter, a low-cost ADC driven via equivalent-time Vernier sampling, or a laser diode pulsed in the nanosecond regime beyond factory test conditions carries an **empirical, hierarchical distribution** across units, lots, temperatures, and operating hours. PrismSim turns that imperfection into an engineering lever through four linked capabilities:

1. **Hierarchical imperfection & system-level compensation:** Separate within-unit noise, unit-to-unit spread, lot-to-lot vendor drift, and thermal/aging kinetics — then quantify how `$0`-BOM or low-cost system levers (adaptive detector overvoltage, wider field stops, per-unit calibration LUTs, phase-slip dithering, matched-filter veto rules) absorb real-world part spread without punitive incoming scrap.
2. **Total manufactured cost (TMC) & CVaR risk, not nominal BOM fantasies:** Evaluate every architecture/component trade-off across `BOM + incoming screening + assembly yield loss + factory calibration time + warranty/degradation risk`, ranking candidates by **epistemically colored CVaR tail risk** (`fs-robust`) rather than optimistic nominal point estimates.
3. **Continuous anytime-valid statistical monitoring:** Monitor residuals, incoming lot populations, calibration staleness, and runtime field telemetry using **optional-stopping-safe e-processes** (`fs-eproc::lot_drift`, `fs-eproc::bernoulli`) and **stratified empirical coverage audits** (`fs-evidence::coverage`), catching silent vendor shifts and subgroup miscalibration immediately.
4. **Honest empirical walls:** Explicitly mark regimes where physics simulation cannot replace physical testing (e.g., nanosecond laser facet COD degradation, >100 dB PCB coherent EMI pickup, turbulent industrial dust plumes, coherent diffuser microstructure variance, and formal regulatory certification), using PrismSim to design high-VoI test matrices, fit statistical degradation/reliability curves, and enforce strict out-of-sample predictive validation.

**Guiding rule: stay as small as possible relative to FrankenSim.** Never re-implement, fork, or wrap what FrankenSim already owns. Every crate in PrismSim closes a genuine capability gap, connects to a runnable `prism` CLI command, and is verified against independent analytical, numerical, or measured oracles.

See [`docs/IMPERFECT_COMPONENTS_AND_TRADEOFFS.md`](IMPERFECT_COMPONENTS_AND_TRADEOFFS.md) for the detailed mathematical and operational specification of the imperfect-component, statistical monitoring, and quality–cost–reliability trade-space engine.

---

## 2. What PrismSim Reuses Directly From FrankenSim & the Franken-* Constellation

Verified directly against `.external/frankensim/` and `.external/`:

| Capability | Upstream Owner (Layer) | How PrismSim Uses It |
|---|---|---|
| Optical dispersion (Sellmeier, Cauchy, spectral complex index), Schott TIE-19 thermo-optics, Ciddor moist-air phase/group index, Corning 7980 silica, stress-optic birefringence, sourced material bundles with covariance receipts | `fs-matdb` (L1), `fs-material` (L3), `data/matdb/seed-v1/` | Author additional optical glasses/polymers strictly as native `frankensim.matdb-source.v1` / `matdb-manifest.v3` TSV bundles compiled via `fs-matdb` (with explicit catalog tolerance `uncertainty` rows) — zero parallel material framework. |
| Coherent/incoherent multilayer thin-film S-matrix (Byrnes, evanescent-safe), thickness-tolerance ensembles, exact Maxwell $k_z$ angular-spectrum diffraction | `fs-em` (`plane_wave::{layers, angular_spectrum, optical}`, L3) | Consume directly for coated optics and planar diffraction; add only a thin measured-$T(\lambda, \theta)$ / $n_{\text{eff}}$ filter card & angle-tuned wavemeter wrapper for commercial filters without disclosed recipes. |
| Rotationally symmetric conics & Zemax even aspheres ($A_4\dots A_{16}$ with analytic bounds), bulk glass group delay (`SequentialLens::group_delay_s`), 2-bounce Mueller/Stokes ghosts, exact Fresnel polygonal diffraction with defocus, Woodcock volumetric media, full Lorenz–Mie scattering over size distributions, reciprocal EON rough diffuse reflection, NIST SP 250-41 spectral QE channels | `fs-render` (L5, `default-features = false`, minimal features `["chart-backends", "tracer", "volumes"]`) | Consumed directly from L5 `prism-optics` via `upstream_bridge.rs`, avoiding heavy optional pulls (`fs-lbm`, `fs-solid`, `fs-conduction`) and eliminating ~100k LOC of duplication. |
| Lumped circuit DAEs (`CircuitDae`, `CircuitGraph`), port-Hamiltonian composition, frozen `COMPONENT_CONTRACT_V1`, public `LoweringRegistry` | `fs-phs` (L2), `fs-ports` (L3), `fs-system` (L3) | Electro-thermal emitter & detector bias nodes implement `fs_ports::component::Component` (+ `PortTangent`), wire into `fs-phs` pulser circuits, and register via `LoweringRegistry::with_kernel_defaults()` + `register_group_verified()`. |
| **Passive rational approximation of measured frequency responses** (relaxed Vector Fitting + Loewner cross-check, Kramers–Kronig causality check, Hamiltonian passivity certification, prewarped bilinear state-space/biquad discretization) | `fs-vfit` (L3) | Consumed from L3 `prism-acq` to turn measured VNA/oscilloscope AFE, RF balun, and switch frequency responses (including low-frequency droop and high-frequency peaking) into certified, bit-exact runtime filters — replacing guessed Gaussian widths. |
| **As-built scan & alignment ingestion** (3-2-1 datum registration, 3D Kabsch rigid fit, calibrated 6-DOF pose covariance, R8 signal-vs-noise screen, surface deviation fields) | `fs-asbuilt` (L2) | Consumed from L5 `prism-optics` to ingest measured lens/carrier alignment, remount repeatability, resin thermal creep, and focal-plane scan data as first-class charts with pose covariance. |
| **Fidelity ladders, discrepancy probes, error budget pie & physics-regime validity** | `fs-ladder` (L3), `fs-probe` (L3), `fs-regime` (L3) | Pairs fast `[S]` models (single-scatter lidar, Campbell/FFT-CF) with `[F]` falsifiers (multiple-scatter MC, per-cell event-MC) to compute localized model-form discrepancy fields and operator-legible error budget pies (numerics vs sampling vs closure vs part tolerance). |
| **Adjoint/sensitivity-driven tolerance allocation & correlated stackups** (`allocate_grouped`, `propagate_correlated_stack_logged` with PSD $C = L L^T$, `propagate_structured_population`, `robustness_check`, `gdt_report`) | `fs-toleralloc` (L4) | Consumed from L4 `prism-twin` to spend tight mechanical/optical tolerances only where $\partial \text{QoI}/\partial g$ is large and provably loosen tolerances elsewhere (e.g., trading lens quality vs stop diameter vs carrier reseat margin for manufacturing yield & cost). |
| **Objective epistemics, CVaR tail risk, fragility curves, hierarchical Bayesian inference & robust screening** (`ColoredObjective`, `empirical_cvar`, `fragility_curve`, `hierarchical`, `robust_screen`) | `fs-robust` (L4) | Consumed from L4 `prism-twin` to enforce colored quality–cost–reliability objectives (weakest-input color rule), rank BOM/architecture candidates by CVaR tail risk across lot/environment/aging ensembles, and separate unit/lot/vendor hierarchy. |
| **Fabrication constraints & Evidence-typed cost models** | `fs-fab` (L4) | Consumed from L4 `prism-twin` to express manufacturability constraints (slot clearance, extrusion envelope, assembly repeatability) alongside Evidence-typed Total Manufactured Cost models. |
| **Anytime-valid statistical monitoring & e-racing** (`LotDriftSuite` 3-channel Mondrian `(lot_id, regime_id)` drift monitor, `CalibrationStalenessReceipt`, `bernoulli` compliance bounds, `BettingEProcess`, `fs-race` e-BH tournaments with structured cancellation) | `fs-eproc` (L4), `fs-race` (L4) | Consumed from L4 `prism-twin` for incoming component lot-shift detection, runtime calibration-staleness alerts, optional-stopping-safe false-valid / life-test bounds, and 2–5× faster BOM/architecture tournament screening. |
| **Conformal surrogates with adaptive drift guards** (`Pod`, `conformal_band`, `certify_or_escalate`, `AdaptiveSurrogateGuard` ACI + e-process + CUSUM, `LearnedComponentCard`) | `fs-surrogate` (L4) | Consumed from L4 `prism-twin` to scan high-dimensional trade spaces (`lens × stop × filter × V_ov × T × range × dust × reflectance`) with distribution-free coverage bands and automatic escalation to full physics on out-of-band corners. |
| **Global sensitivity, UQ, VoI, data assimilation & Bayesian/DFO optimization** | `fs-uq` (L4), `fs-voi` (L4), `fs-assimilate` (L4), `fs-bo` (L4), `fs-dfo` (L4), `fs-opt` (L4) | Consumed from L4 `prism-twin` for Jansen Sobol sensitivity, SVD Jacobian identifiability, Value-of-Information bench-experiment ranking, sequential posterior updates per bench gate, and Pareto frontier search. |
| **Auditable model discrepancy, Kennedy–O'Hagan confounding guards & stratified empirical coverage** | `fs-evidence` (`discrepancy_models`, `coverage`, `color`, `refusal`, UTIL), `fs-vvreg` (UTIL), `fs-vmanifest` (UTIL), `fs-detaudit` (UTIL) | Enforces strict `Calibration` vs `HeldOutValidation` / `BlindHoldout` isolation, detects parameter–discrepancy collinearity, rejects aggregate coverage that masks miscalibrated regimes, and audits cross-worker determinism. |
| **Provenance ledger, zero-solver verifiable evidence packages, speculation economics & physics-VCS bisect** | `fs-ledger` (L6, on `frankensqlite`), `fs-package` (L6), `fs-checker` (L6), `fs-spececo` (L6), `fs-bisect` (L6) | Orchestrated from L6 `prism-cli` to persist content-addressed trade studies & lot telemetry, emit independently checkable `EvidencePackage` bundles (verifiable by `fs-checker` with zero solver stack), manage surrogate accept/reject economics, and bisect numerical regressions across commits. |
| **Out-of-process foreign tool quarantine & constellation test oracles** | `ADPT-2026-07` (`fs-io`, `fs-evidence`), `asupersync` (via `fs-exec`), `frankenscipy` (`fsci-stats`/`fsci-special`/`fsci-signal` dev-only) | RTL simulators (`iverilog`), SPICE pulser checks, vendor `.zmx` tables, and legacy Python parity exports cross strictly as quarantined file artifacts; `frankenscipy` crates serve as dev-only mathematical test oracles (zero runtime dependency bloat). |

---

## 3. Layer Architecture & Crate Footprint (7 Public Crates + `prism-xtask`, ~20k LOC)

```
L6 (HELM)     [Downstream private/product verticals]  (depend on PrismSim + FrankenSim)
              prism-cli (~2.0k LOC)
                `prism` binary:
                  run | rtl-vectors | safety | sensitivity | next-experiment |
                  toleralloc | trade-space | monitor | blind-score | verify-package
                Wires L5 prism-optics + L3 components into L4 prism-twin & L6 fs-ledger /
                fs-package / fs-checker / fs-spececo / fs-bisect / LoweringRegistry

L5 (LUMEN)    prism-optics (~4.4k LOC)
                Reuses fs-render (minimal features), fs-em, fs-material, fs-asbuilt, fs-probe/fs-ladder:
                - 3D non-axisymmetric TX->RX overlap O(R) through real obstructions & F-rep/keyhole stops
                - Astigmatic elliptical M^2 / complex-q laser beam propagation & turning-optic wing clipping
                - Aberrated pupil OPD -> FFT PSF + measured through-focus PSF stack -> virtual EE(d_stop, dz, theta)
                - As-built alignment/reseat/creep chart ingestion & 6-DOF pose covariance (fs-asbuilt)
                - Coherent diffuser speckle -> 2D microcell Gamma(M) + zero-order f0 lot variance
                - Hapke (2012) opposition-surge granular BRDF + wet-facet GGX + oblique D*tan(theta) spread
                - EmpiricalDust (kappa, S) audited by upstream Lorenz-Mie; measured filter T(lambda, theta) OOB
                  NIR leakage + angle-tuned wavemeter inversion lambda(theta)
                - Path-length-binned transient ToF ([S] single-scatter + [F] control-variate MC falsifier)
                  wired as fs-ladder/fs-probe rungs + time-binned StrayLedger & window-fouling BSDF

L4 (ASCENT)   prism-twin (~3.2k LOC)  [Callback-driven library — NEVER imports L5!]
                Reuses fs-toleralloc, fs-robust, fs-fab, fs-eproc, fs-race, fs-surrogate,
                fs-uq, fs-voi, fs-assimilate, fs-bo/fs-dfo, fs-evidence::{discrepancy_models, coverage}:
                - Hierarchical imperfect-component population sampler (unit / lot / vendor / T / aging)
                - System-level compensation evaluator (adaptive V_ov, stop margin, per-unit cal LUT, dither)
                - Quality x Total Manufactured Cost (TMC) x Reliability CVaR/Pareto trade-space engine
                - Sensitivity-driven GD&T tolerance allocation & correlated optical/mech stackups
                - Anytime-valid e-racing BOM/architecture tournaments & AdaptiveSurrogateGuard accelerator
                - 3-channel Mondrian (lot_id, regime_id) drift monitor & CalibrationStalenessReceipt
                - Preregistered out-of-sample predictive validation with Kennedy-O'Hagan & coverage audits

L3 (FLUX)     prism-acq (~3.2k LOC)
                Wideband AFE (LTI cascades, measured H(i*omega) -> certified passive state-space/biquad via
                fs-vfit, AC/balun/switch LF droop, attenuator states, overdrive recovery state machine),
                N-bit ADC (quantization, clip counters, static vs thermal INL/DNL, aperture jitter, walk),
                exact Campbell + FFT-CF propagation, integer equivalent-time Vernier & dual-bank accumulators,
                runtime self-supervision telemetry flags, quarantined ADPT-2026-07 RTL vector I/O

              prism-photodet (~3.4k LOC)
                2D microcell SiPM/SPAD/APD/PIN (V_br(T) & V_ov(T) laws, unit/lot PDE/V_1pe/DCR spread,
                spatial crosstalk, Hawkes afterpulsing, cell recovery memory, series-resistor anode droop
                under bright glare, first-arrival saturation walk), [S] Campbell + FFT-CF & [F] per-cell
                event-MC auditor wired via fs-ladder/fs-probe, SipmBiasThermalComponent (Component v1)

              prism-emit (~2.6k LOC)
                Empirical/measured optical pulse shapes (Gaussian, EMG with tails, tabulated), idle-time
                energy uplift & launch-delay drift, diode lot lambda_0(T) + pulsed chirp + I_th(T) spread,
                multi-stress statistical lifetime/degradation kinetics (Weibull/Arrhenius-Eyring with
                explicit COD empirical-wall boundary), PulsedLaserComponent (Component v1) coupled to
                fs-phs pulser CircuitDae, advisory IEC 60825-1:2014 & IEC 60079-28 fault-matrix evaluator
                (Estimated authority cap; never certifies)

L1 (BEDROCK)  prism-core (~2.0k LOC)
                Solid-angle & detection-stage count tags over 6-base fs-qty (Photons -> PhotoElectrons ->
                Avalanches -> AdcCodes), 300-1200 nm illuminants (AM1.5, D65, LED, halogen, NIR LEDs) &
                laser LineSpectrum, discrete counting RNG over fs_rand::Stream (Poisson PTRS/inv, binomial
                BTPE, Borel, Gamma), pure TimeResolvedIrradiance contract, pure ComponentImperfectionCard &
                ReliabilityLaw data contracts

DATA / TOOL   data/matdb/* (sourced TSV optical glass/polymer packs)  ·  prism-xtask (~0.8k LOC)
```

### Why Putting `prism-twin` at L4 and `prism-optics` at L5 Eliminates Friction & Duplication

FrankenSim enforces a non-linear layer DAG in which **L4 (ASCENT)** and **L5 (LUMEN)** are siblings that may not depend on each other. By keeping pure data contracts (`TimeResolvedIrradiance`, `ComponentImperfectionCard`, `ReliabilityLaw`) at **L1 (`prism-core`)**, electro-optical components & `fs-vfit`/`fs-probe` rungs at **L3**, callback-driven trade-space / tolerance / drift-monitoring / UQ orchestration at **L4 (`prism-twin`)**, and optical transport + `fs-asbuilt` at **L5 (`prism-optics`)**, both **`prism-cli` (L6)** and **downstream product vertical repos (L6)** can wire any optical + electronic forward chain directly into the full L4/L6 epistemic engine with **zero layer violations** and **zero duplicated kernels**.

---

## 4. Honouring FrankenSim's Rules & Evolving Smoothly With Upstream

PrismSim aligns with FrankenSim's governing convergence epic (`frankensim-rc-1109-root-3gc12`, *Compose, do not enumerate*) and 2026-12-21 Bridge Plan (`3gc12.29`):

1. **Compose, do not enumerate (Operating Rule 1):** No pairing crates (`prism-thermoptic`, `*_with_*`). Electro-thermal-optical and cost–quality–reliability coupling emerge from independent `fs-ports::Component` owners, `fs-matdb` material cards, and callback-driven L4 `prism-twin` studies wired at L6 and verified by causal ablation tests.
2. **Small, resilient upstream contact surface:**
   - Depend only on curated core `fs-*` owners (~30–35 out of 180); never import high-churn `fs-cli`, `fs-report`, `fs-wasm`, domain demo crates (`fs-flyer`, `fs-instruments`, `*-e2e`), legacy `fs-couple`, or heavy optional physics (`fs-lbm`, `fs-solid`, `fs-conduction`).
   - Import frozen bedrock (`fs-qty`, `fs-math`, `fs-rand`, `fs-fft`, `fs-cheb`, `fs-evidence`, `fs-matdb`, `fs-ports::component`) directly.
   - Isolate medium-velocity L2–L6 touchpoints inside small internal `upstream_bridge.rs` modules (`prism-optics`, `prism-emit`, `prism-acq`, `prism-twin`, `prism-cli`) — never a layer-violating `UTIL` monolith.
3. **"Absorb-and-delete" alignment:** Match upstream signatures (`poisson(&mut fs_rand::Stream)`, `frankensim.matdb-source.v1` TSV bundles, `COMPONENT_CONTRACT_V1`, `fs-eproc::lot_drift` schemas). When upstream lands overlapping primitives, delete the pack-local copy cleanly.
4. **Hard-won guardrails enforced by `prism-xtask`:**
   - Every slice closes on runnable `prism` CLI commands verified against independent analytical, numerical, or measured oracles (no unreachable library crates — `prism-cli` must reach every library crate).
   - Strict separation of Level A Code Verification vs. Calibration vs. Blind Validation (`fs-evidence::{discrepancy_models, coverage}` unconditionally refuse calibration leakage; `prism blind-score` requires a preregistered prediction hash and custody-hashed external measurement ingested *after* preregistration).
   - No hardcoded `verified: true` / `certified: true` literals and zero unregistered `#[allow(unsafe_code)]`; verdicts and epistemic colors are computed in one place (weakest-input color rule).
   - Every authored `data/matdb/` bundle declares explicit measurement/tolerance uncertainties (no silent `unstated` cascades).
   - Upstream checkout `.external/frankensim/` stays strictly untouched locally (`prism-xtask check-upstream`).

---

## 5. Vertical-Slice Roadmap (Slices 1–6)

Each slice delivers runnable `prism` CLI commands, oracle-verified physics/statistics, and green `prism-xtask check`:

1. **Slice 1 — Deterministic Photon-to-Accumulator Spine (Complete):**
   - `prism-core`: 6-base `fs-qty` radiometric/count types, 300–1200 nm illuminants & laser `LineSpectrum`, discrete counting RNG over `fs_rand::Stream` (Poisson PTRS/inversion, Binomial BTPE, Borel, Gamma — audited against dev-only `fsci-stats`/`fsci-special`), `TimeResolvedIrradiance`, and `ComponentImperfectionCard` / `ReliabilityLaw` data contracts.
   - `prism-photodet`: 2D microcell SiPM/SPAD/APD/PIN (`V_ov(T)`, PDE/gain/DCR, crosstalk, afterpulsing, recovery memory, series-resistor anode droop, saturation walk), exact `[S]` Campbell + FFT-CF moments audited by `[F]` per-cell event-MC.
   - `prism-acq`: Wideband AFE (LTI + overdrive recovery + attenuators + `fs-vfit` measured-transfer ingestion), N-bit ADC (INL/DNL, jitter, rail clipping), bit-exact integer equivalent-time Vernier & dual-bank accumulators, quarantined `ADPT-2026-07` RTL vectors.
   - `prism-optics`: Thin-lens + semi-analytic single-scatter transient ToF spine over `fs-render` (minimal features).
   - `prism-cli`: `prism run` & `prism rtl-vectors` verified against closed-form and exact-integer oracles.
2. **Slice 2 — Real Glass, Imperfect Optics, As-Built Alignment, Slot Diffraction & Speckle:**
   - `data/matdb/` sourced glass & polymer TSV bundles (`schott-nbk7`, `schott-b270`, `schott-nsf11`, `zeonex-e48r`) with explicit catalog tolerance uncertainties.
   - 3D non-axisymmetric obstruction & keyhole/round-stop overlap $O(R)$ over `fs-render::camera::sequential`, astigmatic $M^2$ beam wing clipping, measured through-focus PSF stack ingestion (`EE(d_stop, Δz, θ)`), `fs-asbuilt` alignment/reseat/creep chart ingestion, filter $T(\lambda, \theta)$ OOB NIR leakage + angle-tuned wavemeter over `fs-em::plane_wave::layers`, and coherent diffuser speckle (`Gamma(M)` + zero-order $f_0$) $\to$ microcell saturation walk.
3. **Slice 3 — Composed Electro-Thermal Plant, Statistical Emitter Aging & Advisory Safety:**
   - `prism-emit`: `PulsedLaserComponent` (coupled to `fs-phs::CircuitDae`), asymmetric EMG pulse tails, idle-time recovery uplift, $\lambda_0(T)$ lot spread + pulsed chirp, multi-stress Weibull/Arrhenius-Eyring lifetime/degradation kinetics (explicit COD empirical-wall tagging), and advisory IEC 60825-1:2014 & IEC 60079-28 fault-matrix evaluator (`prism safety`, `Estimated` authority cap).
   - `prism-photodet`: `SipmBiasThermalComponent` passing `check_component`, registered alongside `PulsedLaserComponent` in `LoweringRegistry` with causal ablation oracles and `fs-ladder`/`fs-probe` fidelity discrepancy probes.
4. **Slice 4 — Granular Targets, Participating Dust, Stray Light & Multiple-Scatter Falsifier:**
   - Hapke (2012) opposition-surge granular BRDF + wet-facet GGX mixture + oblique facet depth spread ($D \tan\theta$), `EmpiricalDust` $(\kappa, S)$ audited against upstream Lorenz–Mie, window-fouling BSDF & time-binned `StrayLedger` (ghosts, baffle scatter, septum leak, internal $t_0$ tap), and `[F]` control-variate multiple-scatter transient MC falsifier wired via `fs-ladder` / `fs-probe` (emitting the Error Budget Pie) with `fs-eproc` anytime stopping.
5. **Slice 5 — Imperfect-Component Trade-Space Engine, Tolerance Allocation & Statistical Monitoring (`prism-twin`):**
   - Introduce L4 `prism-twin` composing `fs-toleralloc`, `fs-robust`, `fs-fab`, `fs-eproc::lot_drift`/`bernoulli`, `fs-race`, `fs-surrogate`, `fs-uq`, `fs-voi`, `fs-assimilate`, `fs-bo`/`fs-dfo`.
   - Runnable commands:
     - `prism sensitivity` — Jansen Sobol global sensitivity + SVD Jacobian identifiability rank & collinearity null-space report.
     - `prism next-experiment` — `fs-voi` ranked experimental campaign planner (maximizing decision-quality-per-cost across component & system unknowns).
     - `prism toleralloc` — Correlated optical/mechanical tolerance stackup + cost-optimal sensitivity-driven GD&T allocation & robustness check (`fs-toleralloc`).
     - `prism trade-space` — Quality × Total Manufactured Cost × Reliability colored CVaR Pareto frontier via `fs-robust` + `fs-fab`, accelerated by `fs-race` e-racing tournaments and `AdaptiveSurrogateGuard`-protected conformal surrogates (`fs-surrogate`).
     - `prism monitor` — 3-channel Mondrian `(lot_id, regime_id)` anytime-valid drift detector (`fs-eproc::lot_drift`) emitting `DriftStatus` and `CalibrationStalenessReceipt` on incoming component lots and field telemetry.
6. **Slice 6 — Custody-Sealed Predictive Validation, Independent Verification Packages & Regression Bisect:**
   - `prism blind-score` — Preregistered out-of-sample predictive validation enforcing `Calibration` vs `BlindHoldout` isolation, Kennedy–O'Hagan confounding checks (`fs-evidence::discrepancy_models`), stratified Clopper–Pearson/Wilson empirical coverage (`fs-evidence::coverage`), and anytime-valid compliance bounds (`fs-eproc::bernoulli`).
   - `prism verify-package` — Emits content-addressed `EvidencePackage` artifacts (`fs-package`) persisted to `fs-ledger` and independently re-verified by `fs-checker` (zero solver dependency), backed by `fs-detaudit` determinism audits and `fs-bisect` regression localization.

---

## 6. Upstream Contribution Opportunities

Without modifying local `./.external/frankensim/` or blocking PrismSim's progress, five clean, high-value contributions naturally emerge for upstream FrankenSim:

1. **Sourced optical glass & polymer `data/matdb/seed-v1/` TSV bundles** with catalog tolerance uncertainties (advancing upstream's glass-optics material expansion).
2. **Discrete counting samplers (`poisson`, `binomial`, `borel`) for `fs-rand`** (~250 LOC over `fs_rand::Stream`, audited against `fsci-stats`).
3. **A flagship out-of-tree FrankenSim domain pack & full-stack proof** exercising `COMPONENT_CONTRACT_V1`, public `LoweringRegistry`, `fs-matdb`, `fs-vfit`, `fs-asbuilt`, `fs-toleralloc`, `fs-robust`, `fs-eproc::lot_drift`, `fs-race`, `fs-surrogate`, `fs-fab`, `fs-evidence::{discrepancy_models, coverage}`, `fs-package`/`fs-checker`, and `ADPT-2026-07` end-to-end on an active electro-optical hardware sensor.
4. **Hardened optical/acquisition V&V fixtures** (analytic lidar/Campbell/FFT-CF/Vernier/stray-light/tolerance benchmarks) structured for `fs-vvreg` / `fs-vmanifest`.
5. **Measured-to-runtime `fs-vfit` + `fs-asbuilt` integration patterns** demonstrating how real bench measurements (VNA transfer functions, PSF stacks, 3D alignment scans, multi-lot drift telemetry) close the as-built twin loop honestly under FrankenSim's three-color epistemics.
