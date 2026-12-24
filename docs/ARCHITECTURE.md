# PrismSim Architecture & FrankenSim Alignment Plan

**PRISM — Photon-Resolved Instrument and Sensor Modelling.**
**Status:** Architecture ratified, 24 December 2026 (aligned to FrankenSim `2bfd90e021`).
**Upstream stance:** Out-of-tree extension pack (`govert/PrismSim`); upstream FrankenSim stays untouched locally, and PrismSim evolves alongside it pragmatically while aiming for clean upstream contribution where useful.

---

## 1. Mission & Explicit Scope

PrismSim extends FrankenSim so that active optical instruments and electro-optical sensors — for example, pulsed 658 nm or 905 nm time-of-flight rangefinders operating through airborne dust against granular bulk surfaces, coaxial/biaxial lidar heads with aspheric lenses, slotted field stops, light-shaping diffusers, SiPM/APD microcell detectors, wideband analog front ends, and equivalent-time vernier digitizers — can be simulated, calibrated, and validated end-to-end on FrankenSim's epistemic and provenance substrate.

**Guiding rule: stay as small as possible relative to FrankenSim.** Never re-implement, fork, or wrap what FrankenSim already owns. Every crate in PrismSim closes a genuine capability gap and connects to a runnable CLI command verified against independent analytical, numerical, or measured oracles.

---

## 2. What PrismSim Reuses Directly From FrankenSim

Verified against FrankenSim `2bfd90e021`:

| Capability | Upstream Owner | How PrismSim Uses It |
|---|---|---|
| Optical dispersion (Sellmeier, Cauchy, spectral complex index), Schott TIE-19 thermo-optics, Ciddor moist-air phase/group index, Corning 7980 silica, stress-optic birefringence, sourced material bundles with covariance receipts | `fs-matdb` (L1), `fs-material` (L3), `data/matdb/seed-v1/` | Author additional optical glasses/polymers strictly as native `frankensim.matdb-source.v1` / `matdb-manifest.v3` TSV bundles compiled via `fs-matdb` (with explicit catalog tolerance `uncertainty` rows) — zero parallel material framework. |
| Coherent/incoherent multilayer thin-film S-matrix (Byrnes, evanescent-safe), thickness-tolerance ensembles, exact Maxwell $k_z$ angular-spectrum diffraction | `fs-em` (`plane_wave::{layers, angular_spectrum, optical}`, L3) | Consume directly for coated optics and planar diffraction; add only a thin measured-$T(\lambda, \theta)$ / $n_{\text{eff}}$ filter card wrapper for commercial filters without disclosed recipes. |
| Rotationally symmetric conics & Zemax even aspheres ($A_4\dots A_{16}$ with analytic bounds), bulk glass group delay (`SequentialLens::group_delay_s`), 2-bounce Mueller/Stokes ghosts, exact Fresnel polygonal diffraction with defocus, Woodcock volumetric media, full Lorenz–Mie scattering over size distributions, reciprocal EON rough diffuse reflection, NIST SP 250-41 spectral QE channels | `fs-render` (L5, minimal features `["chart-backends", "tracer", "volumes"]`) | Consumed directly from L5 `prism-optics`, avoiding heavy optional pulls (`fs-lbm`, `fs-solid`, `fs-conduction`) and eliminating ~100k LOC of duplication. |
| Lumped circuit DAEs (`CircuitDae`, `CircuitGraph`), port-Hamiltonian composition, frozen `COMPONENT_CONTRACT_V1`, public `LoweringRegistry` | `fs-phs` (L2), `fs-ports` (L3), `fs-system` (L3) | Electro-thermal emitter & detector bias nodes implement `fs_ports::component::Component` (+ `PortTangent`), wire into `fs-phs` pulser circuits, and register via `LoweringRegistry::with_kernel_defaults()` + `register_group_verified()`. |
| Direct-model Jansen pick-freeze Sobol sensitivity, PCE, MLMC, control variates, Gaussian copulas, VoI, Kalman assimilation, anytime-valid e-processes, custody-enforced V&V & standards metadata | `fs-uq` (L4), `fs-voi` (L4), `fs-assimilate` (L4), `fs-eproc` (L4), `fs-vvreg` (UTIL), `fs-ledger` (L6) | Orchestrated from L6 `prism-cli` (and downstream verticals) via callback-driven closures; no custom Sobol solver or duplicate ledger database. |
| Out-of-process foreign tool quarantine | `ADPT-2026-07` (`fs-io`, `fs-evidence`) | RTL simulators (e.g. `iverilog`), SPICE pulser cross-checks, vendor `.zmx` tables, and legacy Python parity exports cross strictly as file artifacts with adapter receipts and capped authority. |

---

## 3. Layer Architecture & Crate Footprint (6 Public Crates, ~16k LOC)

```
L6 (HELM)     [Downstream private/product verticals]  (depend on PrismSim + FrankenSim)
              prism-cli (~1.5k LOC)
                `prism` binary: run | sensitivity | safety | blind-score | rtl-vectors
                LoweringRegistry registration, callback-driven fs-uq/fs-voi/fs-eproc orchestration

L5 (LUMEN)    prism-optics (~4.2k LOC)
                Reuses fs-render + fs-em + fs-material; adds:
                - 3D non-axisymmetric TX->RX overlap O(R) through real obstructions & F-rep stops
                - Astigmatic elliptical M^2 / complex-q laser beam propagation & aperture clipping
                - Aberrated pupil OPD -> FFT PSF -> F-rep encircled energy (audited vs polygon::defocus & Huygens)
                - Coherent light-shaping diffuser speckle -> 2D microcell Gamma(M) + zero-order f0
                - Hapke (2012) opposition-surge granular BRDF + wet-facet GGX mixture
                - EmpiricalDust (kappa, S) audited by upstream Lorenz-Mie; measured filter T(lambda, theta) OOB integral
                - Path-length-binned transient ToF transport ([S] single-scatter lidar + [F] control-variate MC falsifier)
                - Time-binned StrayLedger (ghosts, baffle scatter, septum leak, reference tap, window fouling BSDF)

L3 (FLUX)     prism-acq (~3.0k LOC)
                Wideband AFE (LTI cascades, AC/balun droop, attenuator guards, overdrive recovery state machine),
                N-bit ADC (quantization, clip counters, static/thermal INL/DNL, aperture jitter),
                exact Campbell + FFT-CF propagation, integer equivalent-time vernier & accumulators, RTL vector I/O

              prism-photodet (~3.2k LOC)
                2D microcell SiPM/SPAD/APD/PIN (V_ov(T) laws, PDE/gain/DCR, spatial crosstalk, Hawkes afterpulsing,
                cell recovery memory, series-resistor anode droop, first-arrival saturation walk),
                [S] Campbell + FFT-CF moments, [F] per-cell event-MC auditor, SipmBiasThermalComponent (Component v1)

              prism-emit (~2.2k LOC)
                Empirical/measured optical pulse shapes (Gaussian, EMG, tabulated), idle-time energy uplift,
                lambda(T) + chirp spectrum, PulsedLaserComponent (Component v1) coupled to fs-phs pulser CircuitDae,
                advisory IEC 60825-1:2014 & IEC 60079-28 fault-matrix evaluator (Estimated authority cap; never certifies)

L1 (BEDROCK)  prism-core (~1.6k LOC)
                Solid-angle & detection-stage count tags over 6-base fs-qty (Photons -> PhotoElectrons -> Avalanches -> AdcCodes),
                300-1200 nm illuminants (AM1.5, D65, LED) & laser LineSpectrum,
                discrete counting RNG over fs_rand::Stream (Poisson PTRS/inv, binomial BTPE, Borel, Gamma),
                pure TimeResolvedIrradiance data contract

DATA / TOOL   data/matdb/* (sourced TSV optical glass/polymer packs)  ·  prism-xtask (~0.6k LOC)
```

### Why `prism-optics` Sits at L5 (Eliminating Layer Friction & Duplication)

Because `fs-uq` (L4) and `fs-voi` (L4) are callback-driven and never import physics crates directly, placing `TimeResolvedIrradiance` at **L1 (`prism-core`)**, electro-optical components at **L3** (`prism-emit`, `prism-photodet`, `prism-acq`), and optical transport at **L5 (`prism-optics`, sibling to `fs-render`)** lets **L6 (`prism-cli` and downstream verticals)** orchestrate L5 + L3 + L4 with zero layer violations, zero duplicated optical kernels, and full `COMPONENT_CONTRACT_V1` compatibility for L3 components inside `fs-system`.

---

## 4. Honouring FrankenSim's Rules & Evolving Smoothly With Upstream

PrismSim aligns with FrankenSim's governing convergence epic (`frankensim-rc-1109-root-3gc12`, *Compose, do not enumerate*) and 2026-12-21 Bridge Plan (`3gc12.29`):

1. **Compose, do not enumerate (Operating Rule 1):** No pairing crates (no `prism-thermoptic`, no `*_with_*` matrix). Electro-thermal-optical coupling emerges from independent `fs-ports::Component` owners (`PulsedLaserComponent`, `SipmBiasThermalComponent`) + `fs-matdb` material cards wired in declarative `.prism.fsim` assemblies, verified by causal ablation tests (`docs/EMERGENCE_CHECKLIST.md`).
2. **Small, resilient upstream contact surface:**
   - Depend on only ~22 core `fs-*` crates out of 180; never import high-churn `fs-cli`, `fs-report`, `fs-wasm`, domain demo crates, or legacy `fs-couple` pairings.
   - Import frozen bedrock (`fs-qty`, `fs-math`, `fs-rand`, `fs-fft`, `fs-cheb`, `fs-evidence`, `fs-matdb`, `fs-ports::component`) directly.
   - Isolate medium-velocity L3–L5 touchpoints inside three small (~150 LOC) internal `upstream_bridge.rs` modules (`prism-optics`, `prism-emit`, `prism-cli`) — no layer-violating `UTIL` monolith.
3. **"Absorb-and-delete" alignment:** Match upstream signatures (`poisson(&mut fs_rand::Stream)`, `frankensim.matdb-source.v1` TSV bundles, `COMPONENT_CONTRACT_V1`). When upstream lands overlapping primitives, delete the pack-local copy cleanly.
4. **Hard-won guardrails enforced by `prism-xtask`:**
   - Every slice closes on a runnable `prism` CLI command whose output is verified against an independent oracle (no unreachable library crates).
   - Strict separation of Level A Code Verification (closed forms) vs. Blind Validation (`prism blind-score` requires a real `solver_run_id` and a custody-hashed external measurement file ingested *after* preregistration).
   - No hardcoded `verified: true` / `certified: true` literals; verdicts are computed in one place.
   - Every authored `data/matdb/` bundle declares explicit measurement/tolerance uncertainties (no silent `unstated` uncertainty cascades).

---

## 5. Vertical-Slice Roadmap

1. **Slice 1 — Deterministic Photon-to-Accumulator Spine:** `prism-core` + `prism-photodet` (Campbell/FFT-CF + MC auditor) + `prism-acq` (AFE/ADC + bit-exact integer vernier + quarantined RTL vectors) + `prism-optics` (thin-lens + semi-analytic single-scatter mode) + `prism run` & `prism rtl-vectors`.
2. **Slice 2 — Real Glass, Non-Axisymmetric Overlap, Slot Diffraction & Speckle:** `data/matdb/` glass/polymer TSV packs (`schott-nbk7`, `schott-b270`, `schott-nsf11`, `zeonex-e48r`), 3D obstruction/keyhole overlap $O(R)$ over `fs-render::camera::sequential`, filter $T(\lambda, \theta)$ NIR out-of-band leakage over `fs-em::plane_wave::layers`, and coherent diffuser speckle $\to$ microcell saturation walk.
3. **Slice 3 — Composed Electro-Thermal Plant & Advisory Laser Safety:** `PulsedLaserComponent` (wired to `fs-phs::CircuitDae`) + `SipmBiasThermalComponent` passing `check_component`, registered in `LoweringRegistry` with causal ablation oracles; `prism safety` IEC 60825-1:2014 & IEC 60079-28 fault-matrix evaluator.
4. **Slice 4 — Granular Targets, Participating Dust & Multiple-Scatter Falsifier:** Hapke opposition-surge + wet-facet BRDF, `EmpiricalDust` audited by upstream Lorenz–Mie, window-fouling BSDF & `StrayLedger`, and control-variate multiple-scattering transient MC falsifier with `fs-eproc` anytime stopping.
5. **Slice 5 — Sensitivity, Identifiability, VoI & Custody-Sealed Blind Scoring:** `prism sensitivity` (`fs-uq` Jansen Sobol + SVD Jacobian null-space report), `prism next-experiment` (`fs-voi`), and `prism blind-score` (custody-enforced external holdout scoring + cluster-aware false-valid bounds).

---

## 6. Upstream Contribution Opportunities

Without modifying local `./.external/frankensim/` or blocking PrismSim's progress, three clean, low-friction contributions naturally emerge for upstream FrankenSim:

1. **Sourced optical glass & polymer `data/matdb/seed-v1/` TSV bundles** with catalog tolerance uncertainties (advancing upstream's glass-optics material expansion).
2. **Discrete counting samplers (`poisson`, `binomial`, `borel`) for `fs-rand`** (~250 LOC over `fs_rand::Stream`).
3. **A reference pattern for out-of-tree FrankenSim domain packs** built strictly on `COMPONENT_CONTRACT_V1`, public `LoweringRegistry`, `fs-matdb`, and `ADPT-2026-07`.
