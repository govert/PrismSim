# PrismSim

**PRISM — Photon-Resolved Instrument and Sensor Modelling.**

> **Independent, unofficial extension pack built on FrankenSim.** Not affiliated with or endorsed by Jeffrey Emanuel. FrankenSim is © 2026 Jeffrey Emanuel; see [`NOTICE`](NOTICE) and [`LICENSE-FRANKENSIM`](LICENSE-FRANKENSIM).

PrismSim is an out-of-tree Rust extension pack for end-to-end simulation, imperfect-component modeling, anytime-valid statistical monitoring, and quality–cost–reliability trade-space engineering of active optical instruments and sensors — such as pulsed time-of-flight rangefinders, lidar, and optical metrology instruments — built directly on an untouched checkout of [FrankenSim](https://github.com/Dicklesworthstone/frankensim) and designed to evolve alongside it.

## Scope & Design Philosophy

FrankenSim already ships rich optical, circuit, statistical, manufacturing, and epistemic foundations: Sellmeier/Cauchy/spectral complex-index dispersion, Schott TIE-19 thermo-optics, Ciddor air refraction, stress-optic birefringence, sourced material bundles (`fs-matdb` / `fs-material`), Byrnes S-matrix multilayer thin films and Maxwell angular-spectrum diffraction (`fs-em`), Zemax-convention even aspheres with bulk glass group delay, Mueller/Stokes sequential ghosts, exact Fresnel polygonal diffraction with defocus, Lorenz–Mie particle scattering, reciprocal energy-preserving Oren–Nayar (EON), SI spectral QE channels (`fs-render`), port-Hamiltonian circuit DAEs (`fs-phs`), passive rational frequency-response fitting (`fs-vfit`), as-built scan/datum ingestion (`fs-asbuilt`), fidelity discrepancy probes & error budget pies (`fs-ladder` / `fs-probe`), frozen `COMPONENT_CONTRACT_V1` + `LoweringRegistry` (`fs-ports` / `fs-system`), adjoint-driven tolerance allocation (`fs-toleralloc`), objective epistemics / CVaR / hierarchical Bayesian inference (`fs-robust`), Evidence-typed fabrication cost models (`fs-fab`), anytime-valid multi-lot drift monitoring & e-racing (`fs-eproc::lot_drift` / `fs-race`), conformal surrogates with adaptive drift guards (`fs-surrogate`), global UQ / VoI / assimilation (`fs-uq` / `fs-voi` / `fs-assimilate`), Kennedy–O'Hagan discrepancy & stratified empirical coverage (`fs-evidence`), and zero-solver verifiable evidence packages (`fs-package` / `fs-checker` / `fs-ledger` / `fs-vvreg`).

**PrismSim stays as small as possible relative to FrankenSim.** It reuses all of those upstream owners directly without wrapping or duplicating them, and adds only the active electro-optical sensor physics and sensor-specific trade-space glue FrankenSim does not own:

- **Time-resolved (transient / path-length-binned) light transport** (semi-analytic single-scatter lidar equation audited by control-variate multiple-scatter Monte Carlo via `fs-ladder`/`fs-probe`) and time-binned non-sequential stray light / internal reference taps.
- **Non-axisymmetric & imperfect active optical-head geometry** (3D TX$\to$RX overlap through real obstructions, compound/keyhole field stops, astigmatic $M^2$ beam wing clipping, measured through-focus PSF stack ingestion, `fs-asbuilt` alignment/creep covariance, and coherent diffuser speckle on 2D detector grids).
- **Granular & particulate scattering extensions** (Hapke opposition-surge BRDF + wet-facet mixtures + oblique depth spread, empirical $(\kappa, S)$ dust profiles audited against upstream Mie, measured filter $T(\lambda, \theta)$ OOB NIR leakage & angle-tuned wavemeter inversion).
- **Discrete photon-counting RNG & imperfect microcell photodetectors** (Poisson/binomial/Borel/Gamma samplers; 2D microcell SiPM/SPAD/APD/PIN saturation, recovery memory, crosstalk, afterpulsing, unit/lot parameter spread, bias/thermal & anode-shunt droop; exact Campbell + FFT characteristic-function statistics audited by event Monte Carlo).
- **Imperfect pulsed emitters, statistical aging & advisory laser safety** (asymmetric/measured pulse shapes, idle-time recovery uplift, diode lot $\lambda_0(T)$/chirp coupled to `fs-phs` pulser circuits, multi-stress statistical lifetime/degradation kinetics with explicit COD empirical-wall boundaries, and advisory IEC 60825-1 & IEC 60079-28 fault-matrix margins).
- **Wideband AFE, ADC & bit-exact digital acquisition** (measured VNA/scope $H(i\omega)$ compiled to passive state-space/biquad filters via `fs-vfit`, overdrive recovery, attenuator states, static vs. thermal ADC INL/jitter/clipping, integer equivalent-time Vernier dual-bank accumulation, runtime self-supervision flags, and quarantined out-of-process RTL test-vector cross-checks under `ADPT-2026-07`).
- **Imperfect-component trade-space, tolerance allocation & statistical monitoring (`prism-twin`)** (hierarchical unit/lot/vendor imperfection & system-level compensation evaluation, Quality × Total Manufactured Cost × Reliability colored CVaR Pareto frontiers, sensitivity-driven GD&T tolerance allocation, anytime-valid e-racing & conformal surrogates, 3-channel Mondrian `(lot_id, regime_id)` drift monitoring, and preregistered out-of-sample blind validation with zero-solver `EvidencePackage` verification).

See [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) for the full architecture and vertical-slice roadmap, [`docs/IMPERFECT_COMPONENTS_AND_TRADEOFFS.md`](docs/IMPERFECT_COMPONENTS_AND_TRADEOFFS.md) for the imperfect-component, statistical monitoring, and quality–cost–reliability trade-space specification, and [`docs/UPSTREAM_COEVOLUTION.md`](docs/UPSTREAM_COEVOLUTION.md) for the semi-automated FrankenSim co-evolution workflow (`cargo xtask upstream-diff`).

## Crate Architecture

All pack crates use the `prism-*` prefix and follow FrankenSim's layer rules across both pack-internal and pack-to-upstream edges:

| Layer | Crate / Artifact | Role |
|---|---|---|
| `L1` | `prism-core` | Radiometric & detection-stage count types over 6-base `fs-qty`, 300–1200 nm illuminants & line spectra, discrete photon-counting RNG over `fs_rand::Stream`, `TimeResolvedIrradiance`, `ComponentImperfectionCard` & `ReliabilityLaw` contracts |
| `L3` | `prism-emit` | Imperfect pulsed emitter (`PulsedLaserComponent` behind `COMPONENT_CONTRACT_V1` coupled to `fs-phs` circuit DAEs), multi-stress statistical degradation kinetics + advisory IEC 60825-1 / IEC 60079-28 evaluator |
| `L3` | `prism-photodet` | 2D microcell SiPM/SPAD/APD/PIN (`SipmBiasThermalComponent`), exact Campbell + FFT-CF propagation, per-cell event-MC auditor wired as `fs-ladder`/`fs-probe` rungs |
| `L3` | `prism-acq` | Wideband AFE (`fs-vfit` passive rational filters from measured $H(i\omega)$, overdrive recovery, attenuators), N-bit ADC (INL, jitter, clipping), bit-exact integer equivalent-time Vernier & accumulators, runtime supervision flags, quarantined RTL vector I/O |
| `L4` | `prism-twin` | Callback-driven imperfect-component population & system-compensation engine, Quality × TMC × Reliability colored CVaR Pareto & e-racing (`fs-robust`, `fs-fab`, `fs-race`, `fs-surrogate`), tolerance allocation (`fs-toleralloc`), 3-channel Mondrian lot-drift monitor (`fs-eproc::lot_drift`), Sobol/VoI/blind-validation (`fs-uq`, `fs-voi`, `fs-evidence`) |
| `L5` | `prism-optics` | Directly reuses `fs-render` (minimal features), `fs-em`, `fs-material`, `fs-asbuilt`, and `fs-probe`/`fs-ladder`; adds 3D TX$\to$RX overlap, F-rep/keyhole stops, astigmatic beams, measured PSF stack synthesis, diffuser speckle, Hapke BRDF, `EmpiricalDust`, filter OOB survival, transient ToF transport & `StrayLedger` |
| `L6` | `prism-cli` | Runnable `prism` binary (`run`, `rtl-vectors`, `safety`, `sensitivity`, `next-experiment`, `toleralloc`, `trade-space`, `monitor`, `blind-score`, `verify-package`), `LoweringRegistry` orchestration, `fs-ledger` / `fs-package` / `fs-checker` / `fs-bisect` integration |
| `DATA` | `data/matdb/` | Sourced optical glass & polymer TSV bundles (`frankensim.matdb-source.v1`) compiled via `fs-matdb` — structured for direct upstream contribution |
| `TOOL` | `prism-xtask` | Pack policy checks (layers, dependencies, `prism-*` prefix, contracts, no hardcoded verdicts, reachability, matdb uncertainty, upstream sync checks) |

Product-specific verticals live in separate downstream repositories that depend on PrismSim.

## Status

**All 6 core vertical slices complete and verified green** (Slice 1: Photon-to-Accumulator Spine; Slice 2: Real Glass, `SequentialLens` 3D Overlap, `fs-asbuilt` Alignment, Filter OOB Leakage & Diffuser Speckle; Slice 3: `prism-emit` `fs-phs` Passive RLC Pulser, Electro-Thermal/Chirp Diode, Multi-Stress Degradation & Advisory IEC 60825-1 / IEC 60079-28 Safety Matrix; Slice 4: Hapke Granular BRDF, Mie-Audited Layered Dust, `StrayLedger` & Control-Variate Multiple-Scatter MC Falsifier; Slice 5: L4 `prism-twin` Owen-Scrambled Sobol QMC Sensitivity & SVD Identifiability, VoI Experiment Planner, `fs-toleralloc` + `fs-fab` GD&T Allocation, `fs-robust` Quality–TMC–Reliability CVaR Pareto Trade-Space & `fs-eproc` 3-Channel Mondrian Lot-Drift Monitoring; Slice 6: Custody-Sealed Predictive Validation `prism blind-score` with KO Discrepancy, Stratified Coverage & Bernoulli CS + Zero-Solver `fs-package`/`fs-checker` Verification `prism verify-package`).

## Local Upstream Checkout

PrismSim builds against an untouched, **gitignored** local checkout of FrankenSim at `./.external/frankensim/` (with FrankenSim's constellation siblings bootstrapped alongside it inside `./.external/`), tracking upstream pragmatically via [`frankensim.lock`](frankensim.lock) and matching upstream's nightly toolchain in [`rust-toolchain.toml`](rust-toolchain.toml):

```bash
mkdir -p .external
git clone https://github.com/Dicklesworthstone/frankensim.git .external/frankensim
(cd .external/frankensim && cargo run --manifest-path tools/bootstrap/Cargo.toml)
```

*(Note for Windows checkouts: upstream commit `2bfd90e021` contains three stray colon-containing filenames listed in `frankensim.lock`; use `git -c core.protectNTFS=false read-tree --reset HEAD`, mark those three paths `--skip-worktree`, and run `git checkout-index -a -f`. Linux/macOS checkouts work with a plain `git clone`.)*

## License

Licensed under the **MIT License (with OpenAI/Anthropic Rider)** — matching upstream FrankenSim. See [`LICENSE`](LICENSE), [`LICENSE-FRANKENSIM`](LICENSE-FRANKENSIM) and [`NOTICE`](NOTICE).
