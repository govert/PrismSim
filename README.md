# PrismSim

**PRISM — Photon-Resolved Instrument and Sensor Modelling.**

> **Independent, unofficial extension pack built on FrankenSim.** Not affiliated with or endorsed by Jeffrey Emanuel. FrankenSim is © 2026 Jeffrey Emanuel; see [`NOTICE`](NOTICE) and [`LICENSE-FRANKENSIM`](LICENSE-FRANKENSIM).

PrismSim is an out-of-tree Rust extension pack for end-to-end simulation and calibrated digital twins of active optical instruments and sensors — such as pulsed time-of-flight rangefinders, lidar, and optical metrology instruments — built directly on an untouched checkout of [FrankenSim](https://github.com/Dicklesworthstone/frankensim) and designed to evolve alongside it.

## Scope & Design Philosophy

FrankenSim already ships rich optical and scientific foundations: Sellmeier/Cauchy/spectral complex-index dispersion, Schott TIE-19 thermo-optics, Ciddor air refraction, stress-optic birefringence, sourced material bundles (`fs-matdb` / `fs-material`), Byrnes S-matrix multilayer thin films and Maxwell angular-spectrum diffraction (`fs-em`), Zemax-convention even aspheres with bulk glass group delay, Mueller/Stokes sequential ghosts, exact Fresnel polygonal diffraction with defocus, Lorenz–Mie particle scattering, reciprocal energy-preserving Oren–Nayar (EON), SI spectral QE channels (`fs-render`), port-Hamiltonian circuit DAEs (`fs-phs`), frozen `COMPONENT_CONTRACT_V1` + `LoweringRegistry` (`fs-ports` / `fs-system`), and Jansen Sobol sensitivity + blind-validation custody (`fs-uq` / `fs-vvreg`).

**PrismSim stays as small as possible relative to FrankenSim.** It reuses all of those upstream owners directly without wrapping or duplicating them, and adds only the active electro-optical sensor capabilities FrankenSim does not own:

- **Time-resolved (transient / path-length-binned) light transport** (semi-analytic single-scatter lidar equation audited by control-variate multiple-scatter Monte Carlo) and time-binned non-sequential stray light / internal reference taps.
- **Non-axisymmetric active optical-head geometry** (3D TX$\to$RX overlap through real obstructions, compound apertures/slotted field stops, astigmatic $M^2$ laser beam clipping, and coherent diffuser speckle on 2D detector grids).
- **Granular & particulate scattering extensions** (Hapke opposition-surge BRDF + wet-facet mixtures, empirical $(\kappa, S)$ dust profiles audited against upstream Mie, measured filter $T(\lambda, \theta)$ out-of-band leakage).
- **Discrete photon-counting RNG & microcell photodetectors** (Poisson/binomial/Borel/Gamma samplers; 2D microcell SiPM/SPAD/APD/PIN saturation, recovery memory, crosstalk, afterpulsing, bias/thermal droop; exact Campbell + FFT characteristic-function statistics audited by event Monte Carlo).
- **Pulsed emitters & advisory laser safety** (asymmetric/measured pulse shapes, idle-time recovery uplift, $\lambda(T)$/chirp coupled to `fs-phs` pulser circuits, IEC 60825-1 & IEC 60079-28 fault-matrix safety margins).
- **Wideband AFE, ADC & bit-exact digital acquisition** (overdrive recovery, attenuator states, ADC INL/jitter/clipping, integer equivalent-time vernier accumulation, and quarantined out-of-process RTL test-vector cross-checks under `ADPT-2026-07`).

See [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) for the full design, upstream integration contracts, and delivery slices.

## Crate Architecture

All pack crates use the `prism-*` prefix and follow FrankenSim's layer rules across both pack-internal and pack-to-upstream edges:

| Layer | Crate / Artifact | Role |
|---|---|---|
| `L1` | `prism-core` | Radiometric & detection-stage count types over 6-base `fs-qty`, 300–1200 nm illuminants & line spectra, discrete photon-counting RNG over `fs_rand::Stream`, `TimeResolvedIrradiance` |
| `L3` | `prism-emit` | Pulsed emitter (`PulsedLaserComponent` behind `COMPONENT_CONTRACT_V1` coupled to `fs-phs` circuit DAEs) + advisory IEC 60825-1 / IEC 60079-28 evaluator |
| `L3` | `prism-photodet` | 2D microcell SiPM/SPAD/APD/PIN (`SipmBiasThermalComponent`), exact Campbell + FFT-CF propagation, per-cell event-MC auditor |
| `L3` | `prism-acq` | Wideband AFE (LTI, overdrive recovery, attenuators), 8-bit/N-bit ADC (INL, jitter, clipping), integer equivalent-time vernier & accumulators, quarantined RTL vector I/O |
| `L5` | `prism-optics` | Directly reuses `fs-render` (minimal features), `fs-em`, and `fs-material`; adds 3D TX$\to$RX overlap, F-rep compound stops, astigmatic beams, diffuser speckle, Hapke BRDF, `EmpiricalDust`, filter OOB survival, transient ToF transport & `StrayLedger` |
| `L6` | `prism-cli` | Runnable `prism` binary (`run`, `sensitivity`, `safety`, `blind-score`, `rtl-vectors`), `LoweringRegistry` electro-thermal-optical orchestration, `fs-uq`/`fs-voi` driver |
| `DATA` | `data/matdb/` | Sourced optical glass & polymer TSV bundles (`frankensim.matdb-source.v1`) compiled via `fs-matdb` — structured for direct upstream contribution |
| `TOOL` | `prism-xtask` | Pack policy checks (layers, dependencies, `prism-*` prefix, contracts, no typed verdicts, upstream sync checks) |

Product-specific verticals live in separate downstream repositories that depend on PrismSim.

## Status

**Architecture ratified (December 2026); workspace scaffolding next.** No Rust crates are committed yet.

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
