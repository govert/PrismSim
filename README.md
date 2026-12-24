# PrismSim

**PRISM — Photon-Resolved Instrument and Sensor Modelling.**

> **Independent, unofficial extension pack built on FrankenSim.** Not affiliated with or endorsed by Jeffrey Emanuel. FrankenSim is © 2026 Jeffrey Emanuel; see [`NOTICE`](NOTICE) and [`LICENSE-FRANKENSIM`](LICENSE-FRANKENSIM).

PrismSim is an out-of-tree Rust extension pack for end-to-end simulation and calibrated digital twins of active optical instruments and sensors — from pulsed emitters, glass prescriptions, wave diffraction, thin films and participating media through photodetector microcells, analog front ends, ADCs, digital acquisition, eye-safety evaluation and Bayesian experimental design.

It is built on a pinned, unmodified checkout of [FrankenSim](https://github.com/Dicklesworthstone/frankensim) (reusing FrankenSim's geometry charts, deterministic random streams, uncertainty quantification, anytime-valid statistics, value-of-information, evidence model cards and provenance ledger) while leaving FrankenSim completely untouched.

## Status

**Initial repository setup (December 2026).** No Rust crates have been implemented yet; the repository currently holds the license, attribution notice, toolchain pin and upstream FrankenSim pin.

## Planned Architecture

All pack crates use the `prism-*` prefix so they cannot collide with FrankenSim's `fs-*` crates, and follow FrankenSim's layer discipline (`UTIL`, `L1`–`L6`, `TOOL`) across both pack-internal and pack-to-upstream dependencies:

| Layer | Planned crates | Role |
|---|---|---|
| `UTIL` | `prism-compat`, `prism-radq` | Single upstream API boundary (`prism-compat`); typed radiometric/photometric quantities (`prism-radq`) |
| `L1` | `prism-spectra`, `prism-rand-discrete`, `prism-mcrt` | Spectral grids & illuminants (300–1200 nm); Poisson/binomial/Borel/speckle samplers; media sampling |
| `L2` | `prism-lens` | Optical prescriptions (conics, aspheres, apertures) as MORPH charts with certified intersection |
| `L3` | `prism-material-optic`, `prism-ray`, `prism-wave`, `prism-scatter`, `prism-transient`, `prism-emitter`, `prism-photodet`, `prism-sigchain`, `prism-eyesafe` (+ optional `prism-thermoptic`) | Optical constitutive laws (`fs-material` discipline), path-length-tagged ray tracing, ray–wave PSF/speckle bridge, Mie/BRDF producers, time-resolved transport, emitters, microcell SiPM/APD models, AFE/ADC/vernier acquisition, IEC 60825-1 advisory evaluator |
| `L4` | `prism-calib` | Sobol sensitivity, Jacobian identifiability, Bayesian calibration updates, VoI & preregistered holdout scoring |
| `L5` | *(optional)* `prism-viz` | Debug renders via upstream `fs-render` |
| `L6` | `prism-ledger`, `prism-e2e` | Upstream ledger extension rows + pack sidecar; end-to-end flagships |
| `TOOL` | `prism-xtask` | Policy checks (layers, dependencies, compat boundary, contracts, crate-name prefix, upstream pin, upstream conformance) |

Product-specific verticals live in separate downstream repositories that depend on PrismSim; no product part numbers or proprietary geometries belong in this repository.

## Local Upstream Checkout

PrismSim consumes FrankenSim from a **gitignored** local checkout at `./frankensim/` pinned by [`frankensim.lock`](frankensim.lock):

```bash
git clone https://github.com/Dicklesworthstone/frankensim.git frankensim
git -C frankensim checkout <commit-from-frankensim.lock>
```

The toolchain is pinned in [`rust-toolchain.toml`](rust-toolchain.toml) to match upstream FrankenSim's nightly channel. On Windows, upstream commit `2bfd90e021` contains three stray colon-containing filenames listed in `frankensim.lock`; use `git -c core.protectNTFS=false read-tree --reset HEAD`, mark those three paths `--skip-worktree`, and run `git checkout-index -a -f`.

## License

Licensed under the **MIT License (with OpenAI/Anthropic Rider)** — matching upstream FrankenSim. See [`LICENSE`](LICENSE), [`LICENSE-FRANKENSIM`](LICENSE-FRANKENSIM) and [`NOTICE`](NOTICE).
