# Imperfect Components, Statistical Monitoring & Quality–Cost–Reliability Trade-Offs

**Companion specification to [`docs/ARCHITECTURE.md`](ARCHITECTURE.md).**
**Purpose:** Define how PrismSim models real-world imperfect optical and electronic components, monitors component and field drift with anytime-valid statistics, and drives rigorous quality vs. total-manufactured-cost vs. reliability decisions on top of FrankenSim's L2–L6 epistemic stack.

---

## 1. Why Naive Nominal Simulation Fails Low-Cost Instrument Design

When designing an industrial active optical sensor that must compete with high-cost incumbent instruments at a fraction of their unit cost, **nominal single-point simulation answers the wrong question**:

- A single nominal simulation asks: *"Does an ideal lens + ideal filter + nominal laser + nominal SiPM hit the target spec?"*
- Real hardware engineering asks: *"Across realistic vendor lot spreads, temperature extremes, alignment/reseat errors, window fouling, and unrated operating hours — which combination of low-cost components and `$0`-BOM system compensation levers minimizes **Total Manufactured Cost** while keeping worst-case tail risk (`CVaR`), false-valid rate, and multi-year degradation inside strict commercial and safety bounds?"*

FrankenSim already ships the exact mathematical machinery to answer that second question (`fs-toleralloc`, `fs-robust`, `fs-fab`, `fs-eproc::lot_drift`, `fs-race`, `fs-surrogate`, `fs-vfit`, `fs-asbuilt`, `fs-probe`, `fs-ladder`, `fs-evidence::{discrepancy_models, coverage}`, `fs-package`/`fs-checker`). PrismSim connects active electro-optical physics directly to that machinery.

---

## 2. Four-Level Hierarchical Imperfect-Component Model

Every component modeled in PrismSim (diode, collimator, receive lens, bandpass filter, diffuser, window, SiPM/APD, AFE/balun/switch, ADC/clock, optomechanical carrier) is described by a pure L1 `ComponentImperfectionCard` (`prism-core`) and sampled/inferred at L4 (`prism-twin` via `fs-robust::hierarchical`, `fs-uq`, and `fs-assimilate`) across **four explicit variance tiers**:

| Tier | Physical Meaning | Examples in Active Optical Sensors | Statistical Representation |
|---|---|---|---|
| **1. Within-unit (shot / fast)** | Irreducible quantum, thermal, and timing randomness during a measurement | Photon Poisson noise, SiPM avalanche gain/crosstalk/afterpulsing, AFE thermal noise, ADC quantization & aperture jitter, coherent speckle realization | Exact Campbell/FFT-CF (`[S]`) + Philox-keyed event-MC (`[F]`) |
| **2. Unit-to-unit (intra-lot)** | Manufacturing spread among units drawn from the same production lot | Diode $\lambda_0$, $I_{\text{th}}$, slope $\eta$; lens BFL & encircled energy `EE(d_stop, Δz, θ)`; SiPM $V_{\text{br}}$, PDE, DCR; AFE gain/offset; carrier reseat & screw-lock offset | Correlated Gaussian/copula/piecewise-quadratic population (`fs-toleralloc`, `fs-uq`) |
| **3. Lot-to-lot & vendor shift** | Batch mean shifts, coating runs, resin shrinkage, silent vendor process changes | Diode wavelength batch drift; filter CWL/BW/OOB NIR ($>900\text{ nm}$) blocking run-to-run shift; moulded-lens coma/achromat centration lot shift; diffuser zero-order $f_0$ spike shift | Hierarchical hyper-priors (`fs-robust::hierarchical`) + live Mondrian drift detection (`fs-eproc::lot_drift`) |
| **4. Environment, aging & stress** | Systematic drift over temperature, humidity, fouling, mechanical creep, and pulse count | $d\lambda/dT$ + pulsed chirp, $V_{\text{br}}(T)$ & anode-shunt droop under bright glare, thermal defocus & viscoelastic creep, window dust fouling loss, multi-stress short-pulse laser degradation | Coupled `Component v1` physics (`fs-phs`/`fs-system`) + Weibull / Arrhenius–Eyring reliability kinetics (`prism-emit`, `prism-core`) |

### System-Level Compensation as a First-Class Model Input

Rather than treating component spread solely as incoming scrap ("test and discard"), `prism-twin` explicitly models **compensation policies** $\pi(\text{cal}, \text{telemetry})$ inside the forward evaluation loop:

- **Optical margin levers:** Slightly wider field stops trading modest ambient background for relaxed alignment tolerance and cheaper achromat compatibility; diffuser cone/gap selection absorbing near-field speckle peaks.
- **Electronic / bias levers:** Adaptive detector overvoltage $V_{\text{ov}}(T, \text{regime})$ (zero-BOM sensitivity boost offsetting lower-cost optics or single-channel ADC architectures), switchable attenuator/gain state transitions, and measured `fs-vfit` transfer-function deconvolution.
- **Digital / firmware levers:** Equivalent-time phase-slip dithering (averaging cyclic PLL INL), per-unit factory calibration LUTs (`t_0` offset, amplitude-walk curve, $V_{\text{br}}(T)$ slope, static INL), and dual-bank A/B consistency + clip/fouling veto flags.

This directly exposes **yield vs. calibration-cost trade-offs**: e.g., comparing an expensive tightly-binned component with zero calibration against a cheap wide-tolerance component paired with a 30-second automated factory calibration step.

---

## 3. Measured-to-Runtime Component Ingestion (Closing the As-Built Loop)

Imperfect components rarely obey textbook abstractions. PrismSim replaces placeholder abstractions with measured bench reality through three upstream FrankenSim bridges:

1. **Measured AFE / Balun / Switch Frequency Responses (`prism-acq` $\to$ `fs-vfit`):**
   - Ingest tabulated VNA or impulse-derived $H(i\omega)$ (including low-frequency AC/balun/RF-switch droop and high-frequency current-feedback amplifier peaking).
   - Run `fs-vfit::causality` (Kramers–Kronig check), cross-check `vector_fit_transfer` against `loewner`, certify passivity where physical (`fs-vfit::passivity`), and discretize via prewarped bilinear transform into bit-exact runtime state-space / biquad filters.
2. **Measured Optomechanical Scans & Alignment Repeatability (`prism-optics` $\to$ `fs-asbuilt`):**
   - Ingest multi-operator carrier remount centroids, 24-hour thermal/load creep measurements, and 3D CMM/datum scans via `fs-asbuilt` (3-2-1 datum priority + R8 signal-vs-noise screen).
   - Propagate calibrated 6-DOF pose covariance directly into optical focus/tilt error budgets and `fs-toleralloc` correlated stacks.
3. **Measured Optical PSF Stacks & Filter Tilt Curves (`prism-optics`):**
   - Ingest raw linear through-focus, off-axis PSF stacks $\text{PSF}(x, y; \Delta z, \theta)$ to synthesize encircled energy $\text{EE}(d_{\text{stop}}, \Delta z, \theta)$ for *any* virtual round or keyhole stop without re-measuring every foil geometry.
   - Ingest angle-swept filter transmission $T(\theta)$ and multi-band OOB LED/lamp tests (visible + 850/940 nm NIR) to quantify true detector-weighted OOB leakage and invert $\lambda(\theta) = \lambda_0 \sqrt{1 - \sin^2\theta / n_{\text{eff}}^2}$ as a low-cost relative wavemeter.

---

## 4. Anytime-Valid Statistical Monitoring Across the Hardware Lifecycle

Classical fixed-sample statistical tests break under continuous bench peeking, incremental production lots, and online field monitoring. PrismSim uses FrankenSim's `fs-eproc` and `fs-evidence` primitives across **four monitoring stages**:

| Lifecycle Stage | Monitored Signal | FrankenSim Primitive | Operational Consequence |
|---|---|---|---|
| **1. Bench OED & Early Bring-Up** | Model residuals vs. bench measurements, parameter–discrepancy collinearity | `fs-evidence::discrepancy_models`, `fs-voi`, `fs-probe` | Flags confounded fits (e.g., collinear `P_front × PDE` or `O(R)` vs `N_eff`), renders Error Budget Pie, recommends highest-VoI next measurement |
| **2. Incoming Component Lots** | Per-lot component screen measurements (diode $\lambda_0$, lens `EE`, filter OOB, SiPM $V_{\text{br}}$/DCR) | `fs-eproc::lot_drift::LotDriftSuite` (`InputPopulationPit`, `PredictionResidualPit`, `CoverageDecay`) | Mondrian per-`(lot_id, regime_id)` e-process catches silent vendor shifts immediately without pooling away drift or falsely halting healthy lots; emits `CalibrationStalenessReceipt` |
| **3. Out-of-Sample Predictive Validation & Life Tests** | Held-out hardware-stack predictions, false-valid rates ($\le 0.1\%$), multi-stress diode survival cohorts | `fs-evidence::coverage` (Clopper–Pearson & Wilson CIs per stratum), `fs-eproc::bernoulli` | Refuses calibration leakage; demotes model if *any* operating stratum (e.g., near-field white or far-range dark coal) fails advertised coverage; supports optional-stopping-safe trial budgets |
| **4. Runtime Field Self-Supervision** | `LD_MON` / `DC_MON` bias & current drift, A/B bank divergence, clip/fouling flare counters, surrogate confidence width | `fs-eproc::lot_drift`, `fs-surrogate::AdaptiveSurrogateGuard` (ACI + betting e-process + CUSUM) | Triggers explicit uncertainty widening, calibration-stale flag, window-cleaning alert, or fail-safe unavailable state instead of silent wrong readings |

---

## 5. Quality × Total Manufactured Cost × Reliability Decision Engine (`prism-twin`)

To decide real product-family trade-offs (e.g., low-cost industrial bulk core vs. full-spec commercial long-range configuration), `prism-twin` formulates every design option $d$ as a **colored multi-objective stochastic problem** over component lots, environmental regimes, and compensation policies:

### 5.1 Three-Axis Objective Vector (Epistemically Colored via `fs-robust`)

1. **Quality ($Q$):**
   - Usable operating range envelope (near-window minimum range to unambiguous far limit across dark/sloping/dusty targets),
   - Precision (`p95` error & timing floor), bias stability across 4 decades of flux,
   - Correct-reading yield and strict false-valid rate bound under dust, falling streams, and window fouling.
2. **Total Manufactured Cost ($\text{TMC}$, via `fs-fab` + `fs-toleralloc`):**
   $$\text{TMC}(d) = C_{\text{BOM}}(d) + C_{\text{screen}}(d) + C_{\text{cal}}(d) + \frac{C_{\text{mfg}}(d) + C_{\text{scrap}}(d)}{Y_{\text{asm}}(d)} + C_{\text{warranty}}(d)$$
   where assembly yield $Y_{\text{asm}}(d)$ is propagated from correlated optical/mechanical/electrical tolerance stacks (`fs-toleralloc::propagate_correlated_stack_logged` & `propagate_structured_population`), and `fs-toleralloc::allocate_grouped` solves for cost-optimal tolerances $t_i \propto (c_i / s_i^2)^{1/3}$ with `robustness_check` at tolerance-band extremes.
3. **Reliability & Safety Margin ($R$):**
   - Multi-stress emitter survival / degradation curve over target duty cycles & case temperatures (Weibull / Arrhenius–Eyring posterior with explicit `Estimated` color and finite-sample confidence intervals),
   - Thermal headroom across full ambient envelope (e.g., $-10$ to $+50/+60^\circ\text{C}$),
   - Advisory IEC 60825-1 & IEC 60079-28 fault-matrix margin (always `Estimated` authority cap; never certifies).

### 5.2 Fast, Honest Trade-Space Exploration Loop

```
Candidate Architecture / BOM Portfolio {d_1, ..., d_K}
        │
        ▼
[1] Conformal Surrogate Screen (`fs-surrogate` + `AdaptiveSurrogateGuard`)
    • Scans wide (lens × stop × filter × V_ov × ADC-ch × pulser × T × dust) grid
    • Certify-or-escalate: narrow conformal band -> accept; wide/OOD -> escalate to full physics
        │
        ▼
[2] Anytime-Valid e-Racing Tournament (`fs-race` + `fs-exec` KillRegistry)
    • Evaluates survivors in deterministic CRN rounds (Philox streams)
    • Eliminates dominated BOM/architecture stacks the instant e-BH crosses alpha (2–5× compute savings)
        │
        ▼
[3] Colored CVaR & Fragility Ranking (`fs-robust`)
    • Refuses un-colored objectives; applies weakest-input color rule to every headline
    • Ranks by CVaR_alpha tail risk (worst-case lot × T × dust × fouling) alongside nominal
        │
        ▼
[4] Sensitivity-Driven Tolerance Allocation (`fs-toleralloc`)
    • Outputs GD&T & component-binning savings report with certified sensitivities & extreme-band checks
        │
        ▼
[5] Sealed Evidence Package (`fs-package` -> `fs-ledger` -> `fs-checker`)
    • Emits content-addressed decision artifact verifiable by third parties with zero solver stack
```

---

## 6. Out-of-Sample Predictive Validation Protocol (Anti-Self-Deception Gate)

Before any calibrated PrismSim twin is trusted to authorize a BOM cost-down or tolerance relaxation:

1. **Single-factor calibration only:** Fit component cards and model parameters on reference baselines plus single-factor bench changes (e.g., alternate lens alone, wider stop alone, elevated $V_{\text{ov}}$ alone), strictly partitioned as `Calibration`.
2. **Hold back the target combined cost-down stack:** Keep the combined low-cost stack (e.g., low-cost achromat + wider stop + elevated $V_{\text{ov}}$) strictly in `BlindHoldout`.
3. **Preregister written prediction intervals:** Compute and hash (`fs-ledger` / `fs-package`) predicted distributions and intervals for signal margin, noise floor, clipping onset, timing walk, yield, `p95` error, and usable range across near/mid/far stress regimes — declaring in advance the exact residual that reverses the engineering decision.
4. **Score custody-hashed paired measurements (`prism blind-score`):** Ingest paired ABBA measurements only after preregistration, enforce `fs-evidence::discrepancy_models` collinearity checks and `fs-evidence::coverage` stratified empirical coverage, and retain any failed prediction permanently to narrow the model's declared `ValidityDomain`.

---

## 7. Explicit Empirical Walls & No-Claim Boundaries

To preserve FrankenSim's honesty discipline, PrismSim enforces hard no-claim boundaries where computation **informs test design and monitors telemetry** but **never substitutes for physical measurement**:

1. **Unrated nanosecond diode COD & facet degradation:** Modeled only as empirical multi-stress statistical distributions fitted to multi-unit physical life-test cohorts (`Estimated` color; never extrapolated without physical data).
2. **Sub-0.02 p.e. launch-locked coherent PCB EMI pickup:** Measured via physical pickup ladders and injected as empirical residual templates with measured thermal/bus-voltage drift bounds — never predicted from 3D EM alone.
3. **Real industrial dust plumes, pouring streams & electrostatic fouling:** Modeled with calibrated low-dimensional empirical $(\kappa, S)$ and fouling BSDF parameters audited by Mie/MC falsifiers, always requiring held-out physical site validation for false-valid claims.
4. **Coherent diffuser microstructure & polymer creep:** Measured directly on Wave-0/incoming hardware and ingested via `fs-asbuilt` / PSF stacks; monitored per lot via `fs-eproc::lot_drift`.
5. **Regulatory certification (IEC 60825-1, IEC 60079-28 / ATEX):** PrismSim produces advisory fault-matrix margin analyses and auditable `EvidencePackage` artifacts capped at `Estimated` authority — formal compliance requires accredited traceable physical testing.
