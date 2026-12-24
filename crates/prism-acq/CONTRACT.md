# CONTRACT: prism-acq

## Purpose and layer
Wideband analog front-end (AFE), imperfect N-bit ADC quantization, bit-exact
integer equivalent-time Vernier accumulation with dual-bank atomic snapshots,
runtime self-supervision diagnostics, and quarantined `ADPT-2026-07` RTL
verification vectors for active electro-optical acquisition chains. Directly
integrates upstream `fs-vfit` (`L3 -> L3`) to compile measured bench VNA/scope
frequency responses into stable discrete-time parallel biquad filters.

Layer: `L3` (FLUX). Runtime dependencies: `prism-core` (`L1`), `fs-qty`
(`UTIL`), `fs-evidence` (`UTIL`), `fs-math` (`L0`), `fs-rand` (`L1`), `fs-fft`
(`L1`), `fs-io` (`L2`), `fs-vfit` (`L3`).

## Public types and semantics
- `VERSION` — crate version string for provenance stamping.
- `afe::{AfeSpec, WidebandAfeSpec, AfeOutput, process_wideband_afe}` — static
  and dynamic wideband AFE chains (switchable attenuator, smooth Schottky input
  limiter, bilinear LP/HP AC-balun cascade, and nonlinear amplifier overdrive
  recovery state machine).
- `MeasuredAfeFilter` (via isolated internal `upstream_bridge`) — fits measured
  complex frequency responses `H(i*omega)` via `fs_vfit::vector_fit_transfer`,
  discretizes via prewarped bilinear transform, enforces Jury stability, and
  filters time-domain waveforms deterministically.
- `adc::{AdcSpec, AdcImperfectionSpec, QuantizedTrace, digitize_voltage}` —
  signed two's-complement N-bit ADC (`1..=24` bits) with static INL bow, DC
  offset, slew-coupled aperture jitter, round-ties-even quantization, and exact
  rail clip counters.
- `vernier::{VernierSpec, BankSelect, DualBankAccumulator, DualBankSnapshot,
  SupervisionSummary, synthesize_vernier_superframe}` — exact coprime `M:N`
  equivalent-time Vernier permutation `k = (M*n + phase_slip) mod N`, checked
  `i64` dual-bank `Bank A / Bank B` accumulation, pair-boundary atomic snapshot
  enforcement, and A/B runtime self-supervision metrics.
- `AccumulatorTrace`, `RtlVectorRecord`, `digitize_current`,
  `accumulate_stationary`, `build_rtl_vector_set` — stationary & RTL vector
  helpers.
- `AcqError` — structured, non-panicking validation and arithmetic errors.

## Invariants
- All quantized ADC codes lie strictly within `[-(1 << (bits - 1)), (1 << (bits - 1)) - 1]`.
- `VernierSpec` requires coprime `gcd(shots_per_superframe, bins_per_superframe) == 1`
  so every superframe visits all `N` equivalent-time bins bijectively.
- `DualBankAccumulator::atomic_pair_snapshot` refuses mid-pair snapshots where
  `bank_a_frames != bank_b_frames`.
- Integer accumulation uses checked `i64` arithmetic; overflow returns
  `AcqError::AccumulatorOverflow`.
- `MeasuredAfeFilter` rejects unstable discretized filters before returning.
- RTL vectors cross strictly as file artifacts (`ADPT-2026-07`); `prism-acq`
  never links or invokes foreign HDL simulators in-process.

## Error model
Fallible APIs return `Result<_, AcqError>` without panicking on malformed
parameters, non-coprime Vernier ratios, unbalanced bank snapshots, unstable
`fs-vfit` realizations, or integer accumulator overflow.

## Determinism class
Strict deterministic (`D0`) across all bilinear filters, `fs-vfit` realizations,
integer Vernier permutations, and Philox-keyed noise/jitter paths.

## Cancellation behavior
Synchronous and linear in sample count; no blocking I/O.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None in Slice 1.

## Conformance tests
- `fs-vfit` bandpass AC-coupled AFE recovery test (RMS `< 1e-3`, midband gain
  match, stable decaying impulse response).
- Wideband AFE attenuator and amplifier overdrive recovery tail test.
- Slew-coupled ADC aperture jitter test and exact 8-bit rail-clipping test.
- Exact `64:63` (`63 / 4096` @ `80 MHz` = `5.04 GS/s`, `121.79 m`) Vernier
  bijection test across phase slips, dual-bank phase-slip de-rotation test,
  mid-pair snapshot refusal, and non-coprime ratio rejection.

## No-claim boundaries
- `prism-acq` models electrical acquisition chains (`Estimated` authority) and
  emits quarantined `ADPT-2026-07` RTL test vectors; hardware parity and silicon
  sign-off require external out-of-process HDL simulation and bench calibration.
