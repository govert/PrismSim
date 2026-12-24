# CONTRACT: prism-acq

## Purpose and layer
Analog front-end (AFE), N-bit ADC quantization, bit-exact integer
equivalent-time vernier accumulation, and quarantined RTL test-vector I/O
(`ADPT-2026-07`) for active electro-optical acquisition chains.

Layer: `L3` (FLUX). Runtime dependencies: `prism-core` (`L1`), `fs-qty`
(`UTIL`), `fs-evidence` (`UTIL`), `fs-math` (`L0`), `fs-rand` (`L1`), `fs-fft`
(`L1`), `fs-io` (`L2`).

## Public types and semantics
- `VERSION` — crate version string for provenance stamping.
- `AfeSpec` — transimpedance gain (`ohm > 0`) and input-referred offset (`V`).
- `AdcSpec` — bit resolution (`1..=24`), full-scale peak voltage (`V > 0`), and
  code clipping counters.
- `QuantizedTrace` — signed `AdcCodes` sequence plus `clip_low_count` and
  `clip_high_count`.
- `AccumulatorTrace` — exact integer (`i64`) pulse-accumulated waveform over a
  fixed number of shots.
- `RtlVectorRecord` — deterministic file-artifact schema for quarantined
  out-of-process RTL simulator cross-checks (`ADPT-2026-07`).
- `AcqError` — structured validation error without panics.
- `digitize_current` / `accumulate_shots` / `build_rtl_vector_set` — Slice 1
  deterministic acquisition spine primitives.

## Invariants
- All quantized ADC codes lie strictly within `[-(1 << (bits - 1)), (1 << (bits - 1)) - 1]`.
- Clipping counts equal the exact number of out-of-range samples clamped at the
  low and high rails.
- Integer accumulator arithmetic uses checked `i64` accumulation; overflow
  returns `AcqError::AccumulatorOverflow` rather than wrapping silently.
- RTL vectors cross strictly as file artifacts; `prism-acq` never invokes or
  links foreign HDL simulators in-process.

## Error model
Fallible APIs return `Result<_, AcqError>` on invalid AFE/ADC parameters,
non-finite voltages/currents, zero shot counts, or accumulator overflow.

## Determinism class
Strict deterministic (`D0`) with bit-exact integer accumulation and exact
half-to-even or round-nearest quantization semantics.

## Cancellation behavior
Synchronous and linear in sample count; no blocking I/O.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None in Slice 1.

## Conformance tests
- Exact rail-clipping and mid-scale quantization tests on 8-bit and 12-bit ADCs.
- Bit-exact multi-shot integer accumulator identity (`sum == shots * code` for
  stationary input).
- Deterministic RTL vector serialization format stability test.

## No-claim boundaries
- Slice 1 scaffold provides static transimpedance + ideal uniform quantization
  + exact integer accumulation; wideband LTI cascades, overdrive recovery,
  thermal INL/DNL, and aperture jitter are added in subsequent Slice 1 commits.
- Emitted RTL vectors carry `ADPT-2026-07` quarantine framing and do NOT imply
  silicon sign-off or external simulator agreement until compared externally.
