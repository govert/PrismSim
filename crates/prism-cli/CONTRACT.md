# CONTRACT: prism-cli

## Purpose and layer
Top-level runnable `prism` command-line driver for PrismSim. Orchestrates
L5 optical transport (`prism-optics`), L1 data contracts (`prism-core`), L3
photodetection (`prism-photodet`), and L3 acquisition (`prism-acq`) in Slice 1
via `prism run` and `prism rtl-vectors`. Subsequent slices add `prism safety`,
`prism sensitivity`, `prism next-experiment`, and custody-enforced
`prism blind-score`.

Layer: `L6` (HELM). Runtime dependencies: `prism-core` (`L1`), `prism-photodet`
(`L3`), `prism-acq` (`L3`), `prism-optics` (`L5`), `fs-qty` (`UTIL`),
`fs-evidence` (`UTIL`), `fs-io` (`L2`).

## Public types and semantics
- Binary `prism` with subcommands:
  - `prism run` — executes the Slice 1 deterministic photon-to-accumulator
    spine and prints a structured JSON summary carrying explicit `claim_class`
    and `no_claim` disclosures.
  - `prism rtl-vectors` — generates deterministic quarantined (`ADPT-2026-07`)
    RTL verification vectors for out-of-process HDL cross-checks.
  - `prism version` / `prism --help` — reports workspace crate versions and
    usage.
- `upstream_bridge` (internal module) — isolates medium-velocity upstream
  `fs-evidence` / `fs-io` touchpoints.

## Invariants
- Every user-facing report explicitly emits `claim_class` and `no_claim`
  boundaries; never emits hardcoded `verified: true` or `certified: true`
  verdicts.
- Zero third-party CLI dependencies (`std::env::args` only, honoring Decalogue
  P1).
- Every non-`TOOL` PrismSim library crate is reachable from `prism-cli`.

## Error model
Returns non-zero `ExitCode` with a clear diagnostic on `stderr` for invalid
subcommands, flags, or physics/acquisition validation errors; never panics on
bad CLI arguments.

## Determinism class
Strict deterministic (`D0`): identical CLI invocations emit bit-identical
`stdout` JSON payloads.

## Cancellation behavior
Synchronous, bounded execution in Slice 1.

## Unsafe boundary
Zero `unsafe` code (`#![deny(unsafe_code)]` via workspace lints).

## Feature flags
None in Slice 1.

## Conformance tests
- End-to-end CLI smoke tests validating `prism run` and `prism rtl-vectors`
  determinism and explicit `no_claim` framing.

## No-claim boundaries
- Slice 1 CLI outputs represent Level A code-verification scaffold results
  (`Estimated` / `Unverified` authority) and carry no blind-validation or
  laser-safety certification claims.
