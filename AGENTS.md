# AGENTS.md — PrismSim

Working doctrine for AI coding agents and contributors in **PrismSim** (PRISM — Photon-Resolved Instrument and Sensor Modelling), an out-of-tree Rust active-optics extension pack built on [FrankenSim](https://github.com/Dicklesworthstone/frankensim).

---

## Rule 0 — User Authority & Value Over Process

1. **User override:** Explicit user instructions override anything below.
2. **Value delivery over process (no process porn):** Spend the vast majority of effort on working physics/statistics code, runnable `prism` CLI commands, and oracle tests. Never build validators-of-validators, sprawling governance dashboards, or speculative meta-harnesses.
3. **Public-pack boundary:** PrismSim is a public, general-purpose active electro-optical extension pack. Never commit proprietary product BOMs, vendor quotes, supplier shortlists, or confidential customer data here; product-specific verticals live in separate private downstream repositories.

---

## Non-Negotiable Repository & Host Invariants

1. **Never edit `.external/frankensim/` (or any `.external/*` sibling):** Upstream FrankenSim is read-only and gitignored. Any needed integration glue belongs in internal `upstream_bridge.rs` modules inside PrismSim crates.
2. **Respect 0-swap hosts and `/tmp` quota:**
   - Always keep `CARGO_BUILD_JOBS=4` (also configured in `.cargo/config.toml`).
   - On hosts where `/tmp` is a size-capped `tmpfs` (or `CARGO_TARGET_DIR=/tmp/...` / `sccache` uses `/tmp`), run Cargo with:
     ```bash
     RUSTC_WRAPPER="" TMPDIR="$PWD/.tmp" CARGO_TARGET_DIR="$PWD/target" CARGO_BUILD_JOBS=4 cargo ...
     ```
3. **Never run `cargo fmt --all`:** That walks into `.external/*` path dependencies. Always scope formatting strictly to pack crates:
   ```bash
   cargo fmt -p prism-core -p prism-emit -p prism-photodet -p prism-acq -p prism-twin -p prism-optics -p prism-cli -p prism-xtask
   ```
4. **FrankenSim layer & dependency discipline (enforced by `cargo xtask check`):**
   - `L1` (`prism-core`), `L3` (`prism-emit`, `prism-photodet`, `prism-acq`), `L4` (`prism-twin`), `L5` (`prism-optics`), `L6` (`prism-cli`), `TOOL` (`prism-xtask`).
   - `L4` and `L5` are siblings and must never depend on each other.
   - Runtime dependencies are strictly `std` + `prism-*` + curated upstream `fs-*` + Franken constellation (no arbitrary crates.io runtime deps; foreign simulators/tools cross strictly as quarantined file artifacts under `ADPT-2026-07`).
   - `fs-render` must always keep `default-features = false` with minimal features `["chart-backends", "tracer", "volumes"]`.
   - Every non-`TOOL` crate must have a 10-section `CONTRACT.md` and be reachable from `prism-cli`.
   - No `unsafe_code` (`deny(unsafe_code)` workspace-wide) and no hardcoded `verified: true` / `certified: true` literals in production code.
5. **Deterministic numerics:** Route transcendentals (`ln`, `exp`, `sqrt`, `sin`, `cos`, etc.) through `fs_math::det` in strict kernels, and key all randomness through `fs_rand::Stream` / `StreamKey` so every simulation is bit-replayable.
6. **Honest empirical walls:** Never claim physical certification or extrapolate unmodeled empirical failure modes (nanosecond diode COD, >100 dB PCB EMI pickup, real industrial dust plumes, diffuser microstructure, regulatory sign-off). Tag modeled/advisory outputs with explicit `fs-evidence` claim classes and `no_claim` disclosures.

---

## Lean Flywheel Workflow

- **Beads (`br` / `bv`):** Keep beads concise and concrete — one epic per vertical slice (Slices 1–6) and implementation beads with explicit oracle acceptance checks. Pick unblocked work with `bv --robot-next` / `br ready`, mark `in_progress` when starting, and close once code + oracle tests + gates pass.
- **Inner loop verification:** Run targeted `cargo test -p <crate>` while iterating; before closing a bead or pushing, run:
  1. `cargo test --workspace`
  2. `cargo clippy --workspace --all-targets --no-deps -- -D warnings`
  3. `cargo fmt -p prism-core -p prism-emit -p prism-photodet -p prism-acq -p prism-twin -p prism-optics -p prism-cli -p prism-xtask --check`
  4. `cargo xtask check`
- **Slice-exit bug scan:** Run `ubs crates/ xtask/` (never `.external/`) before closing a vertical slice.
- **Git hygiene:** Use small, atomic commits with clear messages. Never delete files or run destructive git commands without explicit user confirmation.
