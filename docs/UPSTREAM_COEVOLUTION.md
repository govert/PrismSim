# FrankenSim Upstream Co-Evolution Playbook

PrismSim rides a fast-moving upstream river ([FrankenSim](https://github.com/Dicklesworthstone/frankensim) and its constellation siblings). Rather than forking FrankenSim or chasing every daily commit blindly, PrismSim uses a **semi-automated 4-stage co-evolution loop** built directly into `cargo xtask` and Beads (`br`).

---

## Core Principle: Stay Thin, Pin Deliberately, Adopt Aggressively

1. **Never edit `.external/frankensim/` locally.** All PrismSim integration glue lives in internal `upstream_bridge.rs` modules.
2. **Read-only scouting is cheap and frequent; lock bumps are deliberate and gated.**
3. **Shrink PrismSim whenever upstream grows:** When FrankenSim adds a better owner for something PrismSim approximates (e.g., spectral thin films, QMC tables, `fs-matdb` glass schemas, `fs-race` / `fs-surrogate` accelerators, `fs-detaudit` / `fs-bisect`), delete PrismSim's shim and delegate directly.

---

## Stage 1 — Automated Scout (`cargo xtask upstream-diff`)

Run the built-in read-only scout weekly (or before any new PrismSim milestone):

```bash
RUSTC_WRAPPER="" TMPDIR="$PWD/.tmp" CARGO_TARGET_DIR="$PWD/target" CARGO_BUILD_JOBS=4 \
  cargo xtask upstream-diff --fetch --json
```

*(Without `--fetch`, it compares `frankensim.lock` against your current local `.external/frankensim` `HEAD`; with `--fetch`, it runs `git fetch origin --prune` inside `.external/frankensim` without touching the checked-out working tree and compares against `origin/main`.)*

The report automatically classifies every upstream change since `frankensim.lock` into 5 decision signals:

| Signal | Meaning | Action |
|---|---|---|
| `direct_deps_touched` | Crates PrismSim already depends on (`fs-render`, `fs-phs`, `fs-vfit`, `fs-asbuilt`, `fs-toleralloc`, `fs-robust`, `fs-eproc`, `fs-evidence`, `fs-package`, `fs-checker`, `fs-fab`, `fs-la`, `fs-rand`, …) | Inspect commit log for API changes, bugfixes, or newly exposed physics/UQ capabilities. |
| `watchlist_crates_touched` | High-value upstream crates on PrismSim's adoption radar (`fs-em`, `fs-matdb`, `fs-material`, `fs-race`, `fs-surrogate`, `fs-uq`, `fs-voi`, `fs-assimilate`, `fs-ports`, `fs-system`, `fs-ladder`, `fs-probe`, `fs-ledger`, `fs-detaudit`, `fs-bisect`, `fs-vvreg`, `fs-bo`) | Evaluate whether PrismSim should adopt a new capability or replace an internal helper. |
| `new_upstream_crates` | Brand-new `crates/<name>/Cargo.toml` added upstream | Scan each new crate's `Cargo.toml` & `lib.rs` doc header for active-optics / UQ relevance. |
| `toolchain_changed` | Upstream bumped `rust-toolchain.toml` | Mirror the exact nightly channel in PrismSim's `rust-toolchain.toml` during the next lock bump. |
| `constellation_lock_changed` | Upstream updated sibling pins (`frankenscipy`, `franken_numpy`, etc.) | Re-run `(cd .external/frankensim && cargo run --manifest-path tools/bootstrap/Cargo.toml)` during the lock bump. |

### Semi-Automated Scheduling Options

- **GitHub Actions Friday Scout (enabled in [`.github/workflows/frankensim-upstream-scout.yml`](../.github/workflows/frankensim-upstream-scout.yml)):** Runs every Friday at `07:00 UTC` (`09:00 Africa/Johannesburg`) plus on-demand via `workflow_dispatch`. Uses a fast blobless `--no-checkout` clone of FrankenSim and a standalone `rustc` build of `prism-xtask`, posting any new movement to the `[Upstream Scout] FrankenSim Co-Evolution Digest` GitHub Issue (triggering standard GitHub email/mobile notifications without requiring any SSH host uptime).
- **Agent-driven recurring check (`dna-firehorse` Antigravity automation):** Runs `cargo xtask upstream-diff --fetch --json` locally inside `/home/ubuntu/projects/PrismSim`, reads the full diffs of touched crates, and drafts candidate `br` beads for human approval — without modifying `frankensim.lock` automatically.
- **Zero-touch CLI check:** Run `cargo xtask upstream-diff --fetch` at the start of any work session; exit is fast (<2 s) and never alters working files.

---

## Stage 2 — Triage into 4 Action Categories

When `upstream-diff` shows relevant movement, triage each item into one of four concrete buckets and log a `br` bead for anything worth acting on:

1. **Adopt & Simplify (`simplify`):** Upstream now owns a capability we previously modeled locally (e.g., `fs-em` multilayer thin-film coatings replacing our Airy single-layer Fresnel, `fs-matdb` compiling `data/matdb/` directly, `fs-ports`/`fs-system` `LoweringRegistry` wiring).
2. **Upgrade & Extend (`upgrade`):** Upstream added a high-leverage new feature that unlocks a PrismSim roadmap extension (e.g., `fs-race` e-racing tournaments or `fs-surrogate` `AdaptiveSurrogateGuard` for thousand-candidate trade-space sweeps, `fs-detaudit` cross-run determinism audits, `fs-bisect` regression localization).
3. **Compatibility Bridge (`compat`):** Breaking signature/schema shift in a `direct_deps_touched` crate — isolate the adaptation strictly inside the affected crate's `upstream_bridge.rs`.
4. **Contribute Upstream (`upstream-pr`):** An upstream commit opens a clean slot for one of PrismSim's planned upstream contributions (`data/matdb/` glass/polymer TSV packs, `fs-rand` discrete counting samplers, active-optics V&V benchmarks).

---

## Stage 3 — Sandboxed Lock Bump Protocol

Never bump `frankensim.lock` on a hunch. Execute the lock bump in one clean, atomic branch/commit:

1. **Advance the untouched upstream checkout:**
   ```bash
   git -C .external/frankensim checkout -- Cargo.lock tools/bootstrap/Cargo.lock 2>/dev/null || true
   git -C .external/frankensim pull --ff-only origin main
   (cd .external/frankensim && cargo run --manifest-path tools/bootstrap/Cargo.toml)
   ```
2. **Update PrismSim's pin files:**
   - Update `commit`, `toolchain` (if changed), and `constellation_lock_sha256` (`sha256sum .external/frankensim/constellation.lock`) in [`frankensim.lock`](../frankensim.lock).
   - Mirror `rust-toolchain.toml` if upstream's nightly changed.
   - Update the provenance lock string in `crates/prism-cli/src/validation_cmd.rs` if applicable.
3. **Adapt any `upstream_bridge.rs` shifts** and run the full 5-gate verification suite:
   ```bash
   cargo fmt -p prism-core -p prism-emit -p prism-photodet -p prism-acq -p prism-twin -p prism-optics -p prism-cli -p prism-xtask --check
   RUSTC_WRAPPER="" TMPDIR="$PWD/.tmp" CARGO_TARGET_DIR="$PWD/target" CARGO_BUILD_JOBS=4 cargo test --workspace
   RUSTC_WRAPPER="" TMPDIR="$PWD/.tmp" CARGO_TARGET_DIR="$PWD/target" CARGO_BUILD_JOBS=4 cargo clippy --workspace --all-targets --no-deps -- -D warnings
   RUSTC_WRAPPER="" TMPDIR="$PWD/.tmp" CARGO_TARGET_DIR="$PWD/target" CARGO_BUILD_JOBS=4 cargo xtask check --strict
   ubs --only=rust crates/ xtask/
   ```
   *(Note: if `tools/bootstrap` dirties `.external/frankensim/Cargo.lock`, run `git -C .external/frankensim checkout -- Cargo.lock tools/bootstrap/Cargo.lock` before `--strict`.)*
4. **Commit the lock bump + bridge updates atomically**, with the `upstream-diff` summary pasted into the commit message.

---

## Stage 4 — Downstream Sync

When a lock bump or adopted upstream feature changes a `prism` CLI JSON schema or unlocks a new capability relevant to a downstream hardware vertical (such as `RangeCore`), record a short changelog entry and update the downstream repo's integration guide rather than coupling downstream files into PrismSim.
