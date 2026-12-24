//! Lightweight Cargo.toml manifest and FrankenSim layer metadata loader.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// FrankenSim / PrismSim architecture layers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Layer {
    /// Utility layer (`fs-qty`, `fs-evidence`, `fs-obs`, `fs-blake3`, etc.).
    Util,
    /// L0: deterministic elementary math.
    L0,
    /// L1: bedrock primitives (`prism-core`, `fs-rand`, `fs-fft`, `fs-matdb`).
    L1,
    /// L2: geometry / I/O / circuit DAE (`fs-io`, `fs-phs`).
    L2,
    /// L3: flux / electro-optical components (`prism-emit`, `prism-photodet`, `prism-acq`).
    L3,
    /// L4: ascent / UQ / VoI (`fs-uq`, `fs-voi`, `fs-eproc`). Sibling to L5.
    L4,
    /// L5: lumen / optical transport (`prism-optics`, `fs-render`). Sibling to L4.
    L5,
    /// L6: helm / CLI & orchestration (`prism-cli`, `fs-ledger`).
    L6,
    /// Repository tooling (`prism-xtask`, `xtask`), outside the shipped graph.
    Tool,
}

impl Layer {
    /// Parse a `[package.metadata.frankensim] layer = "..."` string.
    #[must_use]
    pub fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "UTIL" => Self::Util,
            "L0" => Self::L0,
            "L1" => Self::L1,
            "L2" => Self::L2,
            "L3" => Self::L3,
            "L4" => Self::L4,
            "L5" => Self::L5,
            "L6" => Self::L6,
            "TOOL" => Self::Tool,
            _ => return None,
        })
    }

    /// Canonical string label for this layer.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Util => "UTIL",
            Self::L0 => "L0",
            Self::L1 => "L1",
            Self::L2 => "L2",
            Self::L3 => "L3",
            Self::L4 => "L4",
            Self::L5 => "L5",
            Self::L6 => "L6",
            Self::Tool => "TOOL",
        }
    }

    /// FrankenSim non-linear layer admissibility rule:
    /// `L4` (ASCENT) and `L5` (LUMEN) are siblings and cannot depend on each other.
    /// Nothing may depend on `TOOL`.
    #[must_use]
    pub const fn may_depend_on(self, dep: Self) -> bool {
        use Layer::{L0, L1, L2, L3, L4, L5, L6, Tool, Util};
        if matches!(dep, Tool) {
            return false;
        }
        match self {
            Util => matches!(dep, Util),
            L0 => matches!(dep, Util | L0),
            L1 => matches!(dep, Util | L0 | L1),
            L2 => matches!(dep, Util | L0 | L1 | L2),
            L3 => matches!(dep, Util | L0 | L1 | L2 | L3),
            L4 => matches!(dep, Util | L0 | L1 | L2 | L3 | L4),
            L5 => matches!(dep, Util | L0 | L1 | L2 | L3 | L5),
            L6 | Tool => true,
        }
    }
}

/// One parsed `[dependencies]` or `[workspace.dependencies]` entry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DepSpec {
    /// Dependency crate name (key in Cargo.toml).
    pub name: String,
    /// Raw TOML value expression (e.g. `{ workspace = true }` or inline table).
    pub raw_value: String,
}

/// Parsed metadata for one workspace crate manifest.
#[derive(Debug, Clone)]
pub struct Manifest {
    /// `[package] name`.
    pub name: String,
    /// `[package.metadata.frankensim] layer`.
    pub layer: Layer,
    /// Runtime `[dependencies]` (and target-scoped runtime dependencies).
    pub runtime_deps: Vec<DepSpec>,
    /// `[dev-dependencies]`.
    pub dev_deps: Vec<DepSpec>,
    /// Directory containing this `Cargo.toml`.
    pub dir: PathBuf,
    /// Whether this crate lives under `crates/`.
    pub in_crates_dir: bool,
    /// Whether `src/lib.rs` exists in this crate.
    pub has_lib: bool,
}

fn value_delimiter_delta(value: &str) -> i32 {
    let mut quote = None;
    let mut escaped = false;
    let mut delta = 0i32;
    for byte in value.bytes() {
        if let Some(delimiter) = quote {
            if escaped {
                escaped = false;
            } else if byte == b'\\' && delimiter == b'"' {
                escaped = true;
            } else if byte == delimiter {
                quote = None;
            }
            continue;
        }
        match byte {
            b'\'' | b'"' => quote = Some(byte),
            b'[' | b'{' => delta += 1,
            b']' | b'}' => delta -= 1,
            b'#' => break,
            _ => {}
        }
    }
    delta
}

/// Strip inline `#` comment outside quotes.
fn strip_inline_comment(s: &str) -> &str {
    let mut quote = None;
    let mut escaped = false;
    for (idx, byte) in s.bytes().enumerate() {
        if let Some(delim) = quote {
            if escaped {
                escaped = false;
            } else if byte == b'\\' && delim == b'"' {
                escaped = true;
            } else if byte == delim {
                quote = None;
            }
            continue;
        }
        match byte {
            b'\'' | b'"' => quote = Some(byte),
            b'#' => return s[..idx].trim(),
            _ => {}
        }
    }
    s.trim()
}

fn is_runtime_deps_section(section: &str) -> bool {
    section == "[dependencies]"
        || (section.starts_with("[target.") && section.ends_with(".dependencies]"))
}

fn is_dev_deps_section(section: &str) -> bool {
    section == "[dev-dependencies]"
        || (section.starts_with("[target.") && section.ends_with(".dev-dependencies]"))
}

#[derive(Default)]
struct ManifestParseState {
    section: String,
    name: Option<String>,
    layer: Option<Layer>,
    runtime_deps: Vec<DepSpec>,
    dev_deps: Vec<DepSpec>,
    multiline_depth: i32,
    pending_dep: Option<(bool, String, String)>,
}

impl ManifestParseState {
    fn push_dep(&mut self, is_runtime: bool, name: String, raw_value: String) {
        let dep = DepSpec { name, raw_value };
        if is_runtime {
            self.runtime_deps.push(dep);
        } else {
            self.dev_deps.push(dep);
        }
    }

    fn process_line(&mut self, path: &Path, lineno: usize, line: &str) -> Result<(), String> {
        if self.multiline_depth > 0 {
            self.multiline_depth += value_delimiter_delta(line);
            if let Some((_, _, ref mut acc)) = self.pending_dep {
                acc.push(' ');
                acc.push_str(strip_inline_comment(line));
            }
            if self.multiline_depth < 0 {
                return Err(format!(
                    "{}:{}: multiline value closes more delimiters than it opens",
                    path.display(),
                    lineno + 1
                ));
            }
            if self.multiline_depth == 0
                && let Some((is_runtime, key, val)) = self.pending_dep.take()
            {
                self.push_dep(is_runtime, key, val);
            }
            return Ok(());
        }
        if line.starts_with('[') {
            self.section = line.to_string();
            return Ok(());
        }
        let Some(eq) = line.find('=') else {
            return Err(format!(
                "{}:{}: unparseable line {line:?}",
                path.display(),
                lineno + 1
            ));
        };
        let key = line[..eq].trim().trim_matches('"').to_string();
        let value = strip_inline_comment(&line[eq + 1..]);
        self.multiline_depth = value_delimiter_delta(value);
        if self.multiline_depth < 0 {
            return Err(format!(
                "{}:{}: value closes more delimiters than it opens",
                path.display(),
                lineno + 1
            ));
        }
        if self.section == "[package]" && key == "name" {
            self.name = Some(value.trim_matches('"').to_string());
        } else if self.section == "[package.metadata.frankensim]" && key == "layer" {
            let v = value.trim_matches('"');
            self.layer = Some(
                Layer::parse(v)
                    .ok_or_else(|| format!("{}: unknown layer {v:?}", path.display()))?,
            );
        } else if is_runtime_deps_section(&self.section) {
            if self.multiline_depth > 0 {
                self.pending_dep = Some((true, key, value.to_string()));
            } else {
                self.push_dep(true, key, value.to_string());
            }
        } else if is_dev_deps_section(&self.section) {
            if self.multiline_depth > 0 {
                self.pending_dep = Some((false, key, value.to_string()));
            } else {
                self.push_dep(false, key, value.to_string());
            }
        }
        Ok(())
    }
}

/// Parse one crate `Cargo.toml`.
pub fn parse_manifest(path: &Path, text: &str, in_crates_dir: bool) -> Result<Manifest, String> {
    let mut state = ManifestParseState::default();
    for (lineno, raw) in text.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        state.process_line(path, lineno, line)?;
    }
    if state.multiline_depth != 0 {
        return Err(format!(
            "{}: unterminated multiline manifest value",
            path.display()
        ));
    }

    let dir = path.parent().unwrap_or(Path::new(".")).to_path_buf();
    let has_lib = dir.join("src").join("lib.rs").is_file();

    Ok(Manifest {
        name: state
            .name
            .ok_or_else(|| format!("{}: missing package.name", path.display()))?,
        layer: state.layer.ok_or_else(|| {
            format!(
                "{}: missing [package.metadata.frankensim] layer — every workspace crate must \
                 declare its layer",
                path.display()
            )
        })?,
        runtime_deps: state.runtime_deps,
        dev_deps: state.dev_deps,
        dir,
        in_crates_dir,
        has_lib,
    })
}

/// Parse `[workspace.dependencies]` from the workspace root `Cargo.toml`.
pub fn parse_workspace_deps(text: &str) -> Result<BTreeMap<String, String>, String> {
    let mut section = String::new();
    let mut deps = BTreeMap::new();
    let mut multiline_depth = 0i32;
    let mut pending: Option<(String, String)> = None;

    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if multiline_depth > 0 {
            multiline_depth += value_delimiter_delta(line);
            if let Some((_, ref mut acc)) = pending {
                acc.push(' ');
                acc.push_str(strip_inline_comment(line));
            }
            if multiline_depth == 0
                && let Some((k, v)) = pending.take()
            {
                deps.insert(k, v);
            }
            continue;
        }
        if line.starts_with('[') {
            section = line.to_string();
            continue;
        }
        if section != "[workspace.dependencies]" {
            continue;
        }
        let Some(eq) = line.find('=') else {
            continue;
        };
        let key = line[..eq].trim().trim_matches('"').to_string();
        let value = strip_inline_comment(&line[eq + 1..]);
        multiline_depth = value_delimiter_delta(value);
        if multiline_depth > 0 {
            pending = Some((key, value.to_string()));
        } else {
            deps.insert(key, value.to_string());
        }
    }
    if multiline_depth != 0 {
        return Err(
            "root Cargo.toml: unterminated multiline [workspace.dependencies] entry".into(),
        );
    }
    Ok(deps)
}

/// Load all PrismSim workspace manifests (`crates/*/Cargo.toml` and `xtask/Cargo.toml`).
pub fn load_prism_manifests(root: &Path) -> Result<Vec<Manifest>, String> {
    let mut out = Vec::new();
    let crates_dir = root.join("crates");
    let entries = std::fs::read_dir(&crates_dir)
        .map_err(|e| format!("cannot read {}: {e}", crates_dir.display()))?;
    for entry in entries {
        let entry = entry.map_err(|e| e.to_string())?;
        let manifest_path = entry.path().join("Cargo.toml");
        if manifest_path.is_file() {
            let text = std::fs::read_to_string(&manifest_path)
                .map_err(|e| format!("cannot read {}: {e}", manifest_path.display()))?;
            out.push(parse_manifest(&manifest_path, &text, true)?);
        }
    }

    let xtask_manifest = root.join("xtask").join("Cargo.toml");
    if xtask_manifest.is_file() {
        let text = std::fs::read_to_string(&xtask_manifest)
            .map_err(|e| format!("cannot read {}: {e}", xtask_manifest.display()))?;
        out.push(parse_manifest(&xtask_manifest, &text, false)?);
    }

    out.sort_by(|a, b| a.name.cmp(&b.name));
    if out.is_empty() {
        return Err(format!(
            "no PrismSim crate manifests found under {}",
            crates_dir.display()
        ));
    }
    Ok(out)
}

/// Load upstream FrankenSim crate layers from `.external/frankensim/crates/*/Cargo.toml`.
pub fn load_upstream_layers(root: &Path) -> Result<BTreeMap<String, Layer>, String> {
    let upstream_crates = root.join(".external").join("frankensim").join("crates");
    let entries = std::fs::read_dir(&upstream_crates).map_err(|e| {
        format!(
            "cannot read upstream FrankenSim crates at {}: {e}",
            upstream_crates.display()
        )
    })?;

    let mut layers = BTreeMap::new();
    for entry in entries {
        let entry = entry.map_err(|e| e.to_string())?;
        let manifest_path = entry.path().join("Cargo.toml");
        if !manifest_path.is_file() {
            continue;
        }
        let text = std::fs::read_to_string(&manifest_path)
            .map_err(|e| format!("cannot read {}: {e}", manifest_path.display()))?;
        if let Ok(m) = parse_manifest(&manifest_path, &text, true) {
            layers.insert(m.name, m.layer);
        }
    }
    Ok(layers)
}
