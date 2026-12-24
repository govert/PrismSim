//! Core PrismSim repository policy checks.

use crate::manifest::{DepSpec, Layer, Manifest};
use std::collections::BTreeMap;
use std::path::Path;

/// A hard policy violation that fails the gate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Violation {
    /// Machine-readable check identifier.
    pub check: &'static str,
    /// Crate or file subject.
    pub subject: String,
    /// Human-readable explanation.
    pub detail: String,
}

/// Non-fatal informational or drift warning note.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PolicyNote {
    /// Machine-readable check identifier.
    pub check: &'static str,
    /// Crate or file subject.
    pub subject: String,
    /// Severity label (`info` or `warn`).
    pub level: &'static str,
    /// Human-readable note.
    pub detail: String,
}

/// Required FrankenSim `CONTRACT.md` sections.
pub const CONTRACT_SECTIONS: &[&str] = &[
    "## Purpose and layer",
    "## Public types and semantics",
    "## Invariants",
    "## Error model",
    "## Determinism class",
    "## Cancellation behavior",
    "## Unsafe boundary",
    "## Feature flags",
    "## Conformance tests",
    "## No-claim boundaries",
];

/// Franken constellation prefixes (matching upstream Decalogue P1).
const CONSTELLATION_PREFIXES: &[&str] = &[
    "asupersync",
    "fsqlite",
    "fnx-",
    "fnp-",
    "ft-",
    "fsci-",
    "fp-",
];

/// Upstream FrankenSim crates PrismSim MUST NOT import (`docs/ARCHITECTURE.md` §4.2).
const FORBIDDEN_UPSTREAM_CRATES: &[&str] = &[
    "fs-cli",
    "fs-report",
    "fs-wasm",
    "fs-couple",
    "fs-lbm",
    "fs-solid",
    "fs-conduction",
    "fs-flyer",
    "fs-instruments",
    "fs-evidence-runner",
];

/// Heavy `fs-render` features PrismSim must not activate (`docs/ARCHITECTURE.md` §2).
const FORBIDDEN_FS_RENDER_FEATURES: &[&str] = &[
    "free-surface",
    "material-geometry",
    "material-state",
    "optical-heating",
];

/// Hardcoded verdict field-value patterns banned in production source files.
const FORBIDDEN_VERDICT_PATTERNS: &[&str] = &[
    "verified:true",
    "certified:true",
    "is_verified:true",
    "is_certified:true",
    "safety_certified:true",
];

/// Returns `true` if `name` is a Franken constellation crate.
#[must_use]
pub fn is_constellation_dep(name: &str) -> bool {
    CONSTELLATION_PREFIXES
        .iter()
        .any(|p| name == p.trim_end_matches('-') || name.starts_with(p))
}

/// Returns `true` if `name` is a forbidden high-churn/heavy upstream FrankenSim crate.
#[must_use]
pub fn is_forbidden_upstream_crate(name: &str) -> bool {
    FORBIDDEN_UPSTREAM_CRATES.contains(&name) || (name.starts_with("fs-") && name.ends_with("-e2e"))
}

/// Enforce `prism-*` crate prefix, directory parity, and Operating Rule 1 (no pairing crates).
#[must_use]
pub fn check_prefix(manifests: &[Manifest]) -> Vec<Violation> {
    let mut violations = Vec::new();
    for m in manifests {
        if !m.name.starts_with("prism-") {
            violations.push(Violation {
                check: "prefix",
                subject: m.name.clone(),
                detail: format!("workspace crate {:?} must use the `prism-` prefix", m.name),
            });
        }
        if m.in_crates_dir
            && let Some(dir_name) = m.dir.file_name().and_then(|s| s.to_str())
            && dir_name != m.name
        {
            violations.push(Violation {
                check: "prefix",
                subject: m.name.clone(),
                detail: format!(
                    "crate {:?} lives in directory `crates/{dir_name}` (directory must match package name)",
                    m.name
                ),
            });
        }
        if m.name.contains("_with_") || m.name.contains("-with-") || m.name.contains("thermoptic") {
            violations.push(Violation {
                check: "prefix",
                subject: m.name.clone(),
                detail: format!(
                    "crate {:?} violates Operating Rule 1 (Compose, do not enumerate — no pairing crates)",
                    m.name
                ),
            });
        }
    }
    violations
}

/// Enforce FrankenSim layer rules across BOTH pack-internal and pack-to-upstream edges.
#[must_use]
pub fn check_layers(
    manifests: &[Manifest],
    upstream_layers: &BTreeMap<String, Layer>,
) -> Vec<Violation> {
    let mut layer_of: BTreeMap<&str, Layer> = upstream_layers
        .iter()
        .map(|(k, &v)| (k.as_str(), v))
        .collect();
    for m in manifests {
        layer_of.insert(m.name.as_str(), m.layer);
    }

    let mut violations = Vec::new();
    for m in manifests {
        for dep in &m.runtime_deps {
            if let Some(&dep_layer) = layer_of.get(dep.name.as_str()) {
                if !m.layer.may_depend_on(dep_layer) {
                    violations.push(Violation {
                        check: "layers",
                        subject: m.name.clone(),
                        detail: format!(
                            "{} ({}) must not depend on {} ({}); lower layers never know about \
                             higher ones, and L4/L5 are siblings",
                            m.name,
                            m.layer.name(),
                            dep.name,
                            dep_layer.name()
                        ),
                    });
                }
            } else if dep.name.starts_with("fs-") || dep.name.starts_with("prism-") {
                violations.push(Violation {
                    check: "layers",
                    subject: m.name.clone(),
                    detail: format!(
                        "{} depends on {:?}, whose layer metadata could not be resolved",
                        m.name, dep.name
                    ),
                });
            }
        }
    }
    violations
}

fn effective_dep_raw<'a>(
    dep: &'a DepSpec,
    workspace_deps: &'a BTreeMap<String, String>,
) -> &'a str {
    if dep.raw_value.contains("workspace")
        && let Some(ws_raw) = workspace_deps.get(&dep.name)
    {
        return ws_raw.as_str();
    }
    dep.raw_value.as_str()
}

/// Enforce runtime dependency policy (`std + prism-* + allowed fs-* + constellation` only)
/// plus minimal `fs-render` features.
#[must_use]
pub fn check_deps(
    manifests: &[Manifest],
    upstream_layers: &BTreeMap<String, Layer>,
    workspace_deps: &BTreeMap<String, String>,
) -> (Vec<Violation>, Vec<PolicyNote>) {
    let pack_crates: BTreeMap<&str, Layer> = manifests
        .iter()
        .map(|m| (m.name.as_str(), m.layer))
        .collect();

    let mut violations = Vec::new();
    let mut notes = Vec::new();

    for m in manifests {
        if m.layer == Layer::Tool {
            continue;
        }
        for dep in &m.runtime_deps {
            let is_pack = pack_crates.contains_key(dep.name.as_str());
            let is_upstream = upstream_layers.contains_key(dep.name.as_str());
            let is_constellation = is_constellation_dep(&dep.name);

            if is_forbidden_upstream_crate(&dep.name) {
                violations.push(Violation {
                    check: "dependency-policy",
                    subject: m.name.clone(),
                    detail: format!(
                        "{} must not depend on forbidden high-churn/heavy upstream crate {:?} \
                         (docs/ARCHITECTURE.md §4.2)",
                        m.name, dep.name
                    ),
                });
                continue;
            }

            if !is_pack && !is_upstream && !is_constellation {
                violations.push(Violation {
                    check: "dependency-policy",
                    subject: m.name.clone(),
                    detail: format!(
                        "{} depends on {:?}, which is neither a prism-* workspace crate, an \
                         upstream fs-* crate, nor a Franken constellation library (Decalogue P1; \
                         foreign tools must cross via ADPT-2026-07)",
                        m.name, dep.name
                    ),
                });
                continue;
            }

            if dep.name == "fs-render" {
                let raw = effective_dep_raw(dep, workspace_deps);
                let normalized: String = raw.chars().filter(|c| !c.is_whitespace()).collect();
                if !normalized.contains("default-features=false") {
                    violations.push(Violation {
                        check: "dependency-policy",
                        subject: m.name.clone(),
                        detail: format!(
                            "{} depends on fs-render without `default-features = false` \
                             (docs/ARCHITECTURE.md §2 requires minimal features)",
                            m.name
                        ),
                    });
                }
                for feat in FORBIDDEN_FS_RENDER_FEATURES {
                    if raw.contains(feat) {
                        violations.push(Violation {
                            check: "dependency-policy",
                            subject: m.name.clone(),
                            detail: format!(
                                "{} enables forbidden heavy fs-render feature {feat:?}",
                                m.name
                            ),
                        });
                    }
                }
            }
        }

        for dep in &m.dev_deps {
            let is_pack = pack_crates.contains_key(dep.name.as_str());
            let is_upstream = upstream_layers.contains_key(dep.name.as_str());
            if !is_pack && !is_upstream && !is_constellation_dep(&dep.name) {
                notes.push(PolicyNote {
                    check: "dependency-policy",
                    subject: m.name.clone(),
                    level: "info",
                    detail: format!(
                        "external dev-dependency (allowed, kept visible): {}",
                        dep.name
                    ),
                });
            }
        }
    }

    (violations, notes)
}

/// Enforce that every non-`TOOL` crate carries a complete 10-section `CONTRACT.md`.
#[must_use]
pub fn check_contracts(manifests: &[Manifest]) -> Vec<Violation> {
    let mut violations = Vec::new();
    for m in manifests {
        if m.layer == Layer::Tool {
            continue;
        }
        let contract = m.dir.join("CONTRACT.md");
        match std::fs::read_to_string(&contract) {
            Err(_) => violations.push(Violation {
                check: "contracts",
                subject: m.name.clone(),
                detail: format!("{} is missing CONTRACT.md", m.name),
            }),
            Ok(text) => {
                for section in CONTRACT_SECTIONS {
                    if !text.contains(section) {
                        violations.push(Violation {
                            check: "contracts",
                            subject: m.name.clone(),
                            detail: format!("{} CONTRACT.md missing section {section:?}", m.name),
                        });
                    }
                }
            }
        }
    }
    violations
}

/// Slice off any trailing `#[cfg(test)]` block so test-only fixtures do not trip production guards.
#[must_use]
pub fn production_prefix(source: &str) -> &str {
    let mut offset = 0usize;
    for line in source.split_inclusive('\n') {
        if line.trim() == "#[cfg(test)]" {
            return &source[..offset];
        }
        offset += line.len();
    }
    source
}

/// Strip Rust line comments, block comments, and string literals from source code,
/// replacing stripped regions with spaces so line structure stays clean.
#[must_use]
pub fn strip_comments_and_strings(src: &str) -> String {
    let bytes = src.as_bytes();
    let mut out = String::with_capacity(src.len());
    let mut i = 0usize;
    let mut block_depth = 0usize;

    while i < bytes.len() {
        if block_depth > 0 {
            if i + 1 < bytes.len() && bytes[i] == b'/' && bytes[i + 1] == b'*' {
                block_depth += 1;
                i += 2;
            } else if i + 1 < bytes.len() && bytes[i] == b'*' && bytes[i + 1] == b'/' {
                block_depth -= 1;
                i += 2;
            } else {
                if bytes[i] == b'\n' {
                    out.push('\n');
                }
                i += 1;
            }
            continue;
        }

        // Line comment
        if i + 1 < bytes.len() && bytes[i] == b'/' && bytes[i + 1] == b'/' {
            while i < bytes.len() && bytes[i] != b'\n' {
                i += 1;
            }
            continue;
        }
        // Block comment
        if i + 1 < bytes.len() && bytes[i] == b'/' && bytes[i + 1] == b'*' {
            block_depth = 1;
            i += 2;
            continue;
        }
        // Raw string literal r#"..."#
        if bytes[i] == b'r' {
            let mut j = i + 1;
            while j < bytes.len() && bytes[j] == b'#' {
                j += 1;
            }
            if j < bytes.len() && bytes[j] == b'"' {
                let hashes = j - (i + 1);
                i = j + 1;
                out.push(' ');
                while i < bytes.len() {
                    if bytes[i] == b'"' {
                        let mut k = 0;
                        while k < hashes && i + 1 + k < bytes.len() && bytes[i + 1 + k] == b'#' {
                            k += 1;
                        }
                        if k == hashes {
                            i += 1 + hashes;
                            break;
                        }
                    }
                    if bytes[i] == b'\n' {
                        out.push('\n');
                    }
                    i += 1;
                }
                continue;
            }
        }
        // Normal string literal
        if bytes[i] == b'"' {
            i += 1;
            out.push(' ');
            while i < bytes.len() {
                if bytes[i] == b'\\' && i + 1 < bytes.len() {
                    i += 2;
                    continue;
                }
                if bytes[i] == b'"' {
                    i += 1;
                    break;
                }
                if bytes[i] == b'\n' {
                    out.push('\n');
                }
                i += 1;
            }
            continue;
        }

        out.push(bytes[i] as char);
        i += 1;
    }
    out
}

/// Audit a single production Rust source file for hardcoded verdict literals and `unsafe_code` escapes.
#[must_use]
pub fn audit_source_verdicts(subject: &str, source: &str) -> Vec<Violation> {
    let prod = production_prefix(source);
    let cleaned = strip_comments_and_strings(prod);
    let mut violations = Vec::new();

    for (line_idx, line) in cleaned.lines().enumerate() {
        let compact: String = line.chars().filter(|c| !c.is_whitespace()).collect();
        for pattern in FORBIDDEN_VERDICT_PATTERNS {
            if compact.contains(pattern) {
                violations.push(Violation {
                    check: "verdicts",
                    subject: format!("{subject}:{}", line_idx + 1),
                    detail: format!(
                        "forbidden hardcoded verdict literal matching `{pattern}`; compute verdicts \
                         from evidence in one place"
                    ),
                });
            }
        }
        if compact.contains("allow(unsafe_code)") {
            violations.push(Violation {
                check: "verdicts",
                subject: format!("{subject}:{}", line_idx + 1),
                detail: "unregistered #[allow(unsafe_code)] escape hatch is forbidden in PrismSim"
                    .to_string(),
            });
        }
    }
    violations
}

fn collect_rs_files(dir: &Path, out: &mut Vec<std::path::PathBuf>) -> Result<(), String> {
    if !dir.is_dir() {
        return Ok(());
    }
    for entry in
        std::fs::read_dir(dir).map_err(|e| format!("cannot read {}: {e}", dir.display()))?
    {
        let entry = entry.map_err(|e| e.to_string())?;
        let path = entry.path();
        if path.is_dir() {
            collect_rs_files(&path, out)?;
        } else if path.extension().and_then(|e| e.to_str()) == Some("rs") {
            out.push(path);
        }
    }
    Ok(())
}

/// Audit all non-`TOOL` pack crates for hardcoded verdict literals and unsafe escapes.
pub fn check_verdicts(root: &Path, manifests: &[Manifest]) -> Result<Vec<Violation>, String> {
    let mut violations = Vec::new();
    for m in manifests {
        if m.layer == Layer::Tool {
            continue;
        }
        let mut files = Vec::new();
        collect_rs_files(&m.dir.join("src"), &mut files)?;
        files.sort();
        for file in files {
            let src = std::fs::read_to_string(&file)
                .map_err(|e| format!("cannot read {}: {e}", file.display()))?;
            let rel = file
                .strip_prefix(root)
                .unwrap_or(&file)
                .display()
                .to_string();
            violations.extend(audit_source_verdicts(&rel, &src));
        }
    }
    Ok(violations)
}

/// Enforce that `prism-cli` reaches every library crate under `crates/` (no dead/unreachable libraries).
#[must_use]
pub fn check_reachability(manifests: &[Manifest]) -> Vec<Violation> {
    let Some(cli) = manifests.iter().find(|m| m.name == "prism-cli") else {
        return vec![Violation {
            check: "reachability",
            subject: "prism-cli".into(),
            detail: "workspace must contain runnable `prism-cli` crate".into(),
        }];
    };

    let cli_deps: std::collections::BTreeSet<&str> =
        cli.runtime_deps.iter().map(|d| d.name.as_str()).collect();

    let mut violations = Vec::new();
    for m in manifests {
        if m.layer == Layer::Tool || m.name == "prism-cli" || !m.has_lib {
            continue;
        }
        if !cli_deps.contains(m.name.as_str()) {
            violations.push(Violation {
                check: "reachability",
                subject: m.name.clone(),
                detail: format!(
                    "library crate {:?} is not directly reachable from `prism-cli` \
                     (docs/ARCHITECTURE.md §4.4: no unreachable library crates)",
                    m.name
                ),
            });
        }
    }
    violations
}

/// Audit authored `data/matdb/` TSV bundles to ensure explicit measurement/tolerance uncertainties.
pub fn check_matdb(root: &Path) -> Result<(Vec<Violation>, Vec<PolicyNote>), String> {
    let matdb_dir = root.join("data").join("matdb");
    if !matdb_dir.is_dir() {
        return Ok((
            Vec::new(),
            vec![PolicyNote {
                check: "matdb",
                subject: "data/matdb".into(),
                level: "info",
                detail: "no authored data/matdb bundles yet (expected in Slice 1; bundles land in Slice 2)".into(),
            }],
        ));
    }

    let mut tsv_files = Vec::new();
    collect_files_with_ext(&matdb_dir, "tsv", &mut tsv_files)?;
    tsv_files.sort();
    if tsv_files.is_empty() {
        return Ok((
            Vec::new(),
            vec![PolicyNote {
                check: "matdb",
                subject: "data/matdb".into(),
                level: "info",
                detail: "data/matdb directory exists with no .tsv bundles yet".into(),
            }],
        ));
    }

    let mut violations = Vec::new();
    for file in tsv_files {
        let text = std::fs::read_to_string(&file)
            .map_err(|e| format!("cannot read {}: {e}", file.display()))?;
        let rel = file
            .strip_prefix(root)
            .unwrap_or(&file)
            .display()
            .to_string();
        for (line_idx, line) in text.lines().enumerate() {
            let lower = line.to_ascii_lowercase();
            if lower.split('\t').any(|cell| cell.trim() == "unstated") {
                violations.push(Violation {
                    check: "matdb",
                    subject: format!("{rel}:{}", line_idx + 1),
                    detail: "authored matdb bundle contains `unstated` uncertainty; declare explicit catalog tolerance uncertainty".into(),
                });
            }
        }
    }
    Ok((violations, Vec::new()))
}

fn collect_files_with_ext(
    dir: &Path,
    ext: &str,
    out: &mut Vec<std::path::PathBuf>,
) -> Result<(), String> {
    for entry in
        std::fs::read_dir(dir).map_err(|e| format!("cannot read {}: {e}", dir.display()))?
    {
        let entry = entry.map_err(|e| e.to_string())?;
        let path = entry.path();
        if path.is_dir() {
            collect_files_with_ext(&path, ext, out)?;
        } else if path.extension().and_then(|e| e.to_str()) == Some(ext) {
            out.push(path);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::manifest::parse_manifest;

    fn mk_manifest(name: &str, layer: &str, deps: &[(&str, &str)], has_lib: bool) -> Manifest {
        use std::fmt::Write as _;
        let mut toml = format!(
            "[package]\nname = \"{name}\"\n[package.metadata.frankensim]\nlayer = \"{layer}\"\n[dependencies]\n"
        );
        for (k, v) in deps {
            let _ = writeln!(toml, "{k} = {v}");
        }
        let mut m = parse_manifest(Path::new(&format!("crates/{name}/Cargo.toml")), &toml, true)
            .expect("parse");
        m.has_lib = has_lib;
        m
    }

    #[test]
    fn rejects_l4_l5_sibling_and_cross_pack_layer_violations() {
        let mut upstream = BTreeMap::new();
        upstream.insert("fs-uq".into(), Layer::L4);
        upstream.insert("fs-render".into(), Layer::L5);

        let bad_optics = mk_manifest(
            "prism-optics",
            "L5",
            &[("fs-uq", "{ workspace = true }")],
            true,
        );
        let bad_core = mk_manifest(
            "prism-core",
            "L1",
            &[("fs-render", "{ workspace = true }")],
            true,
        );

        let v = check_layers(&[bad_optics, bad_core], &upstream);
        assert_eq!(v.len(), 2);
        assert!(v[0].detail.contains("L5") && v[0].detail.contains("L4"));
        assert!(v[1].detail.contains("L1") && v[1].detail.contains("L5"));
    }

    #[test]
    fn rejects_forbidden_upstream_and_default_fs_render_features() {
        let mut upstream = BTreeMap::new();
        upstream.insert("fs-cli".into(), Layer::L6);
        upstream.insert("fs-render".into(), Layer::L5);

        let mut ws_deps = BTreeMap::new();
        ws_deps.insert(
            "fs-render".into(),
            "{ path = \".external/frankensim/crates/fs-render\", features = [\"free-surface\"] }"
                .into(),
        );

        let m = mk_manifest(
            "prism-optics",
            "L5",
            &[
                ("fs-cli", "{ workspace = true }"),
                ("fs-render", "{ workspace = true }"),
            ],
            true,
        );
        let (v, _) = check_deps(&[m], &upstream, &ws_deps);
        assert_eq!(v.len(), 3);
    }

    #[test]
    fn rejects_bad_prefix_and_pairing_crate_names() {
        let m1 = mk_manifest("foo-core", "L1", &[], true);
        let m2 = mk_manifest("prism-thermoptic", "L3", &[], true);
        let m3 = mk_manifest("prism-optics-with-thermal", "L5", &[], true);
        let v = check_prefix(&[m1, m2, m3]);
        assert_eq!(v.len(), 3);
    }

    #[test]
    fn detects_hardcoded_verdicts_but_ignores_comments_strings_and_tests() {
        let src = r#"
// verified: true in comment is fine
const MSG: &str = "certified: true in string is fine";
fn bad() -> Report {
    Report {
        verified: true,
        certified: true,
    }
}
#[cfg(test)]
mod tests {
    fn ok_in_test() {
        let _ = Report { verified: true };
    }
}
"#;
        let v = audit_source_verdicts("crates/prism-core/src/lib.rs", src);
        assert_eq!(v.len(), 2);
    }

    #[test]
    fn reachability_catches_orphan_library_crate() {
        let core = mk_manifest("prism-core", "L1", &[], true);
        let orphan = mk_manifest("prism-orphan", "L3", &[], true);
        let cli = mk_manifest(
            "prism-cli",
            "L6",
            &[("prism-core", "{ workspace = true }")],
            false,
        );
        let v = check_reachability(&[core, orphan, cli]);
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].subject, "prism-orphan");
    }
}
