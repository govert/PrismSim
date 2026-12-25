//! Upstream FrankenSim lock parity, toolchain parity, and cleanliness checks.

use crate::checks::{PolicyNote, Violation};
use crate::sha256::sha256_hex;
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::process::Command;

/// High-value upstream FrankenSim crates on PrismSim's adoption radar even when
/// not yet listed in root `Cargo.toml` `[workspace.dependencies]`.
const WATCHLIST_CRATES: &[&str] = &[
    "fs-assimilate",
    "fs-bisect",
    "fs-bo",
    "fs-detaudit",
    "fs-em",
    "fs-ladder",
    "fs-ledger",
    "fs-matdb",
    "fs-material",
    "fs-ports",
    "fs-probe",
    "fs-race",
    "fs-surrogate",
    "fs-system",
    "fs-uq",
    "fs-voi",
    "fs-vvreg",
];

/// Structured report describing upstream FrankenSim movement since `frankensim.lock`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UpstreamDiffReport {
    /// Pinned commit from `frankensim.lock`.
    pub pinned_commit: String,
    /// Target git ref evaluated (e.g. `origin/main` or `HEAD`).
    pub target_ref: String,
    /// Resolved 40-char commit hash of `target_ref`.
    pub target_commit: String,
    /// Number of commits strictly ahead of `pinned_commit`.
    pub commits_ahead: usize,
    /// Whether `rust-toolchain.toml` changed in upstream.
    pub toolchain_changed: bool,
    /// Whether `constellation.lock` changed in upstream.
    pub constellation_lock_changed: bool,
    /// Direct PrismSim workspace dependencies touched (`crate -> file count`).
    pub direct_deps_touched: BTreeMap<String, usize>,
    /// Watchlist upstream crates touched (`crate -> file count`).
    pub watchlist_crates_touched: BTreeMap<String, usize>,
    /// Brand-new crates added under `crates/<name>/Cargo.toml`.
    pub new_upstream_crates: Vec<String>,
    /// Recent commit summaries (`<short-sha> <subject>`), capped at 25.
    pub recent_commits: Vec<String>,
}

/// Parsed contents of `frankensim.lock`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FrankensimLock {
    /// Expected schema identifier (`prismsim-frankensim-lock-v1`).
    pub schema: String,
    /// Upstream repository URL.
    pub repository: String,
    /// Pinned upstream FrankenSim commit SHA.
    pub commit: String,
    /// Pinned Rust nightly toolchain channel.
    pub toolchain: String,
    /// Expected SHA-256 of `.external/frankensim/constellation.lock`.
    pub constellation_lock_sha256: String,
}

/// Parse `frankensim.lock` without external TOML dependencies.
pub fn parse_lock(text: &str) -> Result<FrankensimLock, String> {
    let mut schema = None;
    let mut repository = None;
    let mut commit = None;
    let mut toolchain = None;
    let mut constellation_lock_sha256 = None;

    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let Some(eq) = line.find('=') else {
            continue;
        };
        let key = line[..eq].trim();
        let val = line[eq + 1..].trim().trim_matches('"').to_string();
        match key {
            "schema" => schema = Some(val),
            "repository" => repository = Some(val),
            "commit" => commit = Some(val),
            "toolchain" => toolchain = Some(val),
            "constellation_lock_sha256" => constellation_lock_sha256 = Some(val),
            _ => {}
        }
    }

    let lock = FrankensimLock {
        schema: schema.ok_or("frankensim.lock: missing `schema`")?,
        repository: repository.ok_or("frankensim.lock: missing `repository`")?,
        commit: commit.ok_or("frankensim.lock: missing `commit`")?,
        toolchain: toolchain.ok_or("frankensim.lock: missing `toolchain`")?,
        constellation_lock_sha256: constellation_lock_sha256
            .ok_or("frankensim.lock: missing `constellation_lock_sha256`")?,
    };
    if lock.schema != "prismsim-frankensim-lock-v1" {
        return Err(format!(
            "frankensim.lock: unsupported schema {:?} (expected \"prismsim-frankensim-lock-v1\")",
            lock.schema
        ));
    }
    Ok(lock)
}

/// Parse `channel = "..."` from `rust-toolchain.toml`.
pub fn parse_toolchain_channel(text: &str) -> Option<String> {
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if let Some(rest) = line.strip_prefix("channel") {
            let rest = rest.trim_start();
            if let Some(val) = rest.strip_prefix('=') {
                return Some(val.trim().trim_matches('"').to_string());
            }
        }
    }
    None
}

fn git_output_raw(dir: &Path, args: &[&str]) -> Result<String, String> {
    let out = Command::new("git")
        .arg("-C")
        .arg(dir)
        .args(args)
        .output()
        .map_err(|e| format!("failed to run git in {}: {e}", dir.display()))?;
    if !out.status.success() {
        let stderr = String::from_utf8_lossy(&out.stderr);
        return Err(format!(
            "git {} failed in {}: {}",
            args.join(" "),
            dir.display(),
            stderr.trim()
        ));
    }
    Ok(String::from_utf8_lossy(&out.stdout).into_owned())
}

fn git_output(dir: &Path, args: &[&str]) -> Result<String, String> {
    Ok(git_output_raw(dir, args)?.trim().to_string())
}

fn parse_porcelain_path(line: &str) -> &str {
    // Porcelain v1 format: `XY PATH` (2 status columns + 1 space + path).
    line.get(3..).unwrap_or(line).trim()
}

fn git_succeeds(dir: &Path, args: &[&str]) -> bool {
    Command::new("git")
        .arg("-C")
        .arg(dir)
        .args(args)
        .output()
        .is_ok_and(|o| o.status.success())
}

fn check_toolchain_parity(
    root: &Path,
    lock: &FrankensimLock,
    violations: &mut Vec<Violation>,
    notes: &mut Vec<PolicyNote>,
) -> Result<(), String> {
    let tc_path = root.join("rust-toolchain.toml");
    let tc_text = std::fs::read_to_string(&tc_path)
        .map_err(|e| format!("cannot read {}: {e}", tc_path.display()))?;
    match parse_toolchain_channel(&tc_text) {
        Some(ch) if ch == lock.toolchain => notes.push(PolicyNote {
            check: "upstream",
            subject: "rust-toolchain.toml".into(),
            level: "info",
            detail: format!("toolchain matches frankensim.lock ({ch})"),
        }),
        Some(ch) => violations.push(Violation {
            check: "upstream",
            subject: "rust-toolchain.toml".into(),
            detail: format!(
                "rust-toolchain.toml channel {ch:?} does not match frankensim.lock {:?}",
                lock.toolchain
            ),
        }),
        None => violations.push(Violation {
            check: "upstream",
            subject: "rust-toolchain.toml".into(),
            detail: "could not parse `channel` from rust-toolchain.toml".into(),
        }),
    }
    Ok(())
}

fn check_constellation_lock(
    upstream_dir: &Path,
    lock: &FrankensimLock,
    strict: bool,
    violations: &mut Vec<Violation>,
    notes: &mut Vec<PolicyNote>,
) -> Result<(), String> {
    let const_lock_path = upstream_dir.join("constellation.lock");
    if !const_lock_path.is_file() {
        violations.push(Violation {
            check: "upstream",
            subject: ".external/frankensim/constellation.lock".into(),
            detail: "missing upstream constellation.lock".into(),
        });
        return Ok(());
    }
    let bytes = std::fs::read(&const_lock_path)
        .map_err(|e| format!("cannot read {}: {e}", const_lock_path.display()))?;
    let digest = sha256_hex(&bytes);
    if digest == lock.constellation_lock_sha256 {
        notes.push(PolicyNote {
            check: "upstream",
            subject: "constellation.lock".into(),
            level: "info",
            detail: "constellation.lock SHA-256 matches frankensim.lock".into(),
        });
    } else if strict {
        violations.push(Violation {
            check: "upstream",
            subject: "constellation.lock".into(),
            detail: format!(
                "constellation.lock SHA-256 {digest} does not match frankensim.lock {}",
                lock.constellation_lock_sha256
            ),
        });
    } else {
        notes.push(PolicyNote {
            check: "upstream",
            subject: "constellation.lock".into(),
            level: "warn",
            detail: format!(
                "constellation.lock SHA-256 {digest} differs from frankensim.lock {} (use --strict to fail)",
                lock.constellation_lock_sha256
            ),
        });
    }
    Ok(())
}

/// Verify upstream FrankenSim lock parity, toolchain alignment, and untouched upstream checkout.
///
/// When `strict` is `false`, forward commit advancement (where the locked commit is an ancestor of
/// `HEAD`), `constellation.lock` hash drift, and Cargo-generated lockfile churn inside
/// `.external/frankensim` are emitted as `warn` notes; modified upstream source files and toolchain
/// mismatches are always hard violations. When `strict` is `true`, all drift fails closed.
pub fn check_upstream(
    root: &Path,
    strict: bool,
) -> Result<(Vec<Violation>, Vec<PolicyNote>), String> {
    let mut violations = Vec::new();
    let mut notes = Vec::new();

    let lock_path = root.join("frankensim.lock");
    let lock_text = std::fs::read_to_string(&lock_path)
        .map_err(|e| format!("cannot read {}: {e}", lock_path.display()))?;
    let lock = parse_lock(&lock_text)?;

    check_toolchain_parity(root, &lock, &mut violations, &mut notes)?;

    let upstream_dir = root.join(".external").join("frankensim");
    if !upstream_dir.is_dir() {
        violations.push(Violation {
            check: "upstream",
            subject: ".external/frankensim".into(),
            detail: "upstream FrankenSim checkout is missing at .external/frankensim".into(),
        });
        return Ok((violations, notes));
    }

    let status = git_output_raw(&upstream_dir, &["status", "--porcelain"])?;
    for line in status.lines().filter(|l| !l.trim().is_empty()) {
        let rel_path = parse_porcelain_path(line);
        let is_cargo_lock_only =
            rel_path == "Cargo.lock" || rel_path == "tools/bootstrap/Cargo.lock";
        if is_cargo_lock_only && !strict {
            notes.push(PolicyNote {
                check: "upstream",
                subject: format!(".external/frankensim/{rel_path}"),
                level: "warn",
                detail: "bootstrap/cargo lockfile modified in upstream checkout (allowed in non-strict mode)".into(),
            });
        } else {
            violations.push(Violation {
                check: "upstream",
                subject: format!(".external/frankensim/{rel_path}"),
                detail: "upstream FrankenSim checkout must never be edited locally".into(),
            });
        }
    }

    let head = git_output(&upstream_dir, &["rev-parse", "HEAD"])?;
    if head == lock.commit {
        notes.push(PolicyNote {
            check: "upstream",
            subject: ".external/frankensim".into(),
            level: "info",
            detail: format!("HEAD matches frankensim.lock commit {}", &head[..10]),
        });
    } else {
        let is_ancestor = git_succeeds(
            &upstream_dir,
            &["merge-base", "--is-ancestor", &lock.commit, "HEAD"],
        );
        if is_ancestor && !strict {
            let ahead = git_output(
                &upstream_dir,
                &["rev-list", "--count", &format!("{}..HEAD", lock.commit)],
            )
            .unwrap_or_else(|_| "?".into());
            notes.push(PolicyNote {
                check: "upstream",
                subject: ".external/frankensim".into(),
                level: "warn",
                detail: format!(
                    "HEAD {} is {ahead} commit(s) ahead of frankensim.lock {} (run with --strict to enforce exact pin)",
                    &head[..10.min(head.len())],
                    &lock.commit[..10.min(lock.commit.len())]
                ),
            });
        } else {
            violations.push(Violation {
                check: "upstream",
                subject: ".external/frankensim".into(),
                detail: format!(
                    "HEAD {head} does not match frankensim.lock commit {} (ancestor={is_ancestor})",
                    lock.commit
                ),
            });
        }
    }

    check_constellation_lock(&upstream_dir, &lock, strict, &mut violations, &mut notes)?;
    Ok((violations, notes))
}

fn crate_from_upstream_path(path: &str) -> Option<&str> {
    let rest = path.strip_prefix("crates/")?;
    rest.split('/').next().filter(|s| !s.is_empty())
}

/// Classified file-level summary from `git diff --name-status`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DiffClassification {
    /// Direct PrismSim workspace dependencies touched (`crate -> file count`).
    pub direct_deps_touched: BTreeMap<String, usize>,
    /// Watchlist upstream crates touched (`crate -> file count`).
    pub watchlist_crates_touched: BTreeMap<String, usize>,
    /// Brand-new crates added under `crates/<name>/Cargo.toml`.
    pub new_upstream_crates: Vec<String>,
    /// Whether `rust-toolchain.toml` changed.
    pub toolchain_changed: bool,
    /// Whether `constellation.lock` changed.
    pub constellation_lock_changed: bool,
}

/// Classify a git `--name-status` diff between `pinned_commit` and `target_ref`
/// into direct dependencies, watchlist crates, new crates, and toolchain/lock changes.
pub fn classify_name_status(
    name_status: &str,
    direct_deps: &BTreeSet<String>,
) -> DiffClassification {
    let watchlist: BTreeSet<&str> = WATCHLIST_CRATES.iter().copied().collect();
    let mut direct_touched = BTreeMap::new();
    let mut watch_touched = BTreeMap::new();
    let mut new_crates = BTreeSet::new();
    let mut toolchain_changed = false;
    let mut constellation_changed = false;

    for raw in name_status.lines() {
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        let mut parts = line.split('\t');
        let status = parts.next().unwrap_or("");
        let path = parts.next_back().unwrap_or("");
        if path == "rust-toolchain.toml" {
            toolchain_changed = true;
        } else if path == "constellation.lock" {
            constellation_changed = true;
        }
        if let Some(crate_name) = crate_from_upstream_path(path) {
            if direct_deps.contains(crate_name) {
                *direct_touched.entry(crate_name.to_string()).or_insert(0) += 1;
            } else if watchlist.contains(crate_name) {
                *watch_touched.entry(crate_name.to_string()).or_insert(0) += 1;
            }
            if status.starts_with('A') && path == format!("crates/{crate_name}/Cargo.toml") {
                new_crates.insert(crate_name.to_string());
            }
        }
    }

    DiffClassification {
        direct_deps_touched: direct_touched,
        watchlist_crates_touched: watch_touched,
        new_upstream_crates: new_crates.into_iter().collect(),
        toolchain_changed,
        constellation_lock_changed: constellation_changed,
    }
}

/// Inspect upstream FrankenSim commits since `frankensim.lock` without modifying
/// the local working tree. When `fetch` is true, runs `git fetch origin --prune`
/// first and defaults `target_ref` to `origin/main` (falling back to `HEAD`).
pub fn diff_upstream(
    root: &Path,
    direct_deps: &BTreeSet<String>,
    fetch: bool,
    explicit_ref: Option<&str>,
) -> Result<UpstreamDiffReport, String> {
    let lock_text = std::fs::read_to_string(root.join("frankensim.lock"))
        .map_err(|e| format!("cannot read frankensim.lock: {e}"))?;
    let lock = parse_lock(&lock_text)?;

    let upstream_dir = root.join(".external").join("frankensim");
    if !upstream_dir.is_dir() {
        return Err("missing upstream checkout at .external/frankensim".into());
    }
    if fetch {
        git_output(&upstream_dir, &["fetch", "origin", "--prune"])?;
    }

    let target_ref = if let Some(r) = explicit_ref {
        r.to_string()
    } else if fetch && git_succeeds(&upstream_dir, &["rev-parse", "--verify", "origin/main"]) {
        "origin/main".to_string()
    } else {
        "HEAD".to_string()
    };

    let target_commit = git_output(&upstream_dir, &["rev-parse", &target_ref])?;
    let range = format!("{}..{}", lock.commit, target_ref);
    let count_str = git_output(&upstream_dir, &["rev-list", "--count", &range])?;
    let commits_ahead = count_str
        .parse::<usize>()
        .map_err(|_| format!("invalid commit count {count_str:?}"))?;

    let name_status = git_output_raw(&upstream_dir, &["diff", "--name-status", &range])?;
    let cls = classify_name_status(&name_status, direct_deps);

    let log_raw = git_output_raw(
        &upstream_dir,
        &["log", "--oneline", "--max-count=25", &range],
    )?;
    let recent_commits = log_raw
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .map(String::from)
        .collect();

    Ok(UpstreamDiffReport {
        pinned_commit: lock.commit,
        target_ref,
        target_commit,
        commits_ahead,
        toolchain_changed: cls.toolchain_changed,
        constellation_lock_changed: cls.constellation_lock_changed,
        direct_deps_touched: cls.direct_deps_touched,
        watchlist_crates_touched: cls.watchlist_crates_touched,
        new_upstream_crates: cls.new_upstream_crates,
        recent_commits,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_lock_and_toolchain() {
        let lock_text = r#"
schema = "prismsim-frankensim-lock-v1"
repository = "https://github.com/Dicklesworthstone/frankensim.git"
commit = "2bfd90e021d4349be462f02c6ffe8cd883f02e07"
toolchain = "nightly-2026-07-06"
constellation_lock_sha256 = "2e2a0199dd8f9dcd78c7cdb2dcde969eeafaa46d1f647b3bd7db11731e1bdc1e"
"#;
        let lock = parse_lock(lock_text).expect("parse lock");
        assert_eq!(lock.toolchain, "nightly-2026-07-06");

        let tc = "[toolchain]\nchannel = \"nightly-2026-07-06\"\n";
        assert_eq!(
            parse_toolchain_channel(tc).as_deref(),
            Some("nightly-2026-07-06")
        );
        assert_eq!(parse_porcelain_path(" M Cargo.lock"), "Cargo.lock");
        assert_eq!(
            parse_porcelain_path(" M tools/bootstrap/Cargo.lock"),
            "tools/bootstrap/Cargo.lock"
        );
    }

    #[test]
    fn classifies_upstream_diff_into_direct_watchlist_and_new_crates() {
        let direct: BTreeSet<String> = ["fs-render", "fs-evidence"]
            .into_iter()
            .map(String::from)
            .collect();
        let diff = "\
M\tcrates/fs-render/src/camera/sequential.rs
M\tcrates/fs-render/src/volumes/mod.rs
M\tcrates/fs-surrogate/src/lib.rs
A\tcrates/fs-lidar-new/Cargo.toml
M\tconstellation.lock
M\trust-toolchain.toml
";
        let cls = classify_name_status(diff, &direct);
        assert_eq!(cls.direct_deps_touched.get("fs-render"), Some(&2));
        assert_eq!(cls.watchlist_crates_touched.get("fs-surrogate"), Some(&1));
        assert_eq!(cls.new_upstream_crates, vec!["fs-lidar-new".to_string()]);
        assert!(cls.toolchain_changed);
        assert!(cls.constellation_lock_changed);
    }
}
