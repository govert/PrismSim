//! Upstream FrankenSim lock parity, toolchain parity, and cleanliness checks.

use crate::checks::{PolicyNote, Violation};
use crate::sha256::sha256_hex;
use std::path::Path;
use std::process::Command;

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
}
