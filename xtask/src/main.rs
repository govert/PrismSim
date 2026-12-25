//! `prism-xtask` — PrismSim pack policy checker (`TOOL` layer).
//!
//! Zero external dependencies so policy gates build instantaneously and never
//! block on upstream physics crate builds.

mod checks;
mod manifest;
mod sha256;
mod upstream;

use checks::{PolicyNote, Violation};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

fn workspace_root() -> Result<PathBuf, String> {
    let manifest_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    manifest_dir
        .parent()
        .map(Path::to_path_buf)
        .ok_or_else(|| "cannot resolve workspace root from CARGO_MANIFEST_DIR".into())
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c => out.push(c),
        }
    }
    out
}

fn print_report(violations: &[Violation], notes: &[PolicyNote], as_json: bool) {
    if as_json {
        println!("{{");
        println!("  \"schema\": \"prismsim.xtask.report.v1\",");
        println!("  \"violation_count\": {},", violations.len());
        println!("  \"violations\": [");
        for (idx, v) in violations.iter().enumerate() {
            let comma = if idx + 1 < violations.len() { "," } else { "" };
            println!(
                "    {{\"check\": \"{}\", \"subject\": \"{}\", \"detail\": \"{}\"}}{comma}",
                json_escape(v.check),
                json_escape(&v.subject),
                json_escape(&v.detail)
            );
        }
        println!("  ],");
        println!("  \"notes\": [");
        for (idx, n) in notes.iter().enumerate() {
            let comma = if idx + 1 < notes.len() { "," } else { "" };
            println!(
                "    {{\"check\": \"{}\", \"level\": \"{}\", \"subject\": \"{}\", \"detail\": \"{}\"}}{comma}",
                json_escape(n.check),
                json_escape(n.level),
                json_escape(&n.subject),
                json_escape(&n.detail)
            );
        }
        println!("  ]");
        println!("}}");
        return;
    }

    for n in notes {
        println!(
            "[{}] ({}) {}: {}",
            n.level.to_uppercase(),
            n.check,
            n.subject,
            n.detail
        );
    }
    for v in violations {
        eprintln!("[FAIL] ({}) {}: {}", v.check, v.subject, v.detail);
    }
    if violations.is_empty() {
        println!("prism-xtask: OK (0 violations, {} note(s))", notes.len());
    } else {
        eprintln!(
            "prism-xtask: FAILED ({} violation(s), {} note(s))",
            violations.len(),
            notes.len()
        );
    }
}

fn print_help() {
    println!(
        "prism-xtask — PrismSim repository policy gate\n\n\
         USAGE:\n  cargo xtask <COMMAND> [--strict] [--json]\n\n\
         COMMANDS:\n  \
         check               Run all policy checks\n  \
         check-prefix        Verify prism-* crate naming, dir match, and no pairing crates\n  \
         check-layers        Verify FrankenSim layer DAG across pack + upstream edges\n  \
         check-deps          Verify runtime dependency policy and minimal fs-render features\n  \
         check-contracts     Verify 10-section CONTRACT.md on every non-TOOL crate\n  \
         check-verdicts      Ban hardcoded verified/certified:true literals and unsafe escapes\n  \
         check-reachability  Verify every library crate is reachable from prism-cli\n  \
         check-matdb         Verify authored data/matdb bundles declare explicit uncertainties\n  \
         check-upstream      Verify frankensim.lock, toolchain parity, and untouched checkout\n  \
         upstream-diff       Scout upstream FrankenSim changes vs frankensim.lock ([--fetch] [--ref REF] [--json])\n  \
         help                Show this help message"
    );
}

fn print_upstream_diff(rep: &upstream::UpstreamDiffReport, as_json: bool) {
    if as_json {
        let map_json = |m: &std::collections::BTreeMap<String, usize>| -> String {
            m.iter()
                .map(|(k, v)| format!("\"{}\": {v}", json_escape(k)))
                .collect::<Vec<_>>()
                .join(", ")
        };
        let list_json = |items: &[String]| -> String {
            items
                .iter()
                .map(|s| format!("\"{}\"", json_escape(s)))
                .collect::<Vec<_>>()
                .join(", ")
        };
        println!("{{");
        println!("  \"schema\": \"prismsim.xtask.upstream_diff.v1\",");
        println!(
            "  \"pinned_commit\": \"{}\",",
            json_escape(&rep.pinned_commit)
        );
        println!("  \"target_ref\": \"{}\",", json_escape(&rep.target_ref));
        println!(
            "  \"target_commit\": \"{}\",",
            json_escape(&rep.target_commit)
        );
        println!("  \"commits_ahead\": {},", rep.commits_ahead);
        println!("  \"toolchain_changed\": {},", rep.toolchain_changed);
        println!(
            "  \"constellation_lock_changed\": {},",
            rep.constellation_lock_changed
        );
        println!(
            "  \"direct_deps_touched\": {{{}}},",
            map_json(&rep.direct_deps_touched)
        );
        println!(
            "  \"watchlist_crates_touched\": {{{}}},",
            map_json(&rep.watchlist_crates_touched)
        );
        println!(
            "  \"new_upstream_crates\": [{}],",
            list_json(&rep.new_upstream_crates)
        );
        println!("  \"recent_commits\": [{}]", list_json(&rep.recent_commits));
        println!("}}");
        return;
    }

    println!(
        "FrankenSim upstream-diff: {} -> {} ({} commit(s) ahead)",
        &rep.pinned_commit[..10.min(rep.pinned_commit.len())],
        rep.target_ref,
        rep.commits_ahead
    );
    println!(
        "  toolchain_changed={}, constellation_lock_changed={}",
        rep.toolchain_changed, rep.constellation_lock_changed
    );
    println!(
        "  direct_deps_touched ({}): {:?}",
        rep.direct_deps_touched.len(),
        rep.direct_deps_touched
    );
    println!(
        "  watchlist_crates_touched ({}): {:?}",
        rep.watchlist_crates_touched.len(),
        rep.watchlist_crates_touched
    );
    println!(
        "  new_upstream_crates ({}): {:?}",
        rep.new_upstream_crates.len(),
        rep.new_upstream_crates
    );
    if !rep.recent_commits.is_empty() {
        println!("  recent_commits:");
        for c in &rep.recent_commits {
            println!("    - {c}");
        }
    }
}

struct XtaskArgs {
    cmd: String,
    strict: bool,
    as_json: bool,
    fetch: bool,
    explicit_ref: Option<String>,
}

fn parse_xtask_args(raw_args: &[String]) -> Result<XtaskArgs, String> {
    let mut strict = false;
    let mut as_json = false;
    let mut fetch = false;
    let mut explicit_ref: Option<String> = None;
    let mut positional = Vec::new();
    let mut idx = 0;
    while idx < raw_args.len() {
        match raw_args[idx].as_str() {
            "--strict" => {
                strict = true;
                idx += 1;
            }
            "--json" => {
                as_json = true;
                idx += 1;
            }
            "--fetch" => {
                fetch = true;
                idx += 1;
            }
            "--ref" => {
                let val = raw_args
                    .get(idx + 1)
                    .ok_or_else(|| "missing value for --ref".to_string())?;
                explicit_ref = Some(val.clone());
                idx += 2;
            }
            other => {
                positional.push(other.to_string());
                idx += 1;
            }
        }
    }
    Ok(XtaskArgs {
        cmd: positional
            .first()
            .cloned()
            .unwrap_or_else(|| "check".to_string()),
        strict,
        as_json,
        fetch,
        explicit_ref,
    })
}

fn run() -> Result<ExitCode, String> {
    let raw_args: Vec<String> = std::env::args().skip(1).collect();
    let parsed = parse_xtask_args(&raw_args)?;
    let (strict, as_json) = (parsed.strict, parsed.as_json);
    let cmd = parsed.cmd.as_str();
    if matches!(cmd, "help" | "--help" | "-h") {
        print_help();
        return Ok(ExitCode::SUCCESS);
    }

    let root = workspace_root()?;
    let root_cargo = std::fs::read_to_string(root.join("Cargo.toml"))
        .map_err(|e| format!("cannot read root Cargo.toml: {e}"))?;
    let ws_deps = manifest::parse_workspace_deps(&root_cargo)?;
    if cmd == "upstream-diff" {
        let direct_deps: std::collections::BTreeSet<String> = ws_deps
            .keys()
            .filter(|k| k.starts_with("fs-"))
            .cloned()
            .collect();
        let rep = upstream::diff_upstream(
            &root,
            &direct_deps,
            parsed.fetch,
            parsed.explicit_ref.as_deref(),
        )?;
        print_upstream_diff(&rep, as_json);
        return Ok(ExitCode::SUCCESS);
    }

    let manifests = manifest::load_prism_manifests(&root)?;
    let upstream_layers = manifest::load_upstream_layers(&root)?;

    let mut violations = Vec::new();
    let mut notes = Vec::new();

    match cmd {
        "check" => {
            violations.extend(checks::check_prefix(&manifests));
            violations.extend(checks::check_layers(&manifests, &upstream_layers));
            let (dep_v, dep_n) = checks::check_deps(&manifests, &upstream_layers, &ws_deps);
            violations.extend(dep_v);
            notes.extend(dep_n);
            violations.extend(checks::check_contracts(&manifests));
            violations.extend(checks::check_verdicts(&root, &manifests)?);
            violations.extend(checks::check_reachability(&manifests));
            let (mat_v, mat_n) = checks::check_matdb(&root)?;
            violations.extend(mat_v);
            notes.extend(mat_n);
            let (up_v, up_n) = upstream::check_upstream(&root, strict)?;
            violations.extend(up_v);
            notes.extend(up_n);
        }
        "check-prefix" => violations.extend(checks::check_prefix(&manifests)),
        "check-layers" => violations.extend(checks::check_layers(&manifests, &upstream_layers)),
        "check-deps" => {
            let (v, n) = checks::check_deps(&manifests, &upstream_layers, &ws_deps);
            violations.extend(v);
            notes.extend(n);
        }
        "check-contracts" => violations.extend(checks::check_contracts(&manifests)),
        "check-verdicts" => violations.extend(checks::check_verdicts(&root, &manifests)?),
        "check-reachability" => violations.extend(checks::check_reachability(&manifests)),
        "check-matdb" => {
            let (v, n) = checks::check_matdb(&root)?;
            violations.extend(v);
            notes.extend(n);
        }
        "check-upstream" => {
            let (v, n) = upstream::check_upstream(&root, strict)?;
            violations.extend(v);
            notes.extend(n);
        }
        other => {
            return Err(format!(
                "unknown prism-xtask command {other:?}; run `cargo xtask --help`"
            ));
        }
    }

    print_report(&violations, &notes, as_json);
    if violations.is_empty() {
        Ok(ExitCode::SUCCESS)
    } else {
        Ok(ExitCode::FAILURE)
    }
}

fn main() -> ExitCode {
    match run() {
        Ok(code) => code,
        Err(err) => {
            eprintln!("prism-xtask error: {err}");
            ExitCode::from(2)
        }
    }
}
