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
         help                Show this help message"
    );
}

fn run() -> Result<ExitCode, String> {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let strict = args.iter().any(|a| a == "--strict");
    let as_json = args.iter().any(|a| a == "--json");
    args.retain(|a| a != "--strict" && a != "--json");

    let cmd = args.first().map_or("check", String::as_str);
    if matches!(cmd, "help" | "--help" | "-h") {
        print_help();
        return Ok(ExitCode::SUCCESS);
    }

    let root = workspace_root()?;
    let root_cargo = std::fs::read_to_string(root.join("Cargo.toml"))
        .map_err(|e| format!("cannot read root Cargo.toml: {e}"))?;
    let ws_deps = manifest::parse_workspace_deps(&root_cargo)?;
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
