// SPDX-License-Identifier: MIT
// Copyright (c) 2026 LudaLunizz
//! CLI: numericaltopo3d CASE|all [--verbose] | numericaltopo3d --check reference3d.json

use std::process::ExitCode;
use std::time::Instant;

use numericaltopo3d::{cases, py_e, run_check, solve};

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let verbose = args.iter().any(|a| a == "-v" || a == "--verbose");
    let rest: Vec<&str> = args
        .iter()
        .map(String::as_str)
        .filter(|a| *a != "-v" && *a != "--verbose")
        .collect();
    let mut all = cases();
    all.sort_by_key(|(name, _)| *name);
    let names: Vec<&str> = all.iter().map(|(n, _)| *n).collect();
    match rest.as_slice() {
        ["--check", path] => {
            let t = Instant::now();
            match run_check(path) {
                Ok((report, bad)) => {
                    println!("{report}");
                    println!("total wall time {:.1} s", t.elapsed().as_secs_f64());
                    if bad == 0 {
                        ExitCode::SUCCESS
                    } else {
                        ExitCode::FAILURE
                    }
                }
                Err(e) => {
                    eprintln!("error: {e}");
                    ExitCode::FAILURE
                }
            }
        }
        [case] if *case == "all" || names.contains(case) => {
            let print = |s: &str| println!("{s}");
            for (name, pb) in all.iter().filter(|(n, _)| *case == "all" || n == case) {
                let t = Instant::now();
                match solve(pb, if verbose { Some(&print) } else { None }) {
                    Ok(r) => println!(
                        "{name}: c0 {}  c_final {}  vol {:.9}  its {}  kept {}  {:.1} s",
                        py_e(r.compliance.first().copied().unwrap_or(f64::NAN), 9),
                        py_e(r.compliance.last().copied().unwrap_or(f64::NAN), 9),
                        r.volume.last().copied().unwrap_or(f64::NAN),
                        r.compliance.len(),
                        r.kept_cells,
                        t.elapsed().as_secs_f64()
                    ),
                    Err(e) => {
                        eprintln!("{name}: error: {e}");
                        return ExitCode::FAILURE;
                    }
                }
            }
            ExitCode::SUCCESS
        }
        _ => {
            eprintln!(
                "usage: numericaltopo3d <{}|all> [-v|--verbose]\n       numericaltopo3d --check reference3d.json",
                names.join("|")
            );
            ExitCode::from(2)
        }
    }
}
