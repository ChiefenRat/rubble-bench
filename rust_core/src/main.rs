//! CLI runner for `rubble_bench_core`.
//!
//! Supports both legacy summary mode (no `--emit-snapshot`) and Phase 1/2
//! snapshot emission mode:
//!   rubble_bench_core --fixture kepler_e0|kepler_e05|fig8|plummer16
//!                     --precision fp64|fp32
//!                     --steps <N> --dt <DT> --eps <EPS> --seed <S>
//!                     --emit-snapshot <path>

use std::env;
use std::path::PathBuf;
use std::process;

use rubble_bench_core::snapshot::{to_json_f32, to_json_f64, write_json_file};
use rubble_bench_core::{
    build_fixture_f64, cast_to_f32, compute_conserved_f32, compute_conserved_f64,
    run_velocity_verlet_f32, run_velocity_verlet_f64, FixtureKind,
};

struct CliArgs {
    fixture: FixtureKind,
    precision: String,
    steps: Option<u64>,
    dt: Option<f64>,
    eps: Option<f64>,
    seed: Option<u64>,
    emit_snapshot: Option<PathBuf>,
}

fn next_value(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    if *i >= args.len() {
        return Err(format!("Missing value for flag {}", flag));
    }
    Ok(args[*i].clone())
}

fn parse_args(args: &[String]) -> Result<CliArgs, String> {
    let mut fixture = FixtureKind::KeplerE0;
    let mut precision = String::from("fp64");
    let mut steps: Option<u64> = None;
    let mut dt: Option<f64> = None;
    let mut eps: Option<f64> = None;
    let mut seed: Option<u64> = None;
    let mut emit_snapshot: Option<PathBuf> = None;

    let mut i = 1usize;
    while i < args.len() {
        let arg = &args[i];
        match arg.as_str() {
            "--fixture" => {
                let v = next_value(args, &mut i, "--fixture")?;
                fixture = FixtureKind::from_str(&v)?;
            }
            "--precision" => {
                let v = next_value(args, &mut i, "--precision")?;
                if v != "fp64" && v != "fp32" {
                    return Err(format!(
                        "Invalid precision '{}'. Expected fp64 or fp32",
                        v
                    ));
                }
                precision = v;
            }
            "--steps" => {
                let v = next_value(args, &mut i, "--steps")?;
                steps = Some(
                    v.parse::<u64>()
                        .map_err(|_| format!("Invalid --steps '{}'", v))?,
                );
            }
            "--dt" => {
                let v = next_value(args, &mut i, "--dt")?;
                dt = Some(v.parse::<f64>().map_err(|_| format!("Invalid --dt '{}'", v))?);
            }
            "--eps" => {
                let v = next_value(args, &mut i, "--eps")?;
                eps = Some(
                    v.parse::<f64>()
                        .map_err(|_| format!("Invalid --eps '{}'", v))?,
                );
            }
            "--seed" => {
                let v = next_value(args, &mut i, "--seed")?;
                seed = Some(
                    v.parse::<u64>()
                        .map_err(|_| format!("Invalid --seed '{}'", v))?,
                );
            }
            "--emit-snapshot" => {
                let v = next_value(args, &mut i, "--emit-snapshot")?;
                emit_snapshot = Some(PathBuf::from(v));
            }
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            // Support legacy positional fixture name (`rubble_bench_core fig8`).
            other if !other.starts_with('-') && i == 1 => {
                fixture = FixtureKind::from_str(other)?;
            }
            other => {
                return Err(format!("Unknown argument: {}", other));
            }
        }
        i += 1;
    }

    Ok(CliArgs {
        fixture,
        precision,
        steps,
        dt,
        eps,
        seed,
        emit_snapshot,
    })
}

fn print_usage() {
    println!("rubble_bench_core v0.3.0");
    println!("Usage:");
    println!("  rubble_bench_core [--fixture kepler_e0|kepler_e05|fig8|plummer16]");
    println!("                    [--precision fp64|fp32]");
    println!("                    [--steps <N>] [--dt <DT>] [--eps <EPS>] [--seed <S>]");
    println!("                    [--emit-snapshot <path>]");
}

fn run() -> Result<(), String> {
    let raw_args: Vec<String> = env::args().collect();
    let cli = parse_args(&raw_args)?;
    let (def_steps, def_dt, def_eps, def_seed) = cli.fixture.default_params();
    let steps = cli.steps.unwrap_or(def_steps);
    let dt = cli.dt.unwrap_or(def_dt);
    let eps = cli.eps.unwrap_or(def_eps);
    let seed = cli.seed.unwrap_or(def_seed);

    let st0 = build_fixture_f64(cli.fixture, seed, dt, eps);

    if cli.precision == "fp64" {
        let mut st = st0;
        let (e0, _, _) = compute_conserved_f64(&st);
        run_velocity_verlet_f64(&mut st, steps);
        if let Some(out_path) = cli.emit_snapshot {
            let json = to_json_f64(&st)?;
            write_json_file(&out_path, &json)?;
            return Ok(());
        }
        let (e1, _, l1) = compute_conserved_f64(&st);
        let de = (e1.total - e0.total).abs() / e0.total.abs().max(1e-30);
        println!(
            "{{\"fixture\":\"{}\",\"precision\":\"fp64\",\"steps\":{},\"dt\":{:.17e},\"eps\":{:.17e},\"seed\":{},\"time_code\":{:.17e},\"dE_over_E\":{:.17e},\"L\":[{:.17e},{:.17e},{:.17e}]}}",
            cli.fixture.as_str(),
            steps,
            dt,
            eps,
            seed,
            st.time_code,
            de,
            l1[0],
            l1[1],
            l1[2]
        );
    } else {
        let mut st = cast_to_f32(&st0);
        let (e0, _, _) = compute_conserved_f32(&st);
        run_velocity_verlet_f32(&mut st, steps);
        if let Some(out_path) = cli.emit_snapshot {
            let json = to_json_f32(&st)?;
            write_json_file(&out_path, &json)?;
            return Ok(());
        }
        let (e1, _, l1) = compute_conserved_f32(&st);
        let de = (e1.total - e0.total).abs() / e0.total.abs().max(1e-30);
        println!(
            "{{\"fixture\":\"{}\",\"precision\":\"fp32\",\"steps\":{},\"dt\":{:.9e},\"eps\":{:.9e},\"seed\":{},\"time_code\":{:.17e},\"dE_over_E\":{:.17e},\"L\":[{:.17e},{:.17e},{:.17e}]}}",
            cli.fixture.as_str(),
            steps,
            st.dt,
            st.softening_eps,
            seed,
            st.time_code,
            de,
            l1[0],
            l1[1],
            l1[2]
        );
    }

    Ok(())
}

fn main() {
    if let Err(err) = run() {
        eprintln!("error: {}", err);
        process::exit(1);
    }
}
