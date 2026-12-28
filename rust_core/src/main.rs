use std::env;
use std::process;

use rubble_bench_core::{figure_eight_three_body, kepler_two_body, plummer_16};

fn main() {
    let args: Vec<String> = env::args().collect();
    let fixture = args.get(1).map(|s| s.as_str()).unwrap_or("kepler");
    let precision = args.get(2).map(|s| s.as_str()).unwrap_or("fp64");

    match fixture {
        "kepler" => {
            let (mut s64, period) = kepler_two_body(0.5);
            let n_steps = 4000u64;
            let dt = period / (n_steps as f64);
            if precision == "fp32" {
                let mut s32 = s64.to_f32();
                s32.integrate(dt as f32, n_steps);
                println!("{}", s32.to_json_snapshot());
            } else {
                s64.integrate(dt, n_steps);
                println!("{}", s64.to_json_snapshot());
            }
        }
        "fig8" => {
            let (mut s64, period) = figure_eight_three_body();
            let n_steps = 4000u64;
            let dt = period / (n_steps as f64);
            if precision == "fp32" {
                let mut s32 = s64.to_f32();
                s32.integrate(dt as f32, n_steps);
                println!("{}", s32.to_json_snapshot());
            } else {
                s64.integrate(dt, n_steps);
                println!("{}", s64.to_json_snapshot());
            }
        }
        "plummer16" => {
            let mut s64 = plummer_16(42, 0.05);
            let dt = 0.005f64;
            let n_steps = 200u64;
            if precision == "fp32" {
                let mut s32 = s64.to_f32();
                s32.integrate(dt as f32, n_steps);
                println!("{}", s32.to_json_snapshot());
            } else {
                s64.integrate(dt, n_steps);
                println!("{}", s64.to_json_snapshot());
            }
        }
        other => {
            eprintln!("Unknown fixture: '{}'. Use: kepler | fig8 | plummer16", other);
            eprintln!("Usage: rubble_bench_core <kepler|fig8|plummer16> [fp64|fp32]");
            process::exit(2);
        }
    }
}
