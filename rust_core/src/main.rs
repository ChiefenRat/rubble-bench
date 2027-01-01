//! CLI runner for `rubble_bench_core` (v3.6.0 — SpatialGrid & Barnes-Hut Octree Capstone).

use std::env;
use std::path::PathBuf;
use std::process;

use rubble_bench_core::contact::{
    build_rubble_pair, pile_geometry_metrics_f64, run_ssdem_verlet_f64,
    total_angular_momentum_with_spin_f64, ContactParams,
};
use rubble_bench_core::explorer::run_explorer;
use rubble_bench_core::live::run_live_server;
use rubble_bench_core::snapshot::{to_json_f32, to_json_f64, write_json_file};
use rubble_bench_core::barnes_hut::bench_gravity;
use rubble_bench_core::spatial_grid::bench_broadphase;
use rubble_bench_core::{
    build_fixture_f64, cast_to_f32, compute_conserved_f32, compute_conserved_f64,
    run_velocity_verlet_f32, run_velocity_verlet_f64, FixtureKind,
};

struct CliArgs {
    fixture_name: String,
    precision: String,
    steps: Option<u64>,
    dt: Option<f64>,
    eps: Option<f64>,
    seed: Option<u64>,
    emit_snapshot: Option<PathBuf>,
    emit_series: Option<PathBuf>,
    emit_every: u64,
    n_per_pile: usize,
    particle_radius: f64,
    k_n: f64,
    e_n: f64,
    c_adh: f64,
    mu_s: f64,
    mu_r: f64,
    v_imp: f64,
    impact_b: f64,
    live: bool,
    port: u16,
    scenario: String,
    explore: Option<String>,
    threads: usize,
    budget_sec: f64,
    out_dir: Option<PathBuf>,
    bench_broadphase: bool,
    bench_gravity: bool,
}

fn next_value(args: &[String], i: &mut usize, flag: &str) -> Result<String, String> {
    *i += 1;
    if *i >= args.len() {
        return Err(format!("Missing value for flag {}", flag));
    }
    Ok(args[*i].clone())
}

fn vec_diff_norm(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

fn parse_args(args: &[String]) -> Result<CliArgs, String> {
    let mut fixture_name = String::from("kepler_e0");
    let mut precision = String::from("fp64");
    let mut steps: Option<u64> = None;
    let mut dt: Option<f64> = None;
    let mut eps: Option<f64> = None;
    let mut seed: Option<u64> = None;
    let mut emit_snapshot: Option<PathBuf> = None;
    let mut emit_series: Option<PathBuf> = None;
    let mut emit_every: u64 = 10;
    let mut n_per_pile: usize = 12;
    let mut particle_radius: f64 = 0.12;
    let mut k_n: f64 = 200.0;
    let mut e_n: f64 = 0.5;
    let mut c_adh: f64 = 0.05;
    let mut mu_s: f64 = 0.0;
    let mut mu_r: f64 = 0.0;
    let mut v_imp: f64 = 0.8;
    let mut impact_b: f64 = 0.2;
    let mut live: bool = false;
    let mut port: u16 = 9009;
    let mut scenario: String = String::from("filled_impact");
    let mut explore: Option<String> = None;
    let mut threads: usize = 4;
    let mut budget_sec: f64 = 60.0;
    let mut out_dir: Option<PathBuf> = None;
    let mut bench_broadphase: bool = false;
    let mut bench_gravity: bool = false;

    let mut i = 1usize;
    while i < args.len() {
        let arg = &args[i];
        match arg.as_str() {
            "--fixture" => fixture_name = next_value(args, &mut i, "--fixture")?,
            "--precision" => {
                let v = next_value(args, &mut i, "--precision")?;
                if v != "fp64" && v != "fp32" {
                    return Err(format!("Invalid precision '{}'. Expected fp64 or fp32", v));
                }
                precision = v;
            }
            "--steps" => {
                let v = next_value(args, &mut i, "--steps")?;
                steps = Some(v.parse::<u64>().map_err(|_| format!("Invalid --steps '{}'", v))?);
            }
            "--dt" => {
                let v = next_value(args, &mut i, "--dt")?;
                dt = Some(v.parse::<f64>().map_err(|_| format!("Invalid --dt '{}'", v))?);
            }
            "--eps" => {
                let v = next_value(args, &mut i, "--eps")?;
                eps = Some(v.parse::<f64>().map_err(|_| format!("Invalid --eps '{}'", v))?);
            }
            "--seed" => {
                let v = next_value(args, &mut i, "--seed")?;
                seed = Some(v.parse::<u64>().map_err(|_| format!("Invalid --seed '{}'", v))?);
            }
            "--n-per-pile" => {
                let v = next_value(args, &mut i, "--n-per-pile")?;
                n_per_pile = v
                    .parse::<usize>()
                    .map_err(|_| format!("Invalid --n-per-pile '{}'", v))?;
                if n_per_pile == 0 {
                    return Err(String::from("--n-per-pile must be >= 1"));
                }
            }
            "--particle-radius" => {
                let v = next_value(args, &mut i, "--particle-radius")?;
                particle_radius = v
                    .parse::<f64>()
                    .map_err(|_| format!("Invalid --particle-radius '{}'", v))?;
                if particle_radius <= 0.0 {
                    return Err(String::from("--particle-radius must be > 0"));
                }
            }
            "--emit-snapshot" => {
                emit_snapshot = Some(PathBuf::from(next_value(args, &mut i, "--emit-snapshot")?));
            }
            "--emit-series" => {
                emit_series = Some(PathBuf::from(next_value(args, &mut i, "--emit-series")?));
            }
            "--emit-every" => {
                let v = next_value(args, &mut i, "--emit-every")?;
                emit_every = v.parse::<u64>().map_err(|_| format!("Invalid --emit-every '{}'", v))?;
            }
            "--k-n" => {
                let v = next_value(args, &mut i, "--k-n")?;
                k_n = v.parse::<f64>().map_err(|_| format!("Invalid --k-n '{}'", v))?;
            }
            "--e-n" => {
                let v = next_value(args, &mut i, "--e-n")?;
                e_n = v.parse::<f64>().map_err(|_| format!("Invalid --e-n '{}'", v))?;
            }
            "--c-adh" => {
                let v = next_value(args, &mut i, "--c-adh")?;
                c_adh = v.parse::<f64>().map_err(|_| format!("Invalid --c-adh '{}'", v))?;
            }
            "--mu-s" => {
                let v = next_value(args, &mut i, "--mu-s")?;
                mu_s = v.parse::<f64>().map_err(|_| format!("Invalid --mu-s '{}'", v))?;
            }
            "--mu-r" => {
                let v = next_value(args, &mut i, "--mu-r")?;
                mu_r = v.parse::<f64>().map_err(|_| format!("Invalid --mu-r '{}'", v))?;
            }
            "--v-imp" => {
                let v = next_value(args, &mut i, "--v-imp")?;
                v_imp = v.parse::<f64>().map_err(|_| format!("Invalid --v-imp '{}'", v))?;
            }
            "--impact-b" => {
                let v = next_value(args, &mut i, "--impact-b")?;
                impact_b = v.parse::<f64>().map_err(|_| format!("Invalid --impact-b '{}'", v))?;
            }
            "--live" => {
                live = true;
            }
            "--port" => {
                let v = next_value(args, &mut i, "--port")?;
                port = v.parse::<u16>().map_err(|_| format!("Invalid --port '{}'", v))?;
            }
            "--scenario" => {
                scenario = next_value(args, &mut i, "--scenario")?;
            }
            "--explore" => {
                explore = Some(next_value(args, &mut i, "--explore")?);
            }
            "--bench-broadphase" | "bench-broadphase" => {
                bench_broadphase = true;
            }
            "--bench-gravity" | "bench-gravity" => {
                bench_gravity = true;
            }
            "--threads" => {
                let v = next_value(args, &mut i, "--threads")?;
                threads = v.parse::<usize>().map_err(|_| format!("Invalid --threads '{}'", v))?;
            }
            "--budget-sec" => {
                let v = next_value(args, &mut i, "--budget-sec")?;
                budget_sec = v.parse::<f64>().map_err(|_| format!("Invalid --budget-sec '{}'", v))?;
            }
            "--out-dir" => {
                out_dir = Some(PathBuf::from(next_value(args, &mut i, "--out-dir")?));
            }
            "-h" | "--help" => {
                print_usage();
                process::exit(0);
            }
            other if !other.starts_with('-') && i == 1 => {
                fixture_name = other.to_string();
            }
            other => {
                return Err(format!("Unknown argument: {}", other));
            }
        }
        i += 1;
    }

    Ok(CliArgs {
        fixture_name,
        precision,
        steps,
        dt,
        eps,
        seed,
        emit_snapshot,
        emit_series,
        emit_every,
        n_per_pile,
        particle_radius,
        k_n,
        e_n,
        c_adh,
        mu_s,
        mu_r,
        v_imp,
        impact_b,
        live,
        port,
        scenario,
        explore,
        threads,
        budget_sec,
        out_dir,
        bench_broadphase,
        bench_gravity,
    })
}

fn print_usage() {
    println!("rubble_bench_core v3.6.0");
    println!("Usage:");
    println!("  rubble_bench_core [--fixture kepler_e0|kepler_e05|fig8|plummer16|rubble_pair]");
    println!("                    [--precision fp64|fp32]");
    println!("                    [--steps <N>] [--dt <DT>] [--eps <EPS>] [--seed <S>]");
    println!("                    [--n-per-pile <N>] [--particle-radius <R>]");
    println!("                    [--emit-snapshot <path>] [--emit-series <dir> --emit-every <K>]");
    println!("                    [--k-n <K> --e-n <E> --c-adh <C> --mu-s <MU_S> --mu-r <MU_R>]");
    println!("                    [--v-imp <V> --impact-b <B>]");
    println!("  rubble_bench_core --live [--port 9009] [--scenario filled_impact|tidal_disruption|accretion_disk|binary_merger] [--seed <S>]");
    println!("  rubble_bench_core --explore roche_breakup|ejecta_beta|ejecta_beta_hires|ejecta_beta_n500|ejecta_double_tap|spin_breakup|spin_breakup_n500 [--threads <K>] [--budget-sec <S>] [--out-dir <path>] [--seed <S>]");
    println!("  rubble_bench_core --bench-broadphase");
    println!("  rubble_bench_core --bench-gravity");
}

fn run() -> Result<(), String> {
    let raw_args: Vec<String> = env::args().collect();
    let cli = parse_args(&raw_args)?;

    if cli.bench_broadphase {
        bench_broadphase();
        return Ok(());
    }
    if cli.bench_gravity {
        bench_gravity();
        return Ok(());
    }

    if let Some(ref camp) = cli.explore {
        let seed = cli.seed.unwrap_or(2026);
        return run_explorer(camp, cli.threads, cli.budget_sec, cli.out_dir.as_deref(), seed);
    }

    if cli.live {
        let seed = cli.seed.unwrap_or(1337);
        return run_live_server(cli.port, &cli.scenario, seed);
    }

    if cli.fixture_name == "rubble_pair" {
        let steps = cli.steps.unwrap_or(600);
        let dt = cli.dt.unwrap_or(0.0025);
        let eps = cli.eps.unwrap_or(0.04);
        let seed = cli.seed.unwrap_or(1337);

        let mut st = build_rubble_pair(
            seed,
            cli.v_imp,
            cli.impact_b,
            cli.n_per_pile,
            cli.particle_radius,
            dt,
            eps,
        );
        let geom = pile_geometry_metrics_f64(&st, cli.n_per_pile, cli.k_n);
        let r_pile = 0.5 * (geom.r_pile1 + geom.r_pile2);
        let v_imp_over_vesc = cli.v_imp / geom.v_esc.max(1e-12);
        let m_tot = geom.m_pile1 + geom.m_pile2;
        let mu_red = if m_tot > 0.0 { (geom.m_pile1 * geom.m_pile2) / m_tot } else { 0.0 };
        let q_r = if m_tot > 0.0 { 0.5 * mu_red * cli.v_imp * cli.v_imp / m_tot } else { 0.0 };
        let w0 = vec![[0.0_f64; 3]; st.positions.len()];
        let (e0, p0, _) = compute_conserved_f64(&st);
        let l0_tot = total_angular_momentum_with_spin_f64(&st, &w0);

        let params = ContactParams {
            k_n: cli.k_n,
            e_n: cli.e_n,
            c_adh: cli.c_adh,
            mu_s: cli.mu_s,
            mu_r: cli.mu_r,
            gamma_t: 25.0,
            gamma_r: 2.0,
            use_gravity: true,
            repulsive_clamp: false,
        };
        let summary = run_ssdem_verlet_f64(
            &mut st,
            steps,
            &params,
            Some(&w0),
            cli.emit_series.as_deref(),
            cli.emit_every,
        )?;
        let (e1, p1, _) = compute_conserved_f64(&st);
        let l1_tot = total_angular_momentum_with_spin_f64(&st, &summary.omega);
        let e_mech = e1.total + summary.e_spring_final + summary.e_spin_final;
        let e_bal = ((e_mech + summary.e_diss) - e0.total).abs() / e0.total.abs().max(1e-30);
        let dp = vec_diff_norm(p1, p0);
        let dl_tot = vec_diff_norm(l1_tot, l0_tot);

        if let Some(out_path) = cli.emit_snapshot {
            let json = to_json_f64(&st)?;
            write_json_file(&out_path, &json)?;
        }
        println!(
            "{{\"fixture\":\"rubble_pair\",\"n_per_pile\":{},\"particle_radius\":{:.12e},\"r_pile\":{:.12e},\"v_esc\":{:.12e},\"v_imp_over_vesc\":{:.12e},\"q_r\":{:.12e},\"init_overlaps\":{},\"e_spring0\":{:.12e},\"steps\":{},\"dt\":{:.17e},\"seed\":{},\"v_imp\":{:.6},\"impact_b\":{:.6},\"mu_s\":{:.6},\"mu_r\":{:.6},\"n_contacts_peak\":{},\"e_diss\":{:.17e},\"e_spin\":{:.17e},\"max_omega\":{:.17e},\"energy_balance_rel\":{:.17e},\"dP\":{:.17e},\"dL_tot\":{:.17e}}}",
            cli.n_per_pile,
            cli.particle_radius,
            r_pile,
            geom.v_esc,
            v_imp_over_vesc,
            q_r,
            geom.init_overlaps,
            geom.e_spring0,
            steps,
            dt,
            seed,
            cli.v_imp,
            cli.impact_b,
            cli.mu_s,
            cli.mu_r,
            summary.n_contacts_peak,
            summary.e_diss,
            summary.e_spin_final,
            summary.max_omega,
            e_bal,
            dp,
            dl_tot
        );
        return Ok(());
    }

    let fixture = FixtureKind::from_str(&cli.fixture_name)?;
    let (def_steps, def_dt, def_eps, def_seed) = fixture.default_params();
    let steps = cli.steps.unwrap_or(def_steps);
    let dt = cli.dt.unwrap_or(def_dt);
    let eps = cli.eps.unwrap_or(def_eps);
    let seed = cli.seed.unwrap_or(def_seed);

    let st0 = build_fixture_f64(fixture, seed, dt, eps);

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
            fixture.as_str(),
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
            fixture.as_str(),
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
