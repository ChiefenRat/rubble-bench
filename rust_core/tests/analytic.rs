use rubble_bench_core::{
    figure_eight_three_body, kepler_two_body, plummer_16, vec3_norm,
};

fn rel_error(now: f64, reference: f64) -> f64 {
    (now - reference).abs() / reference.abs().max(1e-15)
}

#[test]
fn nan_inf_and_determinism_plummer16() {
    let mut a = plummer_16(1337, 0.05);
    let mut b = plummer_16(1337, 0.05);
    a.integrate(0.005, 100);
    b.integrate(0.005, 100);

    assert!(!a.has_non_finite(), "detected NaN/Inf in plummer_16");
    assert_eq!(a.positions, b.positions, "non-deterministic positions");
    assert_eq!(a.velocities, b.velocities, "non-deterministic velocities");
}

#[test]
fn kepler_circular_e0_fp64_and_fp32() {
    let (init, period) = kepler_two_body(0.0);
    let n_steps = 2000u64;
    let dt = period / (n_steps as f64);
    let d0 = init.diagnostics();
    let l0 = vec3_norm(d0.angular_momentum);

    let mut s64 = init.clone();
    s64.integrate(dt, n_steps);
    let d64 = s64.diagnostics();
    assert!(rel_error(d64.total, d0.total) < 1e-6);
    assert!(rel_error(vec3_norm(d64.angular_momentum), l0) < 1e-12);

    let mut s32 = init.to_f32();
    s32.integrate(dt as f32, n_steps);
    let d32 = s32.diagnostics();
    assert!(rel_error(d32.total, d0.total) < 1e-3);
    assert!(rel_error(vec3_norm(d32.angular_momentum), l0) < 1e-3);
}

#[test]
fn kepler_eccentric_e05_fp64_and_fp32() {
    let (init, period) = kepler_two_body(0.5);
    let n_steps = 4000u64;
    let dt = period / (n_steps as f64);
    let d0 = init.diagnostics();
    let l0 = vec3_norm(d0.angular_momentum);

    let mut s64 = init.clone();
    s64.integrate(dt, n_steps);
    let d64 = s64.diagnostics();
    assert!(rel_error(d64.total, d0.total) < 1e-4);
    assert!(rel_error(vec3_norm(d64.angular_momentum), l0) < 1e-12);

    let mut s32 = init.to_f32();
    s32.integrate(dt as f32, n_steps);
    let d32 = s32.diagnostics();
    assert!(rel_error(d32.total, d0.total) < 1e-2);
    assert!(rel_error(vec3_norm(d32.angular_momentum), l0) < 1e-2);
}

#[test]
fn figure_eight_period_return_fp64() {
    let (init, period) = figure_eight_three_body();
    let n_steps = 4000u64;
    let dt = period / (n_steps as f64);
    let d0 = init.diagnostics();

    let mut s64 = init.clone();
    s64.integrate(dt, n_steps);
    let d1 = s64.diagnostics();

    let mut max_dr = 0.0f64;
    for i in 0..3 {
        let dx = s64.positions[i][0] - init.positions[i][0];
        let dy = s64.positions[i][1] - init.positions[i][1];
        let dz = s64.positions[i][2] - init.positions[i][2];
        let dr = (dx * dx + dy * dy + dz * dz).sqrt();
        if dr > max_dr {
            max_dr = dr;
        }
    }

    assert!(max_dr < 1e-3, "figure-8 position error too large: {}", max_dr);
    assert!(rel_error(d1.total, d0.total) < 1e-5);
}

#[test]
fn plummer_16_conservation_fp64() {
    let init = plummer_16(42, 0.05);
    let d0 = init.diagnostics();
    let mut s64 = init;
    s64.integrate(0.005, 200);
    let d1 = s64.diagnostics();

    let de = rel_error(d1.total, d0.total);
    let dp = vec3_norm([
        d1.momentum[0] - d0.momentum[0],
        d1.momentum[1] - d0.momentum[1],
        d1.momentum[2] - d0.momentum[2],
    ]);
    let dl = vec3_norm([
        d1.angular_momentum[0] - d0.angular_momentum[0],
        d1.angular_momentum[1] - d0.angular_momentum[1],
        d1.angular_momentum[2] - d0.angular_momentum[2],
    ]);

    assert!(de < 1e-3, "dE/E too large: {}", de);
    assert!(dp < 1e-12, "|dP| too large: {}", dp);
    assert!(dl < 1e-12, "|dL| too large: {}", dl);
}
