use rubble_bench_core::{
    cast_to_f32, compute_conserved_f32, compute_conserved_f64, figure_eight_f64,
    kepler_two_body_f64, plummer_16_f64, run_velocity_verlet_f32, run_velocity_verlet_f64,
};

fn vec_norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn vec_diff_norm(a: [f64; 3], b: [f64; 3]) -> f64 {
    vec_norm([a[0] - b[0], a[1] - b[1], a[2] - b[2]])
}

#[test]
fn kepler_circular_fp64_conserves_energy_and_angular_momentum() {
    let mut st = kepler_two_body_f64(0.0, 0, 0.005, 0.0);
    let (e0, _, l0) = compute_conserved_f64(&st);
    run_velocity_verlet_f64(&mut st, 1257);
    let (e1, _, l1) = compute_conserved_f64(&st);
    let de = (e1.total - e0.total).abs() / e0.total.abs();
    let dl = vec_diff_norm(l1, l0) / vec_norm(l0);
    assert!(de < 1e-6, "dE/E too large: {}", de);
    assert!(dl < 1e-12, "dL/L too large: {}", dl);
}

#[test]
fn kepler_circular_fp32_conserves_within_fp32_budget() {
    let st0 = kepler_two_body_f64(0.0, 0, 0.005, 0.0);
    let mut st = cast_to_f32(&st0);
    let (e0, _, l0) = compute_conserved_f32(&st);
    run_velocity_verlet_f32(&mut st, 1257);
    let (e1, _, l1) = compute_conserved_f32(&st);
    let de = (e1.total - e0.total).abs() / e0.total.abs();
    let dl = vec_diff_norm(l1, l0) / vec_norm(l0);
    assert!(de < 1e-3, "fp32 dE/E too large: {}", de);
    assert!(dl < 1e-3, "fp32 dL/L too large: {}", dl);
}

#[test]
fn figure_eight_returns_after_one_period() {
    let st0 = figure_eight_f64(0, 0.002, 0.0);
    let (e0, _, _) = compute_conserved_f64(&st0);
    let mut st1 = st0.clone();
    run_velocity_verlet_f64(&mut st1, 3163);
    let (e1, _, _) = compute_conserved_f64(&st1);
    let mut max_dr = 0.0_f64;
    for i in 0..st0.positions.len() {
        let dr = vec_diff_norm(st1.positions[i], st0.positions[i]);
        if dr > max_dr {
            max_dr = dr;
        }
    }
    let de = (e1.total - e0.total).abs() / e0.total.abs();
    assert!(max_dr < 1e-3, "fig8 max_dr too large: {}", max_dr);
    assert!(de < 1e-5, "fig8 dE/E too large: {}", de);
}

#[test]
fn plummer_16_deterministic_and_conserving() {
    let mut a = plummer_16_f64(1337, 0.005, 0.05);
    let mut b = plummer_16_f64(1337, 0.005, 0.05);
    let (e0, p0, l0) = compute_conserved_f64(&a);
    run_velocity_verlet_f64(&mut a, 200);
    run_velocity_verlet_f64(&mut b, 200);
    assert_eq!(a.positions, b.positions);
    assert_eq!(a.velocities, b.velocities);
    let (e1, p1, l1) = compute_conserved_f64(&a);
    let de = (e1.total - e0.total).abs() / e0.total.abs();
    assert!(de < 1e-3, "plummer16 dE/E too large: {}", de);
    assert!(vec_diff_norm(p1, p0) < 1e-12);
    assert!(vec_diff_norm(l1, l0) < 1e-12);
}
