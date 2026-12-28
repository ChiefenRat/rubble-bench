use rubble_bench_core::contact::{
    build_two_sphere_collision, run_ssdem_verlet_f64, ContactParams,
};
use rubble_bench_core::compute_conserved_f64;

fn vec_diff_norm(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[test]
fn contact_elastic_two_sphere_bounce() {
    let mut st = build_two_sphere_collision(1.0, 0.25, 0.05, 0.5);
    let (e0, p0, _) = compute_conserved_f64(&st);
    let params = ContactParams {
        k_n: 500.0,
        e_n: 1.0,
        c_adh: 0.0,
        use_gravity: false,
        repulsive_clamp: false,
    };
    let summary = run_ssdem_verlet_f64(&mut st, 1600, &params, None, 0).expect("run failed");
    let (e1, p1, _) = compute_conserved_f64(&st);
    let e_mech = e1.kinetic + summary.e_spring_final;
    let de = (e_mech - e0.kinetic).abs() / e0.kinetic.max(1e-30);
    let dp = vec_diff_norm(p1, p0);
    let v_after = (st.velocities[1][0] - st.velocities[0][0]).abs();
    assert!(dp < 1e-13, "dP too large: {}", dp);
    assert!(de < 1e-4, "dE/E too large: {}", de);
    assert!((v_after - 1.0).abs() < 1e-3, "rebound speed mismatch: {}", v_after);
}

#[test]
fn contact_inelastic_two_sphere_e05() {
    let target_e = 0.5_f64;
    let mut st = build_two_sphere_collision(1.0, 0.25, 0.05, 0.5);
    let (e0, p0, _) = compute_conserved_f64(&st);
    let params = ContactParams {
        k_n: 500.0,
        e_n: target_e,
        c_adh: 0.0,
        use_gravity: false,
        repulsive_clamp: false,
    };
    let summary = run_ssdem_verlet_f64(&mut st, 2000, &params, None, 0).expect("run failed");
    let (e1, p1, _) = compute_conserved_f64(&st);
    let e_mech = e1.kinetic + summary.e_spring_final;
    let e_bal = ((e_mech + summary.e_diss) - e0.kinetic).abs() / e0.kinetic.max(1e-30);
    let dp = vec_diff_norm(p1, p0);
    let e_meas = (st.velocities[1][0] - st.velocities[0][0]).abs();
    assert!(dp < 1e-13, "dP too large: {}", dp);
    assert!((e_meas - target_e).abs() < 0.03, "e_meas={} vs {}", e_meas, target_e);
    assert!(e_bal < 0.02, "E balance error too large: {}", e_bal);
}

#[test]
fn contact_cohesion_capture_vs_escape() {
    let params = ContactParams {
        k_n: 500.0,
        e_n: 0.5,
        c_adh: 2.0,
        use_gravity: false,
        repulsive_clamp: false,
    };
    let mut st_low = build_two_sphere_collision(0.25, 0.25, 0.02, 0.5);
    st_low.dt = 0.0005;
    run_ssdem_verlet_f64(&mut st_low, 1000, &params, None, 0).expect("low_v run failed");
    let d_low = vec_diff_norm(st_low.positions[1], st_low.positions[0]);
    assert!(d_low <= (st_low.radii[0] + st_low.radii[1]) + 1e-3, "low_v did not stick: {}", d_low);

    let mut st_hi = build_two_sphere_collision(2.0, 0.25, 0.02, 0.5);
    st_hi.dt = 0.0005;
    run_ssdem_verlet_f64(&mut st_hi, 1000, &params, None, 0).expect("high_v run failed");
    let d_hi = vec_diff_norm(st_hi.positions[1], st_hi.positions[0]);
    assert!(d_hi > (st_hi.radii[0] + st_hi.radii[1]) + 0.05, "high_v did not escape: {}", d_hi);
}
