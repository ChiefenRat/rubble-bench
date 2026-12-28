use rubble_bench_core::contact::{
    build_oblique_two_sphere_collision, build_two_sphere_collision, run_ssdem_verlet_f64,
    total_angular_momentum_with_spin_f64, ContactParams,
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
        use_gravity: false,
        ..ContactParams::default()
    };
    let summary = run_ssdem_verlet_f64(&mut st, 1600, &params, None, None, 0).expect("run failed");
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
        use_gravity: false,
        ..ContactParams::default()
    };
    let summary = run_ssdem_verlet_f64(&mut st, 2000, &params, None, None, 0).expect("run failed");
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
        ..ContactParams::default()
    };
    let mut st_low = build_two_sphere_collision(0.25, 0.25, 0.02, 0.5);
    st_low.dt = 0.0005;
    run_ssdem_verlet_f64(&mut st_low, 1000, &params, None, None, 0).expect("low_v run failed");
    let d_low = vec_diff_norm(st_low.positions[1], st_low.positions[0]);
    assert!(d_low <= (st_low.radii[0] + st_low.radii[1]) + 1e-3, "low_v did not stick: {}", d_low);

    let mut st_hi = build_two_sphere_collision(2.0, 0.25, 0.02, 0.5);
    st_hi.dt = 0.0005;
    run_ssdem_verlet_f64(&mut st_hi, 1000, &params, None, None, 0).expect("high_v run failed");
    let d_hi = vec_diff_norm(st_hi.positions[1], st_hi.positions[0]);
    assert!(d_hi > (st_hi.radii[0] + st_hi.radii[1]) + 0.05, "high_v did not escape: {}", d_hi);
}

#[test]
fn contact_oblique_friction_spin_conserves_total_l() {
    let mut st = build_oblique_two_sphere_collision(1.0, 0.8, 0.25, 0.05, 0.5);
    let w0 = vec![[0.0_f64; 3]; 2];
    let (_, p0, _) = compute_conserved_f64(&st);
    let l0_tot = total_angular_momentum_with_spin_f64(&st, &w0);
    let params = ContactParams {
        k_n: 500.0,
        e_n: 0.7,
        mu_s: 0.5,
        mu_r: 0.0,
        gamma_t: 25.0,
        use_gravity: false,
        ..ContactParams::default()
    };
    let summary = run_ssdem_verlet_f64(&mut st, 2000, &params, Some(&w0), None, 0).expect("run failed");
    let (_, p1, _) = compute_conserved_f64(&st);
    let l1_tot = total_angular_momentum_with_spin_f64(&st, &summary.omega);
    let dp = vec_diff_norm(p1, p0);
    let dl_tot = vec_diff_norm(l1_tot, l0_tot);
    assert!(summary.max_omega > 0.1, "expected spin-up, got {}", summary.max_omega);
    assert!(dp < 1e-13, "dP too large: {}", dp);
    assert!(dl_tot < 1e-12, "dL_tot too large: {}", dl_tot);
}

#[test]
fn contact_rolling_resistance_decays_relative_spin() {
    let st0 = build_two_sphere_collision(0.0, 0.25, -0.01, 0.5);
    let w0 = vec![[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]];
    let (_, p0, _) = compute_conserved_f64(&st0);
    let l0_tot = total_angular_momentum_with_spin_f64(&st0, &w0);
    let params = ContactParams {
        k_n: 500.0,
        e_n: 0.5,
        mu_s: 0.0,
        mu_r: 0.2,
        gamma_r: 2.0,
        use_gravity: false,
        ..ContactParams::default()
    };
    let mut st_mid = st0.clone();
    let mid = run_ssdem_verlet_f64(&mut st_mid, 100, &params, Some(&w0), None, 0).expect("mid failed");
    let mut st_end = st0.clone();
    let end = run_ssdem_verlet_f64(&mut st_end, 400, &params, Some(&w0), None, 0).expect("end failed");

    let dw0 = vec_diff_norm(w0[1], w0[0]);
    let dw_mid = vec_diff_norm(mid.omega[1], mid.omega[0]);
    let dw_end = vec_diff_norm(end.omega[1], end.omega[0]);
    let (_, p1, _) = compute_conserved_f64(&st_end);
    let l1_tot = total_angular_momentum_with_spin_f64(&st_end, &end.omega);
    let dp = vec_diff_norm(p1, p0);
    let dl_tot = vec_diff_norm(l1_tot, l0_tot);

    assert!(dw_end < dw_mid && dw_mid < dw0, "expected monotonic decay: {} -> {} -> {}", dw0, dw_mid, dw_end);
    assert!(dp < 1e-13, "dP too large: {}", dp);
    assert!(dl_tot < 1e-12, "dL_tot too large: {}", dl_tot);
}
