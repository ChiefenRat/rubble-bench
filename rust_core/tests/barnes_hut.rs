//! Unit tests for the deterministic Barnes-Hut octree self-gravity solver (`v3.4.0`).

use rubble_bench_core::barnes_hut::{
    gravity_barnes_hut_f64, gravity_exact_f64, BarnesHutTree, GravitySolver,
};
use rubble_bench_core::SplitMix64;

fn sample_cloud(n: usize, seed: u64) -> (Vec<[f64; 3]>, Vec<f64>) {
    let mut rng = SplitMix64::new(seed);
    let mut pos = Vec::with_capacity(n);
    let mut mass = Vec::with_capacity(n);
    for _ in 0..n {
        let u = rng.next_f64();
        let v = rng.next_f64();
        let w = rng.next_f64();
        let r = 2.0 * u.cbrt();
        let ct = 2.0 * v - 1.0;
        let st = (1.0 - ct * ct).max(0.0).sqrt();
        let phi = 2.0 * std::f64::consts::PI * w;
        pos.push([r * st * phi.cos(), r * st * phi.sin(), r * ct]);
        mass.push((1.0 / (n as f64)) * (0.5 + rng.next_f64()));
    }
    (pos, mass)
}

fn rms_rel_err(exact: &[[f64; 3]], approx: &[[f64; 3]]) -> f64 {
    assert_eq!(exact.len(), approx.len());
    let mut sum_sq = 0.0_f64;
    for i in 0..exact.len() {
        let ex = exact[i];
        let ap = approx[i];
        let ex_n = (ex[0] * ex[0] + ex[1] * ex[1] + ex[2] * ex[2]).sqrt();
        let dx = ap[0] - ex[0];
        let dy = ap[1] - ex[1];
        let dz = ap[2] - ex[2];
        let d_n = (dx * dx + dy * dy + dz * dz).sqrt();
        let rel = d_n / ex_n.max(1e-12);
        sum_sq += rel * rel;
    }
    (sum_sq / (exact.len() as f64)).sqrt()
}

#[test]
fn theta_zero_matches_exact_gravity() {
    let (pos, mass) = sample_cloud(120, 777);
    let eps = 0.05;
    let ex = gravity_exact_f64(&pos, &mass, eps);
    let bh = gravity_barnes_hut_f64(&pos, &mass, eps, 0.0);
    let err = rms_rel_err(&ex, &bh);
    assert!(
        err < 1e-12,
        "theta = 0.0 should match exact O(N^2) gravity, got rms_rel_err = {:.3e}",
        err
    );
}

#[test]
fn monopole_accuracy_improves_with_smaller_theta() {
    let (pos, mass) = sample_cloud(250, 12345 + 250);
    let eps = 0.05;
    let ex = gravity_exact_f64(&pos, &mass, eps);
    let bh05 = gravity_barnes_hut_f64(&pos, &mass, eps, 0.5);
    let bh03 = gravity_barnes_hut_f64(&pos, &mass, eps, 0.3);
    let e05 = rms_rel_err(&ex, &bh05);
    let e03 = rms_rel_err(&ex, &bh03);
    assert!(e05 < 1.5e-2, "theta = 0.5 rms_rel_err too large: {:.3e}", e05);
    assert!(e03 < 5e-3, "theta = 0.3 rms_rel_err too large: {:.3e}", e03);
    assert!(
        e03 < e05,
        "theta = 0.3 ({:.3e}) should be tighter than theta = 0.5 ({:.3e})",
        e03,
        e05
    );
}

#[test]
fn deterministic_with_reused_tree_buffers() {
    let (pos, mass) = sample_cloud(180, 99);
    let mut tree = BarnesHutTree::new();
    let mut a1 = Vec::new();
    let mut a2 = Vec::new();
    tree.compute_accelerations(&pos, &mass, 0.05, 0.5, &mut a1);
    tree.compute_accelerations(&pos, &mass, 0.05, 0.5, &mut a2);
    assert_eq!(a1, a2, "Repeated calls reusing scratch buffers must be bit-for-bit identical");
}

#[test]
fn handles_empty_single_large_and_coincident_bodies() {
    let mut tree = BarnesHutTree::new();
    let mut acc = Vec::new();

    tree.compute_accelerations(&[], &[], 0.05, 0.5, &mut acc);
    assert!(acc.is_empty());

    tree.compute_accelerations(&[[1.0, -2.0, 3.0]], &[1.0], 0.05, 0.5, &mut acc);
    assert_eq!(acc, vec![[0.0, 0.0, 0.0]]);

    // Coincident identical positions must hit MAX_DEPTH leaf bucket without infinite recursion
    let dup_pos = vec![[1.0, -1.0, 0.5]; 12];
    let dup_mass = vec![0.25; 12];
    tree.compute_accelerations(&dup_pos, &dup_mass, 0.1, 0.5, &mut acc);
    assert_eq!(acc.len(), 12);
    for a in &acc {
        assert!(a[0].is_finite() && a[1].is_finite() && a[2].is_finite());
    }

    // Large negative/positive coordinates
    let far_pos = vec![[-1e6, 2e6, -3e6], [1e6, -2e6, 3e6]];
    let far_mass = vec![10.0, 10.0];
    let ex = gravity_exact_f64(&far_pos, &far_mass, 1.0);
    let bh = gravity_barnes_hut_f64(&far_pos, &far_mass, 1.0, 0.5);
    assert!(rms_rel_err(&ex, &bh) < 1e-12);

    assert!(!GravitySolver::Exact.use_tree(5000));
    assert!(GravitySolver::BarnesHut { theta: 0.5 }.use_tree(10));
    assert!(!GravitySolver::Auto { theta: 0.5 }.use_tree(500));
    assert!(GravitySolver::Auto { theta: 0.5 }.use_tree(2000));
}
