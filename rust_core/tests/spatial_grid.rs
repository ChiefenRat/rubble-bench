use rubble_bench_core::spatial_grid::{
    contact_pairs_brute_f64, contact_pairs_grid_f64, Broadphase, SpatialGrid,
};
use rubble_bench_core::SplitMix64;

fn make_random_cloud(n: usize, seed: u64, half_extent: f64, r_min: f64, r_max: f64) -> (Vec<[f64; 3]>, Vec<f64>) {
    let mut rng = SplitMix64::new(seed);
    let mut pos = Vec::with_capacity(n);
    let mut rad = Vec::with_capacity(n);
    for _ in 0..n {
        pos.push([
            rng.next_signed() * half_extent,
            rng.next_signed() * half_extent,
            rng.next_signed() * half_extent,
        ]);
        rad.push(r_min + (r_max - r_min) * rng.next_f64());
    }
    (pos, rad)
}

#[test]
fn spatial_grid_matches_brute_force_exact_random_clouds() {
    for &(n, seed, extent, rmin, rmax) in &[
        (50usize, 101u64, 0.70, 0.06, 0.14),
        (200, 202, 1.05, 0.05, 0.15),
        (500, 303, 1.50, 0.04, 0.12),
    ] {
        let (pos, rad) = make_random_cloud(n, seed, extent, rmin, rmax);
        let brute = contact_pairs_brute_f64(&pos, &rad);
        let grid = contact_pairs_grid_f64(&pos, &rad);
        assert_eq!(brute, grid, "Mismatch for N={} seed={}", n, seed);
        // Verify canonical strict ordering i < j
        for w in grid.windows(2) {
            assert!(w[0] < w[1], "Pairs not strictly sorted: {:?}", w);
        }
        for &(i, j) in &grid {
            assert!(i < j, "Non-canonical pair ({}, {})", i, j);
        }
    }
}

#[test]
fn spatial_grid_handles_negative_large_coords_and_mixed_radii() {
    let pos = [
        [-1000.0, 2500.0, -500.0],
        [-999.85, 2500.0, -500.0],
        [-1000.0, 2500.5, -500.0],
        [-1000.0, 2500.0, -500.3], // touching / near boundary
        [5000.0, -3000.0, 1200.0],
        [5000.1, -3000.0, 1200.0],
    ];
    let rad = [0.10, 0.10, 0.45, 0.30, 0.20, 0.20];
    let brute = contact_pairs_brute_f64(&pos, &rad);
    let grid = contact_pairs_grid_f64(&pos, &rad);
    assert_eq!(brute, grid);
}

#[test]
fn spatial_grid_handles_empty_single_and_zero_radii() {
    let empty_p: Vec<[f64; 3]> = Vec::new();
    let empty_r: Vec<f64> = Vec::new();
    assert!(contact_pairs_grid_f64(&empty_p, &empty_r).is_empty());

    assert!(contact_pairs_grid_f64(&[[0.0, 0.0, 0.0]], &[0.1]).is_empty());
    assert!(contact_pairs_grid_f64(&[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], &[0.0, 0.0]).is_empty());
}

#[test]
fn spatial_grid_is_deterministic_across_reused_buffers() {
    let mut grid = SpatialGrid::new();
    let (p1, r1) = make_random_cloud(120, 999, 0.9, 0.05, 0.12);
    let (p2, r2) = make_random_cloud(80, 777, 0.8, 0.06, 0.14);

    let a1 = grid.query_pairs(&p1, &r1).to_vec();
    let _b = grid.query_pairs(&p2, &r2).to_vec();
    let a2 = grid.query_pairs(&p1, &r1).to_vec();
    assert_eq!(a1, a2);
    assert_eq!(a1, contact_pairs_brute_f64(&p1, &r1));
}

#[test]
fn broadphase_enum_crossover() {
    assert!(!Broadphase::BruteForce.use_grid(5000));
    assert!(Broadphase::SpatialGrid.use_grid(10));
    assert!(Broadphase::Auto.use_grid(100));
    assert!(Broadphase::Auto.use_grid(500));
}
