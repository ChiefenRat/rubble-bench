//! Zero-dependency deterministic 3D uniform spatial-hash grid broad-phase
//! for sphere contact detection (`rubble_bench_core` v3.2.0).
//!
//! Uses a flat counting-sort / CSR hash table (zero `HashMap`/SipHash overhead)
//! with reusable `Vec` scratch buffers for zero per-step heap allocations in hot loops.
//!
//! Cell size is `2.0 * max_radius`, guaranteeing every overlapping pair `(i, j)`
//! lies in the same cell or one of the 26 adjacent cells. Exact integer cell
//! coordinates are verified on lookup so hash collisions can never drop a pair
//! or emit duplicates, and output pairs are emitted canonically with `i < j`
//! in ascending lexicographical order — matching brute-force `O(N^2)` bit-for-bit.

use std::time::Instant;

use crate::SplitMix64;

/// Default particle count crossover for `Broadphase::Auto`.
pub const AUTO_GRID_CROSSOVER_N: usize = 100;

/// Broad-phase contact detection strategy.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Broadphase {
    BruteForce,
    SpatialGrid,
    Auto,
}

impl Broadphase {
    pub fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "brute" | "brute_force" => Ok(Broadphase::BruteForce),
            "grid" | "spatial_grid" => Ok(Broadphase::SpatialGrid),
            "auto" => Ok(Broadphase::Auto),
            _ => Err(format!(
                "Unknown --broadphase '{}'. Expected auto|brute|grid",
                s
            )),
        }
    }

    pub fn use_grid(self, n: usize) -> bool {
        match self {
            Broadphase::BruteForce => false,
            Broadphase::SpatialGrid => true,
            Broadphase::Auto => n >= AUTO_GRID_CROSSOVER_N,
        }
    }
}

#[inline]
fn hash_cell(cx: i64, cy: i64, cz: i64, mask: usize) -> usize {
    let h = cx
        .wrapping_mul(73_856_093_i64)
        ^ cy.wrapping_mul(19_349_663_i64)
        ^ cz.wrapping_mul(83_492_791_i64);
    (h as usize) & mask
}

#[inline]
fn safe_cell_coord(v: f64, inv_cell: f64) -> Option<i64> {
    if !v.is_finite() {
        return None;
    }
    let scaled = (v * inv_cell).floor();
    if !scaled.is_finite() || scaled.abs() > 1.0e15 {
        return None;
    }
    Some(scaled as i64)
}

/// Reusable, allocation-free (after warm-up) 3D spatial-hash grid broad-phase.
pub struct SpatialGrid {
    cell_coords: Vec<[i64; 3]>,
    hashes: Vec<usize>,
    counts: Vec<usize>,
    offsets: Vec<usize>,
    write_cursor: Vec<usize>,
    sorted_ids: Vec<usize>,
    pairs: Vec<(usize, usize)>,
}

impl Default for SpatialGrid {
    fn default() -> Self {
        Self::new()
    }
}

impl SpatialGrid {
    pub fn new() -> Self {
        Self {
            cell_coords: Vec::new(),
            hashes: Vec::new(),
            counts: Vec::new(),
            offsets: Vec::new(),
            write_cursor: Vec::new(),
            sorted_ids: Vec::new(),
            pairs: Vec::new(),
        }
    }

    pub fn with_capacity(n: usize) -> Self {
        let table_size = (n.saturating_mul(2)).max(64).next_power_of_two();
        Self {
            cell_coords: Vec::with_capacity(n),
            hashes: Vec::with_capacity(n),
            counts: vec![0; table_size],
            offsets: vec![0; table_size + 1],
            write_cursor: vec![0; table_size],
            sorted_ids: Vec::with_capacity(n),
            pairs: Vec::with_capacity(n.saturating_mul(8)),
        }
    }

    fn query_brute_into(&mut self, positions: &[[f64; 3]], radii: &[f64]) {
        self.pairs.clear();
        let n = positions.len().min(radii.len());
        for i in 0..n {
            let pi = positions[i];
            let ri = radii[i];
            for j in (i + 1)..n {
                let dx = positions[j][0] - pi[0];
                let dy = positions[j][1] - pi[1];
                let dz = positions[j][2] - pi[2];
                let d = (dx * dx + dy * dy + dz * dz).sqrt();
                if (ri + radii[j]) - d > 0.0 {
                    self.pairs.push((i, j));
                }
            }
        }
    }

    /// Find all overlapping sphere pairs `(i, j)` with `i < j`, returned in exact
    /// ascending lexicographical order matching brute-force `O(N^2)`.
    ///
    /// Uses `cell_size = 2.0 * max_radius`. Falls back safely to brute-force when
    /// `cell_size <= 0`, non-finite coordinates appear, or coordinates exceed `|v/cell| > 1e15`.
    pub fn query_pairs(&mut self, positions: &[[f64; 3]], radii: &[f64]) -> &[(usize, usize)] {
        self.pairs.clear();
        let n = positions.len().min(radii.len());
        if n < 2 {
            return &self.pairs;
        }

        let mut max_r = 0.0_f64;
        for &r in &radii[..n] {
            if !r.is_finite() {
                self.query_brute_into(positions, radii);
                return &self.pairs;
            }
            if r > max_r {
                max_r = r;
            }
        }
        let cell_size = 2.0 * max_r;
        if cell_size <= 0.0 || !cell_size.is_finite() {
            return &self.pairs;
        }
        let inv_cell = 1.0 / cell_size;

        let table_size = (n.saturating_mul(2)).max(64).next_power_of_two();
        let mask = table_size - 1;

        self.cell_coords.clear();
        self.hashes.clear();
        if self.counts.len() < table_size {
            self.counts.resize(table_size, 0);
            self.offsets.resize(table_size + 1, 0);
            self.write_cursor.resize(table_size, 0);
        }
        self.counts[..table_size].fill(0);

        for i in 0..n {
            let p = positions[i];
            let cx = match safe_cell_coord(p[0], inv_cell) {
                Some(v) => v,
                None => {
                    self.query_brute_into(positions, radii);
                    return &self.pairs;
                }
            };
            let cy = match safe_cell_coord(p[1], inv_cell) {
                Some(v) => v,
                None => {
                    self.query_brute_into(positions, radii);
                    return &self.pairs;
                }
            };
            let cz = match safe_cell_coord(p[2], inv_cell) {
                Some(v) => v,
                None => {
                    self.query_brute_into(positions, radii);
                    return &self.pairs;
                }
            };
            self.cell_coords.push([cx, cy, cz]);
            let h = hash_cell(cx, cy, cz, mask);
            self.hashes.push(h);
            self.counts[h] += 1;
        }

        // Prefix sum to build CSR bucket offsets
        let mut acc = 0usize;
        for b in 0..table_size {
            self.offsets[b] = acc;
            self.write_cursor[b] = acc;
            acc += self.counts[b];
        }
        self.offsets[table_size] = acc;

        self.sorted_ids.resize(n, 0);
        for i in 0..n {
            let b = self.hashes[i];
            let dst = self.write_cursor[b];
            self.sorted_ids[dst] = i;
            self.write_cursor[b] = dst + 1;
        }

        // Query 27 neighbor cells; verify exact integer cell coordinate to prevent
        // duplicate emissions under hash collisions.
        for i in 0..n {
            let ci = self.cell_coords[i];
            let pi = positions[i];
            let ri = radii[i];
            for dx in -1_i64..=1 {
                let ncx = ci[0] + dx;
                for dy in -1_i64..=1 {
                    let ncy = ci[1] + dy;
                    for dz in -1_i64..=1 {
                        let ncz = ci[2] + dz;
                        let b = hash_cell(ncx, ncy, ncz, mask);
                        let start = self.offsets[b];
                        let end = self.offsets[b + 1];
                        for idx in start..end {
                            let j = self.sorted_ids[idx];
                            if j <= i {
                                continue;
                            }
                            let cj = self.cell_coords[j];
                            if cj[0] != ncx || cj[1] != ncy || cj[2] != ncz {
                                continue;
                            }
                            let pj = positions[j];
                            let ddx = pj[0] - pi[0];
                            let ddy = pj[1] - pi[1];
                            let ddz = pj[2] - pi[2];
                            let d = (ddx * ddx + ddy * ddy + ddz * ddz).sqrt();
                            if (ri + radii[j]) - d > 0.0 {
                                self.pairs.push((i, j));
                            }
                        }
                    }
                }
            }
        }

        // Canonical ascending (i, j) order matching brute-force O(N^2) bit-for-bit
        self.pairs.sort_unstable();
        &self.pairs
    }
}

/// Convenience brute-force `O(N^2)` overlapping sphere pair finder (`i < j`).
pub fn contact_pairs_brute_f64(positions: &[[f64; 3]], radii: &[f64]) -> Vec<(usize, usize)> {
    let mut g = SpatialGrid::new();
    g.query_brute_into(positions, radii);
    g.pairs
}

/// Convenience uniform spatial-hash grid overlapping sphere pair finder (`i < j`).
/// Guaranteed bit-for-bit equivalent to `contact_pairs_brute_f64`.
pub fn contact_pairs_grid_f64(positions: &[[f64; 3]], radii: &[f64]) -> Vec<(usize, usize)> {
    let mut g = SpatialGrid::with_capacity(positions.len());
    g.query_pairs(positions, radii).to_vec()
}

/// Generate a deterministic 3D rubble cloud for broad-phase benchmarking.
fn make_bench_cloud(n: usize, seed: u64) -> (Vec<[f64; 3]>, Vec<f64>) {
    let mut rng = SplitMix64::new(seed);
    let side = (n as f64).cbrt() * 0.24;
    let mut positions = Vec::with_capacity(n);
    let mut radii = Vec::with_capacity(n);
    for _ in 0..n {
        positions.push([
            rng.next_signed() * side,
            rng.next_signed() * side,
            rng.next_signed() * side,
        ]);
        radii.push(0.08 + 0.04 * rng.next_f64());
    }
    (positions, radii)
}

/// Run the `--bench-broadphase` benchmark comparing brute-force `O(N^2)` vs `SpatialGrid`.
pub fn bench_broadphase() {
    let sizes = [100usize, 250, 500, 1000, 2000];
    println!("rubble_bench_core v3.2.0 | Broad-Phase Benchmark: Brute-Force vs SpatialGrid");
    println!(
        "{:>6} | {:>9} | {:>10} | {:>10} | {:>8} | {:>8}",
        "N", "pairs", "brute_ms", "grid_ms", "speedup", "parity"
    );
    println!("-------+-----------+------------+------------+----------+---------");

    let mut crossover: Option<usize> = None;
    for &n in &sizes {
        let (pos, rad) = make_bench_cloud(n, 2026_u64.wrapping_add(n as u64 * 131));
        let iters: usize = if n <= 250 {
            60
        } else if n <= 500 {
            25
        } else if n <= 1000 {
            10
        } else {
            4
        };

        // Warm-up + exact parity check
        let mut grid = SpatialGrid::with_capacity(n);
        let p_brute = contact_pairs_brute_f64(&pos, &rad);
        let p_grid = grid.query_pairs(&pos, &rad).to_vec();
        let parity = if p_brute == p_grid { "MATCH" } else { "MISMATCH" };

        let t0 = Instant::now();
        let mut checksum_b = 0usize;
        for _ in 0..iters {
            let pb = contact_pairs_brute_f64(&pos, &rad);
            checksum_b = checksum_b.wrapping_add(pb.len());
        }
        let brute_ms = t0.elapsed().as_secs_f64() * 1000.0 / (iters as f64);

        let t1 = Instant::now();
        let mut checksum_g = 0usize;
        for _ in 0..iters {
            let pg = grid.query_pairs(&pos, &rad);
            checksum_g = checksum_g.wrapping_add(pg.len());
        }
        let grid_ms = t1.elapsed().as_secs_f64() * 1000.0 / (iters as f64);
        assert_eq!(checksum_b, checksum_g);

        let speedup = if grid_ms > 1e-9 {
            brute_ms / grid_ms
        } else {
            0.0
        };
        if crossover.is_none() && grid_ms < brute_ms {
            crossover = Some(n);
        }
        println!(
            "{:>6} | {:>9} | {:>10.4} | {:>10.4} | {:>7.2}x | {:>8}",
            n,
            p_brute.len(),
            brute_ms,
            grid_ms,
            speedup,
            parity
        );
    }

    match crossover {
        Some(n) => println!(
            "Measured crossover: SpatialGrid beats BruteForce starting at N = {} (AUTO_GRID_CROSSOVER_N = {})",
            n, AUTO_GRID_CROSSOVER_N
        ),
        None => println!("SpatialGrid did not beat BruteForce in tested range."),
    }
}
