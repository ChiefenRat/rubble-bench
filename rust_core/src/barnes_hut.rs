//! Zero-dependency, deterministic Barnes-Hut octree self-gravity solver (`O(N log N)`).
//!
//! Uses a flat arena-indexed `Vec<BhNode>` (no `Box`/`Rc` recursive heap allocations) and
//! reusable scratch buffers cleared in-place so repeated evaluations avoid per-step allocations.
//!
//! Honest accuracy note: monopole Barnes-Hut breaks exact pairwise Newton's 3rd law symmetry,
//! trading `1e-15` momentum conservation for `O(N log N)` scaling at large `N` (typically
//! faster than exact `O(N^2)` starting near `N >= 1500..2000` at `theta = 0.5`).
//! Setting `theta <= 0.0` forces exact leaf-by-leaf evaluation matching `gravity_exact_f64`.

use std::io::{self, Write};
use std::time::Instant;

use crate::{compute_accelerations_f64, SplitMix64};

/// Default Barnes-Hut opening angle.
pub const DEFAULT_THETA: f64 = 0.5;
/// Default particle-count crossover for `GravitySolver::Auto`.
pub const AUTO_BH_CROSSOVER_N: usize = 2000;
/// Maximum octree subdivision depth before storing coincident/near-coincident bodies in a leaf bucket.
const MAX_DEPTH: usize = 28;
/// Gravitational constant matching `compute_accelerations_f64`.
const G: f64 = 1.0;

/// Gravity evaluation backend selector.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GravitySolver {
    Exact,
    BarnesHut { theta: f64 },
    Auto { theta: f64 },
}

impl GravitySolver {
    #[inline]
    pub fn use_tree(self, n: usize) -> bool {
        match self {
            GravitySolver::Exact => false,
            GravitySolver::BarnesHut { .. } => true,
            GravitySolver::Auto { .. } => n >= AUTO_BH_CROSSOVER_N,
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct BhNode {
    cx: f64,
    cy: f64,
    cz: f64,
    half: f64,
    mass: f64,
    com_x: f64,
    com_y: f64,
    com_z: f64,
    children: [i32; 8],
    head: i32,
    is_leaf: bool,
}

impl BhNode {
    #[inline]
    fn new(cx: f64, cy: f64, cz: f64, half: f64) -> Self {
        Self {
            cx,
            cy,
            cz,
            half,
            mass: 0.0,
            com_x: 0.0,
            com_y: 0.0,
            com_z: 0.0,
            children: [-1; 8],
            head: -1,
            is_leaf: true,
        }
    }

    #[inline]
    fn octant_of(&self, x: f64, y: f64, z: f64) -> usize {
        let mut o = 0usize;
        if x >= self.cx {
            o |= 1;
        }
        if y >= self.cy {
            o |= 2;
        }
        if z >= self.cz {
            o |= 4;
        }
        o
    }
}

/// Reusable arena-backed Barnes-Hut octree.
#[derive(Default)]
pub struct BarnesHutTree {
    nodes: Vec<BhNode>,
    next_body: Vec<i32>,
    stack: Vec<usize>,
}

impl BarnesHutTree {
    pub fn new() -> Self {
        Self {
            nodes: Vec::new(),
            next_body: Vec::new(),
            stack: Vec::with_capacity(256),
        }
    }

    #[inline]
    fn alloc_node(&mut self, cx: f64, cy: f64, cz: f64, half: f64) -> usize {
        let idx = self.nodes.len();
        self.nodes.push(BhNode::new(cx, cy, cz, half));
        idx
    }

    #[inline]
    fn ensure_child(&mut self, parent_idx: usize, octant: usize) -> usize {
        let existing = self.nodes[parent_idx].children[octant];
        if existing >= 0 {
            return existing as usize;
        }
        let ch_half = self.nodes[parent_idx].half * 0.5;
        let ox = self.nodes[parent_idx].cx + if (octant & 1) != 0 { ch_half } else { -ch_half };
        let oy = self.nodes[parent_idx].cy + if (octant & 2) != 0 { ch_half } else { -ch_half };
        let oz = self.nodes[parent_idx].cz + if (octant & 4) != 0 { ch_half } else { -ch_half };
        let child = self.alloc_node(ox, oy, oz, ch_half);
        self.nodes[parent_idx].children[octant] = child as i32;
        child
    }

    fn insert(&mut self, root: usize, body: usize, positions: &[[f64; 3]], masses: &[f64]) {
        let mut cur = root;
        let mut depth = 0usize;
        let bx = positions[body][0];
        let by = positions[body][1];
        let bz = positions[body][2];
        let bm = masses[body];

        loop {
            self.nodes[cur].mass += bm;
            self.nodes[cur].com_x += bm * bx;
            self.nodes[cur].com_y += bm * by;
            self.nodes[cur].com_z += bm * bz;

            if self.nodes[cur].is_leaf {
                if self.nodes[cur].head < 0 || depth >= MAX_DEPTH {
                    self.next_body[body] = self.nodes[cur].head;
                    self.nodes[cur].head = body as i32;
                    return;
                }
                let old_head = self.nodes[cur].head;
                self.nodes[cur].head = -1;
                self.nodes[cur].is_leaf = false;

                let mut b = old_head;
                while b >= 0 {
                    let bi = b as usize;
                    let nb = self.next_body[bi];
                    let o = self.nodes[cur].octant_of(
                        positions[bi][0],
                        positions[bi][1],
                        positions[bi][2],
                    );
                    let child = self.ensure_child(cur, o);
                    self.insert_sub(child, depth + 1, bi, positions, masses);
                    b = nb;
                }

                let o = self.nodes[cur].octant_of(bx, by, bz);
                cur = self.ensure_child(cur, o);
                depth += 1;
            } else {
                let o = self.nodes[cur].octant_of(bx, by, bz);
                cur = self.ensure_child(cur, o);
                depth += 1;
            }
        }
    }

    fn insert_sub(
        &mut self,
        start: usize,
        start_depth: usize,
        body: usize,
        positions: &[[f64; 3]],
        masses: &[f64],
    ) {
        let mut cur = start;
        let mut depth = start_depth;
        let bx = positions[body][0];
        let by = positions[body][1];
        let bz = positions[body][2];
        let bm = masses[body];

        loop {
            self.nodes[cur].mass += bm;
            self.nodes[cur].com_x += bm * bx;
            self.nodes[cur].com_y += bm * by;
            self.nodes[cur].com_z += bm * bz;

            if self.nodes[cur].is_leaf {
                if self.nodes[cur].head < 0 || depth >= MAX_DEPTH {
                    self.next_body[body] = self.nodes[cur].head;
                    self.nodes[cur].head = body as i32;
                    return;
                }
                let old_head = self.nodes[cur].head;
                self.nodes[cur].head = -1;
                self.nodes[cur].is_leaf = false;

                let mut b = old_head;
                while b >= 0 {
                    let bi = b as usize;
                    let nb = self.next_body[bi];
                    let o = self.nodes[cur].octant_of(
                        positions[bi][0],
                        positions[bi][1],
                        positions[bi][2],
                    );
                    let child = self.ensure_child(cur, o);
                    self.insert_sub(child, depth + 1, bi, positions, masses);
                    b = nb;
                }

                let o = self.nodes[cur].octant_of(bx, by, bz);
                cur = self.ensure_child(cur, o);
                depth += 1;
            } else {
                let o = self.nodes[cur].octant_of(bx, by, bz);
                cur = self.ensure_child(cur, o);
                depth += 1;
            }
        }
    }

    /// Build the octree and compute accelerations for all bodies into `acc_out`.
    /// Reuses internal scratch buffers; clears in place with zero allocations after warm-up.
    pub fn compute_accelerations(
        &mut self,
        positions: &[[f64; 3]],
        masses: &[f64],
        softening_eps: f64,
        theta: f64,
        acc_out: &mut Vec<[f64; 3]>,
    ) {
        let n = positions.len().min(masses.len());
        acc_out.clear();
        acc_out.resize(n, [0.0; 3]);
        if n <= 1 {
            return;
        }

        let mut minx = f64::INFINITY;
        let mut maxx = f64::NEG_INFINITY;
        let mut miny = f64::INFINITY;
        let mut maxy = f64::NEG_INFINITY;
        let mut minz = f64::INFINITY;
        let mut maxz = f64::NEG_INFINITY;
        let mut valid_count = 0usize;

        for i in 0..n {
            let p = positions[i];
            let m = masses[i];
            if !(p[0].is_finite() && p[1].is_finite() && p[2].is_finite() && m.is_finite()) {
                continue;
            }
            if m <= 0.0 {
                continue;
            }
            if p[0] < minx {
                minx = p[0];
            }
            if p[0] > maxx {
                maxx = p[0];
            }
            if p[1] < miny {
                miny = p[1];
            }
            if p[1] > maxy {
                maxy = p[1];
            }
            if p[2] < minz {
                minz = p[2];
            }
            if p[2] > maxz {
                maxz = p[2];
            }
            valid_count += 1;
        }
        if valid_count == 0 {
            return;
        }

        let cx = 0.5 * (minx + maxx);
        let cy = 0.5 * (miny + maxy);
        let cz = 0.5 * (minz + maxz);
        let span = (maxx - minx).max(maxy - miny).max(maxz - minz);
        let half = (0.5 * span).max(1e-6) * 1.0001 + 1e-6;

        self.nodes.clear();
        self.next_body.clear();
        self.next_body.resize(n, -1);

        let root = self.alloc_node(cx, cy, cz, half);
        for i in 0..n {
            let p = positions[i];
            let m = masses[i];
            if p[0].is_finite() && p[1].is_finite() && p[2].is_finite() && m.is_finite() && m > 0.0 {
                self.insert(root, i, positions, masses);
            }
        }

        for nd in &mut self.nodes {
            if nd.mass > 0.0 {
                let inv_m = 1.0 / nd.mass;
                nd.com_x *= inv_m;
                nd.com_y *= inv_m;
                nd.com_z *= inv_m;
            }
        }

        let eps2 = softening_eps * softening_eps;
        let use_open = theta > 0.0 && theta.is_finite();
        let theta2 = if use_open { theta * theta } else { 0.0 };

        for i in 0..n {
            let p = positions[i];
            if !(p[0].is_finite() && p[1].is_finite() && p[2].is_finite()) {
                continue;
            }
            let xi = p[0];
            let yi = p[1];
            let zi = p[2];
            let mut ax = 0.0_f64;
            let mut ay = 0.0_f64;
            let mut az = 0.0_f64;

            self.stack.clear();
            self.stack.push(root);
            while let Some(idx) = self.stack.pop() {
                let nd = &self.nodes[idx];
                if nd.mass <= 0.0 {
                    continue;
                }
                if nd.is_leaf {
                    let mut b = nd.head;
                    while b >= 0 {
                        let bi = b as usize;
                        if bi != i {
                            let dx = positions[bi][0] - xi;
                            let dy = positions[bi][1] - yi;
                            let dz = positions[bi][2] - zi;
                            let r2 = dx * dx + dy * dy + dz * dz + eps2;
                            let inv_r3 = 1.0 / (r2 * r2.sqrt());
                            let f = G * masses[bi] * inv_r3;
                            ax += f * dx;
                            ay += f * dy;
                            az += f * dz;
                        }
                        b = self.next_body[bi];
                    }
                } else {
                    let dx = nd.com_x - xi;
                    let dy = nd.com_y - yi;
                    let dz = nd.com_z - zi;
                    let d2 = dx * dx + dy * dy + dz * dz;
                    let s = 2.0 * nd.half;
                    if use_open && (s * s) < theta2 * d2 {
                        let r2 = d2 + eps2;
                        let inv_r3 = 1.0 / (r2 * r2.sqrt());
                        let f = G * nd.mass * inv_r3;
                        ax += f * dx;
                        ay += f * dy;
                        az += f * dz;
                    } else {
                        for &ch in &nd.children {
                            if ch >= 0 {
                                self.stack.push(ch as usize);
                            }
                        }
                    }
                }
            }
            acc_out[i] = [ax, ay, az];
        }
    }
}

/// Exact `O(N^2)` softened Newtonian gravity matching `compute_accelerations_f64`.
pub fn gravity_exact_f64(
    positions: &[[f64; 3]],
    masses: &[f64],
    softening_eps: f64,
) -> Vec<[f64; 3]> {
    compute_accelerations_f64(positions, masses, softening_eps)
}

/// Convenience one-shot Barnes-Hut evaluation (`theta <= 0.0` forces exact leaf evaluation).
pub fn gravity_barnes_hut_f64(
    positions: &[[f64; 3]],
    masses: &[f64],
    softening_eps: f64,
    theta: f64,
) -> Vec<[f64; 3]> {
    let mut tree = BarnesHutTree::new();
    let mut acc = Vec::with_capacity(positions.len());
    tree.compute_accelerations(positions, masses, softening_eps, theta, &mut acc);
    acc
}

fn rel_error_stats(exact: &[[f64; 3]], approx: &[[f64; 3]]) -> (f64, f64) {
    let n = exact.len().min(approx.len());
    if n == 0 {
        return (0.0, 0.0);
    }
    let mut sum_sq = 0.0_f64;
    let mut max_e = 0.0_f64;
    for i in 0..n {
        let ex = exact[i];
        let ap = approx[i];
        let ex_norm = (ex[0] * ex[0] + ex[1] * ex[1] + ex[2] * ex[2]).sqrt();
        let dx = ap[0] - ex[0];
        let dy = ap[1] - ex[1];
        let dz = ap[2] - ex[2];
        let diff_norm = (dx * dx + dy * dy + dz * dz).sqrt();
        let rel = diff_norm / ex_norm.max(1e-12);
        sum_sq += rel * rel;
        if rel > max_e {
            max_e = rel;
        }
    }
    ((sum_sq / (n as f64)).sqrt(), max_e)
}

/// Benchmark exact `O(N^2)` vs Barnes-Hut octree across `N = 250..20000` (flushed live per row).
pub fn bench_gravity() {
    println!("rubble-bench v3.5.0 Barnes-Hut Self-Gravity Benchmark (eps = 0.05)");
    println!(
        "{:>5} | {:>8} | {:>8} {:>7} | {:>9} {:>9} | {:>8} {:>7} | {:>9} {:>9}",
        "N", "exact_ms", "bh05_ms", "spd05", "rms05", "max05", "bh03_ms", "spd03", "rms03", "max03"
    );
    println!("{}", "-".repeat(98));

    let eps = 0.05_f64;
    let mut tree = BarnesHutTree::new();
    let mut acc_bh = Vec::new();

    for &n in &[250usize, 500, 1000, 2000, 5000, 10000, 15000, 20000] {
        let mut rng = SplitMix64::new(12345_u64.wrapping_add(n as u64));
        let mut positions = Vec::with_capacity(n);
        let mut masses = Vec::with_capacity(n);
        for _ in 0..n {
            let u = rng.next_f64();
            let v = rng.next_f64();
            let w = rng.next_f64();
            let r = 2.0 * u.cbrt();
            let ct = 2.0 * v - 1.0;
            let st = (1.0 - ct * ct).max(0.0).sqrt();
            let phi = 2.0 * std::f64::consts::PI * w;
            positions.push([r * st * phi.cos(), r * st * phi.sin(), r * ct]);
            masses.push((1.0 / (n as f64)) * (0.5 + rng.next_f64()));
        }

        let reps = if n <= 1000 { 5 } else if n <= 5000 { 2 } else { 1 };

        let acc_ex = gravity_exact_f64(&positions, &masses, eps);
        let t0 = Instant::now();
        for _ in 0..reps {
            let _ = gravity_exact_f64(&positions, &masses, eps);
        }
        let ex_ms = (t0.elapsed().as_secs_f64() * 1000.0) / (reps as f64);

        tree.compute_accelerations(&positions, &masses, eps, 0.5, &mut acc_bh);
        let t1 = Instant::now();
        for _ in 0..reps {
            tree.compute_accelerations(&positions, &masses, eps, 0.5, &mut acc_bh);
        }
        let bh05_ms = (t1.elapsed().as_secs_f64() * 1000.0) / (reps as f64);
        let (rms05, max05) = rel_error_stats(&acc_ex, &acc_bh);

        tree.compute_accelerations(&positions, &masses, eps, 0.3, &mut acc_bh);
        let t2 = Instant::now();
        for _ in 0..reps {
            tree.compute_accelerations(&positions, &masses, eps, 0.3, &mut acc_bh);
        }
        let bh03_ms = (t2.elapsed().as_secs_f64() * 1000.0) / (reps as f64);
        let (rms03, max03) = rel_error_stats(&acc_ex, &acc_bh);

        println!(
            "{:>5} | {:>8.3} | {:>8.3} {:>6.2}x | {:>9.2e} {:>9.2e} | {:>8.3} {:>6.2}x | {:>9.2e} {:>9.2e}",
            n,
            ex_ms,
            bh05_ms,
            ex_ms / bh05_ms.max(1e-9),
            rms05,
            max05,
            bh03_ms,
            ex_ms / bh03_ms.max(1e-9),
            rms03,
            max03
        );
        let _ = io::stdout().flush();
    }

    println!();
    println!(
        "Note: monopole Barnes-Hut trades exact 1e-15 Newton 3rd-law symmetry for O(N log N) speed."
    );
    println!(
        "Use Exact (or theta <= 0.0) for machine-precision conservation; Barnes-Hut (theta = 0.5) for large N."
    );
}
