//! Zero-dependency direct N-body Velocity-Verlet kernels (fp64 and fp32)
//! and deterministic fixtures matched bit-for-bit with `python_ref/`.

pub mod barnes_hut;
pub mod contact;
pub mod explorer;
pub mod live;
pub mod snapshot;
pub mod spatial_grid;

pub use barnes_hut::{bench_gravity, gravity_barnes_hut_f64, gravity_exact_f64, BarnesHutTree, GravitySolver};
pub use spatial_grid::{contact_pairs_brute_f64, contact_pairs_grid_f64, Broadphase, SpatialGrid};

/// Exact 64-bit SplitMix64 PRNG matching `python_ref/fixtures.py`.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform f64 in [0, 1) using exact 53-bit significand.
    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    /// Uniform f64 in [-1, 1).
    pub fn next_signed(&mut self) -> f64 {
        2.0 * self.next_f64() - 1.0
    }
}

/// Conserved quantities computed in f64 regardless of integrator precision.
#[derive(Clone, Debug, PartialEq)]
pub struct Energy {
    pub kinetic: f64,
    pub potential: f64,
    pub total: f64,
}

/// Double-precision (fp64) simulation state.
#[derive(Clone, Debug)]
pub struct State64 {
    pub masses: Vec<f64>,
    pub radii: Vec<f64>,
    pub positions: Vec<[f64; 3]>,
    pub velocities: Vec<[f64; 3]>,
    pub step: u64,
    pub time_code: f64,
    pub seed: u64,
    pub softening_eps: f64,
    pub dt: f64,
    pub integrator: String,
}

/// Single-precision (fp32) simulation state.
#[derive(Clone, Debug)]
pub struct State32 {
    pub masses: Vec<f32>,
    pub radii: Vec<f32>,
    pub positions: Vec<[f32; 3]>,
    pub velocities: Vec<[f32; 3]>,
    pub step: u64,
    pub time_code: f64,
    pub seed: u64,
    pub softening_eps: f32,
    pub dt: f32,
    pub integrator: String,
}

/// Supported fixture names matching CLI `--fixture`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FixtureKind {
    KeplerE0,
    KeplerE05,
    Fig8,
    Plummer16,
}

impl FixtureKind {
    pub fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "kepler_e0" | "kepler" => Ok(FixtureKind::KeplerE0),
            "kepler_e05" => Ok(FixtureKind::KeplerE05),
            "fig8" => Ok(FixtureKind::Fig8),
            "plummer16" => Ok(FixtureKind::Plummer16),
            _ => Err(format!(
                "Unknown fixture '{}'. Expected kepler_e0|kepler_e05|fig8|plummer16",
                s
            )),
        }
    }

    pub fn default_params(self) -> (u64, f64, f64, u64) {
        // (steps, dt, eps, seed)
        match self {
            FixtureKind::KeplerE0 => (1257, 0.005, 0.0, 0),
            FixtureKind::KeplerE05 => (6283, 0.001, 0.0, 0),
            FixtureKind::Fig8 => (3163, 0.002, 0.0, 0),
            FixtureKind::Plummer16 => (200, 0.005, 0.05, 1337),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            FixtureKind::KeplerE0 => "kepler_e0",
            FixtureKind::KeplerE05 => "kepler_e05",
            FixtureKind::Fig8 => "fig8",
            FixtureKind::Plummer16 => "plummer16",
        }
    }
}

pub fn build_fixture_f64(kind: FixtureKind, seed: u64, dt: f64, eps: f64) -> State64 {
    match kind {
        FixtureKind::KeplerE0 => kepler_two_body_f64(0.0, seed, dt, eps),
        FixtureKind::KeplerE05 => kepler_two_body_f64(0.5, seed, dt, eps),
        FixtureKind::Fig8 => figure_eight_f64(seed, dt, eps),
        FixtureKind::Plummer16 => plummer_16_f64(seed, dt, eps),
    }
}

pub fn cast_to_f32(st: &State64) -> State32 {
    State32 {
        masses: st.masses.iter().map(|&v| v as f32).collect(),
        radii: st.radii.iter().map(|&v| v as f32).collect(),
        positions: st
            .positions
            .iter()
            .map(|p| [p[0] as f32, p[1] as f32, p[2] as f32])
            .collect(),
        velocities: st
            .velocities
            .iter()
            .map(|v| [v[0] as f32, v[1] as f32, v[2] as f32])
            .collect(),
        step: st.step,
        time_code: st.time_code,
        seed: st.seed,
        softening_eps: st.softening_eps as f32,
        dt: st.dt as f32,
        integrator: st.integrator.clone(),
    }
}

pub fn kepler_two_body_f64(eccentricity: f64, seed: u64, dt: f64, eps: f64) -> State64 {
    let m1 = 0.5_f64;
    let m2 = 0.5_f64;
    let a = 1.0_f64;
    let r_peri = a * (1.0 - eccentricity);
    let v_peri = ((m1 + m2) * (2.0 / r_peri - 1.0 / a)).sqrt();

    State64 {
        masses: vec![m1, m2],
        radii: vec![0.05, 0.05],
        positions: vec![[-0.5 * r_peri, 0.0, 0.0], [0.5 * r_peri, 0.0, 0.0]],
        velocities: vec![[0.0, -0.5 * v_peri, 0.0], [0.0, 0.5 * v_peri, 0.0]],
        step: 0,
        time_code: 0.0,
        seed,
        softening_eps: eps,
        dt,
        integrator: String::from("velocity_verlet"),
    }
}

pub fn figure_eight_f64(seed: u64, dt: f64, eps: f64) -> State64 {
    let x1 = 0.97000436_f64;
    let y1 = -0.24308753_f64;
    let vx3 = -0.93240737_f64;
    let vy3 = -0.86473146_f64;

    State64 {
        masses: vec![1.0, 1.0, 1.0],
        radii: vec![0.03, 0.03, 0.03],
        positions: vec![[x1, y1, 0.0], [-x1, -y1, 0.0], [0.0, 0.0, 0.0]],
        velocities: vec![
            [-0.5 * vx3, -0.5 * vy3, 0.0],
            [-0.5 * vx3, -0.5 * vy3, 0.0],
            [vx3, vy3, 0.0],
        ],
        step: 0,
        time_code: 0.0,
        seed,
        softening_eps: eps,
        dt,
        integrator: String::from("velocity_verlet"),
    }
}

pub fn plummer_16_f64(seed: u64, dt: f64, eps: f64) -> State64 {
    let n = 16usize;
    let mut rng = SplitMix64::new(seed);
    let masses = vec![1.0_f64 / (n as f64); n];
    let radii = vec![0.02_f64; n];
    let mut positions = vec![[0.0_f64; 3]; n];
    let mut velocities = vec![[0.0_f64; 3]; n];

    for i in 0..n {
        let u_r = rng.next_f64();
        let r = 0.25 + 0.75 * u_r;
        let z = rng.next_signed();
        let phi = 2.0 * std::f64::consts::PI * rng.next_f64();
        let xy = (1.0 - z * z).max(0.0).sqrt();
        positions[i] = [r * xy * phi.cos(), r * xy * phi.sin(), r * z];
        velocities[i] = [
            0.35 * rng.next_signed(),
            0.35 * rng.next_signed(),
            0.35 * rng.next_signed(),
        ];
    }

    // Remove center-of-mass drift so P = 0.
    let mut com_p = [0.0_f64; 3];
    let mut com_v = [0.0_f64; 3];
    for i in 0..n {
        for c in 0..3 {
            com_p[c] += positions[i][c];
            com_v[c] += velocities[i][c];
        }
    }
    for c in 0..3 {
        com_p[c] /= n as f64;
        com_v[c] /= n as f64;
    }
    for i in 0..n {
        for c in 0..3 {
            positions[i][c] -= com_p[c];
            velocities[i][c] -= com_v[c];
        }
    }

    State64 {
        masses,
        radii,
        positions,
        velocities,
        step: 0,
        time_code: 0.0,
        seed,
        softening_eps: eps,
        dt,
        integrator: String::from("velocity_verlet"),
    }
}

pub fn compute_accelerations_f64(
    positions: &[[f64; 3]],
    masses: &[f64],
    softening_eps: f64,
) -> Vec<[f64; 3]> {
    let n = positions.len();
    let mut acc = vec![[0.0_f64; 3]; n];
    let eps2 = softening_eps * softening_eps;

    for i in 0..n {
        let mut ax = 0.0_f64;
        let mut ay = 0.0_f64;
        let mut az = 0.0_f64;
        let xi = positions[i][0];
        let yi = positions[i][1];
        let zi = positions[i][2];
        for j in 0..n {
            if i == j {
                continue;
            }
            let dx = positions[j][0] - xi;
            let dy = positions[j][1] - yi;
            let dz = positions[j][2] - zi;
            let r2 = dx * dx + dy * dy + dz * dz + eps2;
            let inv_r = 1.0_f64 / r2.sqrt();
            let inv_r3 = inv_r * inv_r * inv_r;
            let s = masses[j] * inv_r3;
            ax += s * dx;
            ay += s * dy;
            az += s * dz;
        }
        acc[i] = [ax, ay, az];
    }
    acc
}

pub fn compute_accelerations_f32(
    positions: &[[f32; 3]],
    masses: &[f32],
    softening_eps: f32,
) -> Vec<[f32; 3]> {
    let n = positions.len();
    let mut acc = vec![[0.0_f32; 3]; n];
    let eps2 = softening_eps * softening_eps;

    for i in 0..n {
        let mut ax = 0.0_f32;
        let mut ay = 0.0_f32;
        let mut az = 0.0_f32;
        let xi = positions[i][0];
        let yi = positions[i][1];
        let zi = positions[i][2];
        for j in 0..n {
            if i == j {
                continue;
            }
            let dx = positions[j][0] - xi;
            let dy = positions[j][1] - yi;
            let dz = positions[j][2] - zi;
            let r2 = dx * dx + dy * dy + dz * dz + eps2;
            let inv_r = 1.0_f32 / r2.sqrt();
            let inv_r3 = inv_r * inv_r * inv_r;
            let s = masses[j] * inv_r3;
            ax += s * dx;
            ay += s * dy;
            az += s * dz;
        }
        acc[i] = [ax, ay, az];
    }
    acc
}

pub fn run_velocity_verlet_f64(state: &mut State64, steps: u64) {
    let n = state.positions.len();
    let h = state.dt;
    let half_h = 0.5_f64 * h;
    let eps = state.softening_eps;
    if steps == 0 {
        return;
    }

    let mut acc = compute_accelerations_f64(&state.positions, &state.masses, eps);
    for _ in 0..steps {
        for i in 0..n {
            state.velocities[i][0] += half_h * acc[i][0];
            state.velocities[i][1] += half_h * acc[i][1];
            state.velocities[i][2] += half_h * acc[i][2];
            state.positions[i][0] += h * state.velocities[i][0];
            state.positions[i][1] += h * state.velocities[i][1];
            state.positions[i][2] += h * state.velocities[i][2];
        }
        let acc_new = compute_accelerations_f64(&state.positions, &state.masses, eps);
        for i in 0..n {
            state.velocities[i][0] += half_h * acc_new[i][0];
            state.velocities[i][1] += half_h * acc_new[i][1];
            state.velocities[i][2] += half_h * acc_new[i][2];
        }
        acc = acc_new;
        state.step += 1;
        state.time_code = (state.step as f64) * h;
    }
}

pub fn run_velocity_verlet_f32(state: &mut State32, steps: u64) {
    let n = state.positions.len();
    let h = state.dt;
    let half_h = 0.5_f32 * h;
    let eps = state.softening_eps;
    if steps == 0 {
        return;
    }

    let mut acc = compute_accelerations_f32(&state.positions, &state.masses, eps);
    for _ in 0..steps {
        for i in 0..n {
            state.velocities[i][0] += half_h * acc[i][0];
            state.velocities[i][1] += half_h * acc[i][1];
            state.velocities[i][2] += half_h * acc[i][2];
            state.positions[i][0] += h * state.velocities[i][0];
            state.positions[i][1] += h * state.velocities[i][1];
            state.positions[i][2] += h * state.velocities[i][2];
        }
        let acc_new = compute_accelerations_f32(&state.positions, &state.masses, eps);
        for i in 0..n {
            state.velocities[i][0] += half_h * acc_new[i][0];
            state.velocities[i][1] += half_h * acc_new[i][1];
            state.velocities[i][2] += half_h * acc_new[i][2];
        }
        acc = acc_new;
        state.step += 1;
        state.time_code = (state.step as f64) * (h as f64);
    }
}

fn compute_conserved_raw(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    masses: &[f64],
    eps: f64,
) -> (Energy, [f64; 3], [f64; 3]) {
    let n = positions.len();
    let eps2 = eps * eps;

    let mut ke = 0.0_f64;
    for i in 0..n {
        let vx = velocities[i][0];
        let vy = velocities[i][1];
        let vz = velocities[i][2];
        ke += 0.5 * masses[i] * (vx * vx + vy * vy + vz * vz);
    }

    let mut pe = 0.0_f64;
    for i in 0..n {
        let xi = positions[i][0];
        let yi = positions[i][1];
        let zi = positions[i][2];
        for j in (i + 1)..n {
            let dx = positions[j][0] - xi;
            let dy = positions[j][1] - yi;
            let dz = positions[j][2] - zi;
            let dist = (dx * dx + dy * dy + dz * dz + eps2).sqrt();
            pe -= masses[i] * masses[j] / dist;
        }
    }

    let mut px = 0.0_f64;
    let mut py = 0.0_f64;
    let mut pz = 0.0_f64;
    let mut lx = 0.0_f64;
    let mut ly = 0.0_f64;
    let mut lz = 0.0_f64;
    for i in 0..n {
        let m = masses[i];
        let rx = positions[i][0];
        let ry = positions[i][1];
        let rz = positions[i][2];
        let vx = velocities[i][0];
        let vy = velocities[i][1];
        let vz = velocities[i][2];
        px += m * vx;
        py += m * vy;
        pz += m * vz;
        lx += m * (ry * vz - rz * vy);
        ly += m * (rz * vx - rx * vz);
        lz += m * (rx * vy - ry * vx);
    }

    (
        Energy {
            kinetic: ke,
            potential: pe,
            total: ke + pe,
        },
        [px, py, pz],
        [lx, ly, lz],
    )
}

pub fn compute_conserved_f64(state: &State64) -> (Energy, [f64; 3], [f64; 3]) {
    compute_conserved_raw(
        &state.positions,
        &state.velocities,
        &state.masses,
        state.softening_eps,
    )
}

pub fn compute_conserved_f32(state: &State32) -> (Energy, [f64; 3], [f64; 3]) {
    let pos: Vec<[f64; 3]> = state
        .positions
        .iter()
        .map(|p| [p[0] as f64, p[1] as f64, p[2] as f64])
        .collect();
    let vel: Vec<[f64; 3]> = state
        .velocities
        .iter()
        .map(|v| [v[0] as f64, v[1] as f64, v[2] as f64])
        .collect();
    let masses: Vec<f64> = state.masses.iter().map(|&m| m as f64).collect();
    compute_conserved_raw(&pos, &vel, &masses, state.softening_eps as f64)
}
