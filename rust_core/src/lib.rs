//! Headless fp64 and fp32 Velocity-Verlet (kick-drift-kick) N-body core.
//!
//! Mirrors `python_ref/integrators.py` and `python_ref/fixtures.py` in structure,
//! units (G = 1), PRNG (SplitMix64), and JSON snapshot schema (`0.1.0`).
//!
//! Zero external dependencies so `cargo test` compiles offline on Windows.

use std::f64::consts::PI;

pub const SCHEMA_VERSION: &str = "0.1.0";

/// Deterministic SplitMix64 PRNG matching `python_ref/fixtures.py` bit-for-bit.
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

    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

/// Exact energy, linear momentum, and angular momentum diagnostics (in f64).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Diagnostics {
    pub ke: f64,
    pub pe: f64,
    pub total: f64,
    pub momentum: [f64; 3],
    pub angular_momentum: [f64; 3],
}

/// Double-precision (fp64) N-body simulation state (G = 1).
#[derive(Clone, Debug)]
pub struct State64 {
    pub positions: Vec<[f64; 3]>,
    pub velocities: Vec<[f64; 3]>,
    pub masses: Vec<f64>,
    pub radii: Vec<f64>,
    pub step: u64,
    pub time_code: f64,
    pub seed: u64,
    pub softening_eps: f64,
    pub dt: f64,
}

/// Single-precision (fp32) N-body simulation state (G = 1).
#[derive(Clone, Debug)]
pub struct State32 {
    pub positions: Vec<[f32; 3]>,
    pub velocities: Vec<[f32; 3]>,
    pub masses: Vec<f32>,
    pub radii: Vec<f32>,
    pub step: u64,
    pub time_code: f64,
    pub seed: u64,
    pub softening_eps: f32,
    pub dt: f32,
}

impl State64 {
    pub fn to_f32(&self) -> State32 {
        State32 {
            positions: self
                .positions
                .iter()
                .map(|p| [p[0] as f32, p[1] as f32, p[2] as f32])
                .collect(),
            velocities: self
                .velocities
                .iter()
                .map(|v| [v[0] as f32, v[1] as f32, v[2] as f32])
                .collect(),
            masses: self.masses.iter().map(|&m| m as f32).collect(),
            radii: self.radii.iter().map(|&r| r as f32).collect(),
            step: self.step,
            time_code: self.time_code,
            seed: self.seed,
            softening_eps: self.softening_eps as f32,
            dt: self.dt as f32,
        }
    }

    pub fn has_non_finite(&self) -> bool {
        self.positions
            .iter()
            .any(|p| !p[0].is_finite() || !p[1].is_finite() || !p[2].is_finite())
            || self
                .velocities
                .iter()
                .any(|v| !v[0].is_finite() || !v[1].is_finite() || !v[2].is_finite())
            || self.masses.iter().any(|m| !m.is_finite())
            || self.radii.iter().any(|r| !r.is_finite())
    }

    pub fn compute_accelerations(&self) -> Vec<[f64; 3]> {
        let n = self.positions.len();
        let eps2 = self.softening_eps * self.softening_eps;
        let mut acc = vec![[0.0f64; 3]; n];

        for i in 0..n {
            let ri = self.positions[i];
            let mut ax = 0.0f64;
            let mut ay = 0.0f64;
            let mut az = 0.0f64;
            for j in 0..n {
                if i == j {
                    continue;
                }
                let rj = self.positions[j];
                let dx = rj[0] - ri[0];
                let dy = rj[1] - ri[1];
                let dz = rj[2] - ri[2];
                let dist2 = dx * dx + dy * dy + dz * dz + eps2;
                let inv_dist = 1.0f64 / dist2.sqrt();
                let inv_dist3 = inv_dist * inv_dist * inv_dist;
                let s = self.masses[j] * inv_dist3;
                ax += s * dx;
                ay += s * dy;
                az += s * dz;
            }
            acc[i] = [ax, ay, az];
        }
        acc
    }

    pub fn step_velocity_verlet(&mut self, dt: f64, acc: &mut Vec<[f64; 3]>) {
        let half_dt = 0.5f64 * dt;
        let n = self.positions.len();

        // 1. Half kick
        for i in 0..n {
            self.velocities[i][0] += half_dt * acc[i][0];
            self.velocities[i][1] += half_dt * acc[i][1];
            self.velocities[i][2] += half_dt * acc[i][2];
        }
        // 2. Full drift
        for i in 0..n {
            self.positions[i][0] += dt * self.velocities[i][0];
            self.positions[i][1] += dt * self.velocities[i][1];
            self.positions[i][2] += dt * self.velocities[i][2];
        }
        // 3. Recompute accelerations at new positions
        *acc = self.compute_accelerations();
        // 4. Half kick
        for i in 0..n {
            self.velocities[i][0] += half_dt * acc[i][0];
            self.velocities[i][1] += half_dt * acc[i][1];
            self.velocities[i][2] += half_dt * acc[i][2];
        }

        self.step += 1;
        self.time_code += dt;
        self.dt = dt;
    }

    pub fn integrate(&mut self, dt: f64, n_steps: u64) {
        self.dt = dt;
        let mut acc = self.compute_accelerations();
        for _ in 0..n_steps {
            self.step_velocity_verlet(dt, &mut acc);
        }
    }

    pub fn diagnostics(&self) -> Diagnostics {
        compute_diagnostics_f64(
            &self.positions,
            &self.velocities,
            &self.masses,
            self.softening_eps,
        )
    }

    pub fn to_json_snapshot(&self) -> String {
        let d = self.diagnostics();
        format_snapshot_json(
            self.seed,
            "fp64",
            self.dt,
            self.softening_eps,
            &self.positions,
            &self.velocities,
            &self.masses,
            &self.radii,
            self.step,
            self.time_code,
            &d,
        )
    }
}

impl State32 {
    pub fn has_non_finite(&self) -> bool {
        self.positions
            .iter()
            .any(|p| !p[0].is_finite() || !p[1].is_finite() || !p[2].is_finite())
            || self
                .velocities
                .iter()
                .any(|v| !v[0].is_finite() || !v[1].is_finite() || !v[2].is_finite())
            || self.masses.iter().any(|m| !m.is_finite())
            || self.radii.iter().any(|r| !r.is_finite())
    }

    pub fn compute_accelerations(&self) -> Vec<[f32; 3]> {
        let n = self.positions.len();
        let eps2 = self.softening_eps * self.softening_eps;
        let mut acc = vec![[0.0f32; 3]; n];

        for i in 0..n {
            let ri = self.positions[i];
            let mut ax = 0.0f32;
            let mut ay = 0.0f32;
            let mut az = 0.0f32;
            for j in 0..n {
                if i == j {
                    continue;
                }
                let rj = self.positions[j];
                let dx = rj[0] - ri[0];
                let dy = rj[1] - ri[1];
                let dz = rj[2] - ri[2];
                let dist2 = dx * dx + dy * dy + dz * dz + eps2;
                let inv_dist = 1.0f32 / dist2.sqrt();
                let inv_dist3 = inv_dist * inv_dist * inv_dist;
                let s = self.masses[j] * inv_dist3;
                ax += s * dx;
                ay += s * dy;
                az += s * dz;
            }
            acc[i] = [ax, ay, az];
        }
        acc
    }

    pub fn step_velocity_verlet(&mut self, dt: f32, acc: &mut Vec<[f32; 3]>) {
        let half_dt = 0.5f32 * dt;
        let n = self.positions.len();

        for i in 0..n {
            self.velocities[i][0] += half_dt * acc[i][0];
            self.velocities[i][1] += half_dt * acc[i][1];
            self.velocities[i][2] += half_dt * acc[i][2];
        }
        for i in 0..n {
            self.positions[i][0] += dt * self.velocities[i][0];
            self.positions[i][1] += dt * self.velocities[i][1];
            self.positions[i][2] += dt * self.velocities[i][2];
        }
        *acc = self.compute_accelerations();
        for i in 0..n {
            self.velocities[i][0] += half_dt * acc[i][0];
            self.velocities[i][1] += half_dt * acc[i][1];
            self.velocities[i][2] += half_dt * acc[i][2];
        }

        self.step += 1;
        self.time_code += dt as f64;
        self.dt = dt;
    }

    pub fn integrate(&mut self, dt: f32, n_steps: u64) {
        self.dt = dt;
        let mut acc = self.compute_accelerations();
        for _ in 0..n_steps {
            self.step_velocity_verlet(dt, &mut acc);
        }
    }

    /// Always computes diagnostics in f64 for apples-to-apples fp64 vs fp32 comparison.
    pub fn diagnostics(&self) -> Diagnostics {
        let pos: Vec<[f64; 3]> = self
            .positions
            .iter()
            .map(|p| [p[0] as f64, p[1] as f64, p[2] as f64])
            .collect();
        let vel: Vec<[f64; 3]> = self
            .velocities
            .iter()
            .map(|v| [v[0] as f64, v[1] as f64, v[2] as f64])
            .collect();
        let masses: Vec<f64> = self.masses.iter().map(|&m| m as f64).collect();
        compute_diagnostics_f64(&pos, &vel, &masses, self.softening_eps as f64)
    }

    pub fn to_json_snapshot(&self) -> String {
        let pos: Vec<[f64; 3]> = self
            .positions
            .iter()
            .map(|p| [p[0] as f64, p[1] as f64, p[2] as f64])
            .collect();
        let vel: Vec<[f64; 3]> = self
            .velocities
            .iter()
            .map(|v| [v[0] as f64, v[1] as f64, v[2] as f64])
            .collect();
        let masses: Vec<f64> = self.masses.iter().map(|&m| m as f64).collect();
        let radii: Vec<f64> = self.radii.iter().map(|&r| r as f64).collect();
        let d = compute_diagnostics_f64(&pos, &vel, &masses, self.softening_eps as f64);
        format_snapshot_json(
            self.seed,
            "fp32",
            self.dt as f64,
            self.softening_eps as f64,
            &pos,
            &vel,
            &masses,
            &radii,
            self.step,
            self.time_code,
            &d,
        )
    }
}

pub fn compute_diagnostics_f64(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    masses: &[f64],
    softening_eps: f64,
) -> Diagnostics {
    let n = positions.len();
    let eps2 = softening_eps * softening_eps;

    let mut ke = 0.0f64;
    let mut momentum = [0.0f64; 3];
    let mut angular_momentum = [0.0f64; 3];

    for i in 0..n {
        let m = masses[i];
        let r = positions[i];
        let v = velocities[i];
        let v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        ke += 0.5 * m * v2;

        momentum[0] += m * v[0];
        momentum[1] += m * v[1];
        momentum[2] += m * v[2];

        angular_momentum[0] += m * (r[1] * v[2] - r[2] * v[1]);
        angular_momentum[1] += m * (r[2] * v[0] - r[0] * v[2]);
        angular_momentum[2] += m * (r[0] * v[1] - r[1] * v[0]);
    }

    let mut pe = 0.0f64;
    for i in 0..n {
        for j in (i + 1)..n {
            let dx = positions[j][0] - positions[i][0];
            let dy = positions[j][1] - positions[i][1];
            let dz = positions[j][2] - positions[i][2];
            let dist = (dx * dx + dy * dy + dz * dz + eps2).sqrt();
            pe -= (masses[i] * masses[j]) / dist;
        }
    }

    Diagnostics {
        ke,
        pe,
        total: ke + pe,
        momentum,
        angular_momentum,
    }
}

pub fn vec3_norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

pub fn kepler_two_body(eccentricity: f64) -> (State64, f64) {
    let a = 1.0f64;
    let m1 = 0.5f64;
    let m2 = 0.5f64;
    let total_mass = m1 + m2;
    let r_rel = a * (1.0 - eccentricity);
    let v_rel = (total_mass * (1.0 + eccentricity) / (a * (1.0 - eccentricity))).sqrt();

    let positions = vec![
        [-(m2 / total_mass) * r_rel, 0.0, 0.0],
        [(m1 / total_mass) * r_rel, 0.0, 0.0],
    ];
    let velocities = vec![
        [0.0, -(m2 / total_mass) * v_rel, 0.0],
        [0.0, (m1 / total_mass) * v_rel, 0.0],
    ];
    let period = 2.0 * PI * (a.powi(3) / total_mass).sqrt();

    let state = State64 {
        positions,
        velocities,
        masses: vec![m1, m2],
        radii: vec![0.05, 0.05],
        step: 0,
        time_code: 0.0,
        seed: 0,
        softening_eps: 0.0,
        dt: 0.0,
    };
    (state, period)
}

pub fn figure_eight_three_body() -> (State64, f64) {
    let vx3 = -0.932_407_37f64;
    let vy3 = -0.864_731_46f64;
    let state = State64 {
        positions: vec![
            [0.970_004_36, -0.243_087_53, 0.0],
            [-0.970_004_36, 0.243_087_53, 0.0],
            [0.0, 0.0, 0.0],
        ],
        velocities: vec![
            [-0.5 * vx3, -0.5 * vy3, 0.0],
            [-0.5 * vx3, -0.5 * vy3, 0.0],
            [vx3, vy3, 0.0],
        ],
        masses: vec![1.0, 1.0, 1.0],
        radii: vec![0.05, 0.05, 0.05],
        step: 0,
        time_code: 0.0,
        seed: 0,
        softening_eps: 0.0,
        dt: 0.0,
    };
    (state, 6.325_913_98f64)
}

pub fn plummer_16(seed: u64, softening_eps: f64) -> State64 {
    let n = 16usize;
    let mut rng = SplitMix64::new(seed);
    let masses = vec![1.0f64 / (n as f64); n];
    let radii = vec![0.03f64; n];
    let mut positions = vec![[0.0f64; 3]; n];
    let mut velocities = vec![[0.0f64; 3]; n];

    let scale_a = 3.0 * PI / 16.0;

    for i in 0..n {
        let r = loop {
            let u = rng.next_f64().max(1e-6);
            let candidate = scale_a / (u.powf(-2.0 / 3.0) - 1.0).sqrt();
            if candidate <= 5.0 {
                break candidate;
            }
        };
        let cos_theta = 2.0 * rng.next_f64() - 1.0;
        let sin_theta = (1.0 - cos_theta * cos_theta).max(0.0).sqrt();
        let phi = 2.0 * PI * rng.next_f64();

        positions[i] = [
            r * sin_theta * phi.cos(),
            r * sin_theta * phi.sin(),
            r * cos_theta,
        ];

        let v_cos = 2.0 * rng.next_f64() - 1.0;
        let v_sin = (1.0 - v_cos * v_cos).max(0.0).sqrt();
        let v_phi = 2.0 * PI * rng.next_f64();
        let v_mag = 0.3 + 0.7 * rng.next_f64();

        velocities[i] = [
            v_mag * v_sin * v_phi.cos(),
            v_mag * v_sin * v_phi.sin(),
            v_mag * v_cos,
        ];
    }

    // Shift to center-of-mass frame
    let mut com_pos = [0.0f64; 3];
    let mut com_vel = [0.0f64; 3];
    for i in 0..n {
        for k in 0..3 {
            com_pos[k] += masses[i] * positions[i][k];
            com_vel[k] += masses[i] * velocities[i][k];
        }
    }
    for i in 0..n {
        for k in 0..3 {
            positions[i][k] -= com_pos[k];
            velocities[i][k] -= com_vel[k];
        }
    }

    // Rescale velocities to exact virial equilibrium Q = KE / |PE| = 0.5
    let d0 = compute_diagnostics_f64(&positions, &velocities, &masses, softening_eps);
    let target_ke = 0.5 * d0.pe.abs();
    if d0.ke > 0.0 {
        let scale = (target_ke / d0.ke).sqrt();
        for v in &mut velocities {
            v[0] *= scale;
            v[1] *= scale;
            v[2] *= scale;
        }
    }

    State64 {
        positions,
        velocities,
        masses,
        radii,
        step: 0,
        time_code: 0.0,
        seed,
        softening_eps,
        dt: 0.0,
    }
}

fn format_vec3_list(vecs: &[[f64; 3]]) -> String {
    let items: Vec<String> = vecs
        .iter()
        .map(|v| format!("[{:.17e}, {:.17e}, {:.17e}]", v[0], v[1], v[2]))
        .collect();
    format!("[{}]", items.join(", "))
}

fn format_scalar_list(vals: &[f64]) -> String {
    let items: Vec<String> = vals.iter().map(|v| format!("{:.17e}", v)).collect();
    format!("[{}]", items.join(", "))
}

#[allow(clippy::too_many_arguments)]
fn format_snapshot_json(
    seed: u64,
    precision: &str,
    dt: f64,
    softening_eps: f64,
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    step: u64,
    time_code: f64,
    diag: &Diagnostics,
) -> String {
    format!(
        "{{\n\
  \"schema_version\": \"{schema}\",\n\
  \"seed\": {seed},\n\
  \"integrator\": \"velocity_verlet_kdk\",\n\
  \"precision\": \"{precision}\",\n\
  \"dt\": {dt:.17e},\n\
  \"softening_eps\": {eps:.17e},\n\
  \"positions\": {pos},\n\
  \"velocities\": {vel},\n\
  \"masses\": {masses},\n\
  \"radii\": {radii},\n\
  \"step\": {step},\n\
  \"time_code\": {time:.17e},\n\
  \"energy\": {{\"ke\": {ke:.17e}, \"pe\": {pe:.17e}, \"total\": {et:.17e}}},\n\
  \"momentum\": [{px:.17e}, {py:.17e}, {pz:.17e}],\n\
  \"angular_momentum\": [{lx:.17e}, {ly:.17e}, {lz:.17e}]\n\
}}",
        schema = SCHEMA_VERSION,
        seed = seed,
        precision = precision,
        dt = dt,
        eps = softening_eps,
        pos = format_vec3_list(positions),
        vel = format_vec3_list(velocities),
        masses = format_scalar_list(masses),
        radii = format_scalar_list(radii),
        step = step,
        time = time_code,
        ke = diag.ke,
        pe = diag.pe,
        et = diag.total,
        px = diag.momentum[0],
        py = diag.momentum[1],
        pz = diag.momentum[2],
        lx = diag.angular_momentum[0],
        ly = diag.angular_momentum[1],
        lz = diag.angular_momentum[2],
    )
}
