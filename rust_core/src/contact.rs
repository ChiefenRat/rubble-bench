//! Soft-Sphere DEM (SSDEM) normal contact, cohesion, and two-cluster rubble-pile fixture.
//!
//! Matches `python_ref/contact.py` operation-for-operation with zero external crates.
//! When `k_n == 0.0`, pure gravity mode is completely unchanged.

use std::path::Path;

use crate::snapshot::{to_json_f64, write_json_file};
use crate::{compute_accelerations_f64, SplitMix64, State64};

/// Parameters for linear spring-dashpot normal contact with optional tensile cohesion.
#[derive(Clone, Debug)]
pub struct ContactParams {
    pub k_n: f64,
    pub e_n: f64,
    pub c_adh: f64,
    pub use_gravity: bool,
    pub repulsive_clamp: bool,
}

impl Default for ContactParams {
    fn default() -> Self {
        Self {
            k_n: 0.0,
            e_n: 1.0,
            c_adh: 0.0,
            use_gravity: true,
            repulsive_clamp: false,
        }
    }
}

/// Summary metrics returned by `run_ssdem_verlet_f64`.
#[derive(Clone, Debug)]
pub struct ContactRunSummary {
    pub e_diss: f64,
    pub e_spring_final: f64,
    pub n_contacts_peak: usize,
    pub n_contacts_final: usize,
}

/// Analytic normal dashpot damping for linear spring-dashpot contact.
/// `gamma_n = -2 * ln(e_n) * sqrt(m_eff * k_n / (pi^2 + ln(e_n)^2))`
pub fn damping_from_restitution(k_n: f64, e_n: f64, m_eff: f64) -> f64 {
    if k_n <= 0.0 || m_eff <= 0.0 || e_n >= 1.0 {
        return 0.0;
    }
    let e_clamped = e_n.max(1e-6);
    let ln_e = e_clamped.ln();
    -2.0 * ln_e * ((m_eff * k_n) / (std::f64::consts::PI * std::f64::consts::PI + ln_e * ln_e)).sqrt()
}

fn contact_forces_f64(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    params: &ContactParams,
) -> (Vec<[f64; 3]>, f64, f64, usize) {
    let n = positions.len();
    let mut acc = vec![[0.0_f64; 3]; n];
    if params.k_n <= 0.0 {
        return (acc, 0.0, 0.0, 0);
    }

    let k_n = params.k_n;
    let e_n = params.e_n;
    let c_adh = params.c_adh;
    let mut e_spring = 0.0_f64;
    let mut p_diss = 0.0_f64;
    let mut n_contacts = 0usize;

    for i in 0..n {
        let xi = positions[i][0];
        let yi = positions[i][1];
        let zi = positions[i][2];
        let vxi = velocities[i][0];
        let vyi = velocities[i][1];
        let vzi = velocities[i][2];
        let mi = masses[i];
        let ri = radii[i];

        for j in (i + 1)..n {
            let dx = positions[j][0] - xi;
            let dy = positions[j][1] - yi;
            let dz = positions[j][2] - zi;
            let d = (dx * dx + dy * dy + dz * dz).sqrt();
            let delta = (ri + radii[j]) - d;
            if delta <= 0.0 {
                continue;
            }

            n_contacts += 1;
            let (nx, ny, nz) = if d > 1e-12 {
                let inv_d = 1.0 / d;
                (dx * inv_d, dy * inv_d, dz * inv_d)
            } else {
                (1.0, 0.0, 0.0)
            };

            let mj = masses[j];
            let m_eff = (mi * mj) / (mi + mj);
            let gamma_n = damping_from_restitution(k_n, e_n, m_eff);

            let v_rel_n = (vxi - velocities[j][0]) * nx
                + (vyi - velocities[j][1]) * ny
                + (vzi - velocities[j][2]) * nz;

            let f_raw = k_n * delta + gamma_n * v_rel_n;
            let (f_n, diss_active) = if c_adh > 0.0 {
                (f_raw - c_adh, true)
            } else if params.repulsive_clamp {
                if f_raw > 0.0 {
                    (f_raw, true)
                } else {
                    (0.0, false)
                }
            } else {
                (f_raw, true)
            };

            let fx = f_n * nx;
            let fy = f_n * ny;
            let fz = f_n * nz;
            let inv_mi = 1.0 / mi;
            let inv_mj = 1.0 / mj;
            acc[i][0] -= fx * inv_mi;
            acc[i][1] -= fy * inv_mi;
            acc[i][2] -= fz * inv_mi;
            acc[j][0] += fx * inv_mj;
            acc[j][1] += fy * inv_mj;
            acc[j][2] += fz * inv_mj;

            e_spring += 0.5 * k_n * delta * delta;
            if diss_active && gamma_n > 0.0 {
                p_diss += gamma_n * v_rel_n * v_rel_n;
            }
        }
    }

    (acc, e_spring, p_diss, n_contacts)
}

fn total_acc_f64(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    softening_eps: f64,
    params: &ContactParams,
) -> (Vec<[f64; 3]>, f64, f64, usize) {
    let (mut acc_c, e_spring, p_diss, n_contacts) =
        contact_forces_f64(positions, velocities, masses, radii, params);
    if params.use_gravity {
        let acc_g = compute_accelerations_f64(positions, masses, softening_eps);
        for i in 0..acc_c.len() {
            acc_c[i][0] += acc_g[i][0];
            acc_c[i][1] += acc_g[i][1];
            acc_c[i][2] += acc_g[i][2];
        }
    }
    (acc_c, e_spring, p_diss, n_contacts)
}

/// Integrate Velocity-Verlet + SSDEM normal contact forces in `fp64`.
/// If `emit_dir` is provided, writes `step_000000.json`, ... every `emit_every` steps.
pub fn run_ssdem_verlet_f64(
    state: &mut State64,
    steps: u64,
    params: &ContactParams,
    emit_dir: Option<&Path>,
    emit_every: u64,
) -> Result<ContactRunSummary, String> {
    let n = state.positions.len();
    let h = state.dt;
    let half_h = 0.5 * h;
    let eps = state.softening_eps;
    state.integrator = if params.k_n > 0.0 {
        String::from("velocity_verlet_ssdem")
    } else {
        String::from("velocity_verlet")
    };

    let mut e_diss = 0.0_f64;
    let (mut acc, mut e_spring, mut p_diss, mut n_contacts) =
        total_acc_f64(&state.positions, &state.velocities, &state.masses, &state.radii, eps, params);
    let mut peak_contacts = n_contacts;

    if let Some(dir) = emit_dir {
        let json = to_json_f64(state)?;
        let fname = dir.join(format!("step_{:06}.json", state.step));
        write_json_file(&fname, &json)?;
    }

    let mut v_half = vec![[0.0_f64; 3]; n];
    for _ in 0..steps {
        for i in 0..n {
            v_half[i][0] = state.velocities[i][0] + half_h * acc[i][0];
            v_half[i][1] = state.velocities[i][1] + half_h * acc[i][1];
            v_half[i][2] = state.velocities[i][2] + half_h * acc[i][2];
            state.positions[i][0] += h * v_half[i][0];
            state.positions[i][1] += h * v_half[i][1];
            state.positions[i][2] += h * v_half[i][2];
        }

        let (acc_new, e_spring_new, p_diss_new, n_contacts_new) =
            total_acc_f64(&state.positions, &v_half, &state.masses, &state.radii, eps, params);

        for i in 0..n {
            state.velocities[i][0] = v_half[i][0] + half_h * acc_new[i][0];
            state.velocities[i][1] = v_half[i][1] + half_h * acc_new[i][1];
            state.velocities[i][2] = v_half[i][2] + half_h * acc_new[i][2];
        }

        e_diss += 0.5 * (p_diss + p_diss_new) * h;
        acc = acc_new;
        e_spring = e_spring_new;
        p_diss = p_diss_new;
        n_contacts = n_contacts_new;
        if n_contacts > peak_contacts {
            peak_contacts = n_contacts;
        }

        state.step += 1;
        state.time_code = (state.step as f64) * h;

        if let Some(dir) = emit_dir {
            if emit_every > 0 && (state.step % emit_every == 0 || state.step == steps) {
                let json = to_json_f64(state)?;
                let fname = dir.join(format!("step_{:06}.json", state.step));
                write_json_file(&fname, &json)?;
            }
        }
    }

    Ok(ContactRunSummary {
        e_diss,
        e_spring_final: e_spring,
        n_contacts_peak: peak_contacts,
        n_contacts_final: n_contacts,
    })
}

/// Two equal spheres approaching head-on along the x-axis.
pub fn build_two_sphere_collision(
    v_impact: f64,
    radius: f64,
    separation_gap: f64,
    mass: f64,
) -> State64 {
    let half_d = radius + 0.5 * separation_gap;
    State64 {
        masses: vec![mass, mass],
        radii: vec![radius, radius],
        positions: vec![[-half_d, 0.0, 0.0], [half_d, 0.0, 0.0]],
        velocities: vec![[0.5 * v_impact, 0.0, 0.0], [-0.5 * v_impact, 0.0, 0.0]],
        step: 0,
        time_code: 0.0,
        seed: 0,
        softening_eps: 0.0,
        dt: 0.0002,
        integrator: String::from("velocity_verlet_ssdem"),
    }
}

/// Deterministic SplitMix64 two-cluster rubble-pile collision fixture matching `python_ref/contact.py`.
pub fn build_rubble_pair(
    seed: u64,
    v_imp: f64,
    impact_b: f64,
    n_per_cluster: usize,
    particle_radius: f64,
    dt: f64,
    eps: f64,
) -> State64 {
    let n_total = 2 * n_per_cluster;
    let m_part = 1.0_f64 / (n_total as f64);
    let mut rng = SplitMix64::new(seed);
    let golden = std::f64::consts::PI * (3.0_f64 - 5.0_f64.sqrt());
    let r_shell = 0.34_f64;

    let mut offsets_a = Vec::with_capacity(n_per_cluster);
    let mut offsets_b = Vec::with_capacity(n_per_cluster);
    for c_idx in 0..2 {
        for i in 0..n_per_cluster {
            let y = 1.0_f64 - (2.0_f64 * ((i as f64) + 0.5) / (n_per_cluster as f64));
            let r_xy = (1.0_f64 - y * y).max(0.0).sqrt();
            let theta = golden * (i as f64);
            let rad = r_shell * (0.92 + 0.16 * rng.next_f64());
            let pt = [rad * theta.cos() * r_xy, rad * y, rad * theta.sin() * r_xy];
            if c_idx == 0 {
                offsets_a.push(pt);
            } else {
                offsets_b.push(pt);
            }
        }
    }

    let sep_x = 1.45_f64;
    let mut positions = vec![[0.0_f64; 3]; n_total];
    let mut velocities = vec![[0.0_f64; 3]; n_total];
    let masses = vec![m_part; n_total];
    let radii = vec![particle_radius; n_total];

    for i in 0..n_per_cluster {
        positions[i] = [
            -0.5 * sep_x + offsets_a[i][0],
            0.5 * impact_b + offsets_a[i][1],
            offsets_a[i][2],
        ];
        velocities[i] = [0.5 * v_imp, 0.0, 0.0];

        let j = n_per_cluster + i;
        positions[j] = [
            0.5 * sep_x + offsets_b[i][0],
            -0.5 * impact_b + offsets_b[i][1],
            offsets_b[i][2],
        ];
        velocities[j] = [-0.5 * v_imp, 0.0, 0.0];
    }

    // Remove residual center-of-mass drift.
    let mut com_p = [0.0_f64; 3];
    let mut com_v = [0.0_f64; 3];
    for i in 0..n_total {
        for c in 0..3 {
            com_p[c] += positions[i][c];
            com_v[c] += velocities[i][c];
        }
    }
    for c in 0..3 {
        com_p[c] /= n_total as f64;
        com_v[c] /= n_total as f64;
    }
    for i in 0..n_total {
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
        integrator: String::from("velocity_verlet_ssdem"),
    }
}
