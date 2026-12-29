//! Soft-Sphere DEM (SSDEM) normal contact, cohesion, sphere spin (`omega`),
//! Coulomb tangential sliding friction, rolling resistance, and two-cluster
//! rubble-pile collision fixture.
//!
//! Matches `python_ref/contact.py` operation-for-operation with zero external crates.
//! When `k_n == 0.0`, pure gravity mode is completely unchanged.

use std::path::Path;

use crate::snapshot::{to_json_f64, write_json_file};
use crate::{compute_accelerations_f64, compute_conserved_f64, SplitMix64, State64};

/// Parameters for linear spring-dashpot normal contact, cohesion, friction, and rolling resistance.
#[derive(Clone, Debug)]
pub struct ContactParams {
    pub k_n: f64,
    pub e_n: f64,
    pub c_adh: f64,
    pub mu_s: f64,
    pub mu_r: f64,
    pub gamma_t: f64,
    pub gamma_r: f64,
    pub use_gravity: bool,
    pub repulsive_clamp: bool,
}

impl Default for ContactParams {
    fn default() -> Self {
        Self {
            k_n: 0.0,
            e_n: 1.0,
            c_adh: 0.0,
            mu_s: 0.0,
            mu_r: 0.0,
            gamma_t: 25.0,
            gamma_r: 2.0,
            use_gravity: true,
            repulsive_clamp: false,
        }
    }
}

/// Summary metrics returned by `run_ssdem_verlet_f64`.
#[derive(Clone, Debug)]
pub struct ContactRunSummary {
    pub omega: Vec<[f64; 3]>,
    pub e_diss: f64,
    pub e_spring_final: f64,
    pub e_spin_final: f64,
    pub max_omega: f64,
    pub n_contacts_peak: usize,
    pub n_contacts_final: usize,
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Solid uniform sphere rotational kinetic energy: `sum(0.5 * (2/5) * m_i * r_i^2 * |omega_i|^2)`.
pub fn spin_energy_f64(omega: &[[f64; 3]], masses: &[f64], radii: &[f64]) -> f64 {
    let mut e = 0.0_f64;
    for i in 0..omega.len() {
        let iner = 0.4_f64 * masses[i] * radii[i] * radii[i];
        let w = omega[i];
        e += 0.5_f64 * iner * (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
    }
    e
}

/// Total angular momentum `L_tot = sum(m_i * r_i x v_i + I_i * omega_i)`.
pub fn total_angular_momentum_with_spin_f64(state: &State64, omega: &[[f64; 3]]) -> [f64; 3] {
    let (_, _, mut l_tot) = compute_conserved_f64(state);
    for i in 0..omega.len() {
        let iner = 0.4_f64 * state.masses[i] * state.radii[i] * state.radii[i];
        l_tot[0] += iner * omega[i][0];
        l_tot[1] += iner * omega[i][1];
        l_tot[2] += iner * omega[i][2];
    }
    l_tot
}

/// Analytic normal dashpot damping for linear spring-dashpot contact.
/// `gamma_n = -2 * ln(e_n) * sqrt(m_eff * k_n / (pi^2 + ln(e_n)^2))`
pub fn damping_from_restitution(k_n: f64, e_n: f64, m_eff: f64) -> f64 {
    if k_n <= 0.0 || m_eff <= 0.0 || e_n >= 1.0 {
        return 0.0;
    }
    let e_clamped = e_n.max(1e-6);
    let ln_e = e_clamped.ln();
    -2.0 * ln_e
        * ((m_eff * k_n) / (std::f64::consts::PI * std::f64::consts::PI + ln_e * ln_e)).sqrt()
}

/// Compute SSDEM contact forces with an optional explicit-step no-overshoot impulse clamp.
/// When `clamp_dt == 0.0`, behavior is identical to `contact_forces_f64` (preserving v1/v2 parity).
pub fn contact_forces_f64(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    omega: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    params: &ContactParams,
) -> (Vec<[f64; 3]>, Vec<[f64; 3]>, f64, f64, usize) {
    contact_forces_impl(positions, velocities, omega, masses, radii, params, 0.0)
}

/// Same as `contact_forces_f64`, but clamps tangential sliding force and rolling torque
/// to half the exact two-sphere zero-slip impulse limit for step size `clamp_dt > 0.0`.
/// Prevents explicit-Verlet spin pumping at high `mu_s` while conserving `L_tot` identically.
pub fn contact_forces_clamped_f64(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    omega: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    params: &ContactParams,
    clamp_dt: f64,
) -> (Vec<[f64; 3]>, Vec<[f64; 3]>, f64, f64, usize) {
    contact_forces_impl(positions, velocities, omega, masses, radii, params, clamp_dt)
}

fn contact_forces_impl(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    omega: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    params: &ContactParams,
    clamp_dt: f64,
) -> (Vec<[f64; 3]>, Vec<[f64; 3]>, f64, f64, usize) {
    let n = positions.len();
    let mut acc = vec![[0.0_f64; 3]; n];
    let mut alpha = vec![[0.0_f64; 3]; n];
    if params.k_n <= 0.0 {
        return (acc, alpha, 0.0, 0.0, 0);
    }

    let k_n = params.k_n;
    let e_n = params.e_n;
    let c_adh = params.c_adh;
    let mu_s = params.mu_s;
    let mu_r = params.mu_r;
    let gamma_t = params.gamma_t;
    let gamma_r = params.gamma_r;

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
        let wxi = omega[i][0];
        let wyi = omega[i][1];
        let wzi = omega[i][2];
        let mi = masses[i];
        let ri = radii[i];
        let inv_mi = 1.0 / mi;
        let inv_ii = 1.0 / (0.4 * mi * ri * ri);

        for j in (i + 1)..n {
            let dx = positions[j][0] - xi;
            let dy = positions[j][1] - yi;
            let dz = positions[j][2] - zi;
            let d = (dx * dx + dy * dy + dz * dz).sqrt();
            let rj = radii[j];
            let r_sum = ri + rj;
            let delta = r_sum - d;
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
            let inv_mj = 1.0 / mj;
            let inv_ij = 1.0 / (0.4 * mj * rj * rj);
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

            let fnx = f_n * nx;
            let fny = f_n * ny;
            let fnz = f_n * nz;
            acc[i][0] -= fnx * inv_mi;
            acc[i][1] -= fny * inv_mi;
            acc[i][2] -= fnz * inv_mi;
            acc[j][0] += fnx * inv_mj;
            acc[j][1] += fny * inv_mj;
            acc[j][2] += fnz * inv_mj;

            e_spring += 0.5 * k_n * delta * delta;
            if diss_active && gamma_n > 0.0 {
                p_diss += gamma_n * v_rel_n * v_rel_n;
            }

            let f_n_load = if mu_s > 0.0 || mu_r > 0.0 {
                f_n.max(0.0)
            } else {
                0.0
            };
            if f_n_load > 0.0 {
                let d_i = d * (ri / r_sum);
                let d_j = d * (rj / r_sum);
                let wxj = omega[j][0];
                let wyj = omega[j][1];
                let wzj = omega[j][2];

                if mu_s > 0.0 {
                    let ws = [
                        wxi * d_i + wxj * d_j,
                        wyi * d_i + wyj * d_j,
                        wzi * d_i + wzj * d_j,
                    ];
                    let c = cross3(ws, [nx, ny, nz]);
                    let vrx = (velocities[j][0] - vxi) - c[0];
                    let vry = (velocities[j][1] - vyi) - c[1];
                    let vrz = (velocities[j][2] - vzi) - c[2];
                    let vr_dot_n = vrx * nx + vry * ny + vrz * nz;
                    let vtx = vrx - vr_dot_n * nx;
                    let vty = vry - vr_dot_n * ny;
                    let vtz = vrz - vr_dot_n * nz;

                    let mut ftx = -gamma_t * vtx;
                    let mut fty = -gamma_t * vty;
                    let mut ftz = -gamma_t * vtz;
                    let ft_norm = (ftx * ftx + fty * fty + ftz * ftz).sqrt();
                    let mut ft_max = mu_s * f_n_load;
                    if clamp_dt > 0.0 {
                        let vt_norm = (vtx * vtx + vty * vty + vtz * vtz).sqrt();
                        let inv_mt = inv_mi + inv_mj + d_i * d_i * inv_ii + d_j * d_j * inv_ij;
                        let ft_imp = (0.5 / inv_mt) * vt_norm / clamp_dt;
                        if ft_imp < ft_max {
                            ft_max = ft_imp;
                        }
                    }
                    if ft_norm > ft_max && ft_norm > 0.0 {
                        let scale = ft_max / ft_norm;
                        ftx *= scale;
                        fty *= scale;
                        ftz *= scale;
                    }

                    acc[i][0] -= ftx * inv_mi;
                    acc[i][1] -= fty * inv_mi;
                    acc[i][2] -= ftz * inv_mi;
                    acc[j][0] += ftx * inv_mj;
                    acc[j][1] += fty * inv_mj;
                    acc[j][2] += ftz * inv_mj;

                    let ft = [ftx, fty, ftz];
                    let ti = cross3([-d_i * nx, -d_i * ny, -d_i * nz], ft);
                    let tj = cross3([-d_j * nx, -d_j * ny, -d_j * nz], ft);
                    alpha[i][0] += ti[0] * inv_ii;
                    alpha[i][1] += ti[1] * inv_ii;
                    alpha[i][2] += ti[2] * inv_ii;
                    alpha[j][0] += tj[0] * inv_ij;
                    alpha[j][1] += tj[1] * inv_ij;
                    alpha[j][2] += tj[2] * inv_ij;

                    let p_t = -(ftx * vtx + fty * vty + ftz * vtz);
                    if p_t > 0.0 {
                        p_diss += p_t;
                    }
                }

                if mu_r > 0.0 {
                    let dwx = wxj - wxi;
                    let dwy = wyj - wyi;
                    let dwz = wzj - wzi;
                    let mut trx = -gamma_r * dwx;
                    let mut try_ = -gamma_r * dwy;
                    let mut trz = -gamma_r * dwz;
                    let tr_norm = (trx * trx + try_ * try_ + trz * trz).sqrt();
                    let r_eff = (ri * rj) / r_sum;
                    let mut tr_max = mu_r * f_n_load * r_eff;
                    if clamp_dt > 0.0 {
                        let dw_norm = (dwx * dwx + dwy * dwy + dwz * dwz).sqrt();
                        let inv_ir = inv_ii + inv_ij;
                        let tr_imp = (0.5 / inv_ir) * dw_norm / clamp_dt;
                        if tr_imp < tr_max {
                            tr_max = tr_imp;
                        }
                    }
                    if tr_norm > tr_max && tr_norm > 0.0 {
                        let scale = tr_max / tr_norm;
                        trx *= scale;
                        try_ *= scale;
                        trz *= scale;
                    }

                    alpha[i][0] -= trx * inv_ii;
                    alpha[i][1] -= try_ * inv_ii;
                    alpha[i][2] -= trz * inv_ii;
                    alpha[j][0] += trx * inv_ij;
                    alpha[j][1] += try_ * inv_ij;
                    alpha[j][2] += trz * inv_ij;

                    let p_r = -(trx * dwx + try_ * dwy + trz * dwz);
                    if p_r > 0.0 {
                        p_diss += p_r;
                    }
                }
            }
        }
    }

    (acc, alpha, e_spring, p_diss, n_contacts)
}


/// Evaluate clamped SSDEM contact forces strictly over pre-filtered canonical `(i, j)` pairs
/// (such as output from `SpatialGrid::query_pairs`). Bit-for-bit equivalent to
/// `contact_forces_clamped_f64` when `pairs` contains all overlapping pairs sorted `i < j`.
pub fn contact_forces_pairs_clamped_f64(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    omega: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    params: &ContactParams,
    clamp_dt: f64,
    pairs: &[(usize, usize)],
) -> (Vec<[f64; 3]>, Vec<[f64; 3]>, f64, f64, usize) {
    let n = positions.len();
    let mut acc = vec![[0.0_f64; 3]; n];
    let mut alpha = vec![[0.0_f64; 3]; n];
    if params.k_n <= 0.0 || pairs.is_empty() {
        return (acc, alpha, 0.0, 0.0, 0);
    }

    let k_n = params.k_n;
    let e_n = params.e_n;
    let c_adh = params.c_adh;
    let mu_s = params.mu_s;
    let mu_r = params.mu_r;
    let gamma_t = params.gamma_t;
    let gamma_r = params.gamma_r;

    let mut e_spring = 0.0_f64;
    let mut p_diss = 0.0_f64;
    let mut n_contacts = 0usize;

    for &(i, j) in pairs {
        let xi = positions[i][0];
        let yi = positions[i][1];
        let zi = positions[i][2];
        let dx = positions[j][0] - xi;
        let dy = positions[j][1] - yi;
        let dz = positions[j][2] - zi;
        let d = (dx * dx + dy * dy + dz * dz).sqrt();
        let ri = radii[i];
        let rj = radii[j];
        let r_sum = ri + rj;
        let delta = r_sum - d;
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

        let mi = masses[i];
        let mj = masses[j];
        let inv_mi = 1.0 / mi;
        let inv_mj = 1.0 / mj;
        let inv_ii = 1.0 / (0.4 * mi * ri * ri);
        let inv_ij = 1.0 / (0.4 * mj * rj * rj);
        let m_eff = (mi * mj) / (mi + mj);
        let gamma_n = damping_from_restitution(k_n, e_n, m_eff);

        let vxi = velocities[i][0];
        let vyi = velocities[i][1];
        let vzi = velocities[i][2];
        let v_rel_n = (vxi - velocities[j][0]) * nx
            + (vyi - velocities[j][1]) * ny
            + (vzi - velocities[j][2]) * nz;

        let f_raw = k_n * delta + gamma_n * v_rel_n;
        let (f_n, diss_active) = if c_adh > 0.0 {
            (f_raw - c_adh, true)
        } else if params.repulsive_clamp {
            if f_raw > 0.0 { (f_raw, true) } else { (0.0, false) }
        } else {
            (f_raw, true)
        };

        let fnx = f_n * nx;
        let fny = f_n * ny;
        let fnz = f_n * nz;
        acc[i][0] -= fnx * inv_mi;
        acc[i][1] -= fny * inv_mi;
        acc[i][2] -= fnz * inv_mi;
        acc[j][0] += fnx * inv_mj;
        acc[j][1] += fny * inv_mj;
        acc[j][2] += fnz * inv_mj;

        e_spring += 0.5 * k_n * delta * delta;
        if diss_active && gamma_n > 0.0 {
            p_diss += gamma_n * v_rel_n * v_rel_n;
        }

        let f_n_load = if mu_s > 0.0 || mu_r > 0.0 { f_n.max(0.0) } else { 0.0 };
        if f_n_load > 0.0 {
            let d_i = d * (ri / r_sum);
            let d_j = d * (rj / r_sum);
            let wxi = omega[i][0];
            let wyi = omega[i][1];
            let wzi = omega[i][2];
            let wxj = omega[j][0];
            let wyj = omega[j][1];
            let wzj = omega[j][2];

            if mu_s > 0.0 {
                let ws = [
                    wxi * d_i + wxj * d_j,
                    wyi * d_i + wyj * d_j,
                    wzi * d_i + wzj * d_j,
                ];
                let c = cross3(ws, [nx, ny, nz]);
                let vrx = (velocities[j][0] - vxi) - c[0];
                let vry = (velocities[j][1] - vyi) - c[1];
                let vrz = (velocities[j][2] - vzi) - c[2];
                let vr_dot_n = vrx * nx + vry * ny + vrz * nz;
                let vtx = vrx - vr_dot_n * nx;
                let vty = vry - vr_dot_n * ny;
                let vtz = vrz - vr_dot_n * nz;

                let mut ftx = -gamma_t * vtx;
                let mut fty = -gamma_t * vty;
                let mut ftz = -gamma_t * vtz;
                let ft_norm = (ftx * ftx + fty * fty + ftz * ftz).sqrt();
                let mut ft_max = mu_s * f_n_load;
                if clamp_dt > 0.0 {
                    let vt_norm = (vtx * vtx + vty * vty + vtz * vtz).sqrt();
                    let inv_mt = inv_mi + inv_mj + d_i * d_i * inv_ii + d_j * d_j * inv_ij;
                    let ft_imp = (0.5 / inv_mt) * vt_norm / clamp_dt;
                    if ft_imp < ft_max {
                        ft_max = ft_imp;
                    }
                }
                if ft_norm > ft_max && ft_norm > 0.0 {
                    let scale = ft_max / ft_norm;
                    ftx *= scale;
                    fty *= scale;
                    ftz *= scale;
                }

                acc[i][0] -= ftx * inv_mi;
                acc[i][1] -= fty * inv_mi;
                acc[i][2] -= ftz * inv_mi;
                acc[j][0] += ftx * inv_mj;
                acc[j][1] += fty * inv_mj;
                acc[j][2] += ftz * inv_mj;

                let ft = [ftx, fty, ftz];
                let ti = cross3([-d_i * nx, -d_i * ny, -d_i * nz], ft);
                let tj = cross3([-d_j * nx, -d_j * ny, -d_j * nz], ft);
                alpha[i][0] += ti[0] * inv_ii;
                alpha[i][1] += ti[1] * inv_ii;
                alpha[i][2] += ti[2] * inv_ii;
                alpha[j][0] += tj[0] * inv_ij;
                alpha[j][1] += tj[1] * inv_ij;
                alpha[j][2] += tj[2] * inv_ij;

                let p_t = -(ftx * vtx + fty * vty + ftz * vtz);
                if p_t > 0.0 {
                    p_diss += p_t;
                }
            }

            if mu_r > 0.0 {
                let dwx = wxj - wxi;
                let dwy = wyj - wyi;
                let dwz = wzj - wzi;
                let mut trx = -gamma_r * dwx;
                let mut try_ = -gamma_r * dwy;
                let mut trz = -gamma_r * dwz;
                let tr_norm = (trx * trx + try_ * try_ + trz * trz).sqrt();
                let r_eff = (ri * rj) / r_sum;
                let mut tr_max = mu_r * f_n_load * r_eff;
                if clamp_dt > 0.0 {
                    let dw_norm = (dwx * dwx + dwy * dwy + dwz * dwz).sqrt();
                    let inv_ir = inv_ii + inv_ij;
                    let tr_imp = (0.5 / inv_ir) * dw_norm / clamp_dt;
                    if tr_imp < tr_max {
                        tr_max = tr_imp;
                    }
                }
                if tr_norm > tr_max && tr_norm > 0.0 {
                    let scale = tr_max / tr_norm;
                    trx *= scale;
                    try_ *= scale;
                    trz *= scale;
                }

                alpha[i][0] -= trx * inv_ii;
                alpha[i][1] -= try_ * inv_ii;
                alpha[i][2] -= trz * inv_ii;
                alpha[j][0] += trx * inv_ij;
                alpha[j][1] += try_ * inv_ij;
                alpha[j][2] += trz * inv_ij;

                let p_r = -(trx * dwx + try_ * dwy + trz * dwz);
                if p_r > 0.0 {
                    p_diss += p_r;
                }
            }
        }
    }

    (acc, alpha, e_spring, p_diss, n_contacts)
}

fn total_acc_f64(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    omega: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    softening_eps: f64,
    params: &ContactParams,
) -> (Vec<[f64; 3]>, Vec<[f64; 3]>, f64, f64, usize) {
    let (mut acc_c, alpha_c, e_spring, p_diss, n_contacts) =
        contact_forces_f64(positions, velocities, omega, masses, radii, params);
    if params.use_gravity {
        let acc_g = compute_accelerations_f64(positions, masses, softening_eps);
        for i in 0..acc_c.len() {
            acc_c[i][0] += acc_g[i][0];
            acc_c[i][1] += acc_g[i][1];
            acc_c[i][2] += acc_g[i][2];
        }
    }
    (acc_c, alpha_c, e_spring, p_diss, n_contacts)
}

/// Integrate Velocity-Verlet + SSDEM normal/tangential/rolling contact forces in `fp64`.
/// If `emit_dir` is provided, writes `step_000000.json`, ... every `emit_every` steps.
pub fn run_ssdem_verlet_f64(
    state: &mut State64,
    steps: u64,
    params: &ContactParams,
    initial_omega: Option<&[[f64; 3]]>,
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

    let mut omega = match initial_omega {
        Some(w) => w.to_vec(),
        None => vec![[0.0_f64; 3]; n],
    };

    let mut e_diss = 0.0_f64;
    let (mut acc, mut alpha, mut e_spring, mut p_diss, mut n_contacts) = total_acc_f64(
        &state.positions,
        &state.velocities,
        &omega,
        &state.masses,
        &state.radii,
        eps,
        params,
    );
    let mut peak_contacts = n_contacts;

    if let Some(dir) = emit_dir {
        let json = to_json_f64(state)?;
        let fname = dir.join(format!("step_{:06}.json", state.step));
        write_json_file(&fname, &json)?;
    }

    let mut v_half = vec![[0.0_f64; 3]; n];
    let mut w_half = vec![[0.0_f64; 3]; n];
    for _ in 0..steps {
        for i in 0..n {
            v_half[i][0] = state.velocities[i][0] + half_h * acc[i][0];
            v_half[i][1] = state.velocities[i][1] + half_h * acc[i][1];
            v_half[i][2] = state.velocities[i][2] + half_h * acc[i][2];
            w_half[i][0] = omega[i][0] + half_h * alpha[i][0];
            w_half[i][1] = omega[i][1] + half_h * alpha[i][1];
            w_half[i][2] = omega[i][2] + half_h * alpha[i][2];
            state.positions[i][0] += h * v_half[i][0];
            state.positions[i][1] += h * v_half[i][1];
            state.positions[i][2] += h * v_half[i][2];
        }

        let (acc_new, alpha_new, e_spring_new, p_diss_new, n_contacts_new) = total_acc_f64(
            &state.positions,
            &v_half,
            &w_half,
            &state.masses,
            &state.radii,
            eps,
            params,
        );

        for i in 0..n {
            state.velocities[i][0] = v_half[i][0] + half_h * acc_new[i][0];
            state.velocities[i][1] = v_half[i][1] + half_h * acc_new[i][1];
            state.velocities[i][2] = v_half[i][2] + half_h * acc_new[i][2];
            omega[i][0] = w_half[i][0] + half_h * alpha_new[i][0];
            omega[i][1] = w_half[i][1] + half_h * alpha_new[i][1];
            omega[i][2] = w_half[i][2] + half_h * alpha_new[i][2];
        }

        e_diss += 0.5 * (p_diss + p_diss_new) * h;
        acc = acc_new;
        alpha = alpha_new;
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

    let e_spin_final = spin_energy_f64(&omega, &state.masses, &state.radii);
    let mut max_omega = 0.0_f64;
    for w in &omega {
        let wn = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
        if wn > max_omega {
            max_omega = wn;
        }
    }

    Ok(ContactRunSummary {
        omega,
        e_diss,
        e_spring_final: e_spring,
        e_spin_final,
        max_omega,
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

/// Two equal spheres colliding with tangential slip along y to excite spin around z.
pub fn build_oblique_two_sphere_collision(
    v_normal: f64,
    v_tangential: f64,
    radius: f64,
    separation_gap: f64,
    mass: f64,
) -> State64 {
    let half_d = radius + 0.5 * separation_gap;
    State64 {
        masses: vec![mass, mass],
        radii: vec![radius, radius],
        positions: vec![[-half_d, 0.0, 0.0], [half_d, 0.0, 0.0]],
        velocities: vec![
            [0.5 * v_normal, 0.5 * v_tangential, 0.0],
            [-0.5 * v_normal, -0.5 * v_tangential, 0.0],
        ],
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


/// Initial pile geometry, mutual escape speed, and overlap diagnostics (Phase 5d).
#[derive(Clone, Debug)]
pub struct PileGeometry {
    pub m_pile1: f64,
    pub m_pile2: f64,
    pub r_pile1: f64,
    pub r_pile2: f64,
    pub v_esc: f64,
    pub init_overlaps: usize,
    pub max_delta: f64,
    pub e_spring0: f64,
}

pub fn pile_geometry_metrics_f64(state: &State64, n_per_cluster: usize, k_n: f64) -> PileGeometry {
    let n_total = state.positions.len();
    let n_p = n_per_cluster.min(n_total);

    let mut m1 = 0.0_f64;
    let mut com1 = [0.0_f64; 3];
    for i in 0..n_p {
        let m = state.masses[i];
        m1 += m;
        for c in 0..3 {
            com1[c] += m * state.positions[i][c];
        }
    }
    if m1 > 0.0 {
        for c in 0..3 {
            com1[c] /= m1;
        }
    }

    let mut m2 = 0.0_f64;
    let mut com2 = [0.0_f64; 3];
    for i in n_p..n_total {
        let m = state.masses[i];
        m2 += m;
        for c in 0..3 {
            com2[c] += m * state.positions[i][c];
        }
    }
    if m2 > 0.0 {
        for c in 0..3 {
            com2[c] /= m2;
        }
    }

    let mut r1 = 0.0_f64;
    for i in 0..n_p {
        let dx = state.positions[i][0] - com1[0];
        let dy = state.positions[i][1] - com1[1];
        let dz = state.positions[i][2] - com1[2];
        let rr = (dx * dx + dy * dy + dz * dz).sqrt() + state.radii[i];
        if rr > r1 {
            r1 = rr;
        }
    }
    let mut r2 = 0.0_f64;
    for i in n_p..n_total {
        let dx = state.positions[i][0] - com2[0];
        let dy = state.positions[i][1] - com2[1];
        let dz = state.positions[i][2] - com2[2];
        let rr = (dx * dx + dy * dy + dz * dz).sqrt() + state.radii[i];
        if rr > r2 {
            r2 = rr;
        }
    }

    let v_esc = (2.0_f64 * (m1 + m2) / (r1 + r2).max(1e-12)).sqrt();

    let mut init_overlaps = 0usize;
    let mut max_delta = 0.0_f64;
    let mut e_spring0 = 0.0_f64;
    for i in 0..n_total {
        for j in (i + 1)..n_total {
            let dx = state.positions[j][0] - state.positions[i][0];
            let dy = state.positions[j][1] - state.positions[i][1];
            let dz = state.positions[j][2] - state.positions[i][2];
            let d = (dx * dx + dy * dy + dz * dz).sqrt();
            let ov = (state.radii[i] + state.radii[j]) - d;
            if ov > 0.0 {
                init_overlaps += 1;
                if ov > max_delta {
                    max_delta = ov;
                }
                e_spring0 += 0.5 * k_n * ov * ov;
            }
        }
    }

    PileGeometry {
        m_pile1: m1,
        m_pile2: m2,
        r_pile1: r1,
        r_pile2: r2,
        v_esc,
        init_overlaps,
        max_delta,
        e_spring0,
    }
}
