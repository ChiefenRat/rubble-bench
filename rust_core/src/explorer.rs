//! Autonomous Multi-Core Hypothesis Explorer (`rubble_bench_core` v3.6.0).
//!
//! Zero external crates: uses only `std::thread::scope`, `std::sync::{Mutex, atomic}`,
//! `std::fs`, `std::io::{BufWriter, Write}`, and `std::time`.
//!
//! Supported campaigns:
//!   - `roche_breakup`: parabolic/eccentric flyby of a 79-particle 3D FCC satellite past
//!     a massive planet (`m = 10.0`), normalized to the analytic fluid Roche limit.
//!   - `ejecta_beta`: fast compact boulder impact onto an 87-particle 3D FCC rubble-pile
//!     target, measuring the DART-style momentum enhancement factor `beta`.

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use crate::contact::{
    contact_forces_clamped_f64, contact_forces_pairs_clamped_f64, spin_energy_f64, total_angular_momentum_with_spin_f64, ContactParams,
};
use crate::snapshot::{to_json_f64, write_json_file};
use crate::spatial_grid::{Broadphase, SpatialGrid};
use crate::{compute_accelerations_f64, compute_conserved_f64, SplitMix64, State64};

const SUSPECT_TOL: f64 = 1e-9;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Campaign {
    RocheBreakup,
    EjectaBeta,
    EjectaBetaHires,
    EjectaBetaN500,
    EjectaDoubleTap,
    SpinBreakup,
    SpinBreakupN500,
}

impl Campaign {
    pub fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "roche_breakup" => Ok(Campaign::RocheBreakup),
            "ejecta_beta" => Ok(Campaign::EjectaBeta),
            "ejecta_beta_hires" => Ok(Campaign::EjectaBetaHires),
            "ejecta_beta_n500" => Ok(Campaign::EjectaBetaN500),
            "ejecta_double_tap" => Ok(Campaign::EjectaDoubleTap),
            "spin_breakup" => Ok(Campaign::SpinBreakup),
            "spin_breakup_n500" => Ok(Campaign::SpinBreakupN500),
            _ => Err(format!(
                "Unknown --explore campaign '{}'. Expected roche_breakup|ejecta_beta|spin_breakup",
                s
            )),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Campaign::RocheBreakup => "roche_breakup",
            Campaign::EjectaBeta => "ejecta_beta",
            Campaign::EjectaBetaHires => "ejecta_beta_hires",
            Campaign::EjectaBetaN500 => "ejecta_beta_n500",
            Campaign::EjectaDoubleTap => "ejecta_double_tap",
            Campaign::SpinBreakup => "spin_breakup",
            Campaign::SpinBreakupN500 => "spin_breakup_n500",
        }
    }
}

#[derive(Clone, Debug)]
struct Job {
    stage: u8,
    run_id: usize,
    seed: u64,
    // Shared parameters (unused fields set to defaults per campaign)
    q_over_r_roche: f64,
    v_imp: f64,
    impact_b: f64,
    mu_s: f64,
    mu_r: f64,
    c_adh: f64,
    e_n: f64,
    spin0: f64,
}

#[derive(Clone, Debug)]
struct RunResult {
    stage: u8,
    run_id: usize,
    seed: u64,
    q_over_r_roche: f64,
    v_imp: f64,
    impact_b: f64,
    mu_s: f64,
    mu_r: f64,
    c_adh: f64,
    e_n: f64,
    spin0: f64,
    m_lr_frac: f64,
    primary_metric: f64,   // roche: mass_loss_frac | ejecta: beta
    secondary_metric: f64, // roche: deviation_from_roche | ejecta: beta_excess
    m_ej_frac: f64,
    fragments: usize,
    max_omega: f64,
    e_diss: f64,
    dp: f64,
    dl_tot: f64,
    anomaly_score: f64,
    flag: &'static str, // "VERIFIED" or "SUSPECT_NUMERICAL"
}

fn halton(mut index: usize, base: usize) -> f64 {
    let mut f = 1.0_f64;
    let mut r = 0.0_f64;
    let bf = base as f64;
    while index > 0 {
        f /= bf;
        r += f * ((index % base) as f64);
        index /= base;
    }
    r
}

fn pack_fcc_sphere(max_r: f64, step_a: f64) -> Vec<[f64; 3]> {
    let mut pts = Vec::new();
    let n = (max_r / step_a).ceil() as i32 + 1;
    let basis = [
        [0.0_f64, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.5, 0.0, 0.5],
        [0.0, 0.5, 0.5],
    ];
    let max_r2 = max_r * max_r;
    for ix in -n..=n {
        for iy in -n..=n {
            for iz in -n..=n {
                for b in &basis {
                    let x = (ix as f64 + b[0]) * step_a;
                    let y = (iy as f64 + b[1]) * step_a;
                    let z = (iz as f64 + b[2]) * step_a;
                    if x * x + y * y + z * z <= max_r2 {
                        pts.push([x, y, z]);
                    }
                }
            }
        }
    }
    pts
}

fn vec_diff_norm(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

fn compute_fragments_subset(
    positions: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    start_idx: usize,
) -> (usize, f64, usize) {
    let total = positions.len();
    if start_idx >= total {
        return (0, 0.0, 0);
    }
    let m = total - start_idx;
    let mut parent: Vec<usize> = (0..m).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            let p = parent[parent[x]];
            parent[x] = p;
            x = p;
        }
        x
    }
    for i in 0..m {
        let pi = positions[start_idx + i];
        let ri = radii[start_idx + i];
        for j in (i + 1)..m {
            let pj = positions[start_idx + j];
            let cutoff = 1.20 * (ri + radii[start_idx + j]);
            let dx = pj[0] - pi[0];
            let dy = pj[1] - pi[1];
            let dz = pj[2] - pi[2];
            if dx * dx + dy * dy + dz * dz <= cutoff * cutoff {
                let ra = find(&mut parent, i);
                let rb = find(&mut parent, j);
                if ra != rb {
                    parent[rb] = ra;
                }
            }
        }
    }
    let mut comp_mass = vec![0.0_f64; m];
    let mut m_tot = 0.0_f64;
    for i in 0..m {
        let r = find(&mut parent, i);
        let mi = masses[start_idx + i];
        comp_mass[r] += mi;
        m_tot += mi;
    }
    let mut n_frags = 0usize;
    let mut m_max = 0.0_f64;
    let mut best_root = 0usize;
    for (idx, &cm) in comp_mass.iter().enumerate() {
        if cm > 0.0 {
            n_frags += 1;
            if cm > m_max {
                m_max = cm;
                best_root = idx;
            }
        }
    }
    let m_lr = if m_tot > 0.0 { m_max / m_tot } else { 0.0 };
    (n_frags, m_lr, best_root)
}

fn find_root_ro(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        let p = parent[parent[x]];
        parent[x] = p;
        x = p;
    }
    x
}

fn total_acc(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    omega: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    eps: f64,
    params: &ContactParams,
    clamp_dt: f64,
    grid: &mut SpatialGrid,
) -> (Vec<[f64; 3]>, Vec<[f64; 3]>, f64, f64, usize) {
    let (mut acc_c, alpha_c, e_spring, p_diss, n_contacts) = if Broadphase::Auto.use_grid(positions.len()) {
        let pairs = grid.query_pairs(positions, radii);
        contact_forces_pairs_clamped_f64(
            positions, velocities, omega, masses, radii, params, clamp_dt, pairs,
        )
    } else {
        contact_forces_clamped_f64(positions, velocities, omega, masses, radii, params, clamp_dt)
    };
    let acc_g = compute_accelerations_f64(positions, masses, eps);
    for i in 0..acc_c.len() {
        acc_c[i][0] += acc_g[i][0];
        acc_c[i][1] += acc_g[i][1];
        acc_c[i][2] += acc_g[i][2];
    }
    (acc_c, alpha_c, e_spring, p_diss, n_contacts)
}

fn write_extended_snapshot(
    path: &Path,
    state: &State64,
    omega: &[[f64; 3]],
    e_diss: f64,
) -> Result<(), String> {
    let (_, _, l_orb) = compute_conserved_f64(state);
    let mut l_spin = [0.0_f64; 3];
    for i in 0..omega.len() {
        let iner = 0.4_f64 * state.masses[i] * state.radii[i] * state.radii[i];
        l_spin[0] += iner * omega[i][0];
        l_spin[1] += iner * omega[i][1];
        l_spin[2] += iner * omega[i][2];
    }
    let l_tot = [l_orb[0] + l_spin[0], l_orb[1] + l_spin[1], l_orb[2] + l_spin[2]];
    let base_json = to_json_f64(state)?;
    let trimmed = base_json.trim_end();
    let mut ext = String::with_capacity(trimmed.len() + omega.len() * 64 + 256);
    if let Some(prefix) = trimmed.strip_suffix('}') {
        ext.push_str(prefix);
        ext.push_str(",\"omegas\":[");
        for (i, w) in omega.iter().enumerate() {
            if i > 0 {
                ext.push(',');
            }
            ext.push_str(&format!("[{:.12e},{:.12e},{:.12e}]", w[0], w[1], w[2]));
        }
        ext.push_str(&format!(
            "],\"angular_momentum_spin\":[{:.17e},{:.17e},{:.17e}],\"angular_momentum_total\":[{:.17e},{:.17e},{:.17e}],\"e_diss\":{:.17e}}}\n",
            l_spin[0], l_spin[1], l_spin[2], l_tot[0], l_tot[1], l_tot[2], e_diss
        ));
    } else {
        ext.push_str(&base_json);
    }
    write_json_file(path, &ext)
}

fn simulate_job(
    campaign: Campaign,
    job: &Job,
    replay_dir: Option<&Path>,
    grid: &mut SpatialGrid,
) -> RunResult {
    let mut rng = SplitMix64::new(job.seed);
    let mut masses: Vec<f64> = Vec::new();
    let mut radii: Vec<f64> = Vec::new();
    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut velocities: Vec<[f64; 3]> = Vec::new();
    let mut omega: Vec<[f64; 3]> = Vec::new();

    let (dt, eps, steps, params, p_imp0_x) = match campaign {
        Campaign::RocheBreakup => {
            let m_p = 10.0_f64;
            let r_p = 0.72_f64;
            let m_s = 0.14_f64; // Porous rubble-pile satellite (d_Roche ~ 4.56)
            let r_s = 0.45_f64;
            // Analytic fluid Roche limit: d_Roche = 2.44 * R_p * (rho_p / rho_s)^(1/3)
            let rho_p = m_p / (r_p * r_p * r_p);
            let rho_s = m_s / (r_s * r_s * r_s);
            let d_roche = 2.44_f64 * r_p * (rho_p / rho_s).cbrt();
            let q = (job.q_over_r_roche * d_roche).max(r_p + r_s + 0.15);

            // Start on an exact parabolic flyby (e=1) close enough that t_end=6.0 sweeps well past periapsis
            let r0 = 1.55_f64 * d_roche;
            let cos_f = (2.0 * q / r0 - 1.0).clamp(-0.98, 0.98);
            let sin_f = (1.0 - cos_f * cos_f).max(0.0).sqrt();
            let cx = -r0 * sin_f;
            let cy = r0 * cos_f;
            // Parabolic speed and velocity components from angular momentum h = sqrt(2 * m_p * q)
            let h_ang = (2.0 * m_p * q).sqrt();
            let v_t = h_ang / r0;
            let v_r = -(2.0 * m_p / r0 - v_t * v_t).max(0.0).sqrt();
            let ur_x = cx / r0;
            let ur_y = cy / r0;
            let ut_x = -ur_y;
            let ut_y = ur_x;
            let vx0 = v_r * ur_x + v_t * ut_x;
            let vy0 = v_r * ur_y + v_t * ut_y;

            // Central massive planet at index 0
            masses.push(m_p);
            radii.push(r_p);
            positions.push([0.0, 0.0, 0.0]);
            velocities.push([0.0, 0.0, 0.0]);
            omega.push([0.0, 0.0, 0.0]);

            // 79-particle 3D FCC satellite with mild seed jitter (still overlap-free)
            let pts = pack_fcc_sphere(0.45, 0.27);
            let mp = m_s / (pts.len() as f64);
            for pt in pts {
                let jx = 0.004 * rng.next_signed();
                let jy = 0.004 * rng.next_signed();
                let jz = 0.004 * rng.next_signed();
                let rx = pt[0] + jx;
                let ry = pt[1] + jy;
                let rz = pt[2] + jz;
                masses.push(mp);
                radii.push(0.088);
                positions.push([cx + rx, cy + ry, rz]);
                // Rigid-body rotation around z: v = v0 + spin0 x r
                velocities.push([vx0 - job.spin0 * ry, vy0 + job.spin0 * rx, 0.0]);
                omega.push([0.0, 0.0, job.spin0]);
            }

            let p = ContactParams {
                k_n: 25.0,
                e_n: 0.45,
                c_adh: job.c_adh,
                mu_s: job.mu_s,
                mu_r: job.mu_r,
                gamma_t: 10.0,
                gamma_r: 0.8,
                use_gravity: true,
                repulsive_clamp: false,
            };
            // Tighten dt for high sliding friction (mu_s > 0.60) where explicit damping is stiffest
            let (dt_use, steps_use) = if job.mu_s > 0.60 {
                (0.0025_f64, 2400usize)
            } else {
                (0.005_f64, 1200usize)
            };
            (dt_use, 0.05_f64, steps_use, p, 0.0_f64)
        }
        Campaign::EjectaBeta => {
            // 87-particle 3D FCC target centered near origin
            let pts = pack_fcc_sphere(0.52, 0.30);
            let m_t = 1.0_f64;
            let mp = m_t / (pts.len() as f64);
            for pt in pts {
                let rx = pt[0] + 0.004 * rng.next_signed();
                let ry = pt[1] + 0.004 * rng.next_signed();
                let rz = pt[2] + 0.004 * rng.next_signed();
                masses.push(mp);
                radii.push(0.100);
                positions.push([rx, ry, rz]);
                velocities.push([0.0, 0.0, 0.0]);
                omega.push([0.0, 0.0, 0.0]);
            }
            // Fast compact boulder projectile at index 87
            let m_imp = 0.04_f64;
            let y_off = job.impact_b * 0.52;
            masses.push(m_imp);
            radii.push(0.115);
            positions.push([-1.15, y_off, 0.0]);
            velocities.push([job.v_imp, 0.0, 0.0]);
            omega.push([0.0, 0.0, 0.0]);

            let dt_use = if job.v_imp >= 5.0 {
                0.0012
            } else if job.v_imp >= 3.2 {
                0.0015
            } else {
                0.0025
            };
            let steps_use = ((1.25_f64) / dt_use).round() as usize;
            let p = ContactParams {
                k_n: 80.0,
                e_n: job.e_n,
                c_adh: job.c_adh,
                mu_s: job.mu_s,
                mu_r: 0.04,
                gamma_t: 18.0,
                gamma_r: 1.2,
                use_gravity: true,
                repulsive_clamp: false,
            };
            (dt_use, 0.04_f64, steps_use, p, m_imp * job.v_imp)
        }
        Campaign::EjectaBetaHires => {
            // High-resolution N=249 3D FCC target (1 grain ~ 0.0040 mass, vs 0.0115 legacy) + 1 impactor (N=250 on SpatialGrid)
            let pts = pack_fcc_sphere(0.52, 0.208);
            let m_t = 1.0_f64;
            let mp = m_t / (pts.len() as f64);
            for pt in pts {
                let rx = pt[0] + 0.002 * rng.next_signed();
                let ry = pt[1] + 0.002 * rng.next_signed();
                let rz = pt[2] + 0.002 * rng.next_signed();
                masses.push(mp);
                radii.push(0.072);
                positions.push([rx, ry, rz]);
                velocities.push([0.0, 0.0, 0.0]);
                omega.push([0.0, 0.0, 0.0]);
            }
            let m_imp = 0.04_f64;
            let y_off = job.impact_b * 0.52;
            masses.push(m_imp);
            radii.push(0.095);
            positions.push([-1.05, y_off, 0.0]);
            velocities.push([job.v_imp, 0.0, 0.0]);
            omega.push([0.0, 0.0, 0.0]);

            let dt_use = if job.v_imp >= 5.0 {
                0.0012
            } else if job.v_imp >= 3.2 {
                0.0015
            } else {
                0.0025
            };
            let steps_use = ((1.10_f64) / dt_use).round() as usize;
            let p = ContactParams {
                k_n: 80.0,
                e_n: job.e_n,
                c_adh: job.c_adh,
                mu_s: job.mu_s,
                mu_r: 0.04,
                gamma_t: 18.0,
                gamma_r: 1.2,
                use_gravity: true,
                repulsive_clamp: false,
            };
            (dt_use, 0.04_f64, steps_use, p, m_imp * job.v_imp)
        }
        Campaign::EjectaBetaN500 => {
            // N=531 3D FCC target (1 grain ~ 0.00188 mass) + 1 impactor (N=532 on SpatialGrid)
            let pts = pack_fcc_sphere(0.52, 0.1664);
            let m_t = 1.0_f64;
            let mp = m_t / (pts.len() as f64);
            for pt in pts {
                let rx = pt[0] + 0.0015 * rng.next_signed();
                let ry = pt[1] + 0.0015 * rng.next_signed();
                let rz = pt[2] + 0.0015 * rng.next_signed();
                masses.push(mp);
                radii.push(0.058);
                positions.push([rx, ry, rz]);
                velocities.push([0.0, 0.0, 0.0]);
                omega.push([0.0, 0.0, 0.0]);
            }
            let m_imp = 0.04_f64;
            let y_off = job.impact_b * 0.52;
            masses.push(m_imp);
            radii.push(0.095);
            positions.push([-1.05, y_off, 0.0]);
            velocities.push([job.v_imp, 0.0, 0.0]);
            omega.push([0.0, 0.0, 0.0]);

            let dt_use = if job.v_imp >= 5.0 {
                0.0012
            } else if job.v_imp >= 3.2 {
                0.0015
            } else {
                0.0025
            };
            let steps_use = ((1.10_f64) / dt_use).round() as usize;
            let p = ContactParams {
                k_n: 80.0,
                e_n: job.e_n,
                c_adh: job.c_adh,
                mu_s: job.mu_s,
                mu_r: 0.04,
                gamma_t: 18.0,
                gamma_r: 1.2,
                use_gravity: true,
                repulsive_clamp: false,
            };
            (dt_use, 0.04_f64, steps_use, p, m_imp * job.v_imp)
        }
        Campaign::EjectaDoubleTap => {
            // N=249 3D FCC target + 2 compact impactors = 251 total bodies on SpatialGrid.
            // Impactor #2 starts at x = -1.05 - v_imp * t_delay with v_x = v_imp (ZERO mid-run impulse,
            // preserving exact |dP| and |dL_tot| ~ 1e-15 from t=0 to t_end).
            let pts = pack_fcc_sphere(0.52, 0.208);
            let m_t = 1.0_f64;
            let mp = m_t / (pts.len() as f64);
            for pt in pts {
                let rx = pt[0] + 0.002 * rng.next_signed();
                let ry = pt[1] + 0.002 * rng.next_signed();
                let rz = pt[2] + 0.002 * rng.next_signed();
                masses.push(mp);
                radii.push(0.072);
                positions.push([rx, ry, rz]);
                velocities.push([0.0, 0.0, 0.0]);
                omega.push([0.0, 0.0, 0.0]);
            }
            let m_imp = 0.04_f64;
            let y_off = job.impact_b * 0.52;
            let t_delay = job.q_over_r_roche.clamp(0.8, 3.5);
            // Impactor #1
            masses.push(m_imp);
            radii.push(0.095);
            positions.push([-1.05, y_off, 0.0]);
            velocities.push([job.v_imp, 0.0, 0.0]);
            omega.push([0.0, 0.0, 0.0]);
            // Impactor #2
            masses.push(m_imp);
            radii.push(0.095);
            positions.push([-1.05 - job.v_imp * t_delay, y_off, 0.0]);
            velocities.push([job.v_imp, 0.0, 0.0]);
            omega.push([0.0, 0.0, 0.0]);

            let dt_use = if job.v_imp >= 4.5 { 0.0014 } else { 0.0020 };
            let t_hit1 = (1.05_f64 - 0.52_f64) / job.v_imp.max(0.5);
            let t_end = t_hit1 + t_delay + 0.90;
            let steps_use = (t_end / dt_use).round() as usize;
            let p = ContactParams {
                k_n: 80.0,
                e_n: job.e_n,
                c_adh: job.c_adh,
                mu_s: job.mu_s,
                mu_r: 0.04,
                gamma_t: 18.0,
                gamma_r: 1.2,
                use_gravity: true,
                repulsive_clamp: false,
            };
            (dt_use, 0.04_f64, steps_use, p, m_imp * job.v_imp)
        }
        Campaign::SpinBreakupN500 => {
            // N=531 near-touching 3D FCC rubble-pile sphere (M=1.0, R=1.0 => omega_c=1.0).
            // Same r/step_a ratio (~0.344) as N=249 for clean N-scaling comparison on SpatialGrid.
            let pts = pack_fcc_sphere(1.0, 0.320);
            let m_tot = 1.0_f64;
            let mp = m_tot / (pts.len() as f64);
            let w0 = job.spin0;
            for pt in pts {
                let rx = pt[0] + 0.001 * rng.next_signed();
                let ry = pt[1] + 0.001 * rng.next_signed();
                let rz = pt[2] + 0.001 * rng.next_signed();
                masses.push(mp);
                radii.push(0.110);
                positions.push([rx, ry, rz]);
                velocities.push([-w0 * ry, w0 * rx, 0.0]);
                omega.push([0.0, 0.0, w0]);
            }
            let p = ContactParams {
                k_n: 28.0,
                e_n: 0.40,
                c_adh: job.c_adh,
                mu_s: job.mu_s,
                mu_r: job.mu_r,
                gamma_t: 8.0,
                gamma_r: 0.6,
                use_gravity: true,
                repulsive_clamp: false,
            };
            (0.006_f64, 0.06_f64, 500usize, p, 0.0_f64)
        }
        Campaign::SpinBreakup => {
            // N=249 near-touching 3D FCC rubble-pile sphere (M=1.0, R=1.0 => omega_c=1.0).
            // Uses SpatialGrid (N >= 100) for contact broad-phase + exact clamped damping.
            let pts = pack_fcc_sphere(1.0, 0.40);
            let m_tot = 1.0_f64;
            let mp = m_tot / (pts.len() as f64);
            let w0 = job.spin0; // units of critical disruption spin omega_c = sqrt(G*M/R^3) = 1.0
            for pt in pts {
                let rx = pt[0] + 0.001 * rng.next_signed();
                let ry = pt[1] + 0.001 * rng.next_signed();
                let rz = pt[2] + 0.001 * rng.next_signed();
                masses.push(mp);
                radii.push(0.138);
                positions.push([rx, ry, rz]);
                velocities.push([-w0 * ry, w0 * rx, 0.0]);
                omega.push([0.0, 0.0, w0]);
            }
            let p = ContactParams {
                k_n: 28.0,
                e_n: 0.40,
                c_adh: job.c_adh,
                mu_s: job.mu_s,
                mu_r: job.mu_r,
                gamma_t: 8.0,
                gamma_r: 0.6,
                use_gravity: true,
                repulsive_clamp: false,
            };
            (0.006_f64, 0.06_f64, 500usize, p, 0.0_f64)
        }
    };

    let mut state = State64 {
        masses,
        radii,
        positions,
        velocities,
        step: 0,
        time_code: 0.0,
        seed: job.seed,
        softening_eps: eps,
        dt,
        integrator: String::from("velocity_verlet_ssdem"),
    };
    let n = state.positions.len();
    let (_, p0, _) = compute_conserved_f64(&state);
    let l0_tot = total_angular_momentum_with_spin_f64(&state, &omega);

    let init_clamp_dt = if matches!(campaign, Campaign::SpinBreakup | Campaign::SpinBreakupN500) { dt * 0.25 } else { dt };
    let (mut acc, mut alpha, mut _e_spring, mut p_diss, mut n_contacts) = total_acc(
        &state.positions,
        &state.velocities,
        &omega,
        &state.masses,
        &state.radii,
        eps,
        &params,
        init_clamp_dt,
        grid,
    );
    let mut e_diss = 0.0_f64;
    let mut v_half = vec![[0.0_f64; 3]; n];
    let mut w_half = vec![[0.0_f64; 3]; n];

    let emit_every = 10usize;
    if let Some(dir) = replay_dir {
        let _ = fs::create_dir_all(dir);
        let _ = write_extended_snapshot(&dir.join("step_0000.json"), &state, &omega, e_diss);
    }
    let mut replay_idx = 1usize;
    let dtap_snap_step = if campaign == Campaign::EjectaDoubleTap {
        let t_delay = job.q_over_r_roche.clamp(0.8, 3.5);
        let t_hit1 = (1.05_f64 - 0.52_f64) / job.v_imp.max(0.5);
        let s_snap = ((t_hit1 + 0.72 * t_delay) / dt).round() as usize;
        s_snap.min(steps / 2).max(1)
    } else {
        usize::MAX
    };
    let mut dtap_px1 = 0.0_f64;

    for s in 1..=steps {
        // Contact-aware sub-stepping strictly on SpinBreakup (fixes F-011 dt sensitivity:
        // runs at converged dt_eff = 0.0015 whenever contacts are active, skipping sub-steps
        // during contact-free flight). Legacy campaigns always run substeps = 1 for exact parity.
        let substeps = if matches!(campaign, Campaign::SpinBreakup | Campaign::SpinBreakupN500) && n_contacts > 0 { 4usize } else { 1usize };
        let h = dt / (substeps as f64);
        let half_h = 0.5 * h;
        for _ in 0..substeps {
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
            let (acc_new, alpha_new, e_spring_new, p_diss_new, nc_new) = total_acc(
                &state.positions,
                &v_half,
                &w_half,
                &state.masses,
                &state.radii,
                eps,
                &params,
                h,
                grid,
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
            _e_spring = e_spring_new;
            p_diss = p_diss_new;
            n_contacts = nc_new;
        }
        state.step = s as u64;
        state.time_code = (s as f64) * dt;
        if s == dtap_snap_step {
            let target_n = n - 2;
            let mut parent: Vec<usize> = (0..target_n).collect();
            for i in 0..target_n {
                let pi = state.positions[i];
                let ri = state.radii[i];
                for j in (i + 1)..target_n {
                    let pj = state.positions[j];
                    let cutoff = 1.20 * (ri + state.radii[j]);
                    let dx = pj[0] - pi[0];
                    let dy = pj[1] - pi[1];
                    let dz = pj[2] - pi[2];
                    if dx * dx + dy * dy + dz * dz <= cutoff * cutoff {
                        let ra = find_root_ro(&mut parent, i);
                        let rb = find_root_ro(&mut parent, j);
                        if ra != rb {
                            parent[rb] = ra;
                        }
                    }
                }
            }
            let mut comp_mass = vec![0.0_f64; target_n];
            let mut comp_px = vec![0.0_f64; target_n];
            for i in 0..target_n {
                let r = find_root_ro(&mut parent, i);
                let m = state.masses[i];
                comp_mass[r] += m;
                comp_px[r] += m * state.velocities[i][0];
            }
            let mut m_max = 0.0_f64;
            for idx in 0..target_n {
                if comp_mass[idx] > m_max {
                    m_max = comp_mass[idx];
                    dtap_px1 = comp_px[idx];
                }
            }
        }

        if let Some(dir) = replay_dir {
            if s % emit_every == 0 || s == steps {
                let fname = dir.join(format!("step_{:04}.json", replay_idx));
                let _ = write_extended_snapshot(&fname, &state, &omega, e_diss);
                replay_idx += 1;
            }
        } else if matches!(campaign, Campaign::SpinBreakup | Campaign::SpinBreakupN500) && s >= 180 && s % 60 == 0 {
            // Lever #2 safe early-stop: stop early only when body is clearly intact
            // with zero shedding after settling OR already catastrophically disrupted.
            let mut max_r2 = 0.0_f64;
            for p in &state.positions {
                let r2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
                if r2 > max_r2 {
                    max_r2 = r2;
                }
            }
            if max_r2 < 1.25 * 1.25 {
                break;
            }
            let (_, mlr_chk, _) =
                compute_fragments_subset(&state.positions, &state.masses, &state.radii, 0);
            if 1.0 - mlr_chk > 0.90 {
                break;
            }
        }
    }

    let (_, p1, _) = compute_conserved_f64(&state);
    let l1_tot = total_angular_momentum_with_spin_f64(&state, &omega);
    let _e_spin = spin_energy_f64(&omega, &state.masses, &state.radii);
    let dp = vec_diff_norm(p1, p0);
    let dl_tot = vec_diff_norm(l1_tot, l0_tot);
    let mut max_w = 0.0_f64;
    for w in &omega {
        let wn = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
        if wn > max_w {
            max_w = wn;
        }
    }
    let finite_ok = dp.is_finite() && dl_tot.is_finite() && e_diss.is_finite() && max_w.is_finite();
    let omega_limit = match campaign {
        Campaign::RocheBreakup => 50.0_f64,
        Campaign::EjectaBeta | Campaign::EjectaBetaHires | Campaign::EjectaBetaN500 | Campaign::EjectaDoubleTap => 80.0_f64,
        Campaign::SpinBreakup | Campaign::SpinBreakupN500 => 50.0_f64,
    };
    let flag = if !finite_ok || dp > SUSPECT_TOL || dl_tot > SUSPECT_TOL {
        "SUSPECT_NUMERICAL"
    } else if max_w > omega_limit {
        "SUSPECT_FRICTION_INSTABILITY"
    } else {
        "VERIFIED"
    };

    let (m_lr_frac, primary_metric, secondary_metric, m_ej_frac, fragments, anomaly_score) =
        match campaign {
            Campaign::RocheBreakup => {
                // Exclude central planet (index 0) from satellite fragment analysis
                let (frags, mlr, _) =
                    compute_fragments_subset(&state.positions, &state.masses, &state.radii, 1);
                let mass_loss = (1.0 - mlr).max(0.0);
                // Fluid baseline: disruption sharp step at q/R_roche <= 1.0
                let fluid_pred = if job.q_over_r_roche <= 1.0 { 1.0 } else { 0.0 };
                let dev = (mass_loss - fluid_pred).abs();
                // Reward active tidal stripping, transition cliff (mass_loss ~ 0.5), and multi-fragment breakup.
                // Intact runs (mass_loss == 0, frags == 1) score 0.0 so Stage 2 never ties on flat intact space.
                let trans_bonus = (1.0 - (mass_loss - 0.5).abs() * 2.0).max(0.0);
                let active_bonus = if mass_loss > 0.0 {
                    0.35 + 0.45 * mass_loss
                } else {
                    0.0
                };
                let frag_bonus = ((frags.saturating_sub(1)) as f64 / 20.0).min(0.8);
                let score = active_bonus + 0.85 * trans_bonus + frag_bonus;
                (mlr, mass_loss, dev, mass_loss, frags, score)
            }
            Campaign::EjectaBeta | Campaign::EjectaBetaHires | Campaign::EjectaBetaN500 => {
                let target_n = n - 1;
                // Compute largest remnant momentum along +x among target particles
                let mut parent: Vec<usize> = (0..target_n).collect();
                for i in 0..target_n {
                    let pi = state.positions[i];
                    let ri = state.radii[i];
                    for j in (i + 1)..target_n {
                        let pj = state.positions[j];
                        let cutoff = 1.20 * (ri + state.radii[j]);
                        let dx = pj[0] - pi[0];
                        let dy = pj[1] - pi[1];
                        let dz = pj[2] - pi[2];
                        if dx * dx + dy * dy + dz * dz <= cutoff * cutoff {
                            let ra = find_root_ro(&mut parent, i);
                            let rb = find_root_ro(&mut parent, j);
                            if ra != rb {
                                parent[rb] = ra;
                            }
                        }
                    }
                }
                let mut comp_mass = vec![0.0_f64; target_n];
                let mut comp_px = vec![0.0_f64; target_n];
                let mut m_tot = 0.0_f64;
                for i in 0..target_n {
                    let r = find_root_ro(&mut parent, i);
                    let m = state.masses[i];
                    comp_mass[r] += m;
                    comp_px[r] += m * state.velocities[i][0];
                    m_tot += m;
                }
                let mut frags = 0usize;
                let mut m_max = 0.0_f64;
                let mut px_lr = 0.0_f64;
                for idx in 0..target_n {
                    if comp_mass[idx] > 0.0 {
                        frags += 1;
                        if comp_mass[idx] > m_max {
                            m_max = comp_mass[idx];
                            px_lr = comp_px[idx];
                        }
                    }
                }
                let mlr = if m_tot > 0.0 { m_max / m_tot } else { 0.0 };
                let m_ej = (1.0 - mlr).max(0.0);
                let beta = if p_imp0_x > 1e-12 {
                    px_lr / p_imp0_x
                } else {
                    0.0
                };
                let beta_excess = beta - 1.0;
                // Reward positive momentum enhancement (beta > 1), active ejecta (m_ej > 0), and fragmentation.
                // Dead low-speed impacts (beta < 1, m_ej == 0, frags == 1) score 0.0 instead of dominating via |beta-1|.
                let beta_pos = beta_excess.max(0.0);
                let ej_bonus = 1.2 * m_ej;
                let frag_bonus = ((frags.saturating_sub(1)) as f64 / 20.0).min(0.6);
                let active_cliff = if m_ej > 0.0 {
                    0.25 * (-(beta_excess.abs() * 2.0)).exp()
                } else {
                    0.0
                };
                let score = 1.8 * beta_pos + ej_bonus + frag_bonus + active_cliff;
                (mlr, beta, beta_excess, m_ej, frags, score)
            }
            Campaign::EjectaDoubleTap => {
                let target_n = n - 2;
                let mut parent: Vec<usize> = (0..target_n).collect();
                for i in 0..target_n {
                    let pi = state.positions[i];
                    let ri = state.radii[i];
                    for j in (i + 1)..target_n {
                        let pj = state.positions[j];
                        let cutoff = 1.20 * (ri + state.radii[j]);
                        let dx = pj[0] - pi[0];
                        let dy = pj[1] - pi[1];
                        let dz = pj[2] - pi[2];
                        if dx * dx + dy * dy + dz * dz <= cutoff * cutoff {
                            let ra = find_root_ro(&mut parent, i);
                            let rb = find_root_ro(&mut parent, j);
                            if ra != rb {
                                parent[rb] = ra;
                            }
                        }
                    }
                }
                let mut comp_mass = vec![0.0_f64; target_n];
                let mut comp_px = vec![0.0_f64; target_n];
                let mut m_tot = 0.0_f64;
                for i in 0..target_n {
                    let r = find_root_ro(&mut parent, i);
                    let m = state.masses[i];
                    comp_mass[r] += m;
                    comp_px[r] += m * state.velocities[i][0];
                    m_tot += m;
                }
                let mut frags = 0usize;
                let mut m_max = 0.0_f64;
                let mut px_lr = 0.0_f64;
                for idx in 0..target_n {
                    if comp_mass[idx] > 0.0 {
                        frags += 1;
                        if comp_mass[idx] > m_max {
                            m_max = comp_mass[idx];
                            px_lr = comp_px[idx];
                        }
                    }
                }
                let mlr = if m_tot > 0.0 { m_max / m_tot } else { 0.0 };
                let m_ej = (1.0 - mlr).max(0.0);
                let beta1 = if p_imp0_x > 1e-12 { dtap_px1 / p_imp0_x } else { 0.0 };
                let beta2 = if p_imp0_x > 1e-12 { (px_lr - dtap_px1) / p_imp0_x } else { 0.0 };
                let beta_tot = 0.5 * (beta1 + beta2);
                let delta_beta = beta2 - beta1;
                // Reward multi-grain plumes + large |delta_beta| + high total momentum enhancement
                let ej_bonus = 1.2 * m_ej;
                let frag_bonus = ((frags.saturating_sub(1)) as f64 / 20.0).min(0.8);
                let db_bonus = 1.1 * delta_beta.abs().min(1.5);
                let bt_bonus = 1.2 * (beta_tot - 1.0).max(0.0);
                let score = ej_bonus + frag_bonus + db_bonus + bt_bonus;
                (mlr, beta_tot, delta_beta, m_ej, frags, score)
            }
            Campaign::SpinBreakup | Campaign::SpinBreakupN500 => {
                let (frags, mlr, _) =
                    compute_fragments_subset(&state.positions, &state.masses, &state.radii, 0);
                let mass_loss = (1.0 - mlr).max(0.0);
                let fluid_pred = if job.spin0 >= 1.0 { 1.0 } else { 0.0 };
                let dev = (mass_loss - fluid_pred).abs();
                let trans_bonus = (1.0 - (mass_loss - 0.5).abs() * 2.0).max(0.0);
                let active_bonus = if mass_loss > 0.0 {
                    0.35 + 0.45 * mass_loss
                } else {
                    0.0
                };
                let frag_bonus = ((frags.saturating_sub(1)) as f64 / 25.0).min(0.8);
                let score = active_bonus + 0.85 * trans_bonus + frag_bonus;
                (mlr, mass_loss, dev, mass_loss, frags, score)
            }
        };

    RunResult {
        stage: job.stage,
        run_id: job.run_id,
        seed: job.seed,
        q_over_r_roche: job.q_over_r_roche,
        v_imp: job.v_imp,
        impact_b: job.impact_b,
        mu_s: job.mu_s,
        mu_r: job.mu_r,
        c_adh: job.c_adh,
        e_n: job.e_n,
        spin0: job.spin0,
        m_lr_frac,
        primary_metric,
        secondary_metric,
        m_ej_frac,
        fragments,
        max_omega: max_w,
        e_diss,
        dp,
        dl_tot,
        anomaly_score,
        flag,
    }
}

fn build_stage1_jobs(campaign: Campaign, count: usize, base_seed: u64) -> Vec<Job> {
    let mut jobs = Vec::with_capacity(count);
    for idx in 0..count {
        let h1 = halton(idx + 1, 2);
        let h2 = halton(idx + 1, 3);
        let h3 = halton(idx + 1, 5);
        let h4 = halton(idx + 1, 7);
        let h5 = halton(idx + 1, 11);
        let seed = base_seed.wrapping_add((idx as u64).wrapping_mul(1009));
        let job = match campaign {
            Campaign::RocheBreakup => Job {
                stage: 1,
                run_id: idx + 1,
                seed,
                q_over_r_roche: 0.28 + 0.80 * h1, // 0.28 .. 1.08 (brackets full breakup cliff)
                v_imp: 0.0,
                impact_b: 0.0,
                mu_s: 0.90 * h2,                 // 0.00 .. 0.90
                mu_r: 0.15 * h3,                 // 0.00 .. 0.15
                c_adh: 0.025 * h4,               // 0.000 .. 0.025 (calibrated to m_s=0.14 binding)
                e_n: 0.45,
                spin0: -0.50 + 1.00 * h5,        // -0.50 .. +0.50
            },
            Campaign::EjectaBeta | Campaign::EjectaBetaHires | Campaign::EjectaBetaN500 => Job {
                stage: 1,
                run_id: idx + 1,
                seed,
                q_over_r_roche: 0.0,
                v_imp: 1.2 + 5.8 * h1,           // 1.2 .. 7.0 (brackets beta > 1 peak)
                impact_b: 0.50 * h2,             // 0.00 .. 0.50
                mu_s: 0.90 * h3,                 // 0.00 .. 0.90
                mu_r: 0.04,
                c_adh: 0.15 * h4,                // 0.00 .. 0.15
                e_n: 0.25 + 0.65 * h5,           // 0.25 .. 0.90
                spin0: 0.0,
            },
            Campaign::EjectaDoubleTap => Job {
                stage: 1,
                run_id: idx + 1,
                seed,
                q_over_r_roche: 1.0 + 2.0 * h5,    // t_delay in 1.0 .. 3.0 (stored in unused column)
                v_imp: 1.5 + 5.0 * h1,             // 1.5 .. 6.5
                impact_b: 0.45 * h2,               // 0.00 .. 0.45
                mu_s: 0.90 * h3,                   // 0.00 .. 0.90
                mu_r: 0.04,
                c_adh: 0.14 * h4,                  // 0.00 .. 0.14
                e_n: 0.20 + 0.50 * halton(idx + 1, 13), // 0.20 .. 0.70
                spin0: 0.0,
            },
            Campaign::SpinBreakup | Campaign::SpinBreakupN500 => Job {
                stage: 1,
                run_id: idx + 1,
                seed,
                q_over_r_roche: 0.0,
                v_imp: 0.0,
                impact_b: 0.0,
                mu_s: 0.90 * h2,                 // 0.00 .. 0.90
                mu_r: 0.15 * h3,                 // 0.00 .. 0.15
                c_adh: 0.080 * h4,               // 0.000 .. 0.080
                e_n: 0.40,
                spin0: 0.40 + 1.80 * h1,         // 0.40 .. 2.20 (in units of omega_c)
            },
        };
        jobs.push(job);
    }
    jobs
}

const MAX_ELITES: usize = 256;
const ELITE_DEDUP_SEP: f64 = 0.08;
const PICK_MIN_SEP: f64 = 0.12;
const TOP_REPLAY_POOL: usize = 10;
const PROGRESS_INTERVAL_SEC: f64 = 1.0;
const CHECKPOINT_INTERVAL_SEC: f64 = 60.0;
const FLUSH_EVERY_ROWS: usize = 64;

fn normalized_dist(campaign: Campaign, a: &RunResult, b: &RunResult) -> f64 {
    match campaign {
        Campaign::RocheBreakup => {
            let d1 = (a.q_over_r_roche - b.q_over_r_roche) / 0.80;
            let d2 = (a.mu_s - b.mu_s) / 0.90;
            let d3 = (a.c_adh - b.c_adh) / 0.025;
            let d4 = (a.spin0 - b.spin0) / 1.00;
            (d1 * d1 + d2 * d2 + d3 * d3 + d4 * d4).sqrt()
        }
        Campaign::EjectaBeta | Campaign::EjectaBetaHires | Campaign::EjectaBetaN500 => {
            let d1 = (a.v_imp - b.v_imp) / 5.8;
            let d2 = (a.impact_b - b.impact_b) / 0.50;
            let d3 = (a.c_adh - b.c_adh) / 0.15;
            let d4 = (a.mu_s - b.mu_s) / 0.90;
            (d1 * d1 + d2 * d2 + d3 * d3 + d4 * d4).sqrt()
        }
        Campaign::EjectaDoubleTap => {
            let d1 = (a.v_imp - b.v_imp) / 5.0;
            let d2 = (a.impact_b - b.impact_b) / 0.45;
            let d3 = (a.c_adh - b.c_adh) / 0.14;
            let d4 = (a.q_over_r_roche - b.q_over_r_roche) / 2.0;
            (d1 * d1 + d2 * d2 + d3 * d3 + d4 * d4).sqrt()
        }
        Campaign::SpinBreakup | Campaign::SpinBreakupN500 => {
            let d1 = (a.spin0 - b.spin0) / 1.80;
            let d2 = (a.c_adh - b.c_adh) / 0.080;
            let d3 = (a.mu_s - b.mu_s) / 0.90;
            let d4 = (a.mu_r - b.mu_r) / 0.15;
            (d1 * d1 + d2 * d2 + d3 * d3 + d4 * d4).sqrt()
        }
    }
}

#[derive(Clone, Debug)]
struct EliteEntry {
    result: RunResult,
    rank_score: f64,
}

/// Strictly bounded O(1) elite pool for overnight runs (<= MAX_ELITES items in RAM).
/// Each incoming batch updates only against this bounded pool, so per-round scheduling
/// cost never grows with total completed runs N.
struct ElitePool {
    entries: Vec<EliteEntry>,
    top_replays: Vec<RunResult>,
}

impl ElitePool {
    fn new() -> Self {
        Self {
            entries: Vec::with_capacity(MAX_ELITES + 1),
            top_replays: Vec::with_capacity(TOP_REPLAY_POOL + 1),
        }
    }

    fn ingest_batch(&mut self, campaign: Campaign, batch: &[RunResult]) {
        for r in batch {
            if r.flag != "VERIFIED" {
                continue;
            }
            // Update exact global top-10 verified anomaly replays (strictly by anomaly_score)
            if self.top_replays.len() < TOP_REPLAY_POOL
                || r.anomaly_score
                    > self
                        .top_replays
                        .last()
                        .map(|x| x.anomaly_score)
                        .unwrap_or(-1.0)
            {
                self.top_replays.push(r.clone());
                self.top_replays.sort_by(|a, b| {
                    b.anomaly_score
                        .partial_cmp(&a.anomaly_score)
                        .unwrap_or(std::cmp::Ordering::Equal)
                });
                if self.top_replays.len() > TOP_REPLAY_POOL {
                    self.top_replays.pop();
                }
            }

            // Compute local gradient strictly against the bounded elite pool (O(MAX_ELITES))
            let mut max_grad = 0.0_f64;
            let mut nearest_idx: Option<usize> = None;
            let mut nearest_dist = ELITE_DEDUP_SEP;
            for (ei, e) in self.entries.iter().enumerate() {
                let dist = normalized_dist(campaign, r, &e.result);
                if dist > 0.01 && dist < 0.28 {
                    let g = (r.primary_metric - e.result.primary_metric).abs() / dist;
                    if g > max_grad {
                        max_grad = g;
                    }
                }
                if dist < nearest_dist {
                    nearest_dist = dist;
                    nearest_idx = Some(ei);
                }
            }
            let rank_score = r.anomaly_score + 0.18 * max_grad.min(8.0);

            if let Some(ei) = nearest_idx {
                if rank_score > self.entries[ei].rank_score {
                    self.entries[ei] = EliteEntry {
                        result: r.clone(),
                        rank_score,
                    };
                }
            } else if self.entries.len() < MAX_ELITES {
                self.entries.push(EliteEntry {
                    result: r.clone(),
                    rank_score,
                });
            } else {
                // Evict lowest-scoring elite if incoming candidate beats it
                let mut worst_idx = 0usize;
                let mut worst_score = self.entries[0].rank_score;
                for (ei, e) in self.entries.iter().enumerate().skip(1) {
                    if e.rank_score < worst_score {
                        worst_score = e.rank_score;
                        worst_idx = ei;
                    }
                }
                if rank_score > worst_score {
                    self.entries[worst_idx] = EliteEntry {
                        result: r.clone(),
                        rank_score,
                    };
                }
            }
        }
    }

    fn pick_centers(&mut self, campaign: Campaign, pick_count: usize) -> Vec<RunResult> {
        if self.entries.is_empty() {
            return Vec::new();
        }
        self.entries.sort_by(|a, b| {
            b.rank_score
                .partial_cmp(&a.rank_score)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let want = self.entries.len().min(pick_count);
        let mut chosen: Vec<RunResult> = Vec::with_capacity(want);
        for e in &self.entries {
            if chosen.len() >= want {
                break;
            }
            let too_close = chosen
                .iter()
                .any(|prev| normalized_dist(campaign, prev, &e.result) < PICK_MIN_SEP);
            if !too_close {
                chosen.push(e.result.clone());
            }
        }
        if chosen.len() < want {
            for e in &self.entries {
                if chosen.len() >= want {
                    break;
                }
                if !chosen.iter().any(|prev| prev.run_id == e.result.run_id) {
                    chosen.push(e.result.clone());
                }
            }
        }
        chosen
    }
}

/// Strictly O(1) RAM running statistics for checkpoints and crash-resilient PROGRESS.md.
struct OnlineStats {
    total: usize,
    stage1: usize,
    stage2: usize,
    verified: usize,
    suspect: usize,
    friction_suspect: usize,
    max_dp: f64,
    max_dl: f64,
    max_primary: f64,
    sum_primary: f64,
    active_primary: usize, // roche: mass_loss > 0 | ejecta: m_ej > 0
    active_extra: usize,   // roche: fragments > 1 | ejecta: beta > 1.0
}

impl OnlineStats {
    fn new() -> Self {
        Self {
            total: 0,
            stage1: 0,
            stage2: 0,
            verified: 0,
            suspect: 0,
            friction_suspect: 0,
            max_dp: 0.0,
            max_dl: 0.0,
            max_primary: 0.0,
            sum_primary: 0.0,
            active_primary: 0,
            active_extra: 0,
        }
    }

    fn ingest(&mut self, campaign: Campaign, r: &RunResult) {
        self.total += 1;
        if r.stage == 1 {
            self.stage1 += 1;
        } else {
            self.stage2 += 1;
        }
        if r.flag == "VERIFIED" {
            self.verified += 1;
            if r.dp > self.max_dp {
                self.max_dp = r.dp;
            }
            if r.dl_tot > self.max_dl {
                self.max_dl = r.dl_tot;
            }
            if r.primary_metric > self.max_primary {
                self.max_primary = r.primary_metric;
            }
            self.sum_primary += r.primary_metric;
            match campaign {
                Campaign::RocheBreakup | Campaign::SpinBreakup | Campaign::SpinBreakupN500 => {
                    if r.primary_metric > 0.0 {
                        self.active_primary += 1;
                    }
                    if r.fragments > 1 {
                        self.active_extra += 1;
                    }
                }
                Campaign::EjectaBeta | Campaign::EjectaBetaHires | Campaign::EjectaBetaN500 | Campaign::EjectaDoubleTap => {
                    if r.m_ej_frac > 0.0 {
                        self.active_primary += 1;
                    }
                    if r.primary_metric > 1.0 {
                        self.active_extra += 1;
                    }
                }
            }
        } else if r.flag == "SUSPECT_FRICTION_INSTABILITY" {
            self.friction_suspect += 1;
        } else {
            self.suspect += 1;
        }
    }
}

fn build_stage2_jobs(
    campaign: Campaign,
    pool: &mut ElitePool,
    start_run_id: usize,
    round: usize,
    base_seed: u64,
    halton_cursor: &mut usize,
) -> Vec<Job> {
    let chosen = pool.pick_centers(campaign, 5);
    if chosen.is_empty() {
        return Vec::new();
    }

    // Reserve ~23% (6 / 26) of every Stage 2 batch for fresh global Halton samples
    let seeds_per_point = 4usize;
    let fresh_halton_count = 6usize;
    let mut jobs = Vec::with_capacity(chosen.len() * seeds_per_point + fresh_halton_count);
    let mut next_id = start_run_id;
    let mut rng = SplitMix64::new(base_seed.wrapping_add((round as u64).wrapping_mul(7919)));

    for center in chosen {
        for _ in 0..seeds_per_point {
            let jitter_scale = 0.045 / ((round as f64).powf(0.35));
            let j_seed = rng.next_u64();
            let job = match campaign {
                Campaign::RocheBreakup => Job {
                    stage: 2,
                    run_id: next_id,
                    seed: j_seed,
                    q_over_r_roche: (center.q_over_r_roche + jitter_scale * 0.80 * rng.next_signed())
                        .clamp(0.28, 1.15),
                    v_imp: 0.0,
                    impact_b: 0.0,
                    mu_s: (center.mu_s + jitter_scale * 0.90 * rng.next_signed()).clamp(0.0, 1.0),
                    mu_r: (center.mu_r + jitter_scale * 0.15 * rng.next_signed()).clamp(0.0, 0.2),
                    c_adh: (center.c_adh + jitter_scale * 0.025 * rng.next_signed()).clamp(0.0, 0.04),
                    e_n: 0.45,
                    spin0: (center.spin0 + jitter_scale * 1.00 * rng.next_signed()).clamp(-0.6, 0.6),
                },
                Campaign::EjectaBeta | Campaign::EjectaBetaHires | Campaign::EjectaBetaN500 => Job {
                    stage: 2,
                    run_id: next_id,
                    seed: j_seed,
                    q_over_r_roche: 0.0,
                    v_imp: (center.v_imp + jitter_scale * 5.8 * rng.next_signed()).clamp(1.0, 7.5),
                    impact_b: (center.impact_b + jitter_scale * 0.50 * rng.next_signed()).clamp(0.0, 0.6),
                    mu_s: (center.mu_s + jitter_scale * 0.90 * rng.next_signed()).clamp(0.0, 1.0),
                    mu_r: 0.04,
                    c_adh: (center.c_adh + jitter_scale * 0.15 * rng.next_signed()).clamp(0.0, 0.2),
                    e_n: (center.e_n + jitter_scale * 0.65 * rng.next_signed()).clamp(0.2, 0.95),
                    spin0: 0.0,
                },
                Campaign::EjectaDoubleTap => Job {
                    stage: 2,
                    run_id: next_id,
                    seed: j_seed,
                    q_over_r_roche: (center.q_over_r_roche + jitter_scale * 2.0 * rng.next_signed()).clamp(0.8, 3.2),
                    v_imp: (center.v_imp + jitter_scale * 5.0 * rng.next_signed()).clamp(1.2, 7.0),
                    impact_b: (center.impact_b + jitter_scale * 0.45 * rng.next_signed()).clamp(0.0, 0.5),
                    mu_s: (center.mu_s + jitter_scale * 0.90 * rng.next_signed()).clamp(0.0, 1.0),
                    mu_r: 0.04,
                    c_adh: (center.c_adh + jitter_scale * 0.14 * rng.next_signed()).clamp(0.0, 0.18),
                    e_n: (center.e_n + jitter_scale * 0.50 * rng.next_signed()).clamp(0.15, 0.80),
                    spin0: 0.0,
                },
                Campaign::SpinBreakup | Campaign::SpinBreakupN500 => Job {
                    stage: 2,
                    run_id: next_id,
                    seed: j_seed,
                    q_over_r_roche: 0.0,
                    v_imp: 0.0,
                    impact_b: 0.0,
                    mu_s: (center.mu_s + jitter_scale * 0.90 * rng.next_signed()).clamp(0.0, 1.0),
                    mu_r: (center.mu_r + jitter_scale * 0.15 * rng.next_signed()).clamp(0.0, 0.2),
                    c_adh: (center.c_adh + jitter_scale * 0.080 * rng.next_signed()).clamp(0.0, 0.12),
                    e_n: 0.40,
                    spin0: (center.spin0 + jitter_scale * 1.80 * rng.next_signed()).clamp(0.40, 2.20),
                },
            };
            jobs.push(job);
            next_id += 1;
        }
    }

    // Append fresh global Halton exploration samples (never collapsing to one pocket)
    for _ in 0..fresh_halton_count {
        let idx = *halton_cursor;
        *halton_cursor += 1;
        let h1 = halton(idx, 2);
        let h2 = halton(idx, 3);
        let h3 = halton(idx, 5);
        let h4 = halton(idx, 7);
        let h5 = halton(idx, 11);
        let j_seed = base_seed.wrapping_add((idx as u64).wrapping_mul(1009));
        let job = match campaign {
            Campaign::RocheBreakup => Job {
                stage: 2,
                run_id: next_id,
                seed: j_seed,
                q_over_r_roche: 0.28 + 0.80 * h1,
                v_imp: 0.0,
                impact_b: 0.0,
                mu_s: 0.90 * h2,
                mu_r: 0.15 * h3,
                c_adh: 0.025 * h4,
                e_n: 0.45,
                spin0: -0.50 + 1.00 * h5,
            },
            Campaign::EjectaBeta | Campaign::EjectaBetaHires | Campaign::EjectaBetaN500 => Job {
                stage: 2,
                run_id: next_id,
                seed: j_seed,
                q_over_r_roche: 0.0,
                v_imp: 1.2 + 5.8 * h1,
                impact_b: 0.50 * h2,
                mu_s: 0.90 * h3,
                mu_r: 0.04,
                c_adh: 0.15 * h4,
                e_n: 0.25 + 0.65 * h5,
                spin0: 0.0,
            },
            Campaign::EjectaDoubleTap => Job {
                stage: 2,
                run_id: next_id,
                seed: j_seed,
                q_over_r_roche: 1.0 + 2.0 * h5,
                v_imp: 1.5 + 5.0 * h1,
                impact_b: 0.45 * h2,
                mu_s: 0.90 * h3,
                mu_r: 0.04,
                c_adh: 0.14 * h4,
                e_n: 0.20 + 0.50 * halton(idx, 13),
                spin0: 0.0,
            },
            Campaign::SpinBreakup | Campaign::SpinBreakupN500 => Job {
                stage: 2,
                run_id: next_id,
                seed: j_seed,
                q_over_r_roche: 0.0,
                v_imp: 0.0,
                impact_b: 0.0,
                mu_s: 0.90 * h2,
                mu_r: 0.15 * h3,
                c_adh: 0.080 * h4,
                e_n: 0.40,
                spin0: 0.40 + 1.80 * h1,
            },
        };
        jobs.push(job);
        next_id += 1;
    }

    jobs
}

fn write_manifest_and_progress(
    out_dir: &Path,
    campaign: Campaign,
    threads: usize,
    budget_sec: f64,
    elapsed_sec: f64,
    stats: &OnlineStats,
    top_json: &str,
    elite_len: usize,
    is_final: bool,
) -> Result<(), String> {
    let rate = if elapsed_sec > 1e-6 {
        stats.total as f64 / elapsed_sec
    } else {
        0.0
    };
    let manifest = format!(
        "{{\n  \"version\": \"3.6.0\",\n  \"campaign\": \"{}\",\n  \"status\": \"{}\",\n  \"threads\": {},\n  \"budget_sec\": {:.2},\n  \"elapsed_sec\": {:.2},\n  \"total_runs\": {},\n  \"stage1_runs\": {},\n  \"stage2_runs\": {},\n  \"verified_runs\": {},\n  \"suspect_runs\": {},\n  \"friction_suspect_runs\": {},\n  \"runs_per_sec\": {:.2},\n  \"elite_pool_size\": {},\n  \"max_primary_metric\": {:.6},\n  \"max_dP\": {:.6e},\n  \"max_dL_tot\": {:.6e},\n  \"suspect_tol\": {:.1e},\n  \"top_candidates\": {}\n}}\n",
        campaign.as_str(),
        if is_final { "DONE" } else { "RUNNING" },
        threads,
        budget_sec,
        elapsed_sec,
        stats.total,
        stats.stage1,
        stats.stage2,
        stats.verified,
        stats.suspect,
        stats.friction_suspect,
        rate,
        elite_len,
        stats.max_primary,
        stats.max_dp,
        stats.max_dl,
        SUSPECT_TOL,
        top_json
    );
    fs::write(out_dir.join("manifest.json"), manifest)
        .map_err(|e| format!("Failed to write manifest.json: {}", e))?;

    let v_denom = stats.verified.max(1) as f64;
    let (metric_lbl, active_lbl, extra_lbl) = match campaign {
        Campaign::RocheBreakup | Campaign::SpinBreakup | Campaign::SpinBreakupN500 => ("mass_loss", "mass_loss > 0", "fragments > 1"),
        Campaign::EjectaBeta | Campaign::EjectaBetaHires | Campaign::EjectaBetaN500 => ("beta", "m_ej > 0", "beta > 1.0"),
        Campaign::EjectaDoubleTap => ("beta_tot", "m_ej > 0", "beta_tot > 1.0"),
    };
    let progress_md = format!(
        "# rubble-bench v3.6.0 Explorer Progress — `{}`\n\n\
         - **Status:** `{}`\n\
         - **Elapsed / Budget:** `{:.1}s / {:.1}s`\n\
         - **Total runs:** `{}` (`Stage 1 = {}`, `Stage 2 = {}`)\n\
         - **Throughput:** **`{:.1} runs/sec`** on `{}` thread(s)\n\
         - **Verified / Suspect:** `{}` VERIFIED | `{}` SUSPECT_NUMERICAL | `{}` SUSPECT_FRICTION_INSTABILITY\n\
         - **Elite pool size:** `{}/{}` (bounded O(1))\n\
         - **Max drift:** `|dP| = {:.2e}` | `|dL_tot| = {:.2e}`\n\
         - **Max `{}`:** **`{:.3}`** (mean `{:.3}`)\n\
         - **Active rates:** `{}` = `{:.1}%` | `{}` = `{:.1}%`\n",
        campaign.as_str(),
        if is_final { "DONE" } else { "RUNNING" },
        elapsed_sec,
        budget_sec,
        stats.total,
        stats.stage1,
        stats.stage2,
        rate,
        threads,
        stats.verified,
        stats.suspect,
        stats.friction_suspect,
        elite_len,
        MAX_ELITES,
        stats.max_dp,
        stats.max_dl,
        metric_lbl,
        stats.max_primary,
        stats.sum_primary / v_denom,
        active_lbl,
        100.0 * stats.active_primary as f64 / v_denom,
        extra_lbl,
        100.0 * stats.active_extra as f64 / v_denom,
    );
    let _ = fs::write(out_dir.join("PROGRESS.md"), progress_md);
    Ok(())
}

fn format_top_json(top: &[RunResult], limit: usize, with_replay_dirs: bool) -> String {
    let mut s = String::from("[");
    for (idx, r) in top.iter().take(limit).enumerate() {
        if idx > 0 {
            s.push(',');
        }
        if with_replay_dirs {
            s.push_str(&format!(
                "{{\"rank\":{},\"run_id\":{},\"stage\":{},\"seed\":{},\"anomaly_score\":{:.6},\"primary_metric\":{:.6},\"m_lr_frac\":{:.6},\"fragments\":{},\"dL_tot\":{:.6e},\"replay_dir\":\"replays/top_{}\"}}",
                idx + 1,
                r.run_id,
                r.stage,
                r.seed,
                r.anomaly_score,
                r.primary_metric,
                r.m_lr_frac,
                r.fragments,
                r.dl_tot,
                idx + 1
            ));
        } else {
            s.push_str(&format!(
                "{{\"rank\":{},\"run_id\":{},\"stage\":{},\"seed\":{},\"anomaly_score\":{:.6},\"primary_metric\":{:.6},\"m_lr_frac\":{:.6},\"fragments\":{},\"dL_tot\":{:.6e}}}",
                idx + 1,
                r.run_id,
                r.stage,
                r.seed,
                r.anomaly_score,
                r.primary_metric,
                r.m_lr_frac,
                r.fragments,
                r.dl_tot
            ));
        }
    }
    s.push(']');
    s
}

fn run_batch(
    campaign: Campaign,
    jobs: &[Job],
    threads: usize,
    budget_sec: f64,
    start_instant: Instant,
    csv_writer: &Mutex<(BufWriter<File>, usize)>,
    done_count: &AtomicUsize,
    suspect_count: &AtomicUsize,
    last_print: &Mutex<Instant>,
    stage_label: u8,
) -> Vec<RunResult> {
    let cursor = AtomicUsize::new(0);
    let stop_flag = AtomicBool::new(false);
    let n_threads = threads.max(1).min(jobs.len().max(1));
    let batch_results: Mutex<Vec<RunResult>> = Mutex::new(Vec::with_capacity(jobs.len()));

    std::thread::scope(|scope| {
        for _ in 0..n_threads {
            let cursor_ref = &cursor;
            let stop_ref = &stop_flag;
            let csv_ref = csv_writer;
            let br_ref = &batch_results;
            let done_ref = done_count;
            let susp_ref = suspect_count;
            let print_ref = last_print;
            scope.spawn(move || {
                let mut worker_grid = SpatialGrid::with_capacity(256);
                loop {
                if stop_ref.load(Ordering::Relaxed) {
                    break;
                }
                if start_instant.elapsed().as_secs_f64() >= budget_sec {
                    stop_ref.store(true, Ordering::Relaxed);
                    break;
                }
                let i = cursor_ref.fetch_add(1, Ordering::Relaxed);
                if i >= jobs.len() {
                    break;
                }
                let res = simulate_job(campaign, &jobs[i], None, &mut worker_grid);
                if res.flag != "VERIFIED" {
                    susp_ref.fetch_add(1, Ordering::Relaxed);
                }
                if let Ok(mut guard) = csv_ref.lock() {
                    let (ref mut w, ref mut unflushed) = *guard;
                    let _ = writeln!(
                        w,
                        "{},{},{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{},{:.6},{:.12e},{:.12e},{:.12e},{:.6},{}",
                        res.stage,
                        res.run_id,
                        res.seed,
                        res.q_over_r_roche,
                        res.v_imp,
                        res.impact_b,
                        res.mu_s,
                        res.mu_r,
                        res.c_adh,
                        res.e_n,
                        res.spin0,
                        res.m_lr_frac,
                        res.primary_metric,
                        res.secondary_metric,
                        res.m_ej_frac,
                        res.fragments,
                        res.max_omega,
                        res.e_diss,
                        res.dp,
                        res.dl_tot,
                        res.anomaly_score,
                        res.flag
                    );
                    *unflushed += 1;
                    if *unflushed >= FLUSH_EVERY_ROWS {
                        let _ = w.flush();
                        *unflushed = 0;
                    }
                }
                if let Ok(mut b) = br_ref.lock() {
                    b.push(res);
                }
                let d = done_ref.fetch_add(1, Ordering::Relaxed) + 1;
                if let Ok(mut lp) = print_ref.try_lock() {
                    if d % 500 == 0 || lp.elapsed().as_secs_f64() >= PROGRESS_INTERVAL_SEC {
                        *lp = Instant::now();
                        let s = susp_ref.load(Ordering::Relaxed);
                        let el = start_instant.elapsed().as_secs_f64();
                        let rps = if el > 1e-6 { d as f64 / el } else { 0.0 };
                        let eta = (budget_sec - el).max(0.0);
                        println!(
                            "[Stage {}] {} runs | {:.1} runs/s | {} suspect | {:.1}s / {:.1}s (ETA {:.0}s)",
                            stage_label, d, rps, s, el, budget_sec, eta
                        );
                    }
                }
                }
            });
        }
    });

    if let Ok(mut guard) = csv_writer.lock() {
        let (ref mut w, ref mut unflushed) = *guard;
        if *unflushed > 0 {
            let _ = w.flush();
            *unflushed = 0;
        }
    }

    batch_results.into_inner().unwrap_or_default()
}

pub fn run_explorer(
    campaign_name: &str,
    threads: usize,
    budget_sec: f64,
    out_dir_opt: Option<&Path>,
    base_seed: u64,
) -> Result<(), String> {
    let campaign = Campaign::from_str(campaign_name)?;
    let ts = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let out_dir = match out_dir_opt {
        Some(p) => p.to_path_buf(),
        None => PathBuf::from(format!("runs/explore_{}_{}", campaign.as_str(), ts)),
    };
    fs::create_dir_all(&out_dir)
        .map_err(|e| format!("Failed to create explore dir {}: {}", out_dir.display(), e))?;

    let csv_path = out_dir.join("results.csv");
    let file = File::create(&csv_path)
        .map_err(|e| format!("Failed to create {}: {}", csv_path.display(), e))?;
    let mut writer = BufWriter::with_capacity(64 * 1024, file);
    writeln!(
        writer,
        "stage,run_id,seed,q_over_r_roche,v_imp,impact_b,mu_s,mu_r,c_adh,e_n,spin0,m_lr_frac,primary_metric,secondary_metric,m_ej_frac,fragments,max_omega,e_diss,dP,dL_tot,anomaly_score,flag"
    )
    .map_err(|e| format!("Failed to write CSV header: {}", e))?;
    writer
        .flush()
        .map_err(|e| format!("Failed to flush CSV header: {}", e))?;

    let csv_mutex = Mutex::new((writer, 0usize));
    let done_count = AtomicUsize::new(0);
    let suspect_count = AtomicUsize::new(0);
    let start_instant = Instant::now();
    let last_print = Mutex::new(start_instant);
    let mut last_checkpoint = start_instant;

    let use_threads = threads.max(1);
    let use_budget = budget_sec.max(5.0);
    println!(
        "rubble_bench_core v3.6.0 Autonomous Explorer | campaign='{}' | threads={} | budget={:.1}s | elite_cap={} | out='{}'",
        campaign.as_str(),
        use_threads,
        use_budget,
        MAX_ELITES,
        out_dir.display()
    );

    let mut pool = ElitePool::new();
    let mut stats = OnlineStats::new();

    // Stage 1: Broad Halton exploration
    let stage1_count = 48usize;
    let stage1_jobs = build_stage1_jobs(campaign, stage1_count, base_seed);
    let s1_batch = run_batch(
        campaign,
        &stage1_jobs,
        use_threads,
        use_budget,
        start_instant,
        &csv_mutex,
        &done_count,
        &suspect_count,
        &last_print,
        1,
    );
    pool.ingest_batch(campaign, &s1_batch);
    for r in &s1_batch {
        stats.ingest(campaign, r);
    }

    // Stage 2: Strictly O(1) adaptive boundary zoom + Halton diversity while budget remains
    let mut next_run_id = stage1_count + 1;
    let mut halton_cursor = stage1_count + 1;
    let mut round = 1usize;
    while start_instant.elapsed().as_secs_f64() < use_budget * 0.96 {
        let s2_jobs = build_stage2_jobs(
            campaign,
            &mut pool,
            next_run_id,
            round,
            base_seed,
            &mut halton_cursor,
        );
        if s2_jobs.is_empty() {
            break;
        }
        next_run_id += s2_jobs.len();
        let batch = run_batch(
            campaign,
            &s2_jobs,
            use_threads,
            use_budget,
            start_instant,
            &csv_mutex,
            &done_count,
            &suspect_count,
            &last_print,
            2,
        );
        pool.ingest_batch(campaign, &batch);
        for r in &batch {
            stats.ingest(campaign, r);
        }
        round += 1;

        if last_checkpoint.elapsed().as_secs_f64() >= CHECKPOINT_INTERVAL_SEC {
            last_checkpoint = Instant::now();
            let top_json = format_top_json(&pool.top_replays, 3, false);
            let _ = write_manifest_and_progress(
                &out_dir,
                campaign,
                use_threads,
                use_budget,
                start_instant.elapsed().as_secs_f64(),
                &stats,
                &top_json,
                pool.entries.len(),
                false,
            );
        }
    }

    // Final flush of CSV before writing replays and final manifest
    if let Ok(mut guard) = csv_mutex.lock() {
        let _ = guard.0.flush();
        guard.1 = 0;
    }

    // Re-simulate and save top-3 verified anomalies for Godot 4.8 viewer replay
    for (idx, r) in pool.top_replays.iter().take(3).enumerate() {
        let rdir = out_dir.join("replays").join(format!("top_{}", idx + 1));
        let job = Job {
            stage: r.stage,
            run_id: r.run_id,
            seed: r.seed,
            q_over_r_roche: r.q_over_r_roche,
            v_imp: r.v_imp,
            impact_b: r.impact_b,
            mu_s: r.mu_s,
            mu_r: r.mu_r,
            c_adh: r.c_adh,
            e_n: r.e_n,
            spin0: r.spin0,
        };
        let mut replay_grid = SpatialGrid::with_capacity(256);
        let _ = simulate_job(campaign, &job, Some(&rdir), &mut replay_grid);
    }
    let top_json = format_top_json(&pool.top_replays, 3, true);

    let elapsed = start_instant.elapsed().as_secs_f64();
    write_manifest_and_progress(
        &out_dir,
        campaign,
        use_threads,
        use_budget,
        elapsed,
        &stats,
        &top_json,
        pool.entries.len(),
        true,
    )?;

    let rate = if elapsed > 1e-6 {
        stats.total as f64 / elapsed
    } else {
        0.0
    };
    println!(
        "DONE: {} runs ({} stage1, {} stage2, {} suspect) | {:.1} runs/s in {:.2}s -> {}",
        stats.total,
        stats.stage1,
        stats.stage2,
        stats.suspect,
        rate,
        elapsed,
        out_dir.display()
    );
    Ok(())
}
