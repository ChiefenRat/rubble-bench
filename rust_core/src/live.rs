//! Real-time TCP simulation server for `rubble_bench_core` (v2.1.0 — Live Spin Recording & Binary Merger).
//!
//! Zero external crates: uses only `std::net::{TcpListener, TcpStream}`, `std::io`, and `std::time`.
//! Protocol: newline-delimited JSON over `127.0.0.1:<port>`.
//!   - Server -> Client: `{"type":"frame","scenario":"...","step":...,"t":...,"n":...,"e_tot":...,"e_kin":...,"e_diss":...,"max_omega":...,"dL":...,"paused":...,"pos":[[...],...],"vel":[[...],...],"rad":[...],"omega":[[...],...],"group":[...]}`
//!   - Client -> Server:
//!       `{"cmd":"pause"}`
//!       `{"cmd":"resume"}`
//!       `{"cmd":"reset","scenario":"filled_impact|tidal_disruption|accretion_disk|binary_merger"}`
//!       `{"cmd":"set_params","mu_s":...,"c_adh":...,"e_n":...,"time_scale":...,"g_scale":...}`
//!       `{"cmd":"spawn_impactor","speed":...}`
//!       `{"cmd":"start_record"}`
//!       `{"cmd":"stop_record"}`

use std::fs;
use std::io::{self, Write};
use std::net::{TcpListener, TcpStream};
use std::path::PathBuf;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use crate::contact::{
    contact_forces_f64, spin_energy_f64, total_angular_momentum_with_spin_f64, ContactParams,
};
use crate::snapshot::{to_json_f64, write_json_file};
use crate::{compute_accelerations_f64, compute_conserved_f64, SplitMix64, State64};

const MAX_PARTICLES: usize = 320;

/// Live simulation state wrapping `State64`, particle spins, groups, and user-tunable parameters.
struct LiveSim {
    scenario: String,
    state: State64,
    omega: Vec<[f64; 3]>,
    groups: Vec<u8>, // 0 = Pile A / Inner Disk, 1 = Pile B / Outer Disk, 2 = Central Star/Planet, 3 = Spawned Impactor
    params: ContactParams,
    time_scale: f64,
    g_scale: f64,
    paused: bool,
    e_diss: f64,
    e_spring: f64,
    p_diss: f64,
    acc: Vec<[f64; 3]>,
    alpha: Vec<[f64; 3]>,
    l0_tot: [f64; 3],
    rng: SplitMix64,
    seed: u64,
    recording: bool,
    record_dir: Option<PathBuf>,
    record_path: String,
    record_frames: u64,
    record_tick: u64,
    rec_n_start: usize,
    rec_impactors: u64,
    rec_p0: [f64; 3],
    rec_l_orb0: [f64; 3],
    rec_l_tot0: [f64; 3],
    rec_max_omega: f64,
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

fn total_acc_scaled(
    positions: &[[f64; 3]],
    velocities: &[[f64; 3]],
    omega: &[[f64; 3]],
    masses: &[f64],
    radii: &[f64],
    softening_eps: f64,
    params: &ContactParams,
    g_scale: f64,
) -> (Vec<[f64; 3]>, Vec<[f64; 3]>, f64, f64, usize) {
    let (mut acc_c, alpha_c, e_spring, p_diss, n_contacts) =
        contact_forces_f64(positions, velocities, omega, masses, radii, params);
    if params.use_gravity && g_scale > 0.0 {
        let acc_g = compute_accelerations_f64(positions, masses, softening_eps);
        for i in 0..acc_c.len() {
            acc_c[i][0] += g_scale * acc_g[i][0];
            acc_c[i][1] += g_scale * acc_g[i][1];
            acc_c[i][2] += g_scale * acc_g[i][2];
        }
    }
    (acc_c, alpha_c, e_spring, p_diss, n_contacts)
}

fn build_scenario(name: &str, seed: u64) -> LiveSim {
    let mut rng = SplitMix64::new(seed);
    let mut masses: Vec<f64> = Vec::new();
    let mut radii: Vec<f64> = Vec::new();
    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut velocities: Vec<[f64; 3]> = Vec::new();
    let mut groups: Vec<u8> = Vec::new();

    let (scenario, dt, eps, params, g_scale) = match name {
        "tidal_disruption" => {
            // Central massive planet (group 2)
            masses.push(10.0);
            radii.push(0.72);
            positions.push([0.0, 0.0, 0.0]);
            velocities.push([0.0, 0.0, 0.0]);
            groups.push(2);

            // Dense 3D FCC rubble-pile satellite (141 particles, zero initial overlaps)
            let sat_pts = pack_fcc_sphere(0.45, 0.22);
            let m_part = 0.6 / (sat_pts.len() as f64);
            // Elliptical grazing trajectory passing well inside Roche limit
            let cx = 2.15_f64;
            let cy = 1.25_f64;
            let vx0 = -1.22_f64;
            let vy0 = 0.96_f64;
            for pt in sat_pts {
                masses.push(m_part);
                radii.push(0.072);
                positions.push([cx + pt[0], cy + pt[1], pt[2]]);
                velocities.push([vx0, vy0, 0.0]);
                groups.push(0);
            }

            let p = ContactParams {
                k_n: 36.0,
                e_n: 0.45,
                c_adh: 0.008,
                mu_s: 0.45,
                mu_r: 0.04,
                gamma_t: 14.0,
                gamma_r: 1.0,
                use_gravity: true,
                repulsive_clamp: false,
            };
            (String::from("tidal_disruption"), 0.003, 0.05, p, 1.0)
        }
        "binary_merger" => {
            // Unequal filled 3D FCC rubble-pile binary (87 + 55 = 142 particles, zero initial overlaps)
            let pts_p = pack_fcc_sphere(0.52, 0.30);
            let pts_s = pack_fcc_sphere(0.40, 0.27);
            let m_p_tot = 0.72_f64;
            let m_s_tot = 0.42_f64;
            let m_tot = m_p_tot + m_s_tot;
            let sep = 1.65_f64;
            let x_p = -sep * (m_s_tot / m_tot);
            let x_s = sep * (m_p_tot / m_tot);
            // Sub-circular velocity (~0.72 * v_circ) for decaying tight eccentric merger
            let v_rel = (m_tot / sep).sqrt() * 0.72_f64;
            let vy_p = -v_rel * (m_s_tot / m_tot);
            let vy_s = v_rel * (m_p_tot / m_tot);

            let mp = m_p_tot / (pts_p.len() as f64);
            for pt in pts_p {
                masses.push(mp);
                radii.push(0.100);
                positions.push([x_p + pt[0], pt[1], pt[2]]);
                velocities.push([0.0, vy_p, 0.0]);
                groups.push(0);
            }
            let ms = m_s_tot / (pts_s.len() as f64);
            for pt in pts_s {
                masses.push(ms);
                radii.push(0.090);
                positions.push([x_s + pt[0], pt[1], pt[2]]);
                velocities.push([0.0, vy_s, 0.0]);
                groups.push(1);
            }

            let p = ContactParams {
                k_n: 55.0,
                e_n: 0.42,
                c_adh: 0.015,
                mu_s: 0.50,
                mu_r: 0.04,
                gamma_t: 15.0,
                gamma_r: 1.2,
                use_gravity: true,
                repulsive_clamp: false,
            };
            (String::from("binary_merger"), 0.0025, 0.04, p, 1.0)
        }
        "accretion_disk" => {
            // Central star (group 2)
            let m_star = 12.0_f64;
            masses.push(m_star);
            radii.push(0.48);
            positions.push([0.0, 0.0, 0.0]);
            velocities.push([0.0, 0.0, 0.0]);
            groups.push(2);

            // 180 colliding sticky planetesimals in Keplerian ring (overlap-free placement)
            let target_n = 180usize;
            let r_part = 0.072_f64;
            let min_sep2 = (2.15 * r_part) * (2.15 * r_part);
            let mut attempts = 0usize;
            let mut placed = 0usize;
            while placed < target_n && attempts < 20_000 {
                attempts += 1;
                let u_r = rng.next_f64();
                let rad = 1.30 + 2.55 * u_r.sqrt();
                let theta = 2.0 * std::f64::consts::PI * rng.next_f64();
                let z = 0.14 * rng.next_signed();
                let px = rad * theta.cos();
                let py = rad * theta.sin();

                let mut ok = true;
                for existing in positions.iter() {
                    let dx = px - existing[0];
                    let dy = py - existing[1];
                    let dz = z - existing[2];
                    if dx * dx + dy * dy + dz * dz < min_sep2 {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }

                let v_circ = (m_star / rad).sqrt();
                let v_mag = v_circ * (0.94 + 0.12 * rng.next_f64());
                let vx = -v_mag * theta.sin() + 0.06 * rng.next_signed();
                let vy = v_mag * theta.cos() + 0.06 * rng.next_signed();
                let vz = 0.04 * rng.next_signed();

                masses.push(0.015);
                radii.push(r_part);
                positions.push([px, py, z]);
                velocities.push([vx, vy, vz]);
                groups.push(if rad < 2.55 { 0 } else { 1 });
                placed += 1;
            }

            let p = ContactParams {
                k_n: 45.0,
                e_n: 0.35,
                c_adh: 0.018,
                mu_s: 0.45,
                mu_r: 0.04,
                gamma_t: 14.0,
                gamma_r: 1.0,
                use_gravity: true,
                repulsive_clamp: false,
            };
            (String::from("accretion_disk"), 0.003, 0.05, p, 1.0)
        }
        _ => {
            // Default: filled_impact (2 x 87 = 174 particles, dense 3D FCC spheres, zero overlaps)
            let pts_a = pack_fcc_sphere(0.52, 0.30);
            let pts_b = pack_fcc_sphere(0.52, 0.30);
            let m_part = 0.5 / (pts_a.len() as f64);

            for pt in pts_a {
                masses.push(m_part);
                radii.push(0.100);
                positions.push([-0.92 + pt[0], 0.18 + pt[1], pt[2]]);
                velocities.push([0.92, 0.0, 0.0]);
                groups.push(0);
            }
            for pt in pts_b {
                masses.push(m_part);
                radii.push(0.100);
                positions.push([0.92 + pt[0], -0.18 + pt[1], pt[2]]);
                velocities.push([-0.92, 0.0, 0.0]);
                groups.push(1);
            }

            let p = ContactParams {
                k_n: 60.0,
                e_n: 0.45,
                c_adh: 0.012,
                mu_s: 0.50,
                mu_r: 0.04,
                gamma_t: 16.0,
                gamma_r: 1.2,
                use_gravity: true,
                repulsive_clamp: false,
            };
            (String::from("filled_impact"), 0.0025, 0.04, p, 1.0)
        }
    };

    let n = positions.len();
    let omega = vec![[0.0_f64; 3]; n];
    let state = State64 {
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
    };
    let (acc, alpha, e_spring, p_diss, _) = total_acc_scaled(
        &state.positions,
        &state.velocities,
        &omega,
        &state.masses,
        &state.radii,
        state.softening_eps,
        &params,
        g_scale,
    );
    let l0_tot = total_angular_momentum_with_spin_f64(&state, &omega);

    LiveSim {
        scenario,
        state,
        omega,
        groups,
        params,
        time_scale: 1.0,
        g_scale,
        paused: false,
        e_diss: 0.0,
        e_spring,
        p_diss,
        acc,
        alpha,
        l0_tot,
        rng,
        seed,
        recording: false,
        record_dir: None,
        record_path: String::new(),
        record_frames: 0,
        record_tick: 0,
        rec_n_start: 0,
        rec_impactors: 0,
        rec_p0: [0.0; 3],
        rec_l_orb0: [0.0; 3],
        rec_l_tot0: [0.0; 3],
        rec_max_omega: 0.0,
    }
}

impl LiveSim {
    fn step_once(&mut self) {
        let n = self.state.positions.len();
        let h = self.state.dt;
        let half_h = 0.5 * h;
        let mut v_half = vec![[0.0_f64; 3]; n];
        let mut w_half = vec![[0.0_f64; 3]; n];

        for i in 0..n {
            v_half[i][0] = self.state.velocities[i][0] + half_h * self.acc[i][0];
            v_half[i][1] = self.state.velocities[i][1] + half_h * self.acc[i][1];
            v_half[i][2] = self.state.velocities[i][2] + half_h * self.acc[i][2];
            w_half[i][0] = self.omega[i][0] + half_h * self.alpha[i][0];
            w_half[i][1] = self.omega[i][1] + half_h * self.alpha[i][1];
            w_half[i][2] = self.omega[i][2] + half_h * self.alpha[i][2];
            self.state.positions[i][0] += h * v_half[i][0];
            self.state.positions[i][1] += h * v_half[i][1];
            self.state.positions[i][2] += h * v_half[i][2];
        }

        let (acc_new, alpha_new, e_spring_new, p_diss_new, _) = total_acc_scaled(
            &self.state.positions,
            &v_half,
            &w_half,
            &self.state.masses,
            &self.state.radii,
            self.state.softening_eps,
            &self.params,
            self.g_scale,
        );

        for i in 0..n {
            self.state.velocities[i][0] = v_half[i][0] + half_h * acc_new[i][0];
            self.state.velocities[i][1] = v_half[i][1] + half_h * acc_new[i][1];
            self.state.velocities[i][2] = v_half[i][2] + half_h * acc_new[i][2];
            self.omega[i][0] = w_half[i][0] + half_h * alpha_new[i][0];
            self.omega[i][1] = w_half[i][1] + half_h * alpha_new[i][1];
            self.omega[i][2] = w_half[i][2] + half_h * alpha_new[i][2];
        }

        self.e_diss += 0.5 * (self.p_diss + p_diss_new) * h;
        self.acc = acc_new;
        self.alpha = alpha_new;
        self.e_spring = e_spring_new;
        self.p_diss = p_diss_new;
        self.state.step += 1;
        self.state.time_code = (self.state.step as f64) * h;
    }

    fn active_core_com(&self) -> ([f64; 3], [f64; 3]) {
        let want_central = self.scenario == "tidal_disruption" || self.scenario == "accretion_disk";
        let mut m_sum = 0.0_f64;
        let mut p_sum = [0.0_f64; 3];
        let mut v_sum = [0.0_f64; 3];
        for i in 0..self.state.positions.len() {
            let g = self.groups[i];
            let include = if want_central { g == 2 } else { g == 0 || g == 1 };
            if !include {
                continue;
            }
            let m = self.state.masses[i];
            m_sum += m;
            for c in 0..3 {
                p_sum[c] += m * self.state.positions[i][c];
                v_sum[c] += m * self.state.velocities[i][c];
            }
        }
        if m_sum <= 1e-12 {
            // Fallback to full-system COM
            m_sum = 0.0;
            p_sum = [0.0; 3];
            v_sum = [0.0; 3];
            for i in 0..self.state.positions.len() {
                let m = self.state.masses[i];
                m_sum += m;
                for c in 0..3 {
                    p_sum[c] += m * self.state.positions[i][c];
                    v_sum[c] += m * self.state.velocities[i][c];
                }
            }
        }
        if m_sum <= 1e-12 {
            return ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0]);
        }
        (
            [p_sum[0] / m_sum, p_sum[1] / m_sum, p_sum[2] / m_sum],
            [v_sum[0] / m_sum, v_sum[1] / m_sum, v_sum[2] / m_sum],
        )
    }

    fn start_record(&mut self) {
        let ts = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_secs())
            .unwrap_or(0);
        let rel = format!("runs/live_{}", ts);
        let dir = PathBuf::from(&rel);
        if let Err(e) = fs::create_dir_all(&dir) {
            eprintln!("live: start_record failed to create {}: {}", rel, e);
            return;
        }
        let meta = format!(
            "{{\"scenario\":\"{}\",\"n\":{},\"start_t\":{:.6},\"mu_s\":{:.6},\"c_adh\":{:.6},\"e_n\":{:.6}}}\n",
            self.scenario,
            self.state.positions.len(),
            self.state.time_code,
            self.params.mu_s,
            self.params.c_adh,
            self.params.e_n
        );
        let _ = fs::write(dir.join("meta.json"), meta);
        self.recording = true;
        self.record_dir = Some(dir);
        self.record_path = rel;
        let (_, p0, l_orb0) = compute_conserved_f64(&self.state);
        let l_tot0 = total_angular_momentum_with_spin_f64(&self.state, &self.omega);
        self.rec_n_start = self.state.positions.len();
        self.rec_impactors = 0;
        self.rec_p0 = p0;
        self.rec_l_orb0 = l_orb0;
        self.rec_l_tot0 = l_tot0;
        self.rec_max_omega = 0.0;
        self.record_frames = 0;
        self.record_tick = 0;
        println!("live: recording started -> {}", self.record_path);
        self.maybe_record_frame(true);
    }

    fn stop_record(&mut self) {
        if self.recording {
            let (_, p1, l_orb1) = compute_conserved_f64(&self.state);
            let l_tot1 = total_angular_momentum_with_spin_f64(&self.state, &self.omega);
            let dp = (
                (p1[0] - self.rec_p0[0]).powi(2)
                    + (p1[1] - self.rec_p0[1]).powi(2)
                    + (p1[2] - self.rec_p0[2]).powi(2)
            )
            .sqrt();
            let dl_orb = (
                (l_orb1[0] - self.rec_l_orb0[0]).powi(2)
                    + (l_orb1[1] - self.rec_l_orb0[1]).powi(2)
                    + (l_orb1[2] - self.rec_l_orb0[2]).powi(2)
            )
            .sqrt();
            let dl_tot = (
                (l_tot1[0] - self.rec_l_tot0[0]).powi(2)
                    + (l_tot1[1] - self.rec_l_tot0[1]).powi(2)
                    + (l_tot1[2] - self.rec_l_tot0[2]).powi(2)
            )
            .sqrt();
            if let Some(ref dir) = self.record_dir {
                let summary = format!(
                    "{{\"scenario\":\"{}\",\"frames\":{},\"n_start\":{},\"n_end\":{},\"impactors_spawned\":{},\"dP\":{:.12e},\"dL_orb\":{:.12e},\"dL_tot\":{:.12e},\"e_diss\":{:.12e},\"max_omega\":{:.8e}}}\n",
                    self.scenario,
                    self.record_frames,
                    self.rec_n_start,
                    self.state.positions.len(),
                    self.rec_impactors,
                    dp,
                    dl_orb,
                    dl_tot,
                    self.e_diss,
                    self.rec_max_omega
                );
                let _ = fs::write(dir.join("summary.json"), summary);
            }
            println!(
                "live: recording stopped -> {} ({} frames, |dL_orb|={:.2e}, |dL_tot|={:.2e})",
                self.record_path, self.record_frames, dl_orb, dl_tot
            );
        }
        self.recording = false;
        self.record_dir = None;
    }

    fn maybe_record_frame(&mut self, force: bool) {
        if !self.recording {
            return;
        }
        let should_write = force || (self.record_tick % 2 == 0);
        self.record_tick += 1;
        if !should_write {
            return;
        }
        if let Some(ref dir) = self.record_dir {
            let fname = dir.join(format!("step_{:04}.json", self.record_frames));
            let (_, _, l_orb) = compute_conserved_f64(&self.state);
            let mut l_spin = [0.0_f64; 3];
            for i in 0..self.omega.len() {
                let iner = 0.4_f64 * self.state.masses[i] * self.state.radii[i] * self.state.radii[i];
                l_spin[0] += iner * self.omega[i][0];
                l_spin[1] += iner * self.omega[i][1];
                l_spin[2] += iner * self.omega[i][2];
                let wn = (self.omega[i][0] * self.omega[i][0]
                    + self.omega[i][1] * self.omega[i][1]
                    + self.omega[i][2] * self.omega[i][2])
                    .sqrt();
                if wn > self.rec_max_omega {
                    self.rec_max_omega = wn;
                }
            }
            let l_tot = [l_orb[0] + l_spin[0], l_orb[1] + l_spin[1], l_orb[2] + l_spin[2]];
            match to_json_f64(&self.state) {
                Ok(base_json) => {
                    let trimmed = base_json.trim_end();
                    let mut ext = String::with_capacity(trimmed.len() + self.omega.len() * 64 + 256);
                    if let Some(prefix) = trimmed.strip_suffix('}') {
                        ext.push_str(prefix);
                        ext.push_str(",\"omegas\":[");
                        for (i, w) in self.omega.iter().enumerate() {
                            if i > 0 {
                                ext.push(',');
                            }
                            ext.push_str(&format!("[{:.12e},{:.12e},{:.12e}]", w[0], w[1], w[2]));
                        }
                        ext.push_str(&format!(
                            "],\"angular_momentum_spin\":[{:.17e},{:.17e},{:.17e}],\"angular_momentum_total\":[{:.17e},{:.17e},{:.17e}],\"e_diss\":{:.17e}}}\n",
                            l_spin[0], l_spin[1], l_spin[2],
                            l_tot[0], l_tot[1], l_tot[2],
                            self.e_diss
                        ));
                    } else {
                        ext.push_str(&base_json);
                    }
                    if let Err(e) = write_json_file(&fname, &ext) {
                        eprintln!("live: record write error: {}", e);
                    } else {
                        self.record_frames += 1;
                    }
                }
                Err(e) => eprintln!("live: record serialize error: {}", e),
            }
        }
    }

    fn spawn_impactor(&mut self, speed: f64, target_override: Option<[f64; 3]>) {
        let imp_pts = pack_fcc_sphere(0.22, 0.22);
        if self.state.positions.len() + imp_pts.len() > MAX_PARTICLES {
            eprintln!(
                "live: spawn_impactor skipped (N={} would exceed MAX_PARTICLES={})",
                self.state.positions.len(),
                MAX_PARTICLES
            );
            return;
        }
        let (core_com, core_vel) = self.active_core_com();
        let target = target_override.unwrap_or(core_com);
        let spd = speed.clamp(0.4, 8.0);
        let m_part = 0.16 / (imp_pts.len() as f64);
        let angle = 2.0 * std::f64::consts::PI * self.rng.next_f64();
        let start_dist = 2.4_f64;
        let ox = start_dist * angle.cos();
        let oy = 0.25 * self.rng.next_signed();
        let oz = start_dist * angle.sin();
        let norm = (ox * ox + oy * oy + oz * oz).sqrt().max(1e-6);
        let sx = target[0] + ox;
        let sy = target[1] + oy;
        let sz = target[2] + oz;
        let vx = core_vel[0] - spd * (ox / norm);
        let vy = core_vel[1] - spd * (oy / norm);
        let vz = core_vel[2] - spd * (oz / norm);

        for pt in imp_pts {
            self.state.masses.push(m_part);
            self.state.radii.push(0.070);
            self.state.positions.push([sx + pt[0], sy + pt[1], sz + pt[2]]);
            self.state.velocities.push([vx, vy, vz]);
            self.omega.push([0.0, 0.0, 0.0]);
            self.groups.push(3);
        }

        let (acc_new, alpha_new, e_spring_new, p_diss_new, _) = total_acc_scaled(
            &self.state.positions,
            &self.state.velocities,
            &self.omega,
            &self.state.masses,
            &self.state.radii,
            self.state.softening_eps,
            &self.params,
            self.g_scale,
        );
        self.acc = acc_new;
        self.alpha = alpha_new;
        self.e_spring = e_spring_new;
        self.p_diss = p_diss_new;
        if self.recording {
            self.rec_impactors += 1;
        }
        self.l0_tot = total_angular_momentum_with_spin_f64(&self.state, &self.omega);
    }

    fn compute_fragments(&self) -> (usize, f64) {
        let n = self.state.positions.len();
        if n == 0 {
            return (0, 0.0);
        }
        let mut parent: Vec<usize> = (0..n).collect();
        fn find(parent: &mut [usize], mut x: usize) -> usize {
            while parent[x] != x {
                let p = parent[parent[x]];
                parent[x] = p;
                x = p;
            }
            x
        }
        for i in 0..n {
            let pi = self.state.positions[i];
            let ri = self.state.radii[i];
            for j in (i + 1)..n {
                let pj = self.state.positions[j];
                let cutoff = 1.15 * (ri + self.state.radii[j]);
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
        let mut comp_mass = vec![0.0_f64; n];
        let mut m_tot = 0.0_f64;
        for i in 0..n {
            let r = find(&mut parent, i);
            let m = self.state.masses[i];
            comp_mass[r] += m;
            m_tot += m;
        }
        let mut n_frags = 0usize;
        let mut m_max = 0.0_f64;
        for &cm in &comp_mass {
            if cm > 0.0 {
                n_frags += 1;
                if cm > m_max {
                    m_max = cm;
                }
            }
        }
        let m_lr = if m_tot > 0.0 { m_max / m_tot } else { 0.0 };
        (n_frags, m_lr)
    }

    fn frame_json(&self) -> String {
        let (e, _, _) = compute_conserved_f64(&self.state);
        let e_spin = spin_energy_f64(&self.omega, &self.state.masses, &self.state.radii);
        let e_tot = e.total + self.e_spring + e_spin;
        let l_tot = total_angular_momentum_with_spin_f64(&self.state, &self.omega);
        let dlx = l_tot[0] - self.l0_tot[0];
        let dly = l_tot[1] - self.l0_tot[1];
        let dlz = l_tot[2] - self.l0_tot[2];
        let dl = (dlx * dlx + dly * dly + dlz * dlz).sqrt();

        let mut max_w = 0.0_f64;
        for w in &self.omega {
            let wn = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
            if wn > max_w {
                max_w = wn;
            }
        }

        let (fragments, m_lr_frac) = self.compute_fragments();
        let n = self.state.positions.len();
        let mut out = String::with_capacity(n * 110 + 320);
        out.push_str(&format!(
            "{{\"type\":\"frame\",\"scenario\":\"{}\",\"step\":{},\"t\":{:.5},\"n\":{},\"e_tot\":{:.6},\"e_kin\":{:.6},\"e_diss\":{:.6},\"max_omega\":{:.5},\"dL\":{:.3e},\"fragments\":{},\"m_lr_frac\":{:.4},\"paused\":{},\"recording\":{},\"record_frames\":{},\"record_path\":\"{}\",\"pos\":[",
            self.scenario,
            self.state.step,
            self.state.time_code,
            n,
            e_tot,
            e.kinetic + e_spin,
            self.e_diss,
            max_w,
            dl,
            fragments,
            m_lr_frac,
            if self.paused { "true" } else { "false" },
            if self.recording { "true" } else { "false" },
            self.record_frames,
            self.record_path
        ));
        for (i, p) in self.state.positions.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(&format!("[{:.4},{:.4},{:.4}]", p[0], p[1], p[2]));
        }
        out.push_str("],\"vel\":[");
        for (i, v) in self.state.velocities.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(&format!("[{:.4},{:.4},{:.4}]", v[0], v[1], v[2]));
        }
        out.push_str("],\"rad\":[");
        for (i, r) in self.state.radii.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(&format!("{:.4}", r));
        }
        out.push_str("],\"omega\":[");
        for (i, w) in self.omega.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(&format!("[{:.3},{:.3},{:.3}]", w[0], w[1], w[2]));
        }
        out.push_str("],\"group\":[");
        for (i, g) in self.groups.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            out.push_str(&format!("{}", g));
        }
        out.push_str("]}\n");
        out
    }
}

/// Minimal zero-dependency JSON string field extractor (for flat command lines).
fn extract_json_str<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let needle = format!("\"{}\":", key);
    let idx = line.find(&needle)?;
    let rest = line[idx + needle.len()..].trim_start();
    if !rest.starts_with('"') {
        return None;
    }
    let inner = &rest[1..];
    let end = inner.find('"')?;
    Some(&inner[..end])
}

/// Minimal zero-dependency JSON number field extractor (for flat command lines).
fn extract_json_f64(line: &str, key: &str) -> Option<f64> {
    let needle = format!("\"{}\":", key);
    let idx = line.find(&needle)?;
    let rest = line[idx + needle.len()..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == '+' || c == 'e' || c == 'E'))
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().ok()
}

fn apply_command(sim: &mut LiveSim, line: &str) {
    let trimmed = line.trim();
    if trimmed.is_empty() {
        return;
    }
    let cmd = match extract_json_str(trimmed, "cmd") {
        Some(c) => c,
        None => return,
    };
    match cmd {
        "pause" => sim.paused = true,
        "resume" => sim.paused = false,
        "reset" => {
            let next_scen = extract_json_str(trimmed, "scenario")
                .unwrap_or(&sim.scenario)
                .to_string();
            let prev_ts = sim.time_scale;
            let prev_paused = sim.paused;
            *sim = build_scenario(&next_scen, sim.seed);
            sim.time_scale = prev_ts;
            sim.paused = prev_paused;
            println!("live: reset scenario='{}' (N={})", sim.scenario, sim.state.positions.len());
        }
        "set_params" => {
            if let Some(v) = extract_json_f64(trimmed, "mu_s") {
                sim.params.mu_s = v.clamp(0.0, 2.0);
            }
            if let Some(v) = extract_json_f64(trimmed, "c_adh") {
                sim.params.c_adh = v.clamp(0.0, 1.0);
            }
            if let Some(v) = extract_json_f64(trimmed, "e_n") {
                sim.params.e_n = v.clamp(0.05, 1.0);
            }
            if let Some(v) = extract_json_f64(trimmed, "time_scale") {
                sim.time_scale = v.clamp(0.1, 6.0);
            }
            if let Some(v) = extract_json_f64(trimmed, "g_scale") {
                sim.g_scale = v.clamp(0.0, 4.0);
            }
        }
        "spawn_impactor" => {
            let speed = extract_json_f64(trimmed, "speed").unwrap_or(2.2);
            let target = match (
                extract_json_f64(trimmed, "tx"),
                extract_json_f64(trimmed, "ty"),
                extract_json_f64(trimmed, "tz"),
            ) {
                (Some(x), Some(y), Some(z)) => Some([x, y, z]),
                _ => None,
            };
            sim.spawn_impactor(speed, target);
        }
        "start_record" => {
            sim.start_record();
        }
        "stop_record" => {
            sim.stop_record();
        }
        _ => {}
    }
}

fn handle_client(mut stream: TcpStream, sim: &mut LiveSim) {
    let _ = stream.set_nodelay(true);
    let _ = stream.set_nonblocking(true);
    println!("live: client connected from {:?}", stream.peer_addr().ok());

    let mut read_buf: Vec<u8> = Vec::with_capacity(4096);
    let mut chunk = [0u8; 2048];
    let frame_interval = Duration::from_micros(16_666); // ~60 FPS cap
    let mut last_send = Instant::now() - frame_interval;

    loop {
        // 1. Drain any incoming JSON command lines (non-blocking)
        loop {
            match io::Read::read(&mut stream, &mut chunk) {
                Ok(0) => {
                    println!("live: client disconnected");
                    return;
                }
                Ok(n) => {
                    read_buf.extend_from_slice(&chunk[..n]);
                }
                Err(ref e) if e.kind() == io::ErrorKind::WouldBlock => break,
                Err(_) => {
                    println!("live: read error; closing client");
                    return;
                }
            }
        }
        while let Some(pos) = read_buf.iter().position(|&b| b == b'\n') {
            let line_bytes: Vec<u8> = read_buf.drain(..=pos).collect();
            if let Ok(line) = std::str::from_utf8(&line_bytes) {
                apply_command(sim, line);
            }
        }

        // 2. Step physics if running
        if !sim.paused {
            let substeps = (4.0 * sim.time_scale).round().clamp(1.0, 20.0) as usize;
            for _ in 0..substeps {
                sim.step_once();
            }
        }

        // 3. Send frame JSON line at ~60 Hz
        let now = Instant::now();
        if now.duration_since(last_send) >= frame_interval {
            last_send = now;
            sim.maybe_record_frame(false);
            let payload = sim.frame_json();
            if let Err(e) = stream.write_all(payload.as_bytes()) {
                if e.kind() != io::ErrorKind::WouldBlock {
                    println!("live: client write closed ({})", e);
                    return;
                }
            }
            let _ = stream.flush();
        } else {
            std::thread::sleep(Duration::from_millis(2));
        }
    }
}

/// Start the blocking TCP live-simulation server on `127.0.0.1:<port>`.
pub fn run_live_server(port: u16, scenario: &str, seed: u64) -> Result<(), String> {
    let addr = format!("127.0.0.1:{}", port);
    let listener = TcpListener::bind(&addr)
        .map_err(|e| format!("Failed to bind TCP listener on {}: {}", addr, e))?;
    let mut sim = build_scenario(scenario, seed);
    println!(
        "rubble_bench_core v2.1.0 LIVE server listening on {} (scenario='{}', N={})",
        addr,
        sim.scenario,
        sim.state.positions.len()
    );
    println!("Press Ctrl+C to stop. Waiting for Godot viewer connection...");

    for incoming in listener.incoming() {
        match incoming {
            Ok(stream) => handle_client(stream, &mut sim),
            Err(e) => eprintln!("live: accept error: {}", e),
        }
    }
    Ok(())
}
