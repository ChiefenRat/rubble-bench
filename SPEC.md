# rubble-bench Specification (Phase 5a — Granular SSDEM & Schema v1.0)

## 1. Unit System & Snapshot Schema v1.0
Dimensionless units `G = 1, M = 1, R = 1, T = 1`.
Snapshot Schema v1.0 keeps all 15 required keys (`schema_version`, `seed`, `integrator`, `precision`, `dt`, `softening_eps`, `step`, `time_code`, `masses`, `radii`, `positions`, `velocities`, `energy`, `momentum`, `angular_momentum`) with `{:.17e}` (`f64`) / `{:.9e}` (`f32`) precision.

## 2. Phase 5a SSDEM Normal + Spin + Friction + Rolling Model
- Solid uniform sphere moment of inertia: `I_i = (2/5) * m_i * r_i^2`.
- Exact lever arms at contact plane: `d_i = d * r_i / (r_i + r_j)`, `d_j = d * r_j / (r_i + r_j)` (`d_i + d_j == d`).
- Normal force: `f_raw = k_n * delta + gamma_n * v_rel_n`; `f_n = f_raw - c_adh`.
- Relative surface velocity: `v_rel_surf = (v_j - v_i) - (omega_i * d_i + omega_j * d_j) x n_hat`.
- Tangential slip: `v_t = v_rel_surf - dot(v_rel_surf, n_hat) * n_hat`.
- Sliding friction (applied `-F_t` to `i`, `+F_t` to `j`): `F_t = -gamma_t * v_t`, clamped to `|F_t| <= mu_s * max(f_n, 0.0)`.
- Exact contact torque: `tau_i = (-d_i * n_hat) x F_t`, `tau_j = (-d_j * n_hat) x F_t` (cancels orbital torque identically).
- Rolling resistance: `tau_r = -gamma_r * (omega_j - omega_i)`, clamped to `mu_r * max(f_n, 0.0) * r_eff`, applied `-tau_r` to `i` and `+tau_r` to `j`.
- Total angular momentum: `L_tot = sum(m_i * r_i x v_i + I_i * omega_i)`.
- Backward compatibility: `mu_s == 0.0 && mu_r == 0.0` reproduces Phase 3; `k_n == 0.0` reproduces Phase 0/1/2 bit-identically.

## 3. Hardware Budgets & Exclusions
- 6 GB RAM cap per sweep, 35 GB active NVMe data cap, zero external Rust crates.
- `viewer/` (`C:\rubble-bench\viewer\project.godot`) and `C:\MathematicalTheoremSolver\project.godot` are outside this archive and stay untouched.
