# rubble-bench Specification (Phase 5c — Statistical Robustness & Scaling)

## 1. Unit System & Snapshot Schema v1.0
Dimensionless units `G = 1, M = 1, R = 1, T = 1`.
Snapshot Schema v1.0 keeps all 15 required keys with `{:.17e}` (`f64`) / `{:.9e}` (`f32`) precision.

## 2. Phase 5a SSDEM Normal + Spin + Friction + Rolling Model
Unchanged from v0.6.0 (`I_i = 0.4 m_i r_i^2`, exact overlap-plane lever arms `d_i + d_j == d`, Coulomb-limited `mu_s`, rolling resistance `mu_r`, `L_tot = L_orb + L_spin`).

## 3. Phase 5b / 5c Boundary Sweeps & `v*` Uncertainty
- `--mode boundary`: `v_imp = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]` × `b = [0.0, 0.25, 0.50, 0.70]` × `[(0.0, 0.0), (0.5, 0.05)]` × `e_n = 0.5` × 2 seeds (`128` rows).
- `--mode boundary-quick`: `v_imp = [1.5, 2.5, 3.5, 5.0]` × `b = [0.0, 0.50]` × `[(0.0, 0.0), (0.5, 0.05)]` × 1 seed (`16` rows).
- `--mode oblique-check`: `v_imp = [2.0, 2.25, 2.5, 2.75, 3.0, 3.25, 3.5, 4.0]` × `b = [0.50]` × `[(0.0, 0.0), (0.5, 0.05)]` × 5 seeds (`[1337, 2026, 42, 7, 99]`, `80` rows).
- `--mode oblique-quick`: `v_imp = [2.0, 2.5, 3.0, 3.5]` × `b = [0.50]` × `[(0.0, 0.0), (0.5, 0.05)]` × 2 seeds (`[1337, 2026]`, `16` rows).
- Scaling & engine flags: `--n-per-pile <K>` (default `12` → `N=2K` total), `--seeds <csv>`, `--engine python_ref_ssdem_fp64|rust_release`.
- Anti-tunneling guard: `dt = 0.0015` when `v_imp >= 3.0`, holding `t_end` fixed.
- Disruption threshold `v*`: linearly interpolated `v_imp` where mean `M_lr / M_tot` crosses `0.5` downward. When multiple seeds exist, `boundary_summary.json` also records `v_star_per_seed`, `v_star_seed_mean`, and `v_star_seed_std`.
- Outputs in `runs/rubble_sweeps/<sweep_id>/`: `results.csv`, `manifest.json`, `report.md`, `boundary_summary.json`, `plot_mlr_vs_v.svg`, `plot_phase_map.svg`.
