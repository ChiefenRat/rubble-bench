# rubble-bench Specification (Phase 5b — Phase Boundary & Schema v1.0)

## 1. Unit System & Snapshot Schema v1.0
Dimensionless units `G = 1, M = 1, R = 1, T = 1`.
Snapshot Schema v1.0 keeps all 15 required keys with `{:.17e}` (`f64`) / `{:.9e}` (`f32`) precision.

## 2. Phase 5a SSDEM Normal + Spin + Friction + Rolling Model
Unchanged from v0.6.0 (`I_i = 0.4 m_i r_i^2`, exact overlap-plane lever arms `d_i + d_j == d`, Coulomb-limited `mu_s`, rolling resistance `mu_r`, `L_tot = L_orb + L_spin`).

## 3. Phase 5b Boundary Sweep & `v*` Definition
- `--mode boundary`: `v_imp = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]` × `b = [0.0, 0.25, 0.50, 0.70]` × `[(0.0, 0.0), (0.5, 0.05)]` × `e_n = 0.5` × 2 seeds (`128` rows).
- `--mode boundary-quick`: `v_imp = [1.5, 2.5, 3.5, 5.0]` × `b = [0.0, 0.50]` × `[(0.0, 0.0), (0.5, 0.05)]` × 1 seed (`16` rows).
- Anti-tunneling guard: `dt = 0.0015` when `v_imp >= 3.0`, holding `t_end` fixed.
- Disruption threshold `v*`: linearly interpolated `v_imp` where mean `M_lr / M_tot` crosses `0.5` downward.
- Outputs in `runs/rubble_sweeps/<sweep_id>/`: `results.csv`, `manifest.json`, `report.md`, `boundary_summary.json`, `plot_mlr_vs_v.svg`, `plot_phase_map.svg`.
