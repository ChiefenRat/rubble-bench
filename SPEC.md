# rubble-bench Specification (Phase 5d — Escape-Speed Normalization & Cross-N Convergence)

## 1. Unit System & Snapshot Schema v1.0
Dimensionless units `G = 1, M = 1, R = 1, T = 1`.
Snapshot Schema v1.0 keeps all 15 required keys with `{:.17e}` (`f64`) / `{:.9e}` (`f32`) precision.

## 2. Phase 5a SSDEM Normal + Spin + Friction + Rolling Model
Unchanged from v0.6.0 (`I_i = 0.4 m_i r_i^2`, exact overlap-plane lever arms `d_i + d_j == d`, Coulomb-limited `mu_s`, rolling resistance `mu_r`, `L_tot = L_orb + L_spin`).

## 3. Phase 5d Scaling, Normalization & Convergence
- `v_esc = sqrt(2 * G * (M1 + M2) / (R1 + R2))` where `R_k = max_i(|r_i - r_com,k| + radius_i)` is the outermost-surface pile radius.
- Specific impact energy `Q_R = 0.5 * mu * v_imp^2 / (M1 + M2)` with `mu = M1*M2/(M1+M2)`.
- Resolution scaling modes (`--scale-pile`):
  - `none`: legacy constant `r_p = 0.12`, unscaled `k_n`, `c_adh`.
  - `volume`: `r_p = 0.12 * (12 / n_per_pile)^(1/3)`, `k_n_eff = k_n * (12 / n_per_pile)`, `c_adh_eff = c_adh * (12 / n_per_pile)`.
  - `shell-area` (default for `convergence*`): `r_p = 0.12 * sqrt(12 / n_per_pile)`, `k_n_eff = k_n * (12 / n_per_pile)`, `c_adh_eff = c_adh * (12 / n_per_pile)` — guarantees `init_overlaps == 0` at `N=24, 48, 96`.
- `--mode convergence`: `n_per_pile = [12, 24, 48]` (`N = 24, 48, 96`) × `v/v_esc = [0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2]` × `b = 0.50` × `[(0.0, 0.0), (0.5, 0.05)]` × 3 seeds (`144` rows).
- `--mode convergence-quick`: `n_per_pile = [12, 24]` × `v/v_esc = [1.0, 1.4, 1.8, 2.2]` × `b = 0.50` × `[(0.0, 0.0), (0.5, 0.05)]` × 1 seed (`16` rows).
- Outputs: `results.csv`, `manifest.json`, `report.md`, plus `convergence_summary.json` and `plot_convergence.svg` via `python_ref.plot_convergence`.
