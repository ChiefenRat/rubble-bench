## F-008 — Phase 5c Windows 5-Seed `oblique-check` (v0.8.0, `rust_release`)
- `N=24` (`rubble_oblique_check_n24_20261228T055100Z`, 80 rows in `1.47s`, `|dL_tot| <= 8.4e-16`):
  - `b=0.50` frictionless: `v* = 2.550 ± 0.209 (n=5)` (`M_lr 0.35..0.65`)
  - `b=0.50` frictional: `v* = 2.675 ± 0.274 (n=5)` (`M_lr 0.30..1.00`)
  - Mean-curve shift: `delta_v* = +0.257 (2.643 -> 2.900)` — fully overturned the old Phase 5b `n=2` `-0.250` dip.
- `N=48` unrescaled (`rubble_oblique_check_n48_20261228T055141Z`, `sha256=962e20cfd8ea...`, 80 rows in `1.71s`, `|dL_tot| <= 1.3e-15`):
  - `b=0.50` frictionless: `v* = not crossed` (`M_lr 0.10..0.37`)
  - `b=0.50` frictional: `v* = 2.428 ± 0.345 (n=4)` (`M_lr 0.21..0.61`)
  - Frictional curve stayed strictly above frictionless at every velocity (`v=2.00..4.00`), but `N=48` disrupted dramatically earlier (`68/80` CD).

## F-009 — Root Cause of Unrescaled `N=48` Early Disruption & Phase 5d Fix (v0.8.1)
- In `build_rubble_pair` (`python_ref/contact.py` and `rust_core/src/contact.rs`), `M_pile = 0.5` and `r_shell = 0.34` were fixed while `particle_radius = 0.12` was hardcoded constant:
  - `N=24` (`r_p=0.1200`): `init_overlaps = 0`, `E_spring0 = 0.0000`, `U_bind_A = 0.2529`.
  - `N=48` (`r_p=0.1200`): `init_overlaps = 42`, `max_delta = 0.0245`, `E_spring0 = 0.7665` (~2.7× `U_bind_A = 0.2849`).
  - `N=96` (`r_p=0.1200`): `init_overlaps = 265`, `max_delta = 0.0922`, `E_spring0 = 86.0761` (~281× `U_bind_A = 0.3058`).
- With `scale_pile = "shell-area"` (`r_p = 0.12 * sqrt(12 / n_per_pile)`, `k_n_eff = k_n * (12 / n_per_pile)`, `c_adh_eff = c_adh * (12 / n_per_pile)`), `init_overlaps == 0` at `N=24, 48, 96`.
- Sandbox verification (`python_ref`, `rustc` unavailable in sandbox):
  - `python3 -m python_ref.check`: `14 PASS, 0 FAIL, 1 SKIP` (`0.57s`).
  - `python3 -m python_ref.rubble_sweep --mode convergence-quick --sweep-id sandbox_p5d`: `16` rows in `34.94s` (`sha256=35d0602796fd...`, `ov0=0` on all 16 rows, `|dL_tot| <= 4.0e-16`, `outcome_counts: {'merger': 6, 'hit_and_run': 10}`).
  - `plot_convergence`:
    - `N=24` frictionless `v*/v_esc = 1.800`, `N=48` frictionless `v*/v_esc = 1.800` (exact match).
    - `N=24` frictional `v*/v_esc = 1.800`, `N=48` frictional `v*/v_esc = 2.067`.
