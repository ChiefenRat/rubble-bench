## F-006 — Phase 5b Full Boundary Sweep (Windows, v0.7.0)
- Run ID: `rubble_boundary_20261228T053405Z` (`results.csv`, `sha256=a763c6fd3d00...`, `128` rows, `83.57s`, `|dL_tot| <= 1.4e-15`).
- Outcome counts: `merger=47`, `hit_and_run=45`, `partial_disruption=8`, `catastrophic_disruption=28`.
- Disruption threshold `v*` (`M_lr / M_tot = 0.5`):
  - `b=0.00`: frictionless `v* = 3.625` vs frictional `not crossed` (`M_lr` `0.83..1.00`).
  - `b=0.25`: frictionless `v* = 3.294` vs frictional `v* = 4.000` (`delta_v* = +0.706`).
  - `b=0.50`: frictionless `v* = 2.750` vs frictional `v* = 2.500` (`delta_v* = -0.250`) — visually confirmed in `plot_mlr_vs_v.svg`.
  - `b=0.70`: both `v* = 2.000` (merger to 2-body hit-and-run floor).
- Rust `series_disruption` (`v=5.0, b=0.0, mu=0`) matched Python `e_diss` (`2.445` vs `2.45e+00`).

## F-007 — Phase 5c Sandbox Verification (v0.8.0, Python-only sandbox)
- `python3 -m python_ref.check`: `14 PASS, 0 FAIL, 1 SKIP` (`0.58s`, `rebound` absent).
- `python3 -m python_ref.parity`: `4 PASS, 0 FAIL, 12 SKIP` (`0.46s`, `rustc`/`cargo` and `rebound` absent).
- `python3 -m python_ref.rubble_sweep --mode oblique-quick --sweep-id sandbox_p5c`: `16` rows in `15.00s` (`results.csv` `sha256=948d5a13112c...`, `|dL_tot| <= 4.9e-16`, `outcome_counts: {'hit_and_run': 11, 'catastrophic_disruption': 3, 'merger': 2}`).
- `python3 -m python_ref.plot_outcomes runs/rubble_sweeps/sandbox_p5c`:
  - `b=0.50 mu=(0.00, 0.00)`: `v* = 2.833 ± 0.236 (n=2)` (`M_lr 0.38..0.56`), mean-curve `v* = 2.750`.
  - `b=0.50 mu=(0.50, 0.05)`: `v* = 2.500 ± 0.000 (n=2)` (`M_lr 0.38..1.00`), mean-curve `v* = 2.500`.
  - Friction shift at `b=0.50`: `delta_v* = -0.250 (2.750 -> 2.500)`.
- Note: `cargo test` / `rust_release` verification pending on Windows (`rustc` unavailable in sandbox). Run `oblique-check` (5 seeds) on Windows to test whether the `b=0.50` friction inversion persists above seed noise.
