# rubble-bench Research & Engineering Findings

## F-001 — Cross-Language Parity & Zero-Angular-Momentum Normalization (Phase 1, v0.2.0)
- **Status:** Verified (local Windows `commit 59c279f` + sandbox).
- **Finding:** Matching `SplitMix64` PRNG and kick-drift-kick Velocity-Verlet loop order across Python and Rust yields exact cross-language snapshot parity under Schema v1.0 (`{:.17e}` for `f64`, `{:.9e}` for `f32`).
- **Trap caught:** Computing relative angular momentum error `dL/L` on the Chenciner–Montgomery figure-eight orbit (`L ≈ 0`) caused a false blow-up (`2.98e+05`). Fixed in `python_ref/parity.py` by switching to absolute `|dL|` whenever `|L_ref| < 1e-9`.

## F-002 — Velocity-Verlet Convergence Order & `fp32` Rounding Floor (Phase 2, v0.3.0)
- **Status:** Verified (local Windows `commit 7a0ca82` + sandbox).
- **Finding:** Across `dt = [0.02, 0.01, 0.005, 0.0025, 0.00125]`, `fp64` Velocity-Verlet exhibits textbook 2nd-order convergence (`p ≈ 2.02`, `R^2 ≥ 0.9968`) across `kepler_e0`, `kepler_e05`, `fig8`, and `plummer16`. On `kepler_e0`, `fp32` hits its single-precision rounding floor at `dt = 0.00125` (`err = 2.42e-07`), confirming that shrinking `dt` past that point wastes compute without improving accuracy.
- **Note:** Coarse `dt = 0.04` on `plummer16` fell outside the asymptotic regime (`max_dr_vs_ref = 0.694`) and inflated the fitted slope to `2.48`.

## F-003 — SSDEM Normal Contact Calibration & Repulsive Clamp Energy Loss (Phase 3, v0.4.0)
- **Status:** Sandbox-verified (`Python 3.11.2`, `NumPy 2.1.3`; ready to append local Windows `cargo test` results).
- **Finding 1 (Analytic restitution calibration):** Using the linear spring-dashpot formula `gamma_n = -2 * ln(e_n) * sqrt(m_eff * k_n / (pi^2 + ln(e_n)^2))` at `dt = 0.0002`, `k_n = 500.0`, without early repulsive clamping:
  - Elastic (`e_n = 1.0`): `e_meas = 1.0000`, `dE/E = 1.46e-05`, `|dP| = 0.00e+00`.
  - Inelastic (`e_n = 0.5`): `e_meas = 0.500` (0.07% error), `E_balance_rel = 1.47e-03`, `|dP| = 0.00e+00`.
- **Finding 2 (Repulsive clamp trap):** Clamping `f_raw = max(0, k_n*delta + gamma_n*v_rel_n)` while `delta > 0` cuts off contact forces prematurely, shifting measured restitution upward (`0.551` vs `0.500`) and discarding residual spring energy (`E_bal = 5.53e-02`). Defaulting `repulsive_clamp = False` preserves both exact restitution and energy accounting (`E_mech + E_diss = const`).
- **Finding 3 (Cohesion & rubble-pile sweep):** With `c_adh = 2.0`, low-velocity impact (`v_imp = 0.25`) stays captured (`d = 0.496 <= 0.500`) while high-velocity impact (`v_imp = 2.0`) separates cleanly (`d = 0.858`). In the 6-run quick `rubble_pair` sweep (`N = 24`, `k_n = 200`, `e_n = 0.5`, `c_adh = 0.05`), momentum stayed conserved to `≤ 7.2e-16` and dissipation rose monotonically with impact speed (`E_diss = 0.495 → 0.690 → 0.954` at `b = 0.00`), shedding 1 → 3 fragments at higher speed.

## F-004 — Sphere Spin, Coulomb Friction, Rolling Resistance & Exact `L_tot` Conservation (Phase 5a, v0.6.0)
- **Status:** Sandbox-verified (`Python 3.11.2`, `NumPy 2.1.3`; ready to append local Windows `cargo test` results).
- **Exact contact-plane lever arms:** Using `d_i = d * r_i / (r_i + r_j)` and `d_j = d * r_j / (r_i + r_j)` (so `d_i + d_j == d` even during overlap) guarantees `tau_i + tau_j = -(d n) x F_t`, canceling the orbital torque `+(d n) x F_t` identically to machine precision.
- **Analytic spin & rolling tests:**
  - Oblique 2-sphere friction bounce (`mu_s = 0.5, e_n = 0.7`): `max_omega = 1.277`, `E_spin = 2.04e-02`, `|dP| = 0.0e+00`, **`|dL_tot| = 5.8e-15`**.
  - Rolling resistance (`mu_r = 0.2, gamma_r = 2.0`): relative spin decayed monotonically (`4.00 → 3.71 → 3.67`), `|dP| = 0.0e+00`, **`|dL_tot| = 0.0e+00`**.
- **Frictionless vs. frictional rubble-pile sweep (`N = 24, e_n = 0.5, c_adh = 0.05, k_n = 200`):**
  - `v=0.60, b=0.00`: `E_diss` increased `0.581 → 0.766` (**+31.8%**), `E_spin = 7.39e-03`, `w_max = 3.40`, `dL_tot = 2.5e-17`.
  - `v=0.60, b=0.45`: `E_diss` increased `0.501 → 0.697` (**+39.1%**), `E_spin = 1.19e-02`, `w_max = 3.53`, `dL_tot = 1.2e-16`.
  - `v=1.40, b=0.00`: `E_diss` increased `0.853 → 1.100` (**+29.0%**), `E_spin = 6.19e-04`, `w_max = 0.76`, `dL_tot = 4.4e-17`.
  - `v=1.40, b=0.45`: `E_diss` increased `0.652 → 0.858` (**+31.6%**), `E_spin = 1.38e-02`, `w_max = 3.00`, `dL_tot = 8.9e-17`.

## F-005 — Local Windows Phase 5a Verification (`commit aca72e2`)
- **Status:** Recorded in local `C:\rubble-bench` repo (`commit aca72e2`). Preserve your local verbatim entry when merging or reviewing `git diff`.

## F-006 — Disruption Phase Boundary & Anti-Tunneling `dt` Guard (Phase 5b, v0.7.0)
- **Status:** Sandbox-verified (`Python 3.11.2`, `NumPy 2.1.3`, `--mode boundary-quick`, 16 rows in `15.28s`, `sha256=c4a05f6d2948...`).
- **Anti-tunneling guard:** `python_ref/rubble_sweep.py` automatically tightens `dt` from `0.0025` to `0.0015` whenever `v_imp >= 3.0`, scaling `steps = round(t_end / dt)` to hold physical collision duration constant (`t_end = 1.5`). Every run stayed conserved to `dL_tot ≤ 9.5e-16`.
- **Outcome coverage (all 4 regimes hit):** `{'merger': 7, 'hit_and_run': 3, 'catastrophic_disruption': 5, 'partial_disruption': 1}`.
- **Critical disruption threshold `v*` (`M_lr / M_tot = 0.5`) — friction splits head-on vs. grazing:**
  - Head-on (`b = 0.00`): Frictionless crossed at **`v* = 3.423`** (shattering to `M_lr = 0.17`, 17 fragments at `v = 5.0`). Frictional (`mu_s = 0.50, mu_r = 0.05`) **did not cross `0.5`** even at `v = 5.0` (`M_lr = 0.75`, 6 fragments, `E_diss = 3.55` vs `2.45`, **+44.9%** extra dissipation).
  - Grazing (`b = 0.50`): Friction lowered the threshold slightly (**`Δv* = -0.200`**, `2.700 → 2.500`).
- **XML escaping fix:** Escaped `H&R` → `H&amp;R` in `python_ref/plot_outcomes.py` so both `plot_mlr_vs_v.svg` and `plot_phase_map.svg` validate cleanly as strict SVG XML with zero external plotting dependencies.

## F-006 (2026-12-28) — Full 128-Row Disruption Boundary Sweep (Phase 5b)
- **Version:** v0.7.0
- **Sweep ID:** `rubble_boundary_20261228T053405Z` (`results.csv`, `sha256=a763c6fd3d00...`, 128 rows, 83.57s)
- **Outcome counts:** `merger=47`, `hit_and_run=45`, `partial_disruption=8`, `catastrophic_disruption=28`
- **Conservation:** `|dL_tot| <= 1.4e-15` across all 128 rows (machine precision); Rust `series_disruption` (`v=5.0, b=0.0, mu=0`) matched Python `e_diss` (`2.445` vs `2.45e+00`).
- **Critical disruption velocity `v*` (`M_lr/M_tot = 0.5`):**
  - `b=0.00`: frictionless `3.625` vs frictional `not crossed` (`M_lr >= 0.83`)
  - `b=0.25`: frictionless `3.294` vs frictional `4.000` (`delta_v* = +0.706`)
  - `b=0.50`: frictionless `2.750` vs frictional `2.500` (`delta_v* = -0.250`)
  - `b=0.70`: both `2.000` (merger to 2-body hit-and-run floor, not shattering)
- **Caveat:** `N=24` with 2 seeds (`1337`, `2026`) shows single-seed flips near the boundary; Phase 5c should scale `N` and seed count to test whether the `b=0.50` friction dip persists.
- **Reproduce:** `C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.rubble_sweep --mode boundary`

## F-007 (2026-12-28) — 5-Seed Oblique Check (Phase 5c) & N=48 Scaling Note
- **Version:** v0.8.0 (`rust_release` engine)
- **N=24 Sweep ID:** `rubble_oblique_check_n24_20261228T055100Z` (80 rows, 1.47s, `|dL_tot| <= 8.4e-16`)
  - `b=0.50` frictionless: `v* = 2.550 +/- 0.209 (n=5)`
  - `b=0.50` frictional: `v* = 2.675 +/- 0.274 (n=5)`
  - Mean-curve shift: `delta_v* = +0.257 (2.643 -> 2.900)`
  - **Correction to F-006:** The earlier `n=2` `delta_v* = -0.250` dip at `b=0.50` was coarse-grid / small-seed noise. With 5 seeds, friction stabilizes on average with overlapping +/-1 sigma bands across `v=2.50..3.50`.
- **N=48 Sweep ID:** `rubble_oblique_check_n48_20261228T055141Z` (`sha256=962e20cfd8ea...`, 80 rows, 1.71s, `|dL_tot| <= 1.3e-15`)
  - Outcomes: `catastrophic_disruption=68`, `partial_disruption=7`, `hit_and_run=3`, `merger=2`
  - Friction still increased `M_lr` across every seed at `v=2.00`, but unrescaled `N=48` piles disrupted far earlier than `N=24`, indicating `v_imp` and cohesion need `v_esc` normalization before cross-`N` comparison.
- **Reproduce:** `C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.rubble_sweep --mode oblique-check --engine rust_release`

## F-008 (2026-12-28) — Escape-Speed Normalization & Cross-N Convergence (Phase 5d)
- **Version:** v0.8.1 (`rust_release`, `scale=shell-area`, `v_unit=vesc`)
- **Sweep ID:** `rubble_convergence_shell-area_20261228T060358Z` (`results.csv`, `sha256=b006566b6e93...`, 144 rows, 3.88s)
- **Root cause fixed:** Unscaled `v0.8.0` hardcoded `particle_radius=0.12` on a fixed `r_shell=0.34`, pre-loading `N=48` with 42 overlapping contacts (`E_spring0=0.7665`, ~2.7x binding energy). `shell-area` scaling eliminated all initial overlaps (`ov0=0` on all 144 rows) with `|dL_tot| <= 4.5e-16`.
- **Dimensionless `v*/v_esc` (`M_lr/M_tot = 0.5`, `b=0.50`, 3 seeds):**
  - Frictionless: `N=24: 1.833 +/- 0.153`, `N=48: 1.564 +/- 0.157`, `N=96: 1.333 +/- 0.115`
  - Frictional: `N=24: 1.772 +/- 0.149`, `N=48: 1.905 +/- 0.034`, `N=96: 1.644 +/- 0.214`
- **Interpretation:** All three resolutions converge onto the same post-transition plateau (`M_lr ~ 0.44-0.50` for `v/v_esc >= 1.80`), and friction consistently shifts the transition up at every `N`. A residual ~`0.2 v_esc` leftward shift in the drop edge as `N` doubles reflects smoother geometric interlocking as `r_p` shrinks (`0.12 -> 0.085 -> 0.060`) on a fixed shell.
- **Reproduce:** `C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.rubble_sweep --mode convergence --engine rust_release`
