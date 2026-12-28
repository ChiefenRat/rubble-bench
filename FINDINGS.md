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

## F-005 (2026-12-28) — Full 96-Row Frictionless vs. Frictional Rubble-Pile Outcome Map
- **Version:** v0.6.0 (`641beed`)
- **Sweep ID:** `rubble_p5a_full_20261228T052414Z` (`results.csv`, `sha256=541a8d9b83f9...`, 96 rows, 58.85s)
- **Outcome counts:** `merger=89`, `hit_and_run=5`, `partial_disruption=1`, `catastrophic_disruption=1`
- **Conservation:** `|dL_tot| <= 4.5e-16` across all 96 runs (machine precision).
- **Key signal (friction shifts the disruption boundary):** At `v=2.20`, frictionless runs (`mu=0.00, 0.00`) yielded 6 non-mergers (4 hit-and-run, 1 partial at `M_lr=0.75`, 1 catastrophic at `M_lr=0.42`), while frictional runs (`mu=0.50, 0.05`) yielded only 1 hit-and-run (`v=2.20, b=0.50`) and merged all remaining cases while spinning particles up to `w_max=8.19`.
- **Next sweep:** Extend `v_imp` above `2.20` (e.g., `2.0 -> 5.0`) to map the full merger / hit-and-run / catastrophic-disruption phase boundary with and without friction.
