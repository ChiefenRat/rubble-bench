# rubble-bench Verified Findings (`F-009` – `F-010`, v3.0.3)

These entries record the verified overnight `v3.0.2` Windows runs (`3,076,624` total runs on i9-13900F, 16 threads, `0` numerical conservation failures) and the `v3.0.3` `dt`-convergence diagnosis & fix.

## `F-009` — Explicit Tangential Damping Instability at High `mu_s` in `roche_breakup`

- **Run:** `explore_roche_breakup_1798434753` (`1,463,640` verified runs, `211.7 runs/s`, `max |dL_tot| = 1.20e-14`)
- **Observation:**
  - For `q/R_roche >= 0.5`: `mu_s = 0.0..0.6` produced **`mean_ml = 0.000`** (`max_omega <= 13.81`).
  - At `mu_s = 0.7 -> 0.8 -> 0.9`, `max_omega` spiked **`41.88 -> 106.71 -> 201.46`** and `frac_shattered` (`mass_loss > 0.5`) jumped **`0.000 -> 0.047 -> 0.290`**.
  - Worst-case shattering row: `q/R_roche = 0.662490`, `mu_s = 0.893307`, `mu_r = 0.066376`, `c_adh = 0.020780`, `e_n = 0.45`, `spin0 = 0.337750` (`mass_loss = 0.974684`, `fragments = 74`, `e_diss = 3.342`, `dL_tot = 2.07e-15`).
- **Root Cause (Confirmed via `dt`-Convergence):**
  - Explicit Velocity-Verlet tangential/rolling damping overshoots zero relative surface velocity on low-mass satellite spheres (`m = 0.14 / 79 = 0.001772`, `I = 5.49e-6`) at `dt = 0.005`, pumping spin energy while still conserving total angular momentum `L_tot` to machine precision (`~1e-15`).
- **Fixed-`t_end = 6.0` `dt`-Convergence Table (`seed = 2026`, exact `fp64` replica):**

| Mode | `dt` | `steps` | `mass_loss` | `fragments` | `max_omega` | `e_diss` |
| --- | --- | --- | --- | --- | --- | --- |
| Unclamped | `0.0050` | `1200` | `0.038` | `4` | `13.44` | `0.6143` |
| Unclamped | `0.0025` | `2400` | `0.000` | `1` | `1.80` | `0.0183` |
| Unclamped | `0.0010` | `6000` | `0.000` | `1` | `1.74` | `0.0092` |
| Unclamped | `0.0005` | `12000` | `0.000` | `1` | `1.83` | `0.0069` |
| Clamped (v3.0.3) | `0.0050` | `1200` | `0.000` | `1` | `1.79` | `2.3862` |
| Clamped (v3.0.3) | `0.0025` | `2400` | `0.000` | `1` | `1.62` | `0.0102` |
| Clamped (v3.0.3) | `0.0010` | `6000` | `0.000` | `1` | `1.77` | `0.0070` |
| Clamped (v3.0.3) | `0.0005` | `12000` | `0.000` | `1` | `1.74` | `0.0058` |

- **`v3.0.3` Fix (3 layers, zero external crates):**
  1. `contact_forces_clamped_f64` in `rust_core/src/contact.rs` clamps tangential sliding force and rolling torque to half the exact two-sphere zero-slip impulse limit (`0.5 / inv_mt * |v_t| / dt`). `contact_forces_f64` stays unchanged (`clamp_dt = 0.0`) for full `v1.0.0`/`v2.x` parity.
  2. `explorer.rs` tightens `roche_breakup` step size to `dt = 0.0025, steps = 2400` whenever `mu_s > 0.60` (keeping `t_end = 6.0` fixed).
  3. `explorer.rs` flags any run with `max_omega > 50.0` (`roche_breakup`) or `max_omega > 80.0` (`ejecta_beta`) as `SUSPECT_FRICTION_INSTABILITY`, excluding it from `ElitePool`, `top_replays`, and `VERIFIED` stats.

## `F-010` — `ejecta_beta` Rebound vs. Real-Ejecta Peak Enhancement

- **Run:** `explore_ejecta_beta_1798441674` (`1,612,984` verified runs, `233.3 runs/s`, `max |dL_tot| = 1.67e-15`)
- **Measured Regime Curve:**
  - Mean `beta` rises from `0.768` (`v_imp = 1.0`) to a peak of **`1.010`** (`v_imp = 5.0`), then declines (`0.501` at `v_imp = 6.5`).
  - High sliding friction (`mu_s > 0.6`) exceeds low friction (`mu_s < 0.3`) across every `v_imp = 3.5..7.0` bin by `+0.133` to `+0.512`.
- **Rebound vs. Real Ejecta Separation:**
  - Raw top-10 `beta = 1.35–1.37` were pure **elastic rebounds** (`m_ej_frac = 0.0`, `fragments = 1`).
  - Verified **real ejecta** (`m_ej_frac > 0.01`, `fragments >= 2`) peaks at **`beta = 1.313–1.334`**, tightly clustered at `v_imp = 4.13–4.56`, `b = 0.26–0.32`, `mu_s = 0.40–0.64` (across `c_adh = 0.0015..0.147`).
- **`v3.0.3` Reporting Upgrade:**
  - `python_ref/explore_report.py` now classifies `m_ej > 0.01, fragments >= 2` separately from `m_ej == 0, fragments == 1` elastic rebounds and emits a dedicated **Top 10 Verified Real-Ejecta Candidates** table in `DISCOVERY_REPORT.md`.
