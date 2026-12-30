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

## `F-009` (v3.0.3 Confirmation) — High-`mu_s` Instability Eliminated; Real Friction Stabilizes Tidal Stripping

- **Run:** `C:\rubble-bench\runs\explore_roche_breakup_1798476878` (`DONE`, `212.5 MB` CSV, `v3.0.3` with `contact_forces_clamped_f64` + `dt = 0.0025` for `mu_s > 0.60`)
- **Scale & Conservation:** `1,008,952` verified runs (`Stage 1 = 48`, `Stage 2 = 1,008,904`) in `6,912.90s` (`146.0 runs/s`), **`0 SUSPECT_NUMERICAL`**, **`0 SUSPECT_FRICTION_INSTABILITY`**, `max |dP| = 5.93e-15`, `max |dL_tot| = 1.22e-14`.
- **Distribution:** `mass_loss` min `0.000` | p50 `0.443` | p90 `0.608` | max `0.861` (`795,186 / 1,008,952` = **`78.8%`** disrupting).
- **Verified Physical Effects (reversing the `v3.0.2` explicit damping artifact):**
  - **Sliding friction (`mu_s < 0.3` vs `> 0.6`):** mean `mass_loss` `0.371` vs `0.323` (**`delta = -0.049`**) — confirming the `v3.0.2` `mu_s >= 0.7` shattering spike (`max_omega` up to `201.46`) was an explicit damping overshoot artifact and that resolved friction slightly *stabilizes* tidal stripping.
  - **Cohesion (`c_adh < 0.008` vs `> 0.015`):** mean `mass_loss` `0.437` vs `0.007` (**`delta = -0.429`**).
  - **Initial spin (retrograde `<-0.15` vs prograde `>+0.15`):** mean `mass_loss` `0.234` vs `0.430` (**`delta = +0.196`**).
- **Transition Cliff:** Top 10 verified candidates all sit cleanly on the 50/50 disruption cliff (`mass_loss = 0.506`, `M_lr = 0.494`, `score = 2.217`, `17–23` fragments; replays in `replays/top_1`..`top_3`).
- **Dataset:** `roche_breakup_v3_0_3_1009k.parquet` (`Zstd`-compressed).

## `F-010` (v3.0.3 Confirmation) — `ejecta_beta` Real-Ejecta Peak vs. Elastic Rebound

- **Run:** `C:\rubble-bench\runs\explore_ejecta_beta_1798506418` (`DONE`, `v3.0.3` with `contact_forces_clamped_f64` and `SUSPECT_FRICTION_INSTABILITY` guard)
- **Scale & Conservation:** `1,400,122` verified runs (`Stage 1 = 48`, `Stage 2 = 1,400,074`) in `6,912.78s` (`202.5 runs/s`), **`0 SUSPECT_NUMERICAL`**, **`0 SUSPECT_FRICTION_INSTABILITY`**, `max |dP| = 1.45e-15`, `max |dL_tot| = 1.76e-15`.
- **Distribution:** `beta` min `0.141` | p50 `0.589` | p90 `0.983` | max `1.398` (pure elastic rebound; `176,170` = `12.6%`).
- **Real Ejecta (`m_ej > 0.01`, `fragments >= 2`):** `1,223,952 / 1,400,122` (**`87.4%`**), with `104,402` (**`7.5%`**) achieving `beta > 1.0`.
  - **Real-ejecta peak:** **`beta = 1.348`** (`v_imp = 4.49`, `b = 0.28`, `mu_s = 0.87`, `c_adh = 0.085`, `m_ej = 0.011`, `2` fragments, `|dL_tot| = 1.0e-16`).
  - **Top 10 cluster:** `v_imp = 3.94–5.11`, `b = 0.26–0.32`, `mu_s = 0.59–0.90` (all `m_ej = 0.011`, `2` fragments).
  - **Heavy shattering regime (`mu_s = 0.01`, `m_ej = 0.506`, `35–41` fragments):** drops `beta` to `0.23–0.40`.
  - **Cohesion (`c_adh < 0.04` vs `> 0.10`):** mean `beta` `0.607` vs `0.831`.
- **Dataset:** `ejecta_beta_v3_0_3_1400k.parquet` (`Zstd`-compressed).


## F-011 — Rotational Breakup Cliff (`spin_breakup`, `N = 249` FCC) & `dt`-Convergence Audit of the Friction Split (`v3.2.0`)

- **Run:** `explore_spin_breakup_1798515351` (1-hour campaign on Windows 11, Intel i9-13900F, 24 threads, Rust `1.101.0`, `SpatialGrid` broad-phase `AUTO_GRID_CROSSOVER_N = 100`)
- **Dataset:** `272,164` verified runs (`78.7 runs/s`), `0 SUSPECT_NUMERICAL`, `0 SUSPECT_FRICTION_INSTABILITY`
- **Conservation:** `max |dP| = 1.04e-15`, `max |dL_tot| = 1.63e-14`
- **Setup:** `N = 249` near-touching 3D FCC rubble-pile sphere (`step_a = 0.40`, `r = 0.138`, `M = 1.0`, `R = 1.0`, $\omega_c = 1.0$), `k_n = 28.0`, `e_n = 0.40`, `gamma_t = 8.0`, `gamma_r = 0.6`, `eps = 0.06`, `dt = 0.006`, `max_steps = 500` (`t_end = 3.0`), clamped tangential/rolling impulses, Lever #2 early-stop enabled for non-replay runs.

### Verified `0.02`-Wide Sub-Bin Profile (`1.34..1.46 omega_c`)

| `spin0` ($\omega_c$) | `n` | Mean `mass_loss` | `low_c` vs `high_c` | `low_mu` vs `high_mu` (`delta`) |
| --- | ---: | ---: | --- | --- |
| `1.34` | `703` | `0.026` | `0.069` vs `0.010` | `0.022` vs `0.031` (`+0.009`) |
| `1.36` | `715` | `0.037` | `0.079` vs `0.023` | `0.026` vs `0.035` (`+0.010`) |
| `1.38` | `15,340` | `0.665` | `0.688` vs `0.074` (`9x`) | `0.096` vs `0.100` (`+0.004`) |
| `1.40` | `33,570` | `0.648` | `0.672` vs `0.456` | `0.319` vs `0.546` (**`+0.227`**) |
| `1.42` | `161,634` | `0.718` | `0.743` vs `0.772` (Stage-2 skew) | `0.604` vs `0.784` (**`+0.180`**) |
| `1.44` | `1,434` | `0.803` | `0.904` vs `0.844` | `0.758` vs `0.862` (**`+0.104`**) |
| `1.46` | `743` | `0.919` | `0.946` vs `0.917` | `0.900` vs `0.928` (`+0.028`) |

### `dt`-Convergence Audit on the `spin0 = 1.40` Friction Split (Exact `fp64` C Replica)

Fixed `t_end = 3.0`, `N = 249`, `spin0 = 1.40`, `c_adh = 0.030`, `mu_r = 0.005`, clamped SSDEM contacts, `gcc -O2 -lm`:

| Seed | `dt` | Steps | `mu_s = 0.15` `mass_loss` (frags, `max_w`) | `mu_s = 0.80` `mass_loss` (frags, `max_w`) | `delta` (`high - low`) | Max `|dL_tot|` |
| ---: | ---: | ---: | --- | --- | ---: | ---: |
| `1001` | `0.0060` | `500` | `0.1968` (`15`, `2.027`) | `0.1647` (`13`, `2.812`) | `-0.0321` | `2.23e-16` |
| `1001` | `0.0030` | `1000` | `0.2249` (`17`, `2.034`) | `0.3655` (`15`, `2.739`) | `+0.1406` | `6.67e-16` |
| `1001` | `0.0015` | `2000` | `0.4016` (`17`, `2.134`) | `0.1606` (`14`, `2.636`) | `-0.2410` | `4.47e-16` |
| `2002` | `0.0060` | `500` | `0.2169` (`14`, `2.130`) | `0.1687` (`13`, `2.807`) | `-0.0482` | `3.52e-17` |
| `2002` | `0.0030` | `1000` | `0.2329` (`16`, `2.217`) | `0.1566` (`12`, `2.673`) | `-0.0763` | `2.30e-16` |
| `2002` | `0.0015` | `2000` | `0.2329` (`16`, `2.285`) | `0.1647` (`13`, `2.505`) | `-0.0682` | `2.24e-16` |
| `3003` | `0.0060` | `500` | `0.2008` (`13`, `2.224`) | `0.1727` (`12`, `2.533`) | `-0.0281` | `8.88e-16` |
| `3003` | `0.0030` | `1000` | `0.1727` (`12`, `2.179`) | `0.1486` (`11`, `2.831`) | `-0.0241` | `1.00e-15` |
| `3003` | `0.0015` | `2000` | `0.1406` (`10`, `2.084`) | `0.1406` (`11`, `2.935`) | `0.0000` | `8.88e-16` |

Cohesion cross-check (`seed = 1001`, `spin0 = 1.40`, `mu_r = 0.005`, `t_end = 3.0`):

| `c_adh` | `dt = 0.006` (`low -> high`, `delta`) | `dt = 0.0015` (`low -> high`, `delta`) |
| ---: | --- | --- |
| `0.000` | `0.574 -> 0.610` (`+0.036`) | `0.723 -> 0.586` (`-0.137`) |
| `0.010` | `0.217 -> 0.586` (`+0.369`) | `0.245 -> 0.161` (`-0.084`) |
| `0.020` | `0.120 -> 0.177` (`+0.056`) | `0.116 -> 0.165` (`+0.048`) |
| `0.050` | `0.209 -> 0.386` (`+0.177`) | `0.189 -> 0.185` (`-0.004`) |

### Verdict (Honest Classification)

- **Sharp rotational cliff (`1.36 -> 1.46 omega_c`) & cohesion stabilization (`1.38`: `9x` less loss at high `c_adh`):** **Verified.** Robust across the 272k-run campaign and consistent with tensile bonding resisting centrifugal shedding.
- **High-`mu_s` -> higher `mass_loss` shift (`+0.227` at `1.40`, `+0.180` at `1.42`):** **NOT confirmed as robust physics (timestep-sensitive / cliff-artifact candidate).** In the exact `fp64` replica at `c_adh = 0.030`, `mu_s = 0.80` does *not* systematically exceed `mu_s = 0.15` across seeds 1001/2002/3003. In the `seed = 1001` cohesion sweep, `dt = 0.006` produced positive `high - low` deltas on all four `c_adh` values (`+0.036` to `+0.369`), whereas tightening `4x` to `dt = 0.0015` reversed or flattened three of four (`-0.137`, `-0.084`, `+0.048`, `-0.004`). Total dissipation `e_diss` also shifted slightly downward with smaller `dt` (`~0.093 -> ~0.083`), while individual-grain peak spin `max_omega` remained consistently higher for `mu_s = 0.80` (`2.51..2.94` vs `2.03..2.29`, bounded and conservative).
- **Recommended follow-up:** Before treating any friction-induced destabilization in `spin_breakup` as physical, run a tighter `dt = 0.0015` targeted sweep across `1.36..1.46 omega_c` with uniform (non-adaptive) Stage-1 sampling to eliminate both timestep sensitivity and Stage-2 clustering skew.


## F-011 (Update — Resolved in `v3.3.0`): Sub-Stepped `spin_breakup` Confirms Friction Stabilizes Breakup

- **Run:** `explore_spin_breakup_1798524117` (Windows 11, Intel i9-13900F, 24 threads, Rust `1.101.0`, `SpatialGrid` `AUTO_GRID_CROSSOVER_N = 100`, contact-aware sub-stepping `substeps = 4` / `dt_eff = 0.0015` on contact)
- **Dataset:** `86,004` verified runs (`Stage 1 = 48`, `Stage 2 = 85,956`) in `3458.77s` (`24.9 runs/s`), `0 SUSPECT_NUMERICAL`, `0 SUSPECT_FRICTION_INSTABILITY`
- **Conservation:** `max |dP| = 9.40e-16`, `max |dL_tot| = 1.59e-14`
- **Distribution (`mass_loss`):** min `0.000` | p50 `0.651` | p90 `0.940` | max `0.980` (`75,655 / 86,004` = `88.0%` shedding)
- **Cohesion (`c_adh < 0.02` vs `> 0.05`):** mean `0.599` vs `0.542` (**`delta = -0.057`**)
- **Friction (`mu_s < 0.3` vs `> 0.6`):** mean `0.598` vs `0.560` (**`delta = -0.038`**)
- **Cliff center:** clean 50/50 transition at `spin0 = 1.41–1.42` (`mass_loss = 0.502`, `23–26` fragments, `score = 2.222`).

**Resolution:** The apparent `+0.164` high-`mu_s` destabilization seen in `v3.2.0` (`dt = 0.006`) was a timestep artifact as flagged by the `F-011` `dt`-convergence audit. With contact-aware sub-stepping (`dt_eff = 0.0015` whenever `n_contacts > 0`), higher sliding friction *stabilizes* rotational breakup (`-0.038`), quantitatively consistent with `roche_breakup` (`delta = -0.049` in `v3.0.3`).

## F-012 — High-Resolution `ejecta_beta_hires` (`N = 250` FCC on `SpatialGrid`): Multi-Grain Plumes & Deep Shattering

- **Run:** `explore_ejecta_beta_hires_1798527576` (Windows 11, Intel i9-13900F, 24 threads, Rust `1.101.0`, `SpatialGrid` broad-phase, `N = 249` FCC target + 1 compact impactor = `N = 250`, 1 grain ≈ `0.0040` mass)
- **Dataset:** `108,104` verified runs (`Stage 1 = 48`, `Stage 2 = 108,056`) in `3458.43s` (`31.3 runs/s`), `0 SUSPECT_NUMERICAL`, `0 SUSPECT_FRICTION_INSTABILITY`
- **Conservation:** `max |dP| = 1.11e-15`, `max |dL_tot| = 7.36e-16`
- **Distribution (`beta`):** min `0.356` | p50 `0.770` | p90 `0.902` | max `1.323` (pure elastic rebound; `8,834` = `8.2%`)
- **Active real ejecta (`m_ej > 0.004`, `frags >= 2`):** `99,270 / 108,104` (**`91.8%`**), with `3,817` (`3.5%`) exceeding `beta > 1.0`.
- **Quantization floor broken (multi-grain real-ejecta peaks):**
  - `beta = 1.191` (`3` frags, `m_ej = 0.008`, `v_imp = 6.32`, `mu_s = 0.86`)
  - `beta = 1.182` (`5` frags, `m_ej = 0.016`, `v_imp = 6.46`, `mu_s = 0.75`)
  - `beta = 1.177` (`4` frags, `m_ej = 0.012`)
  - Single-grain peak: `beta = 1.233` (`v_imp = 1.39`, `b = 0.40`)
- **Deep shattering regime (`mu_s = 0.00`):** up to **`87` fragments** (`m_ej = 0.414`, `beta = 0.504`, `score = 1.189`).
- **Cohesion (`c_adh < 0.04` vs `> 0.10`):** mean `beta` **`0.716` vs `0.923` (`delta = +0.207`)**.



## F-013 — Real-Hardware Barnes-Hut Octree Crossover (`v3.5.0`, i9-13900F)

- **Benchmark:** `rubble_bench_core.exe --bench-gravity` (`eps = 0.05`, Rust `1.101.0`, zero external crates, flat-arena `Vec<BhNode>` octree)
- **Measured scaling (`theta = 0.5` vs exact `O(N^2)`):**
  - `N = 5,000`: `11.991 ms` exact vs `18.782 ms` (`0.64x`, `rms = 8.34e-3`)
  - `N = 10,000`: `50.318 ms` exact vs `41.716 ms` (**`1.21x`**, `rms = 7.56e-3`)
  - `N = 15,000`: `118.092 ms` exact vs `76.059 ms` (**`1.55x`**, `rms = 7.28e-3`)
  - `N = 20,000`: `202.431 ms` exact vs `118.446 ms` (**`1.71x`**, `rms = 6.71e-3`)
- **Tighter opening angle (`theta = 0.3`):** remains `0.50x` even at `N = 20,000` (`rms = 1.48e-3`).
- **Takeaway:** On the i9-13900F, monopole Barnes-Hut at `theta = 0.5` crosses over between `N = 5,000` and `N = 10,000` (~`N = 7,500–8,000`) and reaches `1.71x` speedup at `N = 20,000` while trading exact `1e-15` Newton 3rd-law symmetry for `O(N log N)` speed. All production explorer campaigns remain on exact gravity for machine-precision conservation.

## F-014 — `N`-Scaling Impact Momentum Transfer (`ejecta_beta_n500`, `N = 532` FCC)

- **Run:** `explore_ejecta_beta_n500_1798551267` (Windows 11, 24 threads, Rust `1.101.0`, `SpatialGrid`, `N = 531` target grains + 1 impactor = `532`, 1 grain ≈ `0.00188` mass)
- **Dataset:** `32,886` verified runs (`Stage 1 = 48`, `Stage 2 = 32,838`) in `3459.91s` (`9.5 runs/s`), `0` suspect, `max |dP| = 1.00e-15`, `max |dL_tot| = 3.61e-16`.
- **Distribution (`beta`):** min `0.366` | p50 `0.882` | mean `0.937` (std `0.198`) | p90 `1.362` | max **`1.467`**.
- **Active & real ejecta (`m_ej > 0.002`, `frags >= 2`):** `31,455` (`95.6%`) active; `31,077` (`94.5%`) real ejecta; **`5,451` (`16.6%`) with `beta > 1.0`** (up from `3.5%` at `N = 250`). Pure elastic rebounds (`m_ej == 0`, `frags == 1`): `1,431` (`4.4%`, max `beta = 1.379`).
- **Peak real ejecta:** `beta = 1.467` (`v_imp = 1.17`, `b = 0.33`, `mu_s = 0.07`, `c_adh = 0.125`, `m_ej = 0.004`, `3` frags — low-speed cohesive glancing bounce).
- **High-speed shattering (`v_imp = 6.26–6.75`, `mu_s = 0.00–0.04`):** **`102–132` fragments** (`m_ej = 0.232–0.267`, `beta = 0.664–0.911`, top `score = 1.087`).
- **Cohesion (`c_adh < 0.04` vs `> 0.10`):** mean `beta` `0.879` vs `1.212` (**`delta = +0.333`**).

## F-015 — `N`-Scaling Rotational Breakup Cliff (`spin_breakup_n500`, `N = 531` FCC)

- **Run:** `explore_spin_breakup_n500_1798547803` (Windows 11, 24 threads, Rust `1.101.0`, `SpatialGrid`, `substeps = 4` / `dt_eff = 0.0015` on contact)
- **Dataset:** `24,228` verified runs (`Stage 1 = 48`, `Stage 2 = 24,180`) in `3463.74s` (`7.0 runs/s`), `0` suspect, `max |dP| = 1.35e-15`, `max |dL_tot| = 3.18e-14`.
- **Distribution (`mass_loss`):** min `0.000` | p50 `0.478` | p90 `0.966` | max `0.987` (`21,701` = `89.6%` shedding).
- **50/50 cliff shifted downward with resolution:** **`spin0 = 1.35–1.38 omega_c`** (`24–40` frags, `score = 2.224`), down from `1.41–1.42 omega_c` at `N = 249`!
- **Stage-2 selection-bias caveat (must audit at fixed `spin0` slices):** Pooled means invert compared to `N = 249` (`c_adh < 0.02` vs `> 0.05`: `0.465 vs 0.535`, `delta = +0.071`; `mu_s < 0.3` vs `> 0.6`: `0.424 vs 0.499`, `delta = +0.075`). Do **not** treat pooled means as physical inversions until verified inside fixed `0.02`-wide `spin0` bins using `audit_spin_n500_slices.py`.

## F-013 — Real-Hardware Barnes-Hut Octree Crossover (`v3.5.0`, i9-13900F)

- **Benchmark:** `rubble_bench_core.exe --bench-gravity` (`eps = 0.05`, Rust `1.101.0`, zero external crates, flat-arena `Vec<BhNode>` octree)
- **Measured scaling (`theta = 0.5` vs exact `O(N^2)`):**
  - `N = 5,000`: `11.991 ms` exact vs `18.782 ms` (`0.64x`, `rms = 8.34e-3`)
  - `N = 10,000`: `50.318 ms` exact vs `41.716 ms` (**`1.21x`**, `rms = 7.56e-3`)
  - `N = 15,000`: `118.092 ms` exact vs `76.059 ms` (**`1.55x`**, `rms = 7.28e-3`)
  - `N = 20,000`: `202.431 ms` exact vs `118.446 ms` (**`1.71x`**, `rms = 6.71e-3`)
- **Tighter opening angle (`theta = 0.3`):** remains `0.50x` even at `N = 20,000` (`rms = 1.48e-3`).
- **Takeaway:** On the i9-13900F, monopole Barnes-Hut at `theta = 0.5` crosses over between `N = 5,000` and `N = 10,000` (~`N = 7,500–8,000`) and reaches `1.71x` speedup at `N = 20,000` while trading exact `1e-15` Newton 3rd-law symmetry for `O(N log N)` speed. All production explorer campaigns remain on exact gravity for machine-precision conservation.

## F-014 — `N`-Scaling Impact Momentum Transfer (`ejecta_beta_n500`, `N = 532` FCC)

- **Run:** `explore_ejecta_beta_n500_1798551267` (Windows 11, 24 threads, Rust `1.101.0`, `SpatialGrid`, `N = 531` target grains + 1 impactor = `532`, 1 grain ≈ `0.00188` mass)
- **Dataset:** `32,886` verified runs (`Stage 1 = 48`, `Stage 2 = 32,838`) in `3459.91s` (`9.5 runs/s`), `0` suspect, `max |dP| = 1.00e-15`, `max |dL_tot| = 3.61e-16`.
- **Distribution (`beta`):** min `0.366` | p50 `0.882` | mean `0.937` (std `0.198`) | p90 `1.362` | max **`1.467`**.
- **Active & real ejecta (`m_ej > 0.002`, `frags >= 2`):** `31,455` (`95.6%`) active; `31,077` (`94.5%`) real ejecta; **`5,451` (`16.6%`) with `beta > 1.0`** (up from `3.5%` at `N = 250`). Pure elastic rebounds (`m_ej == 0`, `frags == 1`): `1,431` (`4.4%`, max `beta = 1.379`).
- **Peak real ejecta:** `beta = 1.467` (`v_imp = 1.17`, `b = 0.33`, `mu_s = 0.07`, `c_adh = 0.125`, `m_ej = 0.004`, `3` frags — low-speed cohesive glancing bounce).
- **High-speed shattering (`v_imp = 6.26–6.75`, `mu_s = 0.00–0.04`):** **`102–132` fragments** (`m_ej = 0.232–0.267`, `beta = 0.664–0.911`, top `score = 1.087`).
- **Cohesion (`c_adh < 0.04` vs `> 0.10`):** mean `beta` `0.879` vs `1.212` (**`delta = +0.333`**).

## F-015 — `N`-Scaling Rotational Breakup Cliff (`spin_breakup_n500`, `N = 531` FCC)

- **Run:** `explore_spin_breakup_n500_1798547803` (Windows 11, 24 threads, Rust `1.101.0`, `SpatialGrid`, `substeps = 4` / `dt_eff = 0.0015` on contact)
- **Dataset:** `24,228` verified runs (`Stage 1 = 48`, `Stage 2 = 24,180`) in `3463.74s` (`7.0 runs/s`), `0` suspect, `max |dP| = 1.35e-15`, `max |dL_tot| = 3.18e-14`.
- **Distribution (`mass_loss`):** min `0.000` | p50 `0.478` | p90 `0.966` | max `0.987` (`21,701` = `89.6%` shedding).
- **50/50 cliff shifted downward with resolution:** **`spin0 = 1.35–1.38 omega_c`** (`24–40` frags, `score = 2.224`), down from `1.41–1.42 omega_c` at `N = 249`!
- **Stage-2 selection-bias caveat (must audit at fixed `spin0` slices):** Pooled means invert compared to `N = 249` (`c_adh < 0.02` vs `> 0.05`: `0.465 vs 0.535`, `delta = +0.071`; `mu_s < 0.3` vs `> 0.6`: `0.424 vs 0.499`, `delta = +0.075`). Do **not** treat pooled means as physical inversions until verified inside fixed `0.02`-wide `spin0` bins using `audit_spin_n500_slices.py`.

