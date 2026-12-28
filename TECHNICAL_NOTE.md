# rubble-bench Technical Note (`v1.0.0`)

**Author:** Caden  
**License:** MIT  
**Repository:** `C:\rubble-bench` (local reference build)  
**Date:** December 2026

## Abstract

`rubble-bench` is a decoupled, zero-dependency benchmarking suite for studying numerical precision (`fp64` vs. `fp32`), soft-sphere discrete element method (SSDEM) contact physics, granular friction, and resolution convergence in low-velocity gravitational rubble-pile collisions. A deterministic double-precision Rust core (`rust_core`, zero external crates) is cross-verified against a Python reference implementation (`python_ref`) and live REBOUND 5.2.5 (IAS15) integrations. All simulations write immutable JSON snapshots (Schema v1.0) with SHA-256 content hashes and tidy CSV outputs consumed by pure-stdlib analysis scripts and a detached Godot 4.8 Forward+ replay viewer (`C:\rubble-bench\viewer\project.godot`). Across 550+ logged sweep runs, we document exact `0.00e+00` cross-language `fp64` parity, `fp32` precision floors in integrable vs. chaotic regimes, a statistical self-correction on oblique friction-shift estimates (`n=2` to `n=5`), and the diagnosis and resolution of a fixed-radius shell-overlap initialization bug at higher particle counts (`N=48, 96`).

## 1. Architecture & Verification

1. **Zero-dependency Rust core (`rust_core/`):** Implements `fp64` and `fp32` Velocity-Verlet integrators, SplitMix64 PRNG, SSDEM linear spring-dashpot normal contact, tensile cohesion, solid-sphere rotation (`I_i = (2/5) m_i r_i^2`), Coulomb sliding friction (`mu_s`), and rolling resistance (`mu_r`).
2. **Python reference & sweep harness (`python_ref/`):** Mirrors the Rust kernels operation-for-operation, adds optional REBOUND 5.2.5 IAS15 ground-truth cross-checks, and drives parameter sweeps with pure-stdlib SVG plot generation.
3. **Immutable snapshot boundary (Schema v1.0):** Serializes `schema_version`, `seed`, `integrator`, `precision`, `dt`, `softening_eps`, `step`, `time_code`, `masses`, `radii`, `positions`, `velocities`, `energy`, `momentum`, and `angular_momentum` using full scientific precision (`{:.17e}` for `f64`, `{:.9e}` for `f32`) with SHA-256 hashes.
4. **Detached replay viewer (`viewer/`):** Godot 4.8 Forward+ project containing zero physics logic in GDScript, verified with zero console errors during snapshot-series replay.

## 2. Methods

- **Units:** Dimensionless `G = 1, M = 1, R = 1, T = 1`.
- **Mutual escape speed:** `v_esc = sqrt(2 G (M1 + M2) / (R1 + R2))`, where `R_k = max_i(|r_i - r_com,k| + r_p,i)` is the outermost-surface cluster radius.
- **Disruption threshold (`v*`):** Linearly interpolated impact velocity (or `v* / v_esc`) where the largest-remnant mass fraction `M_lr / M_tot` crosses `0.5` downward.
- **Resolution scaling (`shell-area`):** For fixed total pile mass `M_pile = 0.5` and fixed Fibonacci shell radius `r_shell = 0.34`, `v0.8.1` scales `r_p = 0.12 * sqrt(12 / n_per_pile)`, `k_n_eff = k_n * (12 / n_per_pile)`, and `c_adh_eff = c_adh * (12 / n_per_pile)` to eliminate initial overlaps and preserve natural contact frequency `omega_n = sqrt(k_n / m_eff)` and cohesion acceleration `c_adh / m_part`.

## 3. Verified Findings (`F-001` – `F-008`)

- **Cross-language parity (`v0.2.0`, `59c279f`):** All 16/16 parity checks passed. `rust64_vs_py64` matched to `0.00e+00` across `kepler_e0`, `kepler_e05`, `fig8`, and `plummer16`; live REBOUND 5.2.5 IAS15 comparisons agreed within `8.14e-06` to `4.31e-04`.
- **`F-001` – `F-002` (`v0.3.0`, `7a0ca82`, `phase2_full_20261228T035701Z`, `102` rows):** `fp64` Velocity-Verlet achieved second-order convergence `p = 2.00` (`R2 = 1.0000`). `fp32` plateaued at precision floors of `2.21e-06` (`kepler_e0`), `1.33e-05` (`kepler_e05`), and `2.22e-05` (`fig8`). In chaotic `plummer16:s1337`, `fp32` diverged (`err = 7.59e-01` at `dt = 0.01`), while the `fp64` convergence fit degraded to `p = 1.24` (`R2 = 0.8545`).
- **`F-003` (`v0.4.0`, `78c28c8`):** Removing an overly aggressive dry normal clamp (`repulsive_clamp = False`) improved inelastic head-on restitution accuracy from `e_meas = 0.551` to `0.50034` and tightened energy-balance drift `E_bal` to `1.47e-03`.
- **`F-004` – `F-005` (`v0.6.0`, `641beed` / `aca72e2`, `rubble_p5a_full_20261228T052414Z`, `96` rows, `58.85s`):** Adding sphere spin, Coulomb friction, and rolling resistance conserved total angular momentum `L_tot = L_orb + L_spin` to `|dL_tot| <= 4.5e-16`. At `v_imp = 2.20`, enabling friction dropped non-mergers from `6` down to `1` (`w_max = 8.19`).
- **`F-006` (`v0.7.0`, `rubble_boundary_20261228T053405Z`, `128` rows, `83.57s`):** Mapped the merger/hit-and-run/disruption boundary (`merger=47`, `hit_and_run=45`, `partial_disruption=8`, `catastrophic_disruption=28`, `|dL_tot| <= 1.4e-15`). Head-on (`b=0.00`) frictionless `v* = 3.625` vs. frictional not crossed (`M_lr >= 0.83`); at `b=0.25`, friction shifted `v*` by `+0.706`. The Rust `series_disruption` replay (`e_diss = 2.445`) matched Python (`2.45e+00`). An initial `n=2` estimate at `b=0.50` appeared to show a negative shift (`delta_v* = -0.250`).
- **`F-007` (`v0.8.0`, `6f8d02e`, `n=5` self-correction & Rust speedup):** Running the sweep through the `rust_release` backend accelerated execution by ~35× (`80` rows in `1.47s` at `N=24`, `|dL_tot| <= 8.4e-16`). Expanding `b=0.50` to 5 seeds (`rubble_oblique_check_n24_20261228T055100Z`) **overturned the Phase 5b `n=2` dip**: frictionless `v* = 2.550 +/- 0.209` vs. frictional `v* = 2.675 +/- 0.274` (mean-curve shift `delta_v* = +0.257`). An unrescaled `N=48` run (`rubble_oblique_check_n48_20261228T055141Z`, `80` rows in `1.71s`, `|dL_tot| <= 1.3e-15`) kept the frictional curve strictly above frictionless at every velocity (`v = 2.0..4.0`; frictional `v* = 2.428 +/- 0.345` vs. frictionless not crossed), but shattered prematurely (`68/80` catastrophic disruptions).
- **`F-008` (`v0.8.1`, overlap bug fix & cross-N convergence):** Diagnosed the `N=48` fragility as a geometry initialization bug: `particle_radius = 0.12` was hardcoded on a fixed `r_shell = 0.34`, injecting `42` initial overlapping pairs (`E_spring0 = 0.7665`, ~2.7× the gravitational binding energy). Applying `shell-area` radius scaling and `12 / n_per_pile` contact parameter scaling eliminated every initial overlap (`ov0 = 0` on all `144` rows). In `rubble_convergence_shell-area_20261228T060358Z` (`144` rows, `3.88s`, `|dL_tot| <= 4.5e-16`):

| `N` | Frictionless `v*/v_esc` (seed mean ± std, curve) | Frictional `v*/v_esc` (seed mean ± std, curve) |
| --- | --- | --- |
| `24` | `1.833 +/- 0.153` (`curve = 1.800`) | `1.772 +/- 0.149` (`curve = 1.857`) |
| `48` | `1.564 +/- 0.157` (`curve = 1.500`) | `1.905 +/- 0.034` (`curve = 1.912`) |
| `96` | `1.333 +/- 0.115` (`curve = 1.600`) | `1.644 +/- 0.214` (`curve = 1.750`) |

All three resolutions collapse onto the same post-transition plateau (`M_lr ~ 0.44-0.50` for `v/v_esc >= 1.80`), and friction raises the disruption threshold at every tested resolution.

## 4. Limitations & Residual Scaling Behavior

- **Residual ~`0.2 v_esc` leftward shift in drop edge:** Even with zero initial overlaps, smaller spheres (`r_p: 0.12 -> 0.085 -> 0.060`) on a fixed Fibonacci shell interlock slightly less tightly than larger spheres, producing a modest leftward shift in the transition edge as `N` quadruples.
- **Hollow-shell geometry:** `build_rubble_pair` places particles on a thin shell (`r_shell = 0.34`) rather than relaxed 3D random close-packed spheres. Relaxed volumetric piles are a natural next benchmark extension.
- **Fixed timestep ceiling:** High-velocity impacts (`v_imp >= 3.0`) tighten `dt = 0.0015` via an anti-tunneling guard; adaptive substepping is intentionally omitted to preserve exact cross-language step determinism.
- **Direct `O(N^2)` pairwise force loop:** Prioritizes exact determinism and zero dependencies over asymptotic scaling; tested cleanly up to `N = 96`.

## 5. Reproducibility Manifest

| Version | Sweep / Run ID | Rows | Runtime | SHA-256 Prefix (`results.csv`) | Commit |
| --- | --- | --- | --- | --- | --- |
| `v0.1.0` | Phase 0 scaffold | — | — | — | `7977131` |
| `v0.2.0` | Phase 1 parity (16/16) | — | — | — | `59c279f` |
| `v0.3.0` | `phase2_full_20261228T035701Z` | `102` | — | `8ff4a32ee68b...` | `7a0ca82` |
| `v0.4.0` | Phase 3 contact checks | — | — | — | `78c28c8` |
| `v0.5.1` | Phase 4 Godot 4.8 viewer | — | — | — | `641beed` |
| `v0.6.0` | `rubble_p5a_full_20261228T052414Z` | `96` | `58.85s` | `541a8d9b83f9...` | `641beed` / `aca72e2` |
| `v0.7.0` | `rubble_boundary_20261228T053405Z` | `128` | `83.57s` | `a763c6fd3d00...` | — |
| `v0.8.0` | `rubble_oblique_check_n24_20261228T055100Z` | `80` | `1.47s` | — | `6f8d02e` |
| `v0.8.0` | `rubble_oblique_check_n48_20261228T055141Z` | `80` | `1.71s` | `962e20cfd8ea...` | `6f8d02e` |
| `v0.8.1` | `rubble_convergence_shell-area_20261228T060358Z` | `144` | `3.88s` | `b006566b6e93...` | — |
