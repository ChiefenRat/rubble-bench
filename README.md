# rubble-bench

[[https://zenodo.org/badge/github/1514714054.svg]](https://doi.org/10.5281/zenodo.25707906)

**Decoupled, reproducible N-body and soft-sphere DEM (SSDEM) rubble-pile precision-benchmark suite.**

`rubble-bench` measures where floating-point precision (`fp64` vs. `fp32`), contact damping, sphere spin, Coulomb friction, rolling resistance, and particle resolution change the outcome of gravitational and collisional N-body simulations. Every run emits immutable JSON snapshots (Schema v1.0) and SHA-256-hashed CSV datasets so results can be independently reproduced and replayed without coupling the physics engine to a renderer.

- **License:** MIT (author: Caden)
- **Release:** `v1.0.0` (verified on Windows, `i9-13900F`, 16 GB RAM, RTX 4060 8 GB VRAM)
- **Dependencies:** Zero external Rust crates (`rust_core/Cargo.toml` `[dependencies]` empty). Pure Python stdlib for SVG plotting and analysis; optional NumPy & REBOUND 5.2.5 (IAS15) for cross-validation.

## Architecture

```text
+----------------------------------+     +----------------------------------+
|     rust_core (Zero-Dep Rust)    |     |    python_ref (Ref & Analysis)   |
|  - fp64 / fp32 Velocity-Verlet   |     |  - Bit-matched SplitMix64 PRNG   |
|  - SSDEM contact, spin, friction |<--->|  - REBOUND 5.2.5 IAS15 checks    |
|  - Rolling resistance & cohesion |     |  - Sweeps, convergence, SVG plots|
+----------------+-----------------+     +----------------+-----------------+
                 |                                        |
                 +-------------------+--------------------+
                                     v
                     +-------------------------------+
                     |  Immutable Snapshot Schema v1 |
                     |  JSON (fp64 {:.17e}) + SHA-256|
                     |  Tidy CSV + manifest.json     |
                     +---------------+---------------+
                                     | (read-only replay)
                                     v
                     +-------------------------------+
                     |  viewer/ (Godot 4.8 Forward+) |
                     |  Zero physics in GDScript     |
                     +-------------------------------+
```

> **Note:** The Godot 4.8 Forward+ replay viewer lives at `C:\rubble-bench\viewer\project.godot` and is strictly read-only. This release kit contains documentation and metadata only and does not modify any physics code, `FINDINGS.md`, `viewer/`, `.git/`, `Cargo.lock`, or `runs/`.

## Verified Benchmark Results (`v1.0.0`)

All figures below come directly from completed Windows runs (see `TECHNICAL_NOTE.md` for full manifest and SHA-256 prefixes):

| Phase / Version | Run / Sweep ID | Key Verified Result |
| --- | --- | --- |
| Phase 1 (`v0.2.0`, `59c279f`) | Parity harness (16/16 PASS) | Exact `0.00e+00` `rust64_vs_py64` parity on `kepler_e0`, `kepler_e05`, `fig8`, `plummer16`; REBOUND 5.2.5 IAS15 diff `8.14e-06` to `4.31e-04`. |
| Phase 2 (`v0.3.0`, `7a0ca82`) | `phase2_full_20261228T035701Z` (`102` rows) | `fp64` Velocity-Verlet order `p = 2.00` (`R2 = 1.0000`); `fp32` floors: `2.21e-06` (`kepler_e0`), `1.33e-05` (`kepler_e05`), `2.22e-05` (`fig8`); `plummer16:s1337` chaotic jump (`fp32 err = 7.59e-01` at `dt=0.01`, `fp64` fit `p = 1.24`, `R2 = 0.8545`). |
| Phase 3 (`v0.4.0`, `78c28c8`) | Analytic contact checks | Setting `repulsive_clamp=False` improved restitution accuracy `e_meas: 0.551 -> 0.50034` and energy balance `E_bal` to `1.47e-03`. |
| Phase 5a (`v0.6.0`, `641beed` / `aca72e2`) | `rubble_p5a_full_20261228T052414Z` (`96` rows, `58.85s`) | Solid-sphere spin (`I = 0.4 m r^2`), Coulomb friction, rolling resistance (`|dL_tot| <= 4.5e-16`). At `v=2.20`, friction reduced non-mergers from `6 -> 1` (`w_max = 8.19`). |
| Phase 5b (`v0.7.0`) | `rubble_boundary_20261228T053405Z` (`128` rows, `83.57s`) | `merger=47`, `hit_and_run=45`, `partial_disruption=8`, `catastrophic_disruption=28` (`|dL_tot| <= 1.4e-15`). `b=0.00`: frictionless `v*=3.625` vs frictional not crossed (`M_lr>=0.83`); `b=0.25`: `+0.706`. Rust `series_disruption` `e_diss=2.445` matched Python `2.45e+00`. |
| Phase 5c (`v0.8.0`, `6f8d02e`) | `rubble_oblique_check_n24_20261228T055100Z` (`80` rows, `1.47s`) | `rust_release` ~35Ã— faster (`|dL_tot| <= 8.4e-16`). 5-seed `N=24` overturned the `n=2` `-0.250` dip: `b=0.50` frictionless `2.550 +/- 0.209` vs frictional `2.675 +/- 0.274` (mean-curve `delta_v* = +0.257`). |
| Phase 5d (`v0.8.1`) | `rubble_convergence_shell-area_20261228T060358Z` (`144` rows, `3.88s`) | Fixed hardcoded `r_p=0.12` overlap bug (`shell-area` + `12/n_per_pile` contact scaling). **`ov0=0` on all 144 rows**, `|dL_tot| <= 4.5e-16`. All three resolutions (`N=24, 48, 96`) converge onto the `M_lr ~ 0.44-0.50` plateau for `v/v_esc >= 1.80`. |

## Quickstart & Reproduction (Windows PowerShell)

```powershell
# 1. Build zero-dependency Rust core & run all tests
cd C:\rubble-bench\rust_core
cargo build --release
cargo test
cd C:\rubble-bench

# 2. Verify Python health checks & cross-language parity
$PY = "C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe"
& $PY -m python_ref.check
& $PY -m python_ref.parity

# 3. Reproduce the 144-row N=24/48/96 convergence sweep (~4s in rust_release)
& $PY -m python_ref.rubble_sweep --mode convergence --engine rust_release
& $PY -m python_ref.plot_convergence runs\rubble_sweeps\<sweep_id>

# 4. Open the generated SVG overlay plot
Start-Process "runs\rubble_sweeps\<sweep_id>\plot_convergence.svg"
```

## Hardware Requirements

Tested within modest consumer hardware budgets:
- **CPU:** Intel Core i9-13900F (single-threaded sweeps complete in seconds)
- **RAM:** 16 GB system RAM (6 GB active sweep cap)
- **Storage:** 35 GB active dataset cap (typical sweeps are < 1 MB)
- **GPU (optional, viewer only):** RTX 4060 8 GB VRAM for the Godot 4.8 Forward+ replay viewer
