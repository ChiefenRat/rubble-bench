# rubble-bench (v0.8.1 — Phase 5d)

Decoupled, reproducible low-velocity collisional N-body / rubble-pile precision-benchmark suite.

> **Important:** Neither `C:\rubble-bench\viewer\project.godot` nor `C:\MathematicalTheoremSolver\project.godot` is included or touched by this archive. Local `FINDINGS.md` is also omitted so extraction cannot overwrite your history — append `FINDINGS_v0_8_1_append.md` manually.

## What's New in Phase 5d (v0.8.1)

- **Root-Cause Diagnosis of Unrescaled `N=48` Early Disruption:**
  - `build_rubble_pair` kept `M_pile = 0.5` and `r_shell = 0.34` fixed, but hardcoded `particle_radius = 0.12`.
  - Unrescaled `N=48` started with **42 overlapping pairs (`E_spring0 = 0.7665`, ~2.7× binding energy `U_bind_A = 0.2849`)**.
  - Unrescaled `N=96` started with **265 overlapping pairs (`E_spring0 = 86.08`, ~281× `U_bind_A = 0.3058`)**.
- **Escape-Speed Normalization & Resolution Scaling (`python_ref/contact.py`, `rust_core/src/contact.rs`, `rust_core/src/main.rs`, `python_ref/rubble_sweep.py`):**
  - Added `--scale-pile none|volume|shell-area` (default `shell-area` for `convergence*`): scales `r_p = 0.12 * sqrt(12 / n_per_pile)`, `k_n_eff = k_n * (12 / n_per_pile)`, and `c_adh_eff = c_adh * (12 / n_per_pile)` so `init_overlaps == 0`, `omega_n`, and `c_adh / m_part` stay resolution-invariant across `N=24, 48, 96`.
  - Added `--v-unit code|vesc` and emits `r_pile`, `v_esc`, `v_imp_over_vesc`, `q_r`, `init_overlaps`, and `e_spring0` in both `results.csv` and `rust_core` JSON stdout.
  - Added `--particle-radius <R>` to `rust_core/src/main.rs`.
- **Cross-N Convergence Sweeps & Overlay SVG (`python_ref/plot_convergence.py`):**
  - `--mode convergence` (144 rows: `N=[24, 48, 96]` × `b=0.50` × `v/v_esc=0.8..2.2` × frictionless/frictional × 3 seeds).
  - `--mode convergence-quick` (16 rows: `N=[24, 48]` × `v/v_esc=1.0..2.2` × 1 seed).
  - Pure-stdlib `plot_convergence.py` emits `plot_convergence.svg` (side-by-side frictionless vs. frictional with ±1σ bands) and `convergence_summary.json`.

## Quickstart (Windows PowerShell)

```powershell
# 1. Extract flat-root zip over C:\rubble-bench (viewer/ & local FINDINGS.md stay untouched)
Expand-Archive -Path "$env:USERPROFILE\Downloads\rubble_bench_v0_8_1.zip" -DestinationPath "C:\rubble-bench" -Force
cd C:\rubble-bench
git status

# 2. Rebuild release binary & verify all Rust tests
cd C:\rubble-bench\rust_core
cargo build --release
cargo test
cd C:\rubble-bench

# 3. Run full N=24/48/96 convergence sweep with Rust release backend
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.rubble_sweep --mode convergence --engine rust_release

# 4. Generate & open plot_convergence.svg
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.plot_convergence runs\rubble_sweeps\<sweep_id>
Start-Process "runs\rubble_sweeps\<sweep_id>\plot_convergence.svg"
```
