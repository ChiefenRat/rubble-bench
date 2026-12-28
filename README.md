# rubble-bench (v0.7.0 — Phase 5b)

Decoupled, reproducible low-velocity collisional N-body / rubble-pile precision-benchmark suite.

> **Important:** Neither `C:\rubble-bench\viewer\project.godot` nor `C:\MathematicalTheoremSolver\project.godot` is included or touched by this archive.

## What's New in Phase 5b (v0.7.0)

- **Disruption Phase-Boundary Sweeps (`python_ref/rubble_sweep.py`):** Added `--mode boundary` (128 rows: `v_imp = 1.5..5.0 × b = 0.0..0.70 × frictionless/frictional × 2 seeds`) and `--mode boundary-quick` (16 rows, <15s). Automatically tightens `dt = 0.0015` when `v_imp >= 3.0` to prevent tunneling.
- **Threshold Analyzer & Zero-Dependency SVG Plots (`python_ref/plot_outcomes.py`):** Computes linearly interpolated `v*` (where `M_lr / M_tot = 0.5`) and friction shift `Δv*`, writing `boundary_summary.json`, `plot_mlr_vs_v.svg`, and `plot_phase_map.svg` using pure Python stdlib.
- **Rust Core Untouched:** Physics kernels unchanged from v0.6.0 (version bumped to `0.7.0` only), keeping all 11 Rust tests and `0.00e+00` parity intact.

## Quickstart (Windows PowerShell)

```powershell
# 1. Extract flat-root zip over C:\rubble-bench (viewer/ stays untouched)
Expand-Archive -Path "$env:USERPROFILE\Downloads\rubble_bench_v0_7_0.zip" -DestinationPath "C:\rubble-bench" -Force
cd C:\rubble-bench
git status

# 2. Rebuild release binary (version bump only) & verify all 11 Rust tests
cd C:\rubble-bench\rust_core
cargo build --release
cargo test
cd C:\rubble-bench

# 3. Run full 128-row Phase 5b boundary sweep & generate SVG plots
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.rubble_sweep --mode boundary
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.plot_outcomes runs\rubble_sweeps\<sweep_id>

# 4. Emit a dramatic catastrophic-disruption replay series for the Godot 4.8 viewer
.\rust_core\target\release\rubble_bench_core.exe --fixture rubble_pair --steps 1000 --dt 0.0015 --v-imp 5.0 --impact-b 0.0 --k-n 200 --e-n 0.5 --c-adh 0.05 --mu-s 0.0 --mu-r 0.0 --emit-series runs\series_disruption --emit-every 10
```
