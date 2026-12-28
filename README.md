# rubble-bench (v0.8.0 — Phase 5c)

Decoupled, reproducible low-velocity collisional N-body / rubble-pile precision-benchmark suite.

> **Important:** Neither `C:\rubble-bench\viewer\project.godot` nor `C:\MathematicalTheoremSolver\project.godot` is included or touched by this archive. Local `FINDINGS.md` is also omitted from this zip so extraction cannot overwrite your history — append `FINDINGS_v0_8_0_append.md` manually.

## What's New in Phase 5c (v0.8.0)

- **Plot Polish & Multi-Seed Uncertainty (`python_ref/plot_outcomes.py`):**
  - Distinct colors in `plot_phase_map.svg`: `merger` (`#16a34a`), `hit_and_run` (`#0284c7`), `partial_disruption` (`#ea580c`), `catastrophic_disruption` (`#dc2626`).
  - Moved the `M_lr/M = 0.5 (v*)` threshold label in `plot_mlr_vs_v.svg` into the right-margin legend area so it never overlaps data curves.
  - Added translucent ±1σ shaded bands and vertical error whiskers when multiple seeds exist per `(v_imp, b, mu)` point.
  - Reports per-seed `v*` list, `v_star_seed_mean`, and `v_star_seed_std` in console output and `boundary_summary.json`.
- **Statistical Robustness & Scaling (`python_ref/rubble_sweep.py`, `rust_core/src/main.rs`):**
  - Added `--n-per-pile` (default `12` → `N=24` total), `--seeds` (comma-separated, e.g., `1337,2026,42,7,99`), and `--engine python_ref_ssdem_fp64|rust_release` (with clean fallback to Python if the release binary isn't built).
  - Added `--mode oblique-check` (80 rows: `v_imp = 2.0..4.0` at `b=0.50`, 5 seeds, frictionless & frictional) and `--mode oblique-quick` (16 rows, 2 seeds).
  - Updated `rust_core/src/main.rs` to accept `--n-per-pile` and emit `e_bal`, `dP`, and `dL_tot` in its `rubble_pair` JSON stdout line.

## Quickstart (Windows PowerShell)

```powershell
# 1. Extract flat-root zip over C:\rubble-bench (viewer/ & local FINDINGS.md stay untouched)
Expand-Archive -Path "$env:USERPROFILE\Downloads\rubble_bench_v0_8_0.zip" -DestinationPath "C:\rubble-bench" -Force
cd C:\rubble-bench
git status

# 2. Build release binary & run all Rust tests
cd C:\rubble-bench\rust_core
cargo build --release
cargo test
cd C:\rubble-bench

# 3. Re-plot your existing Phase 5b full boundary sweep with the polished v0.8.0 SVG renderer
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.plot_outcomes runs\rubble_sweeps\rubble_boundary_20261228T053405Z

# 4. Run focused 5-seed oblique-check at b=0.50 (rust_release engine for speed)
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.rubble_sweep --mode oblique-check --engine rust_release
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.plot_outcomes runs\rubble_sweeps\<sweep_id>

# 5. Optional scaling test (N=48 total = 24 per pile)
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.rubble_sweep --mode oblique-quick --n-per-pile 24 --engine rust_release
```
