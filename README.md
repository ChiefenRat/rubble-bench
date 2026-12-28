# rubble-bench (v0.3.0 — Phase 2)

Decoupled, reproducible low-velocity collisional N-body / rubble-pile precision-benchmark suite.

> **Important:** Your separate legacy prototype at `C:\MathematicalTheoremSolver\project.godot` is completely untouched. Everything here lives cleanly inside `C:\rubble-bench`.

## What's New in Phase 2 (v0.3.0)

Phase 2 adds **systematic convergence & softening sweeps** and **empirical convergence-order analysis**, keeping `rust_core/` zero-dependency and preserving exact `0.00e+00` Python ↔ Rust parity:

- **Convergence Sweep Driver (`python_ref/sweep.py`):** Sweeps powers-of-2 timesteps (`dt`) across `kepler_e0`, `kepler_e05`, `fig8`, and `plummer16`, plus Plummer softening (`eps`) on `plummer16`. Prefers the compiled Rust release binary (falling back to debug, then Python cleanly if not built) and compares against REBOUND 5.2.5 `IAS15` when installed.
- **Immutable Sweep Datasets (`runs/sweeps/<sweep_id>/`):** Writes `results.csv` (tidy tabular data), `manifest.json` (versions, git commit, seeds, CLI args, SHA-256 of `results.csv`, RAM/NVMe caps), and `report.md`.
- **Convergence Order Analyzer (`python_ref/analyze.py`):** Fits empirical convergence order `p` via log-log OLS regression, verifies the Phase 2 exit gate (`1.8 <= p <= 2.2` for `fp64` Velocity-Verlet), flags where `fp32` saturates at its rounding floor, and writes `summary.json`.

## What Does "Parity Testing" Mean?

When you write the same physics simulation in two languages (Python and Rust) or two precisions (`fp64` and `fp32`), tiny bugs—like a wrong sign, missing softening term, slightly different initial condition, or `f32` rounding mistake—can silently change the orbit.

**Parity testing** runs the exact same starting state through every engine and compares the final particle positions (`max_dr`), velocities (`max_dv`), energy drift (`dE/E`), and angular momentum drift (`dL/L` or `|dL|` when total `L ≈ 0`).

## Hardware Budgets

- **RAM:** 16 GB system (6 GB hard cap per sweep)
- **GPU:** RTX 4060 8 GB VRAM (reserved for Phase 3+)
- **Storage:** ~80 GB free NVMe (35 GB active data cap)

## Quickstart (Windows PowerShell)

Extract `rubble_bench_v0_3_0.zip` directly over `C:\rubble-bench` (flat root, no `.git\`, no `Cargo.lock` conflicts).

```powershell
cd C:\rubble-bench

# 1. Build the fast Rust release binary and run all existing tests
cd C:\rubble-bench\rust_core
cargo build --release
cargo test
cd C:\rubble-bench

# 2. Verify Phase 0/1 health check and parity remain green
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.check
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.parity

# 3. Run a quick Phase 2 convergence & softening sweep (seconds)
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.sweep --mode quick

# 4. Analyze the generated sweep directory (replace <sweep_id> with the folder printed above)
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.analyze runs\sweeps\<sweep_id>

# 5. Optional: run the deeper multi-seed full sweep
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.sweep --mode full
```

## Phase 2 Exit Gate

- All 6 `rust_core` tests (`tests/analytic.rs` + `tests/snapshot.rs`), 10 `check.py` checks, and 16 `parity.py` checks stay green.
- `fp64` Velocity-Verlet achieves empirical 2nd-order convergence (`1.8 <= p <= 2.2`) across all 4 fixtures.
- `fp32` precision floor is explicitly flagged in `summary.json`.
- Sweep datasets (`results.csv`, `manifest.json`, `report.md`, `summary.json`) stay far below the 6 GB RAM / 35 GB NVMe caps.
