# rubble-bench (v0.4.0 — Phase 3)

Decoupled, reproducible low-velocity collisional N-body / rubble-pile precision-benchmark suite.

> **Important:** Your separate legacy prototype at `C:\MathematicalTheoremSolver\project.godot` is completely untouched. Everything here lives cleanly inside `C:\rubble-bench`.

## What's New in Phase 3 (v0.4.0)

Phase 3 adds **Soft-Sphere DEM (SSDEM) normal contact & cohesion**, **analytic contact tests**, a **two-cluster rubble-pile collision sweep**, and **multi-frame snapshot series emission** to prepare for Phase 4's Godot 4.8 replay viewer:

- **SSDEM Contact & Cohesion (`python_ref/contact.py` & `rust_core/src/contact.rs`):** Linear spring-dashpot normal force with analytic damping calibration (`gamma_n` from target `e_n`), optional tensile cohesion (`c_adh`), and explicit dissipated-energy tracking (`E_diss`). Pure gravity mode (`k_n == 0.0`) is 100% untouched.
- **Analytic Contact Tests (`python_ref/check.py` & `rust_core/tests/contact.rs`):** Elastic bounce (`e_n = 1.0`), inelastic bounce (`e_n = 0.5`), and cohesion capture vs. escape.
- **Two-Cluster Rubble-Pile Sweep (`python_ref/rubble_sweep.py`):** Deterministic `SplitMix64` `N = 24` (12+12) collision grid over `(v_imp, b, e_n)` with Leinhardt & Stewart style outcome classification (`merger`, `hit_and_run`, `partial_disruption`, `catastrophic_disruption`), writing `results.csv`, `manifest.json`, and `report.md`.
- **Snapshot Series Emitter (`rust_core/src/main.rs`):** Use `--fixture rubble_pair --emit-series <dir> --emit-every <K>` to write `step_000000.json ...` frames ready for Phase 4 Godot replay.
- **Findings Log (`FINDINGS.md`):** Records `F-001` (parity & zero-`L` fix), `F-002` (2nd-order convergence & `fp32` floor), and `F-003` (SSDEM calibration & repulsive-clamp energy loss).

## Quickstart (Windows PowerShell)

Extract `rubble_bench_v0_4_0.zip` directly over `C:\rubble-bench` (flat root, no `.git\`, no `Cargo.lock` conflicts).

```powershell
cd C:\rubble-bench

# 1. Build release binary and run ALL Rust tests (analytic + snapshot + contact)
cd C:\rubble-bench\rust_core
cargo build --release
cargo test
cd C:\rubble-bench

# 2. Run Python health check (now 13 checks including 3 analytic contact tests)
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.check

# 3. Verify Phase 1/2 pure-gravity parity remains 0.00e+00 untouched
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.parity

# 4. Run the quick Phase 3 two-cluster rubble-pile collision sweep
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.rubble_sweep --mode quick

# 5. Optional: emit a multi-frame replay series for Phase 4's Godot viewer
.\rust_core\target\release\rubble_bench_core.exe --fixture rubble_pair --steps 600 --dt 0.0025 --v-imp 1.0 --impact-b 0.45 --k-n 200 --e-n 0.5 --c-adh 0.05 --emit-series runs\series_demo --emit-every 10
```

## Hardware Budgets

- **RAM:** 16 GB system (6 GB hard cap per sweep)
- **GPU:** RTX 4060 8 GB VRAM (reserved for Phase 4+)
- **Storage:** ~80 GB free NVMe (35 GB active data cap)
