# rubble-bench (v0.6.0 — Phase 5a)

Decoupled, reproducible low-velocity collisional N-body / rubble-pile precision-benchmark suite.

> **Important:** Neither `C:\rubble-bench\viewer\project.godot` nor `C:\MathematicalTheoremSolver\project.godot` is included or touched by this archive.

## What's New in Phase 5a (v0.6.0)

- **Sphere Spin (`omega`), Coulomb Friction & Rolling Resistance (`python_ref/contact.py` & `rust_core/src/contact.rs`):** Solid uniform sphere inertia (`I = 2/5 m r^2`), exact overlap-plane lever arms so `L_tot = L_orb + L_spin` is conserved to `~1e-15`, Coulomb-limited sliding friction (`mu_s`), equal-and-opposite rolling resistance (`mu_r`), and full tangential + rolling dissipation tracking in `E_diss`.
- **Analytic Spin & Friction Tests (`python_ref/check.py` & `rust_core/tests/contact.rs`):** Oblique 2-sphere friction bounce (`mu_s = 0.5`) and rolling resistance decay test (`mu_r = 0.2`).
- **Frictionless vs. Frictional Sweep (`python_ref/rubble_sweep.py`):** Records `mu_s`, `mu_r`, `spin_energy_final`, `max_omega`, and `dL_tot`, running a side-by-side `(0.0, 0.0)` vs `(0.5, 0.05)` comparison in `--mode quick`.
- **CLI Flags (`rust_core/src/main.rs`):** Added `--mu-s` and `--mu-r` to `rubble_pair`.
- **Findings (`FINDINGS.md`):** Preserves `F-001`–`F-003` verbatim and adds `F-004`.

## Quickstart (Windows PowerShell)

```powershell
# 1. Extract flat-root zip over C:\rubble-bench (viewer/ stays untouched)
Expand-Archive -Path "$env:USERPROFILE\Downloads\rubble_bench_v0_6_0.zip" -DestinationPath "C:\rubble-bench" -Force
cd C:\rubble-bench
git status

# 2. Build release binary and run ALL Rust tests (analytic + snapshot + 5 contact tests)
cd C:\rubble-bench\rust_core
cargo build --release
cargo test
cd C:\rubble-bench

# 3. Run Python health check (15 checks) and pure-gravity parity check
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.check
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.parity

# 4. Run frictionless vs. frictional Phase 5a rubble-pile sweep
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.rubble_sweep --mode quick
```
