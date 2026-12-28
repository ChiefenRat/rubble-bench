# rubble-bench (v0.1.0 — Phase 0)

A decoupled, reproducible **low-velocity collisional N-body / rubble-pile precision-benchmark suite**.

> **Important:** This repository lives in its own folder (`C:\rubble-bench`). Your separate legacy prototype at `C:\MathematicalTheoremSolver\project.godot` stays **completely untouched**.

---

## Hardware Budgets (Phase 0 Defaults)

| Resource | System Spec | Hard Cap per Sweep / Dataset |
| --- | --- | --- |
| System RAM | 16 GB | **6 GB** max per sweep |
| GPU VRAM | RTX 4060 (8 GB) | Reserved for later GPU phases (Phase 3+) |
| NVMe Storage | ~80 GB free | **35 GB** max active data in `runs/` |

---

## Quickstart (Windows PowerShell)

### 1. Extract the repo
Extract `rubble_bench_v0_1_0.zip` directly into `C:\rubble-bench` so you see `README.md`, `SPEC.md`, `python_ref\`, and `rust_core\` right inside `C:\rubble-bench`.

```powershell
cd C:\rubble-bench
```

### 2. Run the 1-second Python health check
Use your existing virtual environment (which already has Python 3.14.6, NumPy, and REBOUND 5.2.5):

```powershell
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.check
```

You can also run the script directly:

```powershell
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe python_ref\check.py
```

Optional debugging flags:

```powershell
# Inspect a single timestep (step 5) of Kepler e=0.5 as JSON
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe python_ref\check.py --debug-step 5

# Turn off automatic JSON freeze-frame dumps on failure
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe python_ref\check.py --no-dump-on-fail
```

### 3. Run the Rust core tests (`rust_core/`)
`rust_core` has **zero external dependencies**, so it compiles completely offline:

```powershell
cd C:\rubble-bench\rust_core
cargo test
```

Optional CLI snapshot output (prints canonical Phase 0 JSON):

```powershell
cargo run -- kepler fp64
cargo run -- fig8 fp64
cargo run -- plummer16 fp32
```

---

## How to Read Every `PASS` / `FAIL` / `SKIP` Line

When you run `python_ref/check.py`, each line checks one physics or engineering rule:

| Check | What it verifies in plain English |
| --- | --- |
| `nan_inf_check` | No particle exploded into `NaN` or `Inf` during a 200-step cluster run. |
| `determinism_same_seed` | Running the exact same seed twice gives **bit-identical** positions and velocities. |
| `kepler_circular_e0_fp64` | Circular two-body orbit (`e=0`) in double precision (`fp64`) keeps energy drift `< 1e-6` and angular momentum drift `< 1e-12`. |
| `kepler_circular_e0_fp32` | Same orbit in single precision (`fp32`) stays within `< 1e-3` energy and angular momentum drift. |
| `kepler_eccentric_e05_fp64` | Eccentric orbit (`e=0.5`) in `fp64` keeps energy drift `< 1e-4` and angular momentum drift `< 1e-12`. |
| `kepler_eccentric_e05_fp32` | Same eccentric orbit in `fp32` stays within `< 1e-2` energy and angular momentum drift. |
| `figure_eight_period_fp64` | Three-body Chenciner-Montgomery figure-eight returns to its starting positions after one full period (`max_dr < 1e-3`, `dE/E < 1e-5`). |
| `plummer_16_conservation` | A 16-body bound cluster conserves total energy (`< 1e-3`), linear momentum (`< 1e-12`), and angular momentum (`< 1e-12`). |
| `rebound_ias15_diff` | Compares our Velocity-Verlet solver against REBOUND's high-order `IAS15` integrator (`max_dr < 1e-3`). Shows `SKIP` cleanly if `rebound` is not installed in the active Python environment. |

If any check prints `FAIL`, `--dump-on-fail` (ON by default) saves a freeze-frame JSON file at `runs\fail_<test>.json` with the exact step, particle positions, velocities, masses, and divergence metrics so you can inspect what went wrong immediately.

---

## Repository Layout

```text
C:\rubble-bench\
├── README.md           # This quickstart guide
├── SPEC.md             # Phase 0 units, snapshot schema, exit gates & guardrails
├── LICENSE             # MIT license
├── .gitignore          # Ignores runs/, target/, .venv/, __pycache__/
├── python_ref/
│   ├── __init__.py
│   ├── integrators.py  # fp64 & fp32 Velocity-Verlet (kick-drift-kick) + JSON serializer
│   ├── fixtures.py     # kepler_two_body, figure_eight_three_body, plummer_16 (SplitMix64)
│   ├── rebound_ref.py  # Optional REBOUND IAS15 / WHFast wrapper
│   └── check.py        # One-command plain-English health check
├── rust_core/
│   ├── Cargo.toml      # Zero external dependencies
│   ├── src/lib.rs      # fp64 & fp32 Velocity-Verlet kernels + SplitMix64 + JSON output
│   ├── src/main.rs     # Tiny CLI: kepler | fig8 | plummer16 [fp64|fp32]
│   └── tests/analytic.rs
└── runs/               # Local outputs & fail_*.json freeze-frame dumps (gitignored)
```
