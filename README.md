# rubble-bench (v0.2.0 — Phase 1)

Decoupled, reproducible low-velocity collisional N-body / rubble-pile precision-benchmark suite.

> **Important:** Your separate legacy prototype at `C:\MathematicalTheoremSolver\project.godot` is completely untouched. Everything here lives cleanly inside `C:\rubble-bench`.

## What's New in Phase 1 (v0.2.0)

Phase 1 adds **immutable versioned snapshots (Schema v1.0)** and **cross-language parity testing** with zero external Rust dependencies:

- **Snapshot Schema v1.0 Writer/Reader** (`python_ref/snapshot.py` & `rust_core/src/snapshot.rs`): Writes and reads identical JSON snapshots with full IEEE-754 round-trip precision (`{:.17e}` for `f64`, `{:.9e}` for `f32`) and canonical SHA-256 content hashing.
- **Rust CLI Snapshot Mode** (`rust_core/src/main.rs`): Run any fixture from the command line with `--fixture`, `--precision`, `--steps`, `--dt`, `--eps`, `--seed`, and `--emit-snapshot <path>`.
- **Cross-Language Parity Harness** (`python_ref/parity.py`): Compares Python `fp64`, Python `fp32`, Rust `fp64`, Rust `fp32`, and optional REBOUND 5.2.5 `IAS15` ground truth on the exact same fixtures.
- **Updated Health Check** (`python_ref/check.py`): Now includes `snapshot_roundtrip_hash`.
- **Rust Snapshot Tests** (`rust_core/tests/snapshot.rs`): Verifies schema keys, finite values, array counts, and deterministic serialization.

## What Does "Parity Testing" Mean?

When you write the same physics simulation in two languages (Python and Rust) or two precisions (`fp64` and `fp32`), tiny bugs—like a wrong sign, missing softening term, slightly different initial condition, or `f32` rounding mistake—can silently change the orbit.

**Parity testing** runs the exact same starting state through every engine and compares the final particle positions (`max_dr`), velocities (`max_dv`), energy drift (`dE/E`), and angular momentum drift (`dL/L`). If two engines match within strict numerical tolerances, they agree on the physics. If any check fails, `--dump-on-fail` saves a particle-by-particle diff to `runs/parity_fail_<name>.json` so you can inspect the exact mismatch.

## Hardware Budgets

- **RAM:** 16 GB system (6 GB hard cap per sweep)
- **GPU:** RTX 4060 8 GB VRAM (reserved for Phase 3+)
- **Storage:** ~80 GB free NVMe (35 GB active data cap)

## Quickstart (Windows PowerShell)

Extract `rubble_bench_v0_2_0.zip` directly over `C:\rubble-bench` (it has a flat root with no `.git\` directory, so you can inspect every change with `git status` and `git diff`).

```powershell
cd C:\rubble-bench

# 1. Build and test the zero-dependency Rust core
cd C:\rubble-bench\rust_core
cargo build
cargo test
cd C:\rubble-bench

# 2. Run the Python health check (includes snapshot_roundtrip_hash)
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.check

# 3. Run the cross-language parity harness (Python vs. Rust vs. REBOUND IAS15)
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.parity

# 4. Optional: emit a single Rust snapshot manually
.\rust_core\target\debug\rubble_bench_core.exe --fixture fig8 --precision fp64 --steps 200 --dt 0.005 --eps 0.0 --seed 1337 --emit-snapshot runs\fig8_rust_fp64.json

# 5. Optional: inspect a single Python debug step as JSON
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.check --debug-step 5
```

## Reading the Output

- `[PASS]` — Metric is within the strict tolerance for that engine/precision pair.
- `[FAIL]` — Metric exceeded tolerance; inspect `runs/parity_fail_<name>.json` (or `runs/fail_<name>.json`) for the exact particle-by-particle diff.
- `[SKIP]` — Optional dependency not present in the current environment (e.g., `rebound` not installed or Rust binary not yet compiled).

## Phase 1 Exit Gate

- Zero external crates in `rust_core/Cargo.toml`.
- `cargo test` passes both `tests/analytic.rs` and `tests/snapshot.rs`.
- `python -m python_ref.check` passes all checks.
- `python -m python_ref.parity` passes Python ↔ Rust ↔ REBOUND IAS15 across `kepler_e0`, `kepler_e05`, `fig8`, and `plummer16`.
- No collisions, GPU shaders, or Godot viewer code in Phase 1.
