# rubble-bench Specification (Phase 2 — Schema v1.0 & Sweep Dataset)

## 1. Unit System (Hénon / N-body Code Units)

All internal integrators operate in dimensionless N-body code units with `G = 1`, `M = 1`, `R = 1`, `T = sqrt(R^3 / (G * M)) = 1`.

| Quantity | Code Unit | Example Scale (1 km Asteroid Rubble Pile) | SI Equivalent |
| --- | --- | --- | --- |
| Length | `1 R` | `1.0 km` | `1.0e3 m` |
| Mass | `1 M` | `1.0e12 kg` | `1.0e12 kg` |
| Density | `1 M / R^3` | `1.0 g/cm^3` | `1.0e3 kg/m^3` |
| Time | `1 T` | `sqrt(R^3 / (G*M))` | `~3.87e3 s` |
| Velocity | `1 R / T` | `~0.258 m/s` | `sqrt(G*M / R)` |
| Energy | `1 G*M^2 / R` | `~6.67e10 J` | `G * M^2 / R` |

## 2. Immutable Snapshot Schema v1.0

15 required JSON keys written identically by Python (`python_ref/snapshot.py`) and Rust (`rust_core/src/snapshot.rs`):
`schema_version` (`"1.0"`), `seed`, `integrator`, `precision` (`"fp64"`/`"fp32"`), `dt`, `softening_eps`, `step`, `time_code`, `masses`, `radii`, `positions`, `velocities`, `energy` (`kinetic`, `potential`, `total`), `momentum`, `angular_momentum`.

- Rust float formatting: `{:.17e}` (`f64`), `{:.9e}` (`f32`).
- Content hash: SHA-256 over canonical UTF-8 JSON (`sort_keys=True`, `separators=(",", ":")`, `ensure_ascii=True`).

## 3. Phase 2 Sweep Dataset Schema (`runs/sweeps/<sweep_id>/`)

Each sweep directory is immutable and contains four files:

1. **`results.csv`** — Tidy tabular rows with columns:
   `sweep_id, sweep_type, fixture, engine, precision, seed, dt, steps, time_code, softening_eps, dE_over_E, dL_over_L, dL_is_abs, max_dr_vs_ref, max_dr_vs_ias15, virial_q0, virial_q1, virial_drift, elapsed_ms`
2. **`manifest.json`** — Provenance metadata: `schema_version`, `rubble_bench_version`, `sweep_id`, `mode`, `timestamp_utc`, `elapsed_seconds`, `git_commit`, `engine`, `rust_binary`, `versions` (`python`, `platform`, `numpy`, `rebound`, `rustc`), `cli_args`, `parameters`, `row_count`, `results_csv_sha256`, `hardware_budget`.
3. **`report.md`** — Human-readable Markdown summary tables for `dt_sweep` and `eps_sweep`.
4. **`summary.json`** — Output of `python_ref/analyze.py` containing log-log OLS convergence orders (`order_pos`, `r2_pos`, `order_dE`, `r2_dE`), `fp32_floor` saturation diagnostics, and `gate_passed`.

## 4. Phase Exit Gates

- **Phase 0 (v0.1.0):** Repo skeleton, Python ref Velocity-Verlet, Rust skeleton, health check passing.
- **Phase 1 (v0.2.0):** Snapshot Schema v1.0, SHA-256 content hash, Rust CLI `--emit-snapshot`, exact Python ↔ Rust ↔ REBOUND IAS15 parity.
- **Phase 2 (v0.3.0 — current):** Systematic `dt` and `eps` sweeps, immutable CSV/manifest datasets, empirical 2nd-order convergence gate (`1.8 <= p <= 2.2` for `fp64` Velocity-Verlet), explicit `fp32` rounding-floor detection.
- **Phase 3:** GPU compute shader parity against CPU snapshots.
- **Phase 4:** Low-velocity collisional physics & large-N sweeps inside hardware caps (6 GB RAM / 35 GB NVMe).
- **Phase 5:** Read-only Godot 4 viewer consuming immutable snapshots.

## 5. Hardware Budgets & Guardrails

- RAM hard cap: **6 GB per sweep** (on 16 GB host)
- NVMe hard cap: **35 GB active data** (on ~80 GB free)
- GPU: RTX 4060 8 GB VRAM (reserved for Phase 3+)
- Zero external crates in `rust_core/Cargo.toml`.
