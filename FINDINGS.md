# rubble-bench — Research & Benchmark Findings Log

Verified findings recorded as the project progresses, with exact sweep IDs, hashes, seeds, and reproduce commands.

## F-001 (2026-12-27) — Exact Rust/Python fp64 Parity & REBOUND IAS15 Agreement
- **Version:** v0.2.0 (`59c279f`)
- **Command:** `python -m python_ref.parity`
- **Result:** 16 PASS, 0 FAIL, 0 SKIP (0.65s). All 4 fixtures (`kepler_e0`, `kepler_e05`, `fig8`, `plummer16`) hit `0.00e+00` across position, velocity, energy, and angular momentum between Rust `fp64` and Python `fp64`. Against REBOUND 5.2.5 IAS15: `max_dr` between `8.14e-06` (`fig8`) and `4.31e-04` (`plummer16`).

## F-002 (2026-12-27) — Empirical 2nd-Order Convergence, fp32 Floors & Chaotic Encounter Breakdown
- **Version:** v0.3.0
- **Sweep ID:** `phase2_full_20261228T035701Z` (`results.csv`, `sha256=8ff4a32ee68b...`, 102 rows, 1.70s, `rust_release` + REBOUND 5.2.5 IAS15)
- **Deterministic orbits (`fp64`):** `kepler_e0`, `kepler_e05`, and `fig8` all converged at exact `p = 2.00 (R2 = 1.0000)` against IAS15.
- **Measured `fp32` rounding floors:**
  - `kepler_e0`: floor at `dt = 0.00125` (`err = 2.21e-06`)
  - `kepler_e05`: floor at `dt = 0.000625` (`err = 1.33e-05`)
  - `fig8`: floor at `dt = 0.000625` (`err = 2.22e-05`)
- **Chaotic N-body close-encounter finding (`plummer16`):**
  - `seed=1337` showed coarse-step divergence (`fp32 err = 7.59e-01` at `dt = 0.01`), bending the `fp64` log-log fit down to `p = 1.24 (R2 = 0.8545)`.
  - `seed=2026` showed mild curvature (`fp64 p = 1.67, R2 = 0.9654`).
  - `seed=4242` remained smooth (`fp64 p = 2.13, R2 = 0.9940`).
- **Implication:** Global single-line convergence fits hide close-encounter phase jumps in chaotic clusters; Phase 2/3 analysis should separate the coarse-step regime from the asymptotic tail and flag individual encounter events.
