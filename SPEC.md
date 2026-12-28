# rubble-bench Specification (Phase 3 — SSDEM Contact & Schema v1.0)

## 1. Unit System (Hénon / N-body Code Units)
Dimensionless units: `G = 1`, `M = 1`, `R = 1`, `T = sqrt(R^3 / (G * M)) = 1`.

## 2. Immutable Snapshot Schema v1.0
15 required JSON keys written identically by Python (`python_ref/snapshot.py`) and Rust (`rust_core/src/snapshot.rs`):
`schema_version` (`"1.0"`), `seed`, `integrator`, `precision` (`"fp64"`/`"fp32"`), `dt`, `softening_eps`, `step`, `time_code`, `masses`, `radii`, `positions`, `velocities`, `energy` (`kinetic`, `potential`, `total`), `momentum`, `angular_momentum`.

Multi-frame replay series emit `step_000000.json`, `step_000010.json`, ... using this exact Schema v1.0 format.

## 3. Phase 3 SSDEM Normal Contact & Cohesion Model
For overlapping pairs (`delta = (r_i + r_j) - d > 0`) with approach speed `v_rel_n = dot(v_i - v_j, n)`:
- Reduced mass: `m_eff = (m_i * m_j) / (m_i + m_j)`
- Analytic damping: `gamma_n = -2 * ln(e_n) * sqrt(m_eff * k_n / (pi^2 + ln(e_n)^2))` (`0.0` when `e_n >= 1.0`)
- Normal force: `f_raw = k_n * delta + gamma_n * v_rel_n`; `f_n = f_raw - c_adh` (optional `repulsive_clamp` flag clamps `f_raw >= 0` for dry contact when `c_adh == 0`).
- Elastic spring energy: `PE_spring = 0.5 * k_n * delta^2`
- Dissipated dashpot power: `P_diss = gamma_n * v_rel_n^2`, integrated trapezoidally into `E_diss`.
- Pure gravity guard: when `k_n == 0.0`, contact forces are bypassed completely.

## 4. Two-Cluster Rubble-Pile Outcome Classes
Connected-component + gravitational pair-binding classifier on `N = 24` (12+12):
- `merger`: `M_lr / M_tot >= 0.85`
- `hit_and_run`: `0.40 <= M_lr / M_tot < 0.85` and `M_slr / M_tot >= 0.25`
- `partial_disruption`: `0.50 <= M_lr / M_tot < 0.85` and `M_slr / M_tot < 0.25`
- `catastrophic_disruption`: `M_lr / M_tot < 0.50`

## 5. Phase Exit Gates & Hardware Guardrails
- **Phase 0 (v0.1.0):** Repo skeleton, Python ref Velocity-Verlet, Rust skeleton.
- **Phase 1 (v0.2.0):** Snapshot Schema v1.0, SHA-256 hashing, Rust CLI, Python ↔ Rust ↔ REBOUND parity.
- **Phase 2 (v0.3.0):** Convergence & softening sweeps, 2nd-order gate (`1.8 <= p <= 2.2`), `fp32` floor detection.
- **Phase 3 (v0.4.0 — current):** SSDEM normal contact & cohesion, analytic contact tests, two-cluster rubble sweep, `--emit-series` emitter.
- **Phase 4:** Godot 4.8 read-only replay viewer consuming `step_*.json` series.
- **Caps:** 6 GB RAM per sweep, 35 GB active NVMe data, zero external Rust crates.
