# rubble-bench Specification (Phase 0 — v0.1.0)

## 1. Purpose & Separation Rule

`rubble-bench` is a headless, reproducible precision-benchmark suite for low-velocity collisional N-body and rubble-pile gravitational dynamics.

- Target directory: `C:\rubble-bench`
- Legacy prototype (untouched): `C:\MathematicalTheoremSolver\project.godot`
- Reference Python environment: `C:\MathematicalTheoremSolver\math_lab\.venv` (Python 3.14.6, NumPy, REBOUND 5.2.5)

---

## 2. Unit System

### 2.1 Code Units (N-body / Hénon Dimensionless)
All internal physics kernels run in dimensionless code units:

- Gravitational constant: `G = 1`
- Reference mass: `M = 1`
- Reference length: `R = 1`

### 2.2 Conversion to SI / Rubble-Pile Units
Let $G_{\text{SI}} = 6.67430 \times 10^{-11}\ \text{m}^3\ \text{kg}^{-1}\ \text{s}^{-2}$. Choosing a reference length $L_0$ and mass $M_0$ determines every derived scale:

| Quantity | Formula | Example ($L_0 = 1\text{ km},\ M_0 = 10^{12}\text{ kg}$) | SI / Rubble-Pile Unit |
| --- | --- | --- | --- |
| Length | $L_0$ | $1000.0$ | $\text{m}$ ($1.0\text{ km}$) |
| Mass | $M_0$ | $1.0 \times 10^{12}$ | $\text{kg}$ |
| Time | $T_0 = \sqrt{L_0^3 / (G_{\text{SI}} M_0)}$ | $3870.767966$ | $\text{s}$ ($1.075213\text{ h}$) |
| Velocity | $V_0 = L_0 / T_0 = \sqrt{G_{\text{SI}} M_0 / L_0}$ | $0.258347$ | $\text{m/s}$ |
| Acceleration | $A_0 = L_0 / T_0^2 = G_{\text{SI}} M_0 / L_0^2$ | $6.674300 \times 10^{-5}$ | $\text{m/s}^2$ |
| Energy | $E_0 = G_{\text{SI}} M_0^2 / L_0$ | $6.674300 \times 10^{10}$ | $\text{J}$ |
| Angular momentum | $J_0 = M_0 L_0 V_0$ | $2.583467 \times 10^{14}$ | $\text{kg}\cdot\text{m}^2/\text{s}$ |
| Reference density | $\rho_0 = M_0 / L_0^3$ | $1000.0$ | $\text{kg/m}^3$ ($1.000\text{ g/cm}^3$) |

*(Note: A uniform sphere of radius $R = L_0$ and mass $M_0 = 10^{12}\text{ kg}$ has bulk density $\rho_{\text{bulk}} = M_0 / (\frac{4}{3}\pi L_0^3) \approx 0.238732\ \text{g/cm}^3$. Scale $M_0$ linearly to match target asteroid bulk densities, e.g., $1.2\text{--}2.5\text{ g/cm}^3$.)*

---

## 3. Canonical Snapshot JSON Schema (`schema_version: "0.1.0"`)

Both `python_ref` and `rust_core` emit identical snapshot JSON objects:

```json
{
  "schema_version": "0.1.0",
  "seed": 42,
  "integrator": "velocity_verlet_kdk",
  "precision": "fp64",
  "dt": 0.005,
  "softening_eps": 0.05,
  "positions": [[0.0, 0.0, 0.0]],
  "velocities": [[0.0, 0.0, 0.0]],
  "masses": [0.0625],
  "radii": [0.03],
  "step": 200,
  "time_code": 1.0,
  "energy": {
    "ke": 0.0,
    "pe": 0.0,
    "total": 0.0
  },
  "momentum": [0.0, 0.0, 0.0],
  "angular_momentum": [0.0, 0.0, 0.0]
}
```

| Field | Type | Notes |
| --- | --- | --- |
| `schema_version` | `string` | Always `"0.1.0"` for Phase 0. |
| `seed` | `integer` | Unsigned 64-bit seed passed to `SplitMix64` (`0` for analytic orbits). |
| `integrator` | `string` | `"velocity_verlet_kdk"`. |
| `precision` | `string` | `"fp64"` or `"fp32"`. |
| `dt` | `number` | Fixed timestep in code units. |
| `softening_eps` | `number` | Plummer softening length $\varepsilon$ in code units. |
| `positions` | `number[N][3]` | Particle positions in COM frame. |
| `velocities` | `number[N][3]` | Particle velocities in COM frame. |
| `masses` | `number[N]` | Particle masses. |
| `radii` | `number[N]` | Physical/collision radii (stored for Phase 1+ contact checks). |
| `step` | `integer` | Completed integration steps. |
| `time_code` | `number` | Elapsed simulation time in code units. |
| `energy` | `object` | `ke`, `pe`, and `total` evaluated in `fp64`. |
| `momentum` | `number[3]` | Total linear momentum $\mathbf{P} = \sum m_i \mathbf{v}_i$ in `fp64`. |
| `angular_momentum` | `number[3]` | Total angular momentum $\mathbf{L} = \sum m_i (\mathbf{r}_i \times \mathbf{v}_i)$ in `fp64`. |

---

## 4. Hardware Budgets

- **RAM:** 16 GB system total — **6 GB hard cap** per benchmark sweep.
- **VRAM:** RTX 4060 (8 GB) — unused in Phase 0–1 (CPU-only validation).
- **Disk:** ~80 GB free NVMe — **35 GB hard cap** for active outputs in `runs/`.

---

## 5. Hard Exit Gates (Phase 0 → Phase 5)

| Phase | Milestone | Hard Exit Gate |
| --- | --- | --- |
| **Phase 0** | Starter Repo & Reference Truth | `python -m python_ref.check` passes all analytic checks + REBOUND IAS15 diff `< 1e-3`; `rust_core` `cargo test` passes with zero external deps; deterministic same-seed parity verified. |
| **Phase 1** | Python ↔ Rust Parity & Sweep Harness | Automated cross-language snapshot diff `< 1e-12` (`fp64`) and `< 1e-5` (`fp32`) across `kepler`, `fig8`, and `plummer16`; memory usage logged and capped `<= 6 GB`. |
| **Phase 2** | Low-Velocity Collisions & Contact Model | Restitution + friction contact solver validated against analytic 2-sphere collision, resting contact, and rolling tests with no tunneling or energy injection. |
| **Phase 3** | Performance Scaling / GPU Prototype | Benchmarked `O(N^2)` vs tree/grid or GPU kernel (RTX 4060 8 GB) matching Phase 1–2 error bounds with measured speedup and VRAM ceiling logged. |
| **Phase 4** | Rubble-Pile Formation & Tidal Benchmarks | Reproducible multi-hundred/thousand-particle rubble-pile collapse and slow-impact sweeps with statistical ensemble bands and disk usage `<= 35 GB`. |
| **Phase 5** | Report & Frozen Release | Tagged release with full provenance manifests, reproducible scripts, comparison plots, and archived baseline snapshots. |

---

## 6. What NOT to Build in Phase 0 (Guardrails)

- Do **not** modify `C:\MathematicalTheoremSolver\project.godot`.
- Do **not** add a 3D renderer, Godot bridge, or GUI inside `rubble-bench`.
- Do **not** add external Rust crates in `rust_core/Cargo.toml` (keep offline compilation instant).
- Do **not** implement collisions, adhesion, SPH, or GPU kernels before Phase 0 pure-gravity gates pass.
- Do **not** commit large run outputs or freeze-frame dumps (keep `runs/` ignored in `.gitignore`).
