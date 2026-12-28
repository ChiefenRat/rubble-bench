# rubble-bench Specification (Phase 1 — Schema v1.0)

## 1. Unit System (Hénon / N-body Code Units)

All internal integrators operate in dimensionless N-body code units with:

- Gravitational constant: `G = 1`
- Reference mass: `M = 1`
- Reference length: `R = 1`
- Reference time: `T = sqrt(R^3 / (G * M)) = 1`

### SI / Rubble-Pile Conversion Table

| Quantity | Code Unit | Example Scale (1 km Asteroid Rubble Pile) | SI Equivalent |
| --- | --- | --- | --- |
| Length | `1 R` | `1.0 km` | `1.0e3 m` |
| Mass | `1 M` | `1.0e12 kg` | `1.0e12 kg` |
| Density | `1 M / R^3` | `1.0 g/cm^3` | `1.0e3 kg/m^3` |
| Time | `1 T` | `sqrt(R^3 / (G*M))` | `~3.87e3 s` |
| Velocity | `1 R / T` | `~0.258 m/s` | `sqrt(G*M / R)` |
| Energy | `1 G*M^2 / R` | `~6.67e10 J` | `G * M^2 / R` |

## 2. Immutable Snapshot Schema v1.0

Both Python (`python_ref/snapshot.py`) and Rust (`rust_core/src/snapshot.rs`) read and write identical JSON objects with these 15 required keys:

| Key | JSON Type | Description |
| --- | --- | --- |
| `schema_version` | string | Fixed version string: `"1.0"` |
| `seed` | integer (u64) | Deterministic PRNG seed used to generate the fixture |
| `integrator` | string | Integrator name (e.g., `"velocity_verlet"`, `"rebound_ias15"`) |
| `precision` | string | Floating-point precision: `"fp64"` or `"fp32"` |
| `dt` | number | Fixed timestep in code units (or nominal output interval for IAS15) |
| `softening_eps` | number | Plummer gravitational softening length `eps` in code units |
| `step` | integer (u64) | Current step index |
| `time_code` | number | Elapsed simulation time in code units |
| `masses` | array of numbers | Length `N` particle masses |
| `radii` | array of numbers | Length `N` particle radii |
| `positions` | array of `[x, y, z]` | Length `N` position vectors in code units |
| `velocities` | array of `[vx, vy, vz]` | Length `N` velocity vectors in code units |
| `energy` | object | `{ "kinetic": ..., "potential": ..., "total": ... }` |
| `momentum` | `[px, py, pz]` | Total linear momentum vector |
| `angular_momentum` | `[lx, ly, lz]` | Total angular momentum vector |

### Formatting & Hashing Rules

- **Rust float formatting:** `{:.17e}` for `f64` and `{:.9e}` for `f32` (guaranteed lossless round-trip for IEEE-754 finite values).
- **Content hash:** SHA-256 over canonical UTF-8 JSON (`sort_keys=True`, `separators=(",", ":")`, `ensure_ascii=True`) with normalized numeric values so identical states yield identical digests.
- **Immutability:** Snapshot files are treated as write-once artifacts. Never mutate a saved snapshot in place.

## 3. Standard Fixtures (Deterministic Across Languages)

| Fixture | Bodies (`N`) | Default `dt` | Default `eps` | Default `steps` | Notes |
| --- | --- | --- | --- | --- | --- |
| `kepler_e0` | 2 | `0.005` | `0.0` | `1257` | Circular binary (`e = 0`, ~1 orbit, `T = 2*pi`) |
| `kepler_e05` | 2 | `0.001` | `0.0` | `6283` | Eccentric binary (`e = 0.5`, ~1 orbit, `T = 2*pi`) |
| `fig8` | 3 | `0.002` | `0.0` | `3163` | Chenciner–Montgomery figure-eight (`T ≈ 6.32591398`) |
| `plummer16` | 16 | `0.005` | `0.05` | `200` | Seeded via SplitMix64 (bit-identical ICs in Python & Rust) |

## 4. Phase Exit Gates

- **Phase 0 (v0.1.0):** Repo skeleton, Python ref Velocity-Verlet, Rust skeleton, health check passing.
- **Phase 1 (v0.2.0 — current):** Snapshot Schema v1.0, SHA-256 content hash, Rust CLI `--emit-snapshot`, exact Python ↔ Rust ↔ REBOUND IAS15 parity harness.
- **Phase 2:** Low-velocity collisional physics (restitution, friction, contact damping).
- **Phase 3:** GPU compute shader parity against Phase 1/2 CPU snapshots.
- **Phase 4:** Large-N sweeps inside hardware caps (6 GB RAM / 35 GB NVMe).
- **Phase 5:** Read-only Godot 4 viewer consuming immutable snapshots.

## 5. Hardware Budgets & Guardrails

- RAM hard cap: **6 GB per sweep** (on 16 GB host)
- NVMe hard cap: **35 GB active data** (on ~80 GB free)
- GPU: RTX 4060 8 GB VRAM (reserved for Phase 3+)
- **Phase 1 exclusions:** No collisions, no GPU shaders, no Godot viewer code, no external Rust crates.
