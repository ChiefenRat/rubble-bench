# rubble-bench v2.0.0 — Live Interactive Simulation Milestone

Real-time TCP streaming from the zero-dependency `fp64` Rust SSDEM engine (`127.0.0.1:9009`) straight into the Godot 4.8 Forward+ viewer (`C:\rubble-bench\viewer\project.godot`).

- **Zero external Rust crates** (`std::net::TcpListener` only).
- **Zero physics in GDScript** (`StreamPeerTCP` read-only renderer).
- **All v1.0.0 CLI flags preserved** (`--emit-snapshot`, `--emit-series`, `--fixture rubble_pair`, tests).
- **`C:\MathematicalTheoremSolver\project.godot`, `FINDINGS.md`, `.git/`, `Cargo.lock`, and `runs/` untouched.**

## Three Real 3D Filled Scenarios (Zero Initial Overlaps)
- `filled_impact`: `174` particles (`2 × 87` FCC-packed 3D spheres) colliding obliquely with self-gravity, SSDEM contact, cohesion, Coulomb friction, and spin.
- `tidal_disruption`: `142` particles (massive central planet + `141`-particle FCC satellite) passing inside the Roche limit into a live tidal stream.
- `accretion_disk`: `181` particles (central star + `180` colliding sticky planetesimals in Keplerian orbit).

## Quickstart (Windows PowerShell)
```powershell
Expand-Archive -Path "$env:USERPROFILE\Downloads\rubble_bench_v2_0_0_live.zip" -DestinationPath "C:\rubble-bench" -Force
cd C:\rubble-bench\rust_core
cargo build --release
cargo test
cd C:\rubble-bench
.\start_live_sim.ps1 -Scenario filled_impact
```
To run replay mode:
```powershell
<Godot_v4.8.exe> --path C:\rubble-bench\viewer -- --series C:\rubble-bench\runs\series_disruption
```
