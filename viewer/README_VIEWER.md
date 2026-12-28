# rubble-bench Replay Viewer v1.1.0

Decoupled, **100% dumb Godot 4.8 Forward+ snapshot replay viewer** for `rubble-bench` (`v1.0.0`, `ChiefenRat/rubble-bench`, DOI `10.5281/zenodo.25707906`).

Zero physics in GDScript: this viewer strictly reads immutable Snapshot Schema v1.0 JSON files (`step_*.json`) emitted by Rust `--emit-series` and never modifies particle states.

## Extract Target (Flat-Root Zip)

`rubble_bench_viewer_v1_1_0.zip` has `project.godot` at the zip root. Extract directly into **`C:\rubble-bench\viewer\`** so the project sits at:

```text
C:\rubble-bench\viewer\project.godot
```

Does **not** touch `python_ref/`, `rust_core/`, `.git/`, or `C:\MathematicalTheoremSolver\project.godot`.

## What's New in v1.1.0

- **4 Color Modes (`C` key or button):**
  - **Source Pile:** Pile A (`i < N/2`, cyan) vs Pile B (`i >= N/2`, amber)
  - **Velocity:** Speed magnitude ramp (blue → cyan → amber → red)
  - **Spin:** `|omega|` magnitude ramp when `omega` is present (crisp fallback notice when absent)
  - **Cluster:** Visual-only distance-threshold clump grouping (largest remnants colored distinctly; singletons grey)
- **Particle Trails (`T` key or button):** Lightweight `ImmediateMesh` motion lines across the last ~15 frames (auto-capped for `N <= 512`).
- **Follow Core Camera (`F` key or button):** Smoothly tracks mass-weighted center-of-mass / core during hit-and-run and disruption replays.
- **Scientific HUD:** Live `Series`, `Frame k / total`, `t`, `N`, `E_tot`, `E_kin`, `E_diss`, `max |omega|`, active color mode, and shortcut legend.

## Controls

- `Space`: Play / Pause
- `Left` / `Right`: Step frame
- `+` / `-`: Adjust playback speed (`0.25x`–`4x`)
- `C`: Cycle color mode
- `T`: Toggle particle trails
- `F`: Toggle smooth center-of-mass follow
- `R`: Reset camera
- Mouse drag: Orbit | Middle-drag: Pan | Wheel: Zoom

## Launch from PowerShell

```powershell
& "C:\Users\caden\OneDrive\Documents\Godot_v4.8-stable_win64.exe\Godot_v4.8-stable_win64_console.exe" --path "C:\rubble-bench\viewer" -- --series "C:\rubble-bench\runs\series_disruption"
```
