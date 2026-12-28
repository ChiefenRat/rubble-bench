# rubble-bench Replay Viewer v0.5.1

A minimal, **100% dumb Godot 4.8 snapshot replay viewer** for `rubble-bench` Snapshot Schema v1.0 JSON series (`step_*.json`).

This viewer contains **zero physics** — it does not integrate forces, detect collisions, or modify particle states. It strictly loads and displays immutable snapshots emitted by Rust/Python.

## Extract Target

Extract `rubble_bench_viewer_v0_5_1.zip` into `C:\rubble-bench` so the project lives at:

```text
C:\rubble-bench\viewer\project.godot
```

This does **not** touch `python_ref/`, `rust_core/`, `.git/`, or `C:\MathematicalTheoremSolver\project.godot`.

## Open in Godot 4.8 Editor

1. Launch Godot 4.8.
2. Click **Import**, browse to **`C:\rubble-bench\viewer\project.godot`**, and click **Import & Edit**.
3. Press **F5** (or **Play**) to run the viewer.

By default, it loads `res://../runs/series_demo` (`C:\rubble-bench\runs\series_demo`). You can also paste any folder containing `step_*.json` files into the top **Series** bar and click **Load**.

## Launch Directly from PowerShell

Using the default series (`C:\rubble-bench\runs\series_demo`):

```powershell
& "C:\Users\caden\OneDrive\Documents\Godot_v4.8-stable_win64.exe\Godot_v4.8-stable_win64_console.exe" --path "C:\rubble-bench\viewer"
```

Passing a custom snapshot series folder via `--series`:

```powershell
& "C:\Users\caden\OneDrive\Documents\Godot_v4.8-stable_win64.exe\Godot_v4.8-stable_win64_console.exe" --path "C:\rubble-bench\viewer" -- --series "C:\rubble-bench\runs\series_demo"
```

## Controls

- **Orbit:** Left-drag or Right-drag (outside UI panels)
- **Pan:** Middle-drag
- **Zoom:** Mouse wheel
- **Reset view:** `R`
- **Play / Pause:** `Space`
- **Previous / Next frame:** `Left` / `Right`
- **Color mode:** Toggle **Color: Clump** (first half vs. second half of `N`) or **Color: Speed** (`|v|`)
- **Visual Scale slider:** Visual-only radius multiplier (`1.00x` = exact snapshot `radii[i]`; never alters snapshot data)
