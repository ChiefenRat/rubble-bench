# Changelog

All notable changes to `rubble-bench` are documented here. Commit hashes refer to the local Windows repository at `C:\rubble-bench`.

## `v1.0.0` (2026-12-28) — Public Release & Technical Note Kit
- Finalized public release documentation (`README.md`, `TECHNICAL_NOTE.md`, `CITATION.cff`, `CHANGELOG.md`, `RELEASE_CHECKLIST.md`, `X_POST_DRAFT.md`).
- No physics code modified relative to verified `v0.8.1`.

## `v0.8.1` (Phase 5d) — Escape-Speed Normalization & Cross-N Convergence
- Diagnosed unrescaled `N=48` fragility: hardcoded `particle_radius = 0.12` on fixed `r_shell = 0.34` created `42` initial overlaps (`E_spring0 = 0.7665`, ~2.7× gravitational binding energy).
- Added `--scale-pile none|volume|shell-area`, `--v-unit code|vesc`, `--particle-radius`, and `v_esc` / `Q_R` / `init_overlaps` / `e_spring0` telemetry in Python and Rust.
- Added `--mode convergence` / `--mode convergence-quick` and pure-stdlib `python_ref/plot_convergence.py`.
- Verified `rubble_convergence_shell-area_20261228T060358Z` (`144` rows, `sha256=b006566b6e93...`, `3.88s`, `ov0=0` on all 144 rows, `|dL_tot| <= 4.5e-16`).

## `v0.8.0` (Phase 5c, `6f8d02e`) — Statistical Robustness & Rust Release Engine
- Added `--engine rust_release` (~35× faster than Python), `--n-per-pile`, `--seeds`, and `--mode oblique-check` / `oblique-quick`.
- Polished `plot_outcomes.py` with distinct `H&R` vs. `PD` colors, right-margin threshold legend, ±1σ error bands, and per-seed `v*` uncertainty.
- 5-seed `N=24` run (`rubble_oblique_check_n24_20261228T055100Z`, `1.47s`) overturned the `n=2` `-0.250` dip (`+0.257` mean-curve shift).

## `v0.7.0` (Phase 5b) — Disruption Phase Boundary
- Added `--mode boundary` / `boundary-quick`, anti-tunneling `dt = 0.0015` guard for `v_imp >= 3.0`, and pure-stdlib `plot_outcomes.py`.
- Completed `rubble_boundary_20261228T053405Z` (`128` rows, `sha256=a763c6fd3d00...`, `83.57s`, `|dL_tot| <= 1.4e-15`).

## `v0.6.0` (Phase 5a, `641beed` / `aca72e2`) — Spin, Friction & Rolling Resistance
- Added solid-sphere spin (`I = 0.4 m r^2`), Coulomb sliding friction (`mu_s`), and rolling resistance (`mu_r`) with exact contact-plane lever arms.
- Completed `rubble_p5a_full_20261228T052414Z` (`96` rows, `sha256=541a8d9b83f9...`, `58.85s`, `|dL_tot| <= 4.5e-16`).

## `v0.5.1` (Phase 4, in `641beed`) — Detached Godot 4.8 Replay Viewer
- Added read-only Forward+ replay viewer at `C:\rubble-bench\viewer\project.godot` with zero physics in GDScript and zero console errors.

## `v0.4.0` (Phase 3, `78c28c8`) — SSDEM Normal Contact & Cohesion
- Implemented linear spring-dashpot normal contact, analytic damping from `e_n`, tensile cohesion, and dissipated-energy accounting.
- Fixed `repulsive_clamp=False` (`e_meas: 0.551 -> 0.50034`, `E_bal = 1.47e-03`).

## `v0.3.0` (Phase 2, `7a0ca82`) — Convergence Sweeps & `fp32` Floors
- Added `sweep.py` and `analyze.py`.
- Completed `phase2_full_20261228T035701Z` (`102` rows, `sha256=8ff4a32ee68b...`): `fp64` `p = 2.00 (R2 = 1.0000)`, `fp32` precision floors, and chaotic `plummer16` jump.

## `v0.2.0` (Phase 1, `59c279f`) — Snapshot Schema v1.0 & Exact Parity
- Added immutable JSON snapshot writer/reader (SHA-256), SplitMix64 PRNG, Rust `--emit-snapshot`, and `parity.py` (`16/16 PASS`, `0.00e+00` `rust64_vs_py64`, REBOUND 5.2.5 IAS15 checks `8.14e-06` to `4.31e-04`).

## `v0.1.0` (Phase 0, `7977131`) — Initial Scaffold
- Established specification, Python reference, and zero-dependency Rust core.
