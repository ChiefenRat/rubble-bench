# Draft Posts for Manual Review (Findings-Only)

Two short, grounded drafts summarizing verified `rubble-bench v1.0.0` results. No code or internal architecture logic exposed.

## Option 1 — Overall Release & Key Finding
Released `rubble-bench v1.0.0`: a small, reproducible N-body and rubble-pile collision benchmark with a zero-dependency Rust core, Python/REBOUND 5.2.5 cross-checks (`0.00e+00` `fp64` parity), and SHA-256 JSON snapshots.

Two real bugs we caught along the way:
- An `n=2` oblique friction dip (`delta_v* = -0.250`) vanished when we scaled to 5 seeds (`+0.257`).
- Unrescaled `N=48` piles shattered early because of 42 initial overlapping spheres (`E_spring0` ~2.7× binding energy). Scaling `r_p` by `shell-area` cleared every overlap (`ov0=0` across 144 runs) and brought `N=24`, `48`, and `96` onto the same post-transition plateau.

## Option 2 — Convergence & Precision Snapshot
Finished the `N=24/48/96` rubble-pile convergence sweep in `rubble-bench v1.0.0` (`144` runs in `3.88s`, `|dL_tot| <= 4.5e-16`, zero initial overlaps):
- Friction raises the disruption threshold `v*/v_esc` at every resolution tested.
- Past `v/v_esc = 1.80`, all three resolutions converge onto `M_lr ~ 0.44-0.50`.
- Pure `fp64` Velocity-Verlet holds `p = 2.00` on integrable orbits while `fp32` hits precision floors around `2.2e-06` to `2.2e-05` — and jumps `7.59e-01` in chaotic `plummer16`.
