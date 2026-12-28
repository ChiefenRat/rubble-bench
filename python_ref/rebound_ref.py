"""Optional ground-truth wrapper using REBOUND (IAS15).

Gracefully reports unavailability when `rebound` is not installed in the current
Python environment so sandbox and minimal environments stay clean.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from .integrators import State

try:
    import rebound  # type: ignore
    HAS_REBOUND = True
    REBOUND_VERSION = str(getattr(rebound, "__version__", "unknown"))
except Exception:
    rebound = None
    HAS_REBOUND = False
    REBOUND_VERSION = None


def run_rebound_ias15(
    initial: State,
    steps: int,
    dt_step: float | None = None,
    softening_eps: float | None = None,
) -> Optional[State]:
    """Integrate `initial` to t = steps * dt using REBOUND IAS15 (G = 1).

    Returns None if REBOUND is not installed.
    """
    if not HAS_REBOUND or rebound is None:
        return None

    h = float(initial.dt if dt_step is None else dt_step)
    eps = float(initial.softening_eps if softening_eps is None else softening_eps)
    t_end = float(steps) * h

    sim = rebound.Simulation()
    sim.G = 1.0
    sim.integrator = "ias15"
    sim.softening = eps

    pos = np.asarray(initial.positions, dtype=np.float64)
    vel = np.asarray(initial.velocities, dtype=np.float64)
    masses = np.asarray(initial.masses, dtype=np.float64)
    radii = np.asarray(initial.radii, dtype=np.float64)

    for i in range(pos.shape[0]):
        sim.add(
            m=float(masses[i]),
            r=float(radii[i]),
            x=float(pos[i, 0]),
            y=float(pos[i, 1]),
            z=float(pos[i, 2]),
            vx=float(vel[i, 0]),
            vy=float(vel[i, 1]),
            vz=float(vel[i, 2]),
        )

    sim.integrate(t_end)

    out_pos = np.zeros_like(pos)
    out_vel = np.zeros_like(vel)
    for i, p in enumerate(sim.particles):
        out_pos[i, 0] = p.x
        out_pos[i, 1] = p.y
        out_pos[i, 2] = p.z
        out_vel[i, 0] = p.vx
        out_vel[i, 1] = p.vy
        out_vel[i, 2] = p.vz

    return State(
        masses=masses.copy(),
        radii=radii.copy(),
        positions=out_pos,
        velocities=out_vel,
        step=int(steps),
        time_code=float(t_end),
        precision="fp64",
        seed=int(initial.seed),
        softening_eps=eps,
        dt=h,
        integrator="rebound_ias15",
    )
