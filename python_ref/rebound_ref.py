"""Optional REBOUND ground-truth wrapper (IAS15 / WHFast).

When ``rebound`` is installed (e.g., inside
``C:\\MathematicalTheoremSolver\\math_lab\\.venv`` with REBOUND 5.2.5), this
module integrates any ``SimulationState`` with high-order IAS15 or symplectic
WHFast so our Velocity-Verlet implementations can be validated against an
independent reference.

If ``rebound`` is not installed in the current Python environment, functions
return a clean skip result instead of crashing.
"""

from __future__ import annotations

from typing import Any, Literal

import numpy as np

from .integrators import SimulationState, compute_diagnostics

try:
    import rebound  # type: ignore[import-not-found]

    REBOUND_AVAILABLE = True
    REBOUND_VERSION = getattr(rebound, "__version__", "unknown")
except ModuleNotFoundError:
    rebound = None
    REBOUND_AVAILABLE = False
    REBOUND_VERSION = None


def integrate_with_rebound(
    initial_state: SimulationState,
    t_end: float,
    integrator: Literal["ias15", "whfast"] = "ias15",
    dt: float | None = None,
) -> dict[str, Any]:
    """Integrate ``initial_state`` to ``t_end`` using REBOUND.

    Returns a dictionary containing ``status`` (``"ok"`` or ``"skipped"``).
    """
    if not REBOUND_AVAILABLE or rebound is None:
        return {
            "status": "skipped",
            "reason": "rebound is not installed in this Python environment",
        }

    sim = rebound.Simulation()
    sim.G = 1.0
    sim.softening = float(initial_state.softening_eps)
    sim.integrator = integrator
    if dt is not None:
        sim.dt = float(dt)

    for i in range(initial_state.positions.shape[0]):
        sim.add(
            m=float(initial_state.masses[i]),
            x=float(initial_state.positions[i, 0]),
            y=float(initial_state.positions[i, 1]),
            z=float(initial_state.positions[i, 2]),
            vx=float(initial_state.velocities[i, 0]),
            vy=float(initial_state.velocities[i, 1]),
            vz=float(initial_state.velocities[i, 2]),
            r=float(initial_state.radii[i]),
        )

    sim.integrate(float(t_end))

    positions = np.array([[p.x, p.y, p.z] for p in sim.particles], dtype=np.float64)
    velocities = np.array([[p.vx, p.vy, p.vz] for p in sim.particles], dtype=np.float64)
    masses = np.array([p.m for p in sim.particles], dtype=np.float64)

    diag = compute_diagnostics(
        positions, velocities, masses, initial_state.softening_eps
    )
    return {
        "status": "ok",
        "rebound_version": REBOUND_VERSION,
        "integrator": integrator,
        "time_code": float(sim.t),
        "positions": positions,
        "velocities": velocities,
        "masses": masses,
        "diagnostics": diag,
    }
