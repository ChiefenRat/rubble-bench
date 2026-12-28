"""Velocity-Verlet (kick-drift-kick) direct N-body integrators in fp64 and fp32.

Unit system: Hénon dimensionless code units (G = 1).
Matches rust_core/src/lib.rs operation-for-operation for cross-language parity.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np


@dataclass
class State:
    """Mutable simulation state passed between integration steps."""

    masses: np.ndarray      # shape (N,)
    radii: np.ndarray       # shape (N,)
    positions: np.ndarray   # shape (N, 3)
    velocities: np.ndarray  # shape (N, 3)
    step: int = 0
    time_code: float = 0.0
    precision: str = "fp64"
    seed: int = 0
    softening_eps: float = 0.0
    dt: float = 0.005
    integrator: str = "velocity_verlet"

    def clone(self) -> "State":
        return State(
            masses=self.masses.copy(),
            radii=self.radii.copy(),
            positions=self.positions.copy(),
            velocities=self.velocities.copy(),
            step=self.step,
            time_code=self.time_code,
            precision=self.precision,
            seed=self.seed,
            softening_eps=self.softening_eps,
            dt=self.dt,
            integrator=self.integrator,
        )


def dtype_for_precision(precision: str):
    if precision == "fp64":
        return np.float64
    if precision == "fp32":
        return np.float32
    raise ValueError(f"Unsupported precision: {precision!r} (expected 'fp64' or 'fp32')")


def cast_state(state: State, precision: str) -> State:
    """Return a copy of state cast to the requested floating-point precision."""
    dt = dtype_for_precision(precision)
    return State(
        masses=state.masses.astype(dt, copy=True),
        radii=state.radii.astype(dt, copy=True),
        positions=state.positions.astype(dt, copy=True),
        velocities=state.velocities.astype(dt, copy=True),
        step=int(state.step),
        time_code=float(state.time_code),
        precision=precision,
        seed=int(state.seed),
        softening_eps=float(dt(state.softening_eps)),
        dt=float(dt(state.dt)),
        integrator=state.integrator,
    )


def compute_accelerations(
    positions: np.ndarray,
    masses: np.ndarray,
    softening_eps: float,
    precision: str,
) -> np.ndarray:
    """Direct O(N^2) Newtonian gravity with Plummer softening: r^2 + eps^2."""
    dt = dtype_for_precision(precision)
    pos = np.asarray(positions, dtype=dt)
    m = np.asarray(masses, dtype=dt)
    n = pos.shape[0]
    acc = np.zeros((n, 3), dtype=dt)
    eps2 = dt(softening_eps) * dt(softening_eps)

    for i in range(n):
        ax = dt(0.0)
        ay = dt(0.0)
        az = dt(0.0)
        xi, yi, zi = pos[i, 0], pos[i, 1], pos[i, 2]
        for j in range(n):
            if i == j:
                continue
            dx = pos[j, 0] - xi
            dy = pos[j, 1] - yi
            dz = pos[j, 2] - zi
            r2 = dx * dx + dy * dy + dz * dz + eps2
            inv_r = dt(1.0) / np.sqrt(r2)
            inv_r3 = inv_r * inv_r * inv_r
            s = m[j] * inv_r3
            ax = ax + s * dx
            ay = ay + s * dy
            az = az + s * dz
        acc[i, 0] = ax
        acc[i, 1] = ay
        acc[i, 2] = az
    return acc


def compute_conserved(
    state: State,
    softening_eps: float | None = None,
) -> Tuple[Dict[str, float], list[float], list[float]]:
    """Compute exact (energy_dict, linear_momentum_list, angular_momentum_list)."""
    eps = state.softening_eps if softening_eps is None else softening_eps
    pos = np.asarray(state.positions, dtype=np.float64)
    vel = np.asarray(state.velocities, dtype=np.float64)
    m = np.asarray(state.masses, dtype=np.float64)
    n = pos.shape[0]
    eps2 = float(eps) * float(eps)

    # Kinetic energy
    ke = 0.0
    for i in range(n):
        vx, vy, vz = vel[i, 0], vel[i, 1], vel[i, 2]
        ke += 0.5 * m[i] * (vx * vx + vy * vy + vz * vz)

    # Potential energy (unique pairs i < j)
    pe = 0.0
    for i in range(n):
        xi, yi, zi = pos[i, 0], pos[i, 1], pos[i, 2]
        for j in range(i + 1, n):
            dx = pos[j, 0] - xi
            dy = pos[j, 1] - yi
            dz = pos[j, 2] - zi
            dist = float(np.sqrt(dx * dx + dy * dy + dz * dz + eps2))
            pe -= m[i] * m[j] / dist

    # Linear and angular momentum
    px = py = pz = 0.0
    lx = ly = lz = 0.0
    for i in range(n):
        mi = m[i]
        rx, ry, rz = pos[i, 0], pos[i, 1], pos[i, 2]
        vx, vy, vz = vel[i, 0], vel[i, 1], vel[i, 2]
        px += mi * vx
        py += mi * vy
        pz += mi * vz
        lx += mi * (ry * vz - rz * vy)
        ly += mi * (rz * vx - rx * vz)
        lz += mi * (rx * vy - ry * vx)

    energy = {
        "kinetic": float(ke),
        "potential": float(pe),
        "total": float(ke + pe),
    }
    momentum = [float(px), float(py), float(pz)]
    angular_momentum = [float(lx), float(ly), float(lz)]
    return energy, momentum, angular_momentum


def step_velocity_verlet(
    state: State,
    dt_step: float,
    softening_eps: float,
    acc: np.ndarray | None = None,
) -> np.ndarray:
    """Advance state in-place by one kick-drift-kick Velocity-Verlet step."""
    precision = state.precision
    ftype = dtype_for_precision(precision)
    h = ftype(dt_step)
    half_h = ftype(0.5) * h

    if acc is None:
        acc = compute_accelerations(state.positions, state.masses, softening_eps, precision)

    # First half-kick
    state.velocities = (state.velocities + half_h * acc).astype(ftype, copy=False)
    # Full drift
    state.positions = (state.positions + h * state.velocities).astype(ftype, copy=False)
    # Recompute accelerations at new positions
    acc_new = compute_accelerations(state.positions, state.masses, softening_eps, precision)
    # Second half-kick
    state.velocities = (state.velocities + half_h * acc_new).astype(ftype, copy=False)

    state.step += 1
    state.time_code = float(state.step * float(h))
    state.dt = float(h)
    state.softening_eps = float(ftype(softening_eps))
    return acc_new


def run_velocity_verlet(
    initial: State,
    steps: int,
    dt_step: float | None = None,
    softening_eps: float | None = None,
    precision: str | None = None,
) -> State:
    """Run Velocity-Verlet for `steps` steps and return the final state."""
    prec = initial.precision if precision is None else precision
    state = cast_state(initial, prec)
    h = state.dt if dt_step is None else dt_step
    eps = state.softening_eps if softening_eps is None else softening_eps
    ftype = dtype_for_precision(prec)
    h_typed = float(ftype(h))
    eps_typed = float(ftype(eps))
    state.dt = h_typed
    state.softening_eps = eps_typed
    state.integrator = "velocity_verlet"

    if steps <= 0:
        return state

    acc = compute_accelerations(state.positions, state.masses, eps_typed, prec)
    for _ in range(steps):
        acc = step_velocity_verlet(state, h_typed, eps_typed, acc)
    return state
