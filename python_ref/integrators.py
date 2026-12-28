"""Plummer-softened Velocity-Verlet (kick-drift-kick) N-body integrators.

Units:
    Dimensionless N-body / Henon code units with G = 1.

Both fp64 and fp32 integrators share the exact same algorithm and snapshot
schema so precision drift and Python-vs-Rust parity can be compared directly.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Literal

import numpy as np

SCHEMA_VERSION = "0.1.0"
Precision = Literal["fp64", "fp32"]


@dataclass
class SimulationState:
    """Mutable state of an N-body system in code units (G = 1)."""

    positions: np.ndarray   # shape (N, 3)
    velocities: np.ndarray  # shape (N, 3)
    masses: np.ndarray      # shape (N,)
    radii: np.ndarray       # shape (N,)
    step: int = 0
    time_code: float = 0.0
    seed: int = 0
    precision: Precision = "fp64"
    softening_eps: float = 0.0
    dt: float = 0.0
    integrator: str = "velocity_verlet_kdk"

    def copy(self) -> "SimulationState":
        return SimulationState(
            positions=self.positions.copy(),
            velocities=self.velocities.copy(),
            masses=self.masses.copy(),
            radii=self.radii.copy(),
            step=self.step,
            time_code=self.time_code,
            seed=self.seed,
            precision=self.precision,
            softening_eps=self.softening_eps,
            dt=self.dt,
            integrator=self.integrator,
        )

    def cast_precision(self, precision: Precision) -> "SimulationState":
        """Return a copy cast to fp64 or fp32."""
        dtype = np.float64 if precision == "fp64" else np.float32
        return SimulationState(
            positions=np.asarray(self.positions, dtype=dtype).copy(),
            velocities=np.asarray(self.velocities, dtype=dtype).copy(),
            masses=np.asarray(self.masses, dtype=dtype).copy(),
            radii=np.asarray(self.radii, dtype=dtype).copy(),
            step=self.step,
            time_code=float(self.time_code),
            seed=self.seed,
            precision=precision,
            softening_eps=float(self.softening_eps),
            dt=float(self.dt),
            integrator=self.integrator,
        )


def compute_accelerations(
    positions: np.ndarray,
    masses: np.ndarray,
    softening_eps: float = 0.0,
) -> np.ndarray:
    """Compute direct O(N^2) Plummer-softened Newtonian accelerations (G = 1).

    Preserves the dtype of ``positions`` (float64 or float32) so fp32 runs
    genuinely execute force accumulation in single precision.
    """
    dtype = positions.dtype
    eps2 = dtype.type(softening_eps) * dtype.type(softening_eps)
    n = positions.shape[0]
    acc = np.zeros_like(positions, dtype=dtype)

    for i in range(n):
        rx = positions[i, 0]
        ry = positions[i, 1]
        rz = positions[i, 2]
        ax = dtype.type(0.0)
        ay = dtype.type(0.0)
        az = dtype.type(0.0)
        for j in range(n):
            if i == j:
                continue
            dx = positions[j, 0] - rx
            dy = positions[j, 1] - ry
            dz = positions[j, 2] - rz
            dist2 = dx * dx + dy * dy + dz * dz + eps2
            inv_dist = dtype.type(1.0) / np.sqrt(dist2)
            inv_dist3 = inv_dist * inv_dist * inv_dist
            s = masses[j] * inv_dist3
            ax = ax + s * dx
            ay = ay + s * dy
            az = az + s * dz
        acc[i, 0] = ax
        acc[i, 1] = ay
        acc[i, 2] = az
    return acc


def compute_diagnostics(
    positions: np.ndarray,
    velocities: np.ndarray,
    masses: np.ndarray,
    softening_eps: float = 0.0,
) -> dict[str, Any]:
    """Compute exact KE, PE, E_total, linear momentum P, and angular momentum L.

    Diagnostics are always accumulated in float64 for apples-to-apples error
    measurement between fp64 and fp32 trajectories.
    """
    pos = np.asarray(positions, dtype=np.float64)
    vel = np.asarray(velocities, dtype=np.float64)
    m = np.asarray(masses, dtype=np.float64)
    eps2 = float(softening_eps) ** 2
    n = pos.shape[0]

    # Kinetic energy: 0.5 * sum(m_i * |v_i|^2)
    ke = 0.5 * float(np.sum(m * np.sum(vel * vel, axis=1)))

    # Potential energy: -sum_{i<j} (m_i * m_j) / sqrt(|r_j - r_i|^2 + eps^2)
    pe = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            dx = pos[j, 0] - pos[i, 0]
            dy = pos[j, 1] - pos[i, 1]
            dz = pos[j, 2] - pos[i, 2]
            dist = float(np.sqrt(dx * dx + dy * dy + dz * dz + eps2))
            pe -= float(m[i] * m[j]) / dist

    e_total = ke + pe

    # Linear momentum: sum(m_i * v_i)
    p = np.sum(m[:, None] * vel, axis=0)

    # Angular momentum: sum(m_i * (r_i x v_i))
    l = np.sum(m[:, None] * np.cross(pos, vel), axis=0)

    return {
        "energy": {
            "ke": ke,
            "pe": pe,
            "total": e_total,
        },
        "momentum": [float(p[0]), float(p[1]), float(p[2])],
        "angular_momentum": [float(l[0]), float(l[1]), float(l[2])],
    }


def step_velocity_verlet(
    state: SimulationState,
    dt: float,
    acc: np.ndarray | None = None,
) -> np.ndarray:
    """Advance ``state`` in-place by one kick-drift-kick Velocity-Verlet step.

    Returns the newly computed acceleration array at the end of the step so
    loops can reuse it on the next kick without a redundant O(N^2) force call.
    """
    dtype = state.positions.dtype
    dt_t = dtype.type(dt)
    half_dt = dtype.type(0.5) * dt_t

    if acc is None:
        acc = compute_accelerations(state.positions, state.masses, state.softening_eps)

    # 1. Half kick
    state.velocities = state.velocities + half_dt * acc
    # 2. Full drift
    state.positions = state.positions + dt_t * state.velocities
    # 3. Recompute forces at new positions
    new_acc = compute_accelerations(state.positions, state.masses, state.softening_eps)
    # 4. Half kick
    state.velocities = state.velocities + half_dt * new_acc

    state.step += 1
    state.time_code = float(state.time_code + float(dt_t))
    state.dt = float(dt)
    return new_acc


def integrate(
    initial_state: SimulationState,
    dt: float,
    n_steps: int,
    precision: Precision = "fp64",
) -> SimulationState:
    """Integrate a copy of ``initial_state`` for ``n_steps`` using Velocity-Verlet."""
    state = initial_state.cast_precision(precision)
    state.dt = float(dt)
    acc = compute_accelerations(state.positions, state.masses, state.softening_eps)
    for _ in range(n_steps):
        acc = step_velocity_verlet(state, dt, acc)
    return state


def has_non_finite(state: SimulationState) -> bool:
    """Return True if any position, velocity, mass, or radius is NaN or Inf."""
    return bool(
        not np.all(np.isfinite(state.positions))
        or not np.all(np.isfinite(state.velocities))
        or not np.all(np.isfinite(state.masses))
        or not np.all(np.isfinite(state.radii))
    )


def state_to_snapshot(state: SimulationState) -> dict[str, Any]:
    """Serialize a ``SimulationState`` into the canonical Phase 0 JSON schema."""
    diag = compute_diagnostics(
        state.positions,
        state.velocities,
        state.masses,
        state.softening_eps,
    )
    return {
        "schema_version": SCHEMA_VERSION,
        "seed": int(state.seed),
        "integrator": state.integrator,
        "precision": state.precision,
        "dt": float(state.dt),
        "softening_eps": float(state.softening_eps),
        "positions": [[float(c) for c in row] for row in state.positions],
        "velocities": [[float(c) for c in row] for row in state.velocities],
        "masses": [float(m) for m in state.masses],
        "radii": [float(r) for r in state.radii],
        "step": int(state.step),
        "time_code": float(state.time_code),
        "energy": diag["energy"],
        "momentum": diag["momentum"],
        "angular_momentum": diag["angular_momentum"],
    }
