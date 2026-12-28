"""Deterministic N-body test fixtures matched bit-for-bit with rust_core/src/lib.rs.

Uses SplitMix64 for cross-language deterministic random numbers so `plummer16`
produces identical initial conditions in both Python and Rust for any given seed.
"""

from __future__ import annotations

import math
from typing import Dict

import numpy as np

from .integrators import State, cast_state

MASK64 = 0xFFFFFFFFFFFFFFFF


class SplitMix64:
    """Exact 64-bit SplitMix64 PRNG matching rust_core::SplitMix64."""

    def __init__(self, seed: int) -> None:
        self.state = seed & MASK64

    def next_u64(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK64
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        return (z ^ (z >> 31)) & MASK64

    def next_f64(self) -> float:
        """Uniform float64 in [0, 1) using exact 53-bit significand."""
        return (self.next_u64() >> 11) * (1.0 / float(1 << 53))

    def next_signed(self) -> float:
        """Uniform float64 in [-1, 1)."""
        return 2.0 * self.next_f64() - 1.0


DEFAULT_FIXTURE_CONFIGS: Dict[str, Dict[str, float | int]] = {
    "kepler_e0": {"steps": 1257, "dt": 0.005, "eps": 0.0, "seed": 0},
    "kepler_e05": {"steps": 6283, "dt": 0.001, "eps": 0.0, "seed": 0},
    "fig8": {"steps": 3163, "dt": 0.002, "eps": 0.0, "seed": 0},
    "plummer16": {"steps": 200, "dt": 0.005, "eps": 0.05, "seed": 1337},
}


def kepler_two_body(
    eccentricity: float = 0.0,
    precision: str = "fp64",
    seed: int = 0,
    dt: float | None = None,
    eps: float = 0.0,
) -> State:
    """Equal-mass binary (M_tot = 1, a = 1, T = 2*pi) started at pericenter."""
    m1 = 0.5
    m2 = 0.5
    a = 1.0
    e = float(eccentricity)
    r_peri = a * (1.0 - e)
    # Relative vis-viva speed at pericenter: v^2 = G*M_tot*(2/r - 1/a)
    v_peri = math.sqrt((m1 + m2) * (2.0 / r_peri - 1.0 / a))

    positions = np.array(
        [
            [-0.5 * r_peri, 0.0, 0.0],
            [0.5 * r_peri, 0.0, 0.0],
        ],
        dtype=np.float64,
    )
    velocities = np.array(
        [
            [0.0, -0.5 * v_peri, 0.0],
            [0.0, 0.5 * v_peri, 0.0],
        ],
        dtype=np.float64,
    )
    masses = np.array([m1, m2], dtype=np.float64)
    radii = np.array([0.05, 0.05], dtype=np.float64)
    default_dt = 0.005 if e == 0.0 else 0.001

    st = State(
        masses=masses,
        radii=radii,
        positions=positions,
        velocities=velocities,
        step=0,
        time_code=0.0,
        precision="fp64",
        seed=int(seed),
        softening_eps=float(eps),
        dt=float(default_dt if dt is None else dt),
        integrator="velocity_verlet",
    )
    return cast_state(st, precision)


def figure_eight_three_body(
    precision: str = "fp64",
    seed: int = 0,
    dt: float = 0.002,
    eps: float = 0.0,
) -> State:
    """Chenciner-Montgomery 3-body figure-eight orbit (period T ~= 6.32591398)."""
    x1 = 0.97000436
    y1 = -0.24308753
    vx3 = -0.93240737
    vy3 = -0.86473146

    positions = np.array(
        [
            [x1, y1, 0.0],
            [-x1, -y1, 0.0],
            [0.0, 0.0, 0.0],
        ],
        dtype=np.float64,
    )
    velocities = np.array(
        [
            [-0.5 * vx3, -0.5 * vy3, 0.0],
            [-0.5 * vx3, -0.5 * vy3, 0.0],
            [vx3, vy3, 0.0],
        ],
        dtype=np.float64,
    )
    masses = np.array([1.0, 1.0, 1.0], dtype=np.float64)
    radii = np.array([0.03, 0.03, 0.03], dtype=np.float64)

    st = State(
        masses=masses,
        radii=radii,
        positions=positions,
        velocities=velocities,
        step=0,
        time_code=0.0,
        precision="fp64",
        seed=int(seed),
        softening_eps=float(eps),
        dt=float(dt),
        integrator="velocity_verlet",
    )
    return cast_state(st, precision)


def plummer_16(
    seed: int = 1337,
    precision: str = "fp64",
    dt: float = 0.005,
    eps: float = 0.05,
) -> State:
    """Deterministic N=16 bound cluster using SplitMix64 (exact match to Rust)."""
    n = 16
    rng = SplitMix64(seed)
    masses = np.full(n, 1.0 / n, dtype=np.float64)
    radii = np.full(n, 0.02, dtype=np.float64)
    positions = np.zeros((n, 3), dtype=np.float64)
    velocities = np.zeros((n, 3), dtype=np.float64)

    # Simple, exact, cross-language deterministic sphere sampling (no rejection loops)
    for i in range(n):
        u_r = rng.next_f64()
        r = 0.25 + 0.75 * u_r
        z = rng.next_signed()
        phi = 2.0 * math.pi * rng.next_f64()
        xy = math.sqrt(max(0.0, 1.0 - z * z))
        positions[i, 0] = r * xy * math.cos(phi)
        positions[i, 1] = r * xy * math.sin(phi)
        positions[i, 2] = r * z

        # Moderate sub-virial velocities for a bound cluster
        velocities[i, 0] = 0.35 * rng.next_signed()
        velocities[i, 1] = 0.35 * rng.next_signed()
        velocities[i, 2] = 0.35 * rng.next_signed()

    # Remove center-of-mass drift so P = 0
    com_pos = np.mean(positions, axis=0)
    com_vel = np.mean(velocities, axis=0)
    positions -= com_pos
    velocities -= com_vel

    st = State(
        masses=masses,
        radii=radii,
        positions=positions,
        velocities=velocities,
        step=0,
        time_code=0.0,
        precision="fp64",
        seed=int(seed),
        softening_eps=float(eps),
        dt=float(dt),
        integrator="velocity_verlet",
    )
    return cast_state(st, precision)


def build_fixture(
    name: str,
    precision: str = "fp64",
    seed: int | None = None,
    dt: float | None = None,
    eps: float | None = None,
) -> State:
    """Factory matching the CLI `--fixture` names."""
    if name not in DEFAULT_FIXTURE_CONFIGS:
        raise ValueError(
            f"Unknown fixture {name!r}. Expected one of: {list(DEFAULT_FIXTURE_CONFIGS.keys())}"
        )
    cfg = DEFAULT_FIXTURE_CONFIGS[name]
    use_seed = int(cfg["seed"] if seed is None else seed)
    use_dt = float(cfg["dt"] if dt is None else dt)
    use_eps = float(cfg["eps"] if eps is None else eps)

    if name == "kepler_e0":
        return kepler_two_body(eccentricity=0.0, precision=precision, seed=use_seed, dt=use_dt, eps=use_eps)
    if name == "kepler_e05":
        return kepler_two_body(eccentricity=0.5, precision=precision, seed=use_seed, dt=use_dt, eps=use_eps)
    if name == "fig8":
        return figure_eight_three_body(precision=precision, seed=use_seed, dt=use_dt, eps=use_eps)
    return plummer_16(seed=use_seed, precision=precision, dt=use_dt, eps=use_eps)
