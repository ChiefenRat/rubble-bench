"""Deterministic analytic and smoke-test fixtures for rubble-bench Phase 0.

Fixtures included:
    - kepler_two_body: exact circular (e=0) or eccentric (e=0.5) two-body orbit.
    - figure_eight_three_body: Chenciner-Montgomery (2000) periodic 3-body orbit.
    - plummer_16: deterministic seeded N=16 Plummer-like bound cluster in virial
      equilibrium (Q = KE / |PE| = 0.5). Uses a self-contained SplitMix64 PRNG so
      Python and Rust produce identical initial conditions from the same seed.
"""

from __future__ import annotations

import math

import numpy as np

from .integrators import SimulationState, compute_diagnostics

MASK64 = (1 << 64) - 1


class SplitMix64:
    """Tiny cross-language PRNG matching rust_core/src/lib.rs bit-for-bit."""

    def __init__(self, seed: int) -> None:
        self.state = seed & MASK64

    def next_u64(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK64
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        return (z ^ (z >> 31)) & MASK64

    def next_f64(self) -> float:
        """Uniform float in [0, 1)."""
        return (self.next_u64() >> 11) * (1.0 / (1 << 53))


def kepler_two_body(
    eccentricity: float = 0.0,
    semi_major_axis: float = 1.0,
    m1: float = 0.5,
    m2: float = 0.5,
) -> tuple[SimulationState, dict[str, float]]:
    """Create a two-body Kepler orbit starting at periapsis in the COM frame.

    Returns ``(state, analytic_expectations)`` with exact period, energy, and
    semi-major axis (G = 1, softening_eps = 0).
    """
    if not (0.0 <= eccentricity < 1.0):
        raise ValueError("eccentricity must be in [0, 1) for a bound orbit")

    total_mass = m1 + m2
    r_rel_mag = semi_major_axis * (1.0 - eccentricity)
    v_rel_mag = math.sqrt(total_mass * (1.0 + eccentricity) / (semi_major_axis * (1.0 - eccentricity)))

    r_rel = np.array([r_rel_mag, 0.0, 0.0], dtype=np.float64)
    v_rel = np.array([0.0, v_rel_mag, 0.0], dtype=np.float64)

    positions = np.array(
        [-(m2 / total_mass) * r_rel, (m1 / total_mass) * r_rel],
        dtype=np.float64,
    )
    velocities = np.array(
        [-(m2 / total_mass) * v_rel, (m1 / total_mass) * v_rel],
        dtype=np.float64,
    )
    masses = np.array([m1, m2], dtype=np.float64)
    radii = np.array([0.05, 0.05], dtype=np.float64)

    period = 2.0 * math.pi * math.sqrt((semi_major_axis ** 3) / total_mass)
    energy = -(m1 * m2) / (2.0 * semi_major_axis)

    state = SimulationState(
        positions=positions,
        velocities=velocities,
        masses=masses,
        radii=radii,
        step=0,
        time_code=0.0,
        seed=0,
        precision="fp64",
        softening_eps=0.0,
    )
    expected = {
        "eccentricity": float(eccentricity),
        "semi_major_axis": float(semi_major_axis),
        "period": float(period),
        "energy": float(energy),
    }
    return state, expected


def figure_eight_three_body() -> tuple[SimulationState, dict[str, float]]:
    """Chenciner-Montgomery (2000) equal-mass periodic figure-eight 3-body orbit.

    Uses standard G = 1, m1 = m2 = m3 = 1 initial conditions with period
    T = 6.32591398.
    """
    positions = np.array(
        [
            [0.97000436, -0.24308753, 0.0],
            [-0.97000436, 0.24308753, 0.0],
            [0.0, 0.0, 0.0],
        ],
        dtype=np.float64,
    )
    vx3 = -0.93240737
    vy3 = -0.86473146
    velocities = np.array(
        [
            [-0.5 * vx3, -0.5 * vy3, 0.0],
            [-0.5 * vx3, -0.5 * vy3, 0.0],
            [vx3, vy3, 0.0],
        ],
        dtype=np.float64,
    )
    masses = np.array([1.0, 1.0, 1.0], dtype=np.float64)
    radii = np.array([0.05, 0.05, 0.05], dtype=np.float64)

    state = SimulationState(
        positions=positions,
        velocities=velocities,
        masses=masses,
        radii=radii,
        step=0,
        time_code=0.0,
        seed=0,
        precision="fp64",
        softening_eps=0.0,
    )
    expected = {
        "period": 6.32591398,
    }
    return state, expected


def plummer_16(
    seed: int = 42,
    softening_eps: float = 0.05,
) -> tuple[SimulationState, dict[str, float]]:
    """Generate a deterministic N = 16 Plummer-like bound cluster (M = 1, Q = 0.5).

    The cluster is shifted into the center-of-mass frame and velocities are
    rescaled to exact virial equilibrium (KE / |PE| = 0.5).
    """
    n = 16
    rng = SplitMix64(seed)
    masses = np.full(n, 1.0 / n, dtype=np.float64)
    radii = np.full(n, 0.03, dtype=np.float64)

    positions = np.zeros((n, 3), dtype=np.float64)
    velocities = np.zeros((n, 3), dtype=np.float64)

    # Aarseth Plummer scale factor for unit virial radius
    scale_a = 3.0 * math.pi / 16.0

    for i in range(n):
        # Sample radius from Plummer profile, rejecting extreme outliers
        while True:
            u = max(rng.next_f64(), 1e-6)
            r = scale_a / math.sqrt(u ** (-2.0 / 3.0) - 1.0)
            if r <= 5.0:
                break
        cos_theta = 2.0 * rng.next_f64() - 1.0
        sin_theta = math.sqrt(max(0.0, 1.0 - cos_theta * cos_theta))
        phi = 2.0 * math.pi * rng.next_f64()

        positions[i, 0] = r * sin_theta * math.cos(phi)
        positions[i, 1] = r * sin_theta * math.sin(phi)
        positions[i, 2] = r * cos_theta

        # Simple bounded isotropic velocity draw (rescaled to exact Q = 0.5 below)
        v_cos = 2.0 * rng.next_f64() - 1.0
        v_sin = math.sqrt(max(0.0, 1.0 - v_cos * v_cos))
        v_phi = 2.0 * math.pi * rng.next_f64()
        v_mag = 0.3 + 0.7 * rng.next_f64()
        velocities[i, 0] = v_mag * v_sin * math.cos(v_phi)
        velocities[i, 1] = v_mag * v_sin * math.sin(v_phi)
        velocities[i, 2] = v_mag * v_cos

    # Shift to center-of-mass frame
    com_pos = np.sum(masses[:, None] * positions, axis=0)
    com_vel = np.sum(masses[:, None] * velocities, axis=0)
    positions -= com_pos
    velocities -= com_vel

    # Rescale velocities to exact virial ratio Q = KE / |PE| = 0.5
    diag = compute_diagnostics(positions, velocities, masses, softening_eps)
    ke = diag["energy"]["ke"]
    pe = diag["energy"]["pe"]
    target_ke = 0.5 * abs(pe)
    if ke > 0.0:
        velocities *= math.sqrt(target_ke / ke)

    final_diag = compute_diagnostics(positions, velocities, masses, softening_eps)
    state = SimulationState(
        positions=positions,
        velocities=velocities,
        masses=masses,
        radii=radii,
        step=0,
        time_code=0.0,
        seed=seed,
        precision="fp64",
        softening_eps=softening_eps,
    )
    expected = {
        "n_particles": float(n),
        "total_mass": float(np.sum(masses)),
        "initial_energy": float(final_diag["energy"]["total"]),
        "initial_virial_q": float(final_diag["energy"]["ke"] / abs(final_diag["energy"]["pe"])),
    }
    return state, expected
