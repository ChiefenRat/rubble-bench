"""Soft-Sphere DEM (SSDEM) normal contact, cohesion, and rubble-pile collision fixture.

Matches rust_core/src/contact.rs operation-for-operation for Phase 3 parity.
When `k_n == 0.0`, pure gravity mode is completely unchanged.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Tuple

import numpy as np

from .fixtures import SplitMix64
from .integrators import State, compute_accelerations, compute_conserved


@dataclass
class ContactParams:
    """Parameters for linear spring-dashpot normal contact with optional cohesion."""

    k_n: float = 0.0          # Normal spring stiffness (0.0 disables contacts completely)
    e_n: float = 1.0          # Target normal coefficient of restitution in (0, 1]
    c_adh: float = 0.0          # Constant tensile cohesion force while in contact (delta > 0)
    use_gravity: bool = True    # Toggle self-gravity (False useful for pure 2-sphere analytic bounce tests)
    repulsive_clamp: bool = False  # If True, clamp dry contact f_raw >= 0 (classic non-tensile DEM)


@dataclass
class ContactRunResult:
    """Final state plus contact accounting diagnostics."""

    state: State
    e_diss: float
    e_spring_final: float
    n_contacts_peak: int
    n_contacts_final: int


def damping_from_restitution(k_n: float, e_n: float, m_eff: float) -> float:
    """Analytic normal dashpot damping for linear spring-dashpot contact.

    gamma_n = -2 * ln(e_n) * sqrt(m_eff * k_n / (pi^2 + ln(e_n)^2))
    For e_n >= 1.0 (perfectly elastic), returns 0.0.
    """
    if k_n <= 0.0 or m_eff <= 0.0 or e_n >= 1.0:
        return 0.0
    e_clamped = max(float(e_n), 1e-6)
    ln_e = math.log(e_clamped)
    return -2.0 * ln_e * math.sqrt((m_eff * k_n) / (math.pi * math.pi + ln_e * ln_e))


def _contact_forces(
    positions: np.ndarray,
    velocities: np.ndarray,
    masses: np.ndarray,
    radii: np.ndarray,
    params: ContactParams,
) -> Tuple[np.ndarray, float, float, int]:
    """Compute (acc_contact, e_spring, p_diss, n_contacts) in fp64."""
    n = positions.shape[0]
    acc = np.zeros((n, 3), dtype=np.float64)
    if params.k_n <= 0.0:
        return acc, 0.0, 0.0, 0

    k_n = float(params.k_n)
    e_n = float(params.e_n)
    c_adh = float(params.c_adh)
    e_spring = 0.0
    p_diss = 0.0
    n_contacts = 0

    for i in range(n):
        xi, yi, zi = positions[i, 0], positions[i, 1], positions[i, 2]
        vxi, vyi, vzi = velocities[i, 0], velocities[i, 1], velocities[i, 2]
        mi = masses[i]
        ri = radii[i]
        for j in range(i + 1, n):
            dx = positions[j, 0] - xi
            dy = positions[j, 1] - yi
            dz = positions[j, 2] - zi
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            r_sum = ri + radii[j]
            delta = r_sum - d
            if delta <= 0.0:
                continue

            n_contacts += 1
            if d > 1e-12:
                inv_d = 1.0 / d
                nx, ny, nz = dx * inv_d, dy * inv_d, dz * inv_d
            else:
                nx, ny, nz = 1.0, 0.0, 0.0

            mj = masses[j]
            m_eff = (mi * mj) / (mi + mj)
            gamma_n = damping_from_restitution(k_n, e_n, m_eff)

            # Approach speed (>0 when moving toward each other)
            v_rel_n = (vxi - velocities[j, 0]) * nx + (vyi - velocities[j, 1]) * ny + (vzi - velocities[j, 2]) * nz

            f_raw = k_n * delta + gamma_n * v_rel_n
            if c_adh > 0.0:
                f_n = f_raw - c_adh
                diss_active = True
            elif params.repulsive_clamp:
                if f_raw > 0.0:
                    f_n = f_raw
                    diss_active = True
                else:
                    f_n = 0.0
                    diss_active = False
            else:
                f_n = f_raw
                diss_active = True

            # Repulsive force pushes i along -n and j along +n
            fx = f_n * nx
            fy = f_n * ny
            fz = f_n * nz
            inv_mi = 1.0 / mi
            inv_mj = 1.0 / mj
            acc[i, 0] -= fx * inv_mi
            acc[i, 1] -= fy * inv_mi
            acc[i, 2] -= fz * inv_mi
            acc[j, 0] += fx * inv_mj
            acc[j, 1] += fy * inv_mj
            acc[j, 2] += fz * inv_mj

            e_spring += 0.5 * k_n * delta * delta
            if diss_active and gamma_n > 0.0:
                p_diss += gamma_n * v_rel_n * v_rel_n

    return acc, e_spring, p_diss, n_contacts


def _total_acc(
    positions: np.ndarray,
    velocities: np.ndarray,
    masses: np.ndarray,
    radii: np.ndarray,
    softening_eps: float,
    params: ContactParams,
) -> Tuple[np.ndarray, float, float, int]:
    acc_c, e_spring, p_diss, n_contacts = _contact_forces(positions, velocities, masses, radii, params)
    if params.use_gravity:
        acc_g = compute_accelerations(positions, masses, softening_eps, "fp64")
        return acc_g + acc_c, e_spring, p_diss, n_contacts
    return acc_c, e_spring, p_diss, n_contacts


def run_ssdem_verlet(
    initial: State,
    steps: int,
    dt_step: float,
    softening_eps: float,
    params: ContactParams,
) -> ContactRunResult:
    """Integrate with Velocity-Verlet + SSDEM normal contact forces in fp64.

    Tracks dissipated dashpot energy `e_diss` via trapezoidal integration of
    instantaneous power so `KE + PE_grav + PE_spring + E_diss = const`.
    """
    st = initial.clone()
    st.precision = "fp64"
    st.masses = st.masses.astype(np.float64, copy=False)
    st.radii = st.radii.astype(np.float64, copy=False)
    st.positions = st.positions.astype(np.float64, copy=False)
    st.velocities = st.velocities.astype(np.float64, copy=False)
    st.dt = float(dt_step)
    st.softening_eps = float(softening_eps)
    st.integrator = "velocity_verlet_ssdem" if params.k_n > 0.0 else "velocity_verlet"

    h = float(dt_step)
    half_h = 0.5 * h
    e_diss = 0.0

    acc, e_spring, p_diss, n_contacts = _total_acc(
        st.positions, st.velocities, st.masses, st.radii, softening_eps, params
    )
    peak_contacts = n_contacts

    for _ in range(steps):
        # Predictor half-kick & drift
        v_half = st.velocities + half_h * acc
        st.positions = st.positions + h * v_half

        # Evaluate new forces using predicted velocity v_half
        acc_new, e_spring, p_diss_new, n_contacts = _total_acc(
            st.positions, v_half, st.masses, st.radii, softening_eps, params
        )
        # Complete second half-kick
        st.velocities = v_half + half_h * acc_new

        e_diss += 0.5 * (p_diss + p_diss_new) * h
        p_diss = p_diss_new
        acc = acc_new
        if n_contacts > peak_contacts:
            peak_contacts = n_contacts

        st.step += 1
        st.time_code = float(st.step * h)

    return ContactRunResult(
        state=st,
        e_diss=float(e_diss),
        e_spring_final=float(e_spring),
        n_contacts_peak=int(peak_contacts),
        n_contacts_final=int(n_contacts),
    )


def build_two_sphere_collision(
    v_impact: float = 1.0,
    radius: float = 0.25,
    separation_gap: float = 0.05,
    mass: float = 0.5,
) -> State:
    """Two equal spheres approaching head-on along the x-axis."""
    half_d = radius + 0.5 * separation_gap
    positions = np.array([[-half_d, 0.0, 0.0], [half_d, 0.0, 0.0]], dtype=np.float64)
    velocities = np.array([[0.5 * v_impact, 0.0, 0.0], [-0.5 * v_impact, 0.0, 0.0]], dtype=np.float64)
    masses = np.array([mass, mass], dtype=np.float64)
    radii = np.array([radius, radius], dtype=np.float64)
    return State(
        masses=masses,
        radii=radii,
        positions=positions,
        velocities=velocities,
        step=0,
        time_code=0.0,
        precision="fp64",
        seed=0,
        softening_eps=0.0,
        dt=0.0005,
        integrator="velocity_verlet_ssdem",
    )


def build_rubble_pair(
    seed: int = 1337,
    v_imp: float = 0.8,
    impact_b: float = 0.2,
    n_per_cluster: int = 12,
    particle_radius: float = 0.12,
    dt: float = 0.002,
    eps: float = 0.04,
) -> State:
    """Deterministic SplitMix64 two-cluster rubble-pile collision fixture (N = 2 * n_per_cluster).

    Matches `rust_core::contact::build_rubble_pair` bit-for-bit.
    """
    n_total = 2 * n_per_cluster
    m_part = 1.0 / float(n_total)
    rng = SplitMix64(seed)

    # Compact deterministic shell-lattice template with small seeded jitter
    offsets_a: List[List[float]] = []
    offsets_b: List[List[float]] = []
    golden = math.pi * (3.0 - math.sqrt(5.0))
    r_shell = 0.34

    for c_idx in range(2):
        target = offsets_a if c_idx == 0 else offsets_b
        for i in range(n_per_cluster):
            y = 1.0 - (2.0 * (i + 0.5) / float(n_per_cluster))
            r_xy = math.sqrt(max(0.0, 1.0 - y * y))
            theta = golden * i
            rad = r_shell * (0.92 + 0.16 * rng.next_f64())
            x = rad * math.cos(theta) * r_xy
            yy = rad * y
            z = rad * math.sin(theta) * r_xy
            target.append([x, yy, z])

    sep_x = 1.45
    positions = np.zeros((n_total, 3), dtype=np.float64)
    velocities = np.zeros((n_total, 3), dtype=np.float64)
    masses = np.full(n_total, m_part, dtype=np.float64)
    radii = np.full(n_total, particle_radius, dtype=np.float64)

    for i in range(n_per_cluster):
        positions[i, 0] = -0.5 * sep_x + offsets_a[i][0]
        positions[i, 1] = 0.5 * impact_b + offsets_a[i][1]
        positions[i, 2] = offsets_a[i][2]
        velocities[i, 0] = 0.5 * v_imp

        j = n_per_cluster + i
        positions[j, 0] = 0.5 * sep_x + offsets_b[i][0]
        positions[j, 1] = -0.5 * impact_b + offsets_b[i][1]
        positions[j, 2] = offsets_b[i][2]
        velocities[j, 0] = -0.5 * v_imp

    # Remove residual center-of-mass drift
    positions -= np.mean(positions, axis=0)
    velocities -= np.mean(velocities, axis=0)

    return State(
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
        integrator="velocity_verlet_ssdem",
    )


def classify_collision_outcome(state: State) -> Dict[str, object]:
    """Connected-component / gravitational binding outcome classifier (Leinhardt & Stewart style)."""
    pos = np.asarray(state.positions, dtype=np.float64)
    vel = np.asarray(state.velocities, dtype=np.float64)
    masses = np.asarray(state.masses, dtype=np.float64)
    radii = np.asarray(state.radii, dtype=np.float64)
    n = pos.shape[0]
    m_tot = float(np.sum(masses))

    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for i in range(n):
        for j in range(i + 1, n):
            dx = pos[j, 0] - pos[i, 0]
            dy = pos[j, 1] - pos[i, 1]
            dz = pos[j, 2] - pos[i, 2]
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            r_sum = radii[i] + radii[j]
            if d <= 1.05 * r_sum:
                union(i, j)
                continue
            if d <= 1.8 * r_sum:
                dvx = vel[j, 0] - vel[i, 0]
                dvy = vel[j, 1] - vel[i, 1]
                dvz = vel[j, 2] - vel[i, 2]
                v_rel2 = dvx * dvx + dvy * dvy + dvz * dvz
                m_eff = (masses[i] * masses[j]) / (masses[i] + masses[j])
                e_pair = 0.5 * m_eff * v_rel2 - (masses[i] * masses[j]) / max(d, 1e-12)
                if e_pair < 0.0:
                    union(i, j)

    comp_mass: Dict[int, float] = {}
    for i in range(n):
        r = find(i)
        comp_mass[r] = comp_mass.get(r, 0.0) + float(masses[i])

    frag_masses = sorted(comp_mass.values(), reverse=True)
    m_lr_frac = frag_masses[0] / m_tot if frag_masses else 0.0
    m_slr_frac = frag_masses[1] / m_tot if len(frag_masses) > 1 else 0.0

    if m_lr_frac >= 0.85:
        outcome = "merger"
    elif m_lr_frac >= 0.40 and m_slr_frac >= 0.25:
        outcome = "hit_and_run"
    elif m_lr_frac >= 0.50:
        outcome = "partial_disruption"
    else:
        outcome = "catastrophic_disruption"

    return {
        "outcome": outcome,
        "m_lr_frac": m_lr_frac,
        "m_slr_frac": m_slr_frac,
        "n_fragments": len(frag_masses),
    }


def total_mechanical_energy(state: State, e_spring: float, use_gravity: bool = True) -> float:
    """Return total mechanical energy (KE + optional PE_grav + PE_spring)."""
    energy, _, _ = compute_conserved(state)
    if use_gravity:
        return float(energy["kinetic"] + energy["potential"] + e_spring)
    return float(energy["kinetic"] + e_spring)
