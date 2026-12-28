"""Soft-Sphere DEM (SSDEM) normal contact, cohesion, sphere spin, tangential friction,
and rolling resistance, plus two-cluster rubble-pile collision fixture.

Matches `rust_core/src/contact.rs` operation-for-operation for Phase 5a parity.
When `k_n == 0.0`, pure gravity mode is completely unchanged.
When `mu_s == 0.0` and `mu_r == 0.0`, behavior matches Phase 3 identically.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np

from .fixtures import SplitMix64
from .integrators import State, compute_accelerations, compute_conserved


@dataclass
class ContactParams:
    """Parameters for linear spring-dashpot normal contact, cohesion, friction, and rolling resistance."""

    k_n: float = 0.0              # Normal spring stiffness (0.0 disables contacts completely)
    e_n: float = 1.0              # Target normal coefficient of restitution in (0, 1]
    c_adh: float = 0.0            # Constant tensile cohesion force while in contact (delta > 0)
    mu_s: float = 0.0             # Coulomb sliding friction coefficient (>= 0)
    mu_r: float = 0.0             # Rolling resistance coefficient (>= 0)
    gamma_t: float = 25.0         # Regularized tangential viscous coefficient for F_t = -gamma_t * v_t
    gamma_r: float = 2.0          # Regularized rolling viscous coefficient for tau_r = -gamma_r * d_omega
    use_gravity: bool = True      # Toggle self-gravity (False useful for pure 2-sphere analytic tests)
    repulsive_clamp: bool = False # If True, clamp dry contact f_raw >= 0 (classic non-tensile DEM)


@dataclass
class ContactRunResult:
    """Final state plus contact and spin accounting diagnostics."""

    state: State
    omega: np.ndarray            # shape (N, 3) angular velocity vectors
    e_diss: float
    e_spring_final: float
    e_spin_final: float
    max_omega: float
    n_contacts_peak: int
    n_contacts_final: int


def sphere_inertia(masses: np.ndarray, radii: np.ndarray) -> np.ndarray:
    """Solid uniform sphere moment of inertia: I_i = (2/5) * m_i * r_i^2."""
    return 0.4 * masses * radii * radii


def spin_energy(omega: np.ndarray, masses: np.ndarray, radii: np.ndarray) -> float:
    """Total rotational kinetic energy: sum(0.5 * I_i * |omega_i|^2)."""
    iner = sphere_inertia(masses, radii)
    return float(0.5 * np.sum(iner * np.sum(omega * omega, axis=1)))


def total_angular_momentum_with_spin(
    state: State, omega: np.ndarray
) -> List[float]:
    """Total angular momentum L_tot = sum(m_i * r_i x v_i + I_i * omega_i)."""
    _, _, l_orb = compute_conserved(state)
    iner = sphere_inertia(
        np.asarray(state.masses, dtype=np.float64),
        np.asarray(state.radii, dtype=np.float64),
    )
    l_spin = np.sum(iner[:, None] * np.asarray(omega, dtype=np.float64), axis=0)
    return [
        float(l_orb[0] + l_spin[0]),
        float(l_orb[1] + l_spin[1]),
        float(l_orb[2] + l_spin[2]),
    ]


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


def _cross3(a0: float, a1: float, a2: float, b0: float, b1: float, b2: float) -> Tuple[float, float, float]:
    return (
        a1 * b2 - a2 * b1,
        a2 * b0 - a0 * b2,
        a0 * b1 - a1 * b0,
    )


def _contact_forces(
    positions: np.ndarray,
    velocities: np.ndarray,
    omega: np.ndarray,
    masses: np.ndarray,
    radii: np.ndarray,
    params: ContactParams,
) -> Tuple[np.ndarray, np.ndarray, float, float, int]:
    """Compute (acc_contact, alpha_spin, e_spring, p_diss, n_contacts) in fp64."""
    n = positions.shape[0]
    acc = np.zeros((n, 3), dtype=np.float64)
    alpha = np.zeros((n, 3), dtype=np.float64)
    if params.k_n <= 0.0:
        return acc, alpha, 0.0, 0.0, 0

    k_n = float(params.k_n)
    e_n = float(params.e_n)
    c_adh = float(params.c_adh)
    mu_s = float(params.mu_s)
    mu_r = float(params.mu_r)
    gamma_t = float(params.gamma_t)
    gamma_r = float(params.gamma_r)

    e_spring = 0.0
    p_diss = 0.0
    n_contacts = 0

    for i in range(n):
        xi, yi, zi = positions[i, 0], positions[i, 1], positions[i, 2]
        vxi, vyi, vzi = velocities[i, 0], velocities[i, 1], velocities[i, 2]
        wxi, wyi, wzi = omega[i, 0], omega[i, 1], omega[i, 2]
        mi = masses[i]
        ri = radii[i]
        inv_mi = 1.0 / mi
        inv_Ii = 1.0 / (0.4 * mi * ri * ri)

        for j in range(i + 1, n):
            dx = positions[j, 0] - xi
            dy = positions[j, 1] - yi
            dz = positions[j, 2] - zi
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            rj = radii[j]
            r_sum = ri + rj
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
            inv_mj = 1.0 / mj
            inv_Ij = 1.0 / (0.4 * mj * rj * rj)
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

            # Normal repulsive force pushes i along -n and j along +n
            fnx = f_n * nx
            fny = f_n * ny
            fnz = f_n * nz
            acc[i, 0] -= fnx * inv_mi
            acc[i, 1] -= fny * inv_mi
            acc[i, 2] -= fnz * inv_mi
            acc[j, 0] += fnx * inv_mj
            acc[j, 1] += fny * inv_mj
            acc[j, 2] += fnz * inv_mj

            e_spring += 0.5 * k_n * delta * delta
            if diss_active and gamma_n > 0.0:
                p_diss += gamma_n * v_rel_n * v_rel_n

            # Repulsive load available for Coulomb friction / rolling resistance
            f_n_load = max(f_n, 0.0) if (mu_s > 0.0 or mu_r > 0.0) else 0.0
            if f_n_load > 0.0:
                # Exact contact-plane lever arms so d_i + d_j == d -> L_orb + L_spin strictly conserved
                d_i = d * (ri / r_sum)
                d_j = d * (rj / r_sum)
                wxj, wyj, wzj = omega[j, 0], omega[j, 1], omega[j, 2]

                if mu_s > 0.0:
                    # v_rel_surf = (v_j - v_i) - (omega_i * d_i + omega_j * d_j) x n_hat
                    wsx = wxi * d_i + wxj * d_j
                    wsy = wyi * d_i + wyj * d_j
                    wsz = wzi * d_i + wzj * d_j
                    cx, cy, cz = _cross3(wsx, wsy, wsz, nx, ny, nz)
                    vrx = (velocities[j, 0] - vxi) - cx
                    vry = (velocities[j, 1] - vyi) - cy
                    vrz = (velocities[j, 2] - vzi) - cz

                    vr_dot_n = vrx * nx + vry * ny + vrz * nz
                    vtx = vrx - vr_dot_n * nx
                    vty = vry - vr_dot_n * ny
                    vtz = vrz - vr_dot_n * nz

                    ftx = -gamma_t * vtx
                    fty = -gamma_t * vty
                    ftz = -gamma_t * vtz
                    ft_norm = math.sqrt(ftx * ftx + fty * fty + ftz * ftz)
                    ft_max = mu_s * f_n_load
                    if ft_norm > ft_max and ft_norm > 0.0:
                        scale = ft_max / ft_norm
                        ftx *= scale
                        fty *= scale
                        ftz *= scale

                    # Equal & opposite linear force: -F_t on i, +F_t on j
                    acc[i, 0] -= ftx * inv_mi
                    acc[i, 1] -= fty * inv_mi
                    acc[i, 2] -= ftz * inv_mi
                    acc[j, 0] += ftx * inv_mj
                    acc[j, 1] += fty * inv_mj
                    acc[j, 2] += ftz * inv_mj

                    # Exact contact torque:
                    #   tau_i = (+d_i * n) x (-F_t) = (-d_i * n) x F_t
                    #   tau_j = (-d_j * n) x (+F_t) = (-d_j * n) x F_t
                    #   tau_i + tau_j = -(d * n) x F_t, canceling orbital torque +(d * n) x F_t identically!
                    tix, tiy, tiz = _cross3(-d_i * nx, -d_i * ny, -d_i * nz, ftx, fty, ftz)
                    tjx, tjy, tjz = _cross3(-d_j * nx, -d_j * ny, -d_j * nz, ftx, fty, ftz)
                    alpha[i, 0] += tix * inv_Ii
                    alpha[i, 1] += tiy * inv_Ii
                    alpha[i, 2] += tiz * inv_Ii
                    alpha[j, 0] += tjx * inv_Ij
                    alpha[j, 1] += tjy * inv_Ij
                    alpha[j, 2] += tjz * inv_Ij

                    p_t = -(ftx * vtx + fty * vty + ftz * vtz)
                    if p_t > 0.0:
                        p_diss += p_t

                if mu_r > 0.0:
                    dwx = wxj - wxi
                    dwy = wyj - wyi
                    dwz = wzj - wzi
                    trx = -gamma_r * dwx
                    try_ = -gamma_r * dwy
                    trz = -gamma_r * dwz
                    tr_norm = math.sqrt(trx * trx + try_ * try_ + trz * trz)
                    r_eff = (ri * rj) / r_sum
                    tr_max = mu_r * f_n_load * r_eff
                    if tr_norm > tr_max and tr_norm > 0.0:
                        scale = tr_max / tr_norm
                        trx *= scale
                        try_ *= scale
                        trz *= scale

                    # Equal & opposite rolling torque: -tau_r on i, +tau_r on j
                    alpha[i, 0] -= trx * inv_Ii
                    alpha[i, 1] -= try_ * inv_Ii
                    alpha[i, 2] -= trz * inv_Ii
                    alpha[j, 0] += trx * inv_Ij
                    alpha[j, 1] += try_ * inv_Ij
                    alpha[j, 2] += trz * inv_Ij

                    p_r = -(trx * dwx + try_ * dwy + trz * dwz)
                    if p_r > 0.0:
                        p_diss += p_r

    return acc, alpha, e_spring, p_diss, n_contacts


def _total_acc(
    positions: np.ndarray,
    velocities: np.ndarray,
    omega: np.ndarray,
    masses: np.ndarray,
    radii: np.ndarray,
    softening_eps: float,
    params: ContactParams,
) -> Tuple[np.ndarray, np.ndarray, float, float, int]:
    acc_c, alpha_c, e_spring, p_diss, n_contacts = _contact_forces(
        positions, velocities, omega, masses, radii, params
    )
    if params.use_gravity:
        acc_g = compute_accelerations(positions, masses, softening_eps, "fp64")
        return acc_g + acc_c, alpha_c, e_spring, p_diss, n_contacts
    return acc_c, alpha_c, e_spring, p_diss, n_contacts


def run_ssdem_verlet(
    initial: State,
    steps: int,
    dt_step: float,
    softening_eps: float,
    params: ContactParams,
    initial_omega: Optional[np.ndarray] = None,
) -> ContactRunResult:
    """Integrate with Velocity-Verlet + SSDEM normal/tangential/rolling contact forces in fp64."""
    st = initial.clone()
    st.precision = "fp64"
    st.masses = st.masses.astype(np.float64, copy=False)
    st.radii = st.radii.astype(np.float64, copy=False)
    st.positions = st.positions.astype(np.float64, copy=False)
    st.velocities = st.velocities.astype(np.float64, copy=False)
    st.dt = float(dt_step)
    st.softening_eps = float(softening_eps)
    st.integrator = "velocity_verlet_ssdem" if params.k_n > 0.0 else "velocity_verlet"

    n = st.positions.shape[0]
    if initial_omega is None:
        omega = np.zeros((n, 3), dtype=np.float64)
    else:
        omega = np.array(initial_omega, dtype=np.float64, copy=True)

    h = float(dt_step)
    half_h = 0.5 * h
    e_diss = 0.0

    acc, alpha, e_spring, p_diss, n_contacts = _total_acc(
        st.positions, st.velocities, omega, st.masses, st.radii, softening_eps, params
    )
    peak_contacts = n_contacts

    for _ in range(steps):
        v_half = st.velocities + half_h * acc
        w_half = omega + half_h * alpha
        st.positions = st.positions + h * v_half

        acc_new, alpha_new, e_spring, p_diss_new, n_contacts = _total_acc(
            st.positions, v_half, w_half, st.masses, st.radii, softening_eps, params
        )
        st.velocities = v_half + half_h * acc_new
        omega = w_half + half_h * alpha_new

        e_diss += 0.5 * (p_diss + p_diss_new) * h
        p_diss = p_diss_new
        acc = acc_new
        alpha = alpha_new
        if n_contacts > peak_contacts:
            peak_contacts = n_contacts

        st.step += 1
        st.time_code = float(st.step * h)

    e_spin = spin_energy(omega, st.masses, st.radii)
    max_w = float(np.max(np.linalg.norm(omega, axis=1))) if n > 0 else 0.0

    return ContactRunResult(
        state=st,
        omega=omega,
        e_diss=float(e_diss),
        e_spring_final=float(e_spring),
        e_spin_final=e_spin,
        max_omega=max_w,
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
        dt=0.0002,
        integrator="velocity_verlet_ssdem",
    )


def build_oblique_two_sphere_collision(
    v_normal: float = 1.0,
    v_tangential: float = 0.8,
    radius: float = 0.25,
    separation_gap: float = 0.05,
    mass: float = 0.5,
) -> State:
    """Two equal spheres colliding with tangential slip along y to excite spin around z."""
    half_d = radius + 0.5 * separation_gap
    positions = np.array([[-half_d, 0.0, 0.0], [half_d, 0.0, 0.0]], dtype=np.float64)
    velocities = np.array(
        [
            [0.5 * v_normal, 0.5 * v_tangential, 0.0],
            [-0.5 * v_normal, -0.5 * v_tangential, 0.0],
        ],
        dtype=np.float64,
    )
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
        dt=0.0002,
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


def total_mechanical_energy(
    state: State,
    e_spring: float,
    use_gravity: bool = True,
    e_spin: float = 0.0,
) -> float:
    """Return total mechanical energy (KE_trans + KE_spin + optional PE_grav + PE_spring)."""
    energy, _, _ = compute_conserved(state)
    if use_gravity:
        return float(energy["kinetic"] + e_spin + energy["potential"] + e_spring)
    return float(energy["kinetic"] + e_spin + e_spring)


def scaled_particle_radius(
    n_per_cluster: int,
    base_radius: float = 0.12,
    scale_pile: str = "shell-area",
    ref_n_per_cluster: int = 12,
) -> float:
    """Return resolution-consistent particle radius for the fixed-shell Fibonacci rubble pile.

    Root cause (diagnosed in v0.8.1): `build_rubble_pair` keeps total mass fixed
    (`M_pile = 0.5`) and shell radius fixed (`r_shell = 0.34`), but previously kept
    `particle_radius = 0.12` constant. At `N=48`, that caused 42 initial overlaps
    (`E_spring0 = 0.7665`, ~2.7x binding energy). At `N=96`, 265 overlaps (`E_spring0 = 86.08`).
    - `"none"`: legacy constant radius (`0.12`).
    - `"volume"`: constant solid volume (`0.12 * (12 / n_per_cluster)**(1/3)`).
    - `"shell-area"`: constant 2D shell covering fraction (`0.12 * sqrt(12 / n_per_cluster)`),
      keeping `init_overlaps == 0` at N=24, 48, and 96.
    """
    n_p = max(1, int(n_per_cluster))
    ref = float(ref_n_per_cluster)
    if scale_pile == "none":
        return float(base_radius)
    if scale_pile == "volume":
        return float(base_radius) * ((ref / float(n_p)) ** (1.0 / 3.0))
    if scale_pile == "shell-area":
        return float(base_radius) * math.sqrt(ref / float(n_p))
    raise ValueError(f"Unknown scale_pile mode {scale_pile!r}. Expected none|volume|shell-area")


def scaled_contact_params(
    k_n: float,
    c_adh: float,
    n_per_cluster: int,
    scale_pile: str = "shell-area",
    ref_n_per_cluster: int = 12,
) -> Tuple[float, float]:
    """Scale spring stiffness and tensile cohesion with particle mass (`m_part ~ 1/N`)
    so `omega_n = sqrt(k_n / m_eff)` and `a_adh = c_adh / m_part` stay resolution-invariant."""
    if scale_pile == "none":
        return float(k_n), float(c_adh)
    factor = float(ref_n_per_cluster) / float(max(1, int(n_per_cluster)))
    return float(k_n) * factor, float(c_adh) * factor


def pile_geometry_metrics(
    state: State,
    n_per_cluster: int,
    k_n: float = 200.0,
) -> Dict[str, float | int]:
    """Compute physical pile radii, mutual escape speed `v_esc`, and initial overlap energy."""
    pos = np.asarray(state.positions, dtype=np.float64)
    masses = np.asarray(state.masses, dtype=np.float64)
    radii = np.asarray(state.radii, dtype=np.float64)
    n_total = pos.shape[0]
    n_p = int(n_per_cluster)

    m1 = float(np.sum(masses[:n_p]))
    m2 = float(np.sum(masses[n_p:]))
    com1 = np.average(pos[:n_p], axis=0, weights=masses[:n_p])
    com2 = np.average(pos[n_p:], axis=0, weights=masses[n_p:])
    r1 = float(np.max(np.linalg.norm(pos[:n_p] - com1, axis=1) + radii[:n_p]))
    r2 = float(np.max(np.linalg.norm(pos[n_p:] - com2, axis=1) + radii[n_p:]))
    v_esc = math.sqrt(2.0 * (m1 + m2) / max(r1 + r2, 1e-12))

    init_overlaps = 0
    max_delta = 0.0
    e_spring0 = 0.0
    for i in range(n_total):
        for j in range(i + 1, n_total):
            d = float(np.linalg.norm(pos[j] - pos[i]))
            ov = float(radii[i] + radii[j]) - d
            if ov > 0.0:
                init_overlaps += 1
                if ov > max_delta:
                    max_delta = ov
                e_spring0 += 0.5 * float(k_n) * ov * ov

    return {
        "m_pile1": m1,
        "m_pile2": m2,
        "r_pile1": r1,
        "r_pile2": r2,
        "v_esc": v_esc,
        "init_overlaps": init_overlaps,
        "max_delta": max_delta,
        "e_spring0": e_spring0,
    }


def specific_impact_energy(v_imp: float, m1: float = 0.5, m2: float = 0.5) -> float:
    """Specific impact energy Q_R = 0.5 * mu * v_imp^2 / (m1 + m2), dimensionless units."""
    m_tot = m1 + m2
    if m_tot <= 0.0:
        return 0.0
    mu = (m1 * m2) / m_tot
    return 0.5 * mu * (float(v_imp) ** 2) / m_tot
