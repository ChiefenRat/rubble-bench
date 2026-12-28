"""One-command plain-English health check for rubble-bench (Phase 3 / v0.4.0).

Usage:
    python -m python_ref.check
    python -m python_ref.check --debug-step 5
    python -m python_ref.check --no-dump-on-fail
"""

from __future__ import annotations

import argparse
import json
import math
import tempfile
import time
from pathlib import Path
from typing import Any, Callable, Dict, List, Tuple

import numpy as np

from .contact import (
    ContactParams,
    build_oblique_two_sphere_collision,
    build_two_sphere_collision,
    total_angular_momentum_with_spin,
    run_ssdem_verlet,
    total_mechanical_energy,
)
from .fixtures import figure_eight_three_body, kepler_two_body, plummer_16
from .integrators import State, compute_conserved, run_velocity_verlet
from .rebound_ref import HAS_REBOUND, REBOUND_VERSION, run_rebound_ias15
from .snapshot import (
    load_snapshot,
    snapshot_dict_to_state,
    snapshot_sha256,
    state_to_snapshot_dict,
    write_snapshot,
)


def _rel_err(val: float, ref: float) -> float:
    denom = max(abs(ref), 1e-30)
    return abs(val - ref) / denom


def _vec_norm_diff(a: List[float], b: List[float]) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def _dump_fail(test_name: str, state: State | None, metrics: Dict[str, Any], runs_dir: Path) -> Path:
    runs_dir.mkdir(parents=True, exist_ok=True)
    out = runs_dir / f"fail_{test_name}.json"
    payload: Dict[str, Any] = {"test_name": test_name, "metrics": metrics}
    if state is not None:
        payload["snapshot"] = state_to_snapshot_dict(state)
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    return out


def _print_row(status: str, name: str, detail: str) -> None:
    print(f"[{status:4s}] {name:<34s} | {detail}")


def _check_nan_inf() -> Tuple[str, str, State | None, Dict[str, Any]]:
    st0 = plummer_16(seed=1337, precision="fp64", dt=0.005, eps=0.05)
    st1 = run_velocity_verlet(st0, steps=200)
    finite = (
        np.all(np.isfinite(st1.positions))
        and np.all(np.isfinite(st1.velocities))
        and np.all(np.isfinite(st1.masses))
        and np.all(np.isfinite(st1.radii))
    )
    if finite:
        return "PASS", "all values finite after 200 steps (plummer_16 fp64)", st1, {"finite": True}
    return "FAIL", "non-finite value detected in plummer_16 fp64", st1, {"finite": False}


def _check_determinism() -> Tuple[str, str, State | None, Dict[str, Any]]:
    a = run_velocity_verlet(plummer_16(seed=1337, precision="fp64"), steps=100)
    b = run_velocity_verlet(plummer_16(seed=1337, precision="fp64"), steps=100)
    ok = np.array_equal(a.positions, b.positions) and np.array_equal(a.velocities, b.velocities)
    if ok:
        return "PASS", "bit-identical pos & vel (seed=1337, 100 steps)", a, {"bit_identical": True}
    max_dr = float(np.max(np.linalg.norm(a.positions - b.positions, axis=1)))
    return "FAIL", f"non-deterministic drift max_dr={max_dr:.3e}", a, {"bit_identical": False, "max_dr": max_dr}


def _check_snapshot_roundtrip_hash() -> Tuple[str, str, State | None, Dict[str, Any]]:
    st0 = plummer_16(seed=1337, precision="fp64", dt=0.005, eps=0.05)
    st1 = run_velocity_verlet(st0, steps=25)
    with tempfile.TemporaryDirectory() as tmp:
        snap_path = Path(tmp) / "roundtrip.json"
        h_write = write_snapshot(snap_path, st1)
        loaded = load_snapshot(snap_path)
        h_load = snapshot_sha256(loaded)
        st_back = snapshot_dict_to_state(loaded)
        h_state = snapshot_sha256(st_back)
        exact = (
            h_write == h_load == h_state
            and np.array_equal(st1.positions, st_back.positions)
            and np.array_equal(st1.velocities, st_back.velocities)
            and np.array_equal(st1.masses, st_back.masses)
            and np.array_equal(st1.radii, st_back.radii)
        )
    metrics = {"sha256_write": h_write, "sha256_load": h_load, "sha256_state": h_state, "exact": exact}
    if exact:
        return "PASS", f"exact round-trip & sha256={h_write[:12]}...", st1, metrics
    return "FAIL", f"round-trip hash mismatch ({h_write[:12]} vs {h_load[:12]})", st1, metrics


def _check_kepler(ecc: float, prec: str, steps: int, dt: float, tol_e: float, tol_l: float) -> Tuple[str, str, State, Dict[str, Any]]:
    st0 = kepler_two_body(eccentricity=ecc, precision=prec, dt=dt, eps=0.0)
    e0, _, l0 = compute_conserved(st0)
    st1 = run_velocity_verlet(st0, steps=steps, dt_step=dt, softening_eps=0.0)
    e1, _, l1 = compute_conserved(st1)
    de = _rel_err(e1["total"], e0["total"])
    dl = _vec_norm_diff(l1, l0) / max(_vec_norm_diff(l0, [0.0, 0.0, 0.0]), 1e-30)
    ok = de < tol_e and dl < tol_l
    metrics = {"dE_over_E": de, "dL_over_L": dl, "tol_E": tol_e, "tol_L": tol_l}
    detail = f"dE/E={de:.2e} (<{tol_e:.0e}), dL/L={dl:.2e} (<{tol_l:.0e})"
    return ("PASS" if ok else "FAIL"), detail, st1, metrics


def _check_fig8() -> Tuple[str, str, State, Dict[str, Any]]:
    dt = 0.002
    steps = 3163
    st0 = figure_eight_three_body(precision="fp64", dt=dt, eps=0.0)
    e0, _, _ = compute_conserved(st0)
    st1 = run_velocity_verlet(st0, steps=steps, dt_step=dt, softening_eps=0.0)
    e1, _, _ = compute_conserved(st1)
    max_dr = float(np.max(np.linalg.norm(st1.positions - st0.positions, axis=1)))
    de = _rel_err(e1["total"], e0["total"])
    tol_dr = 1e-3
    tol_e = 1e-5
    ok = max_dr < tol_dr and de < tol_e
    metrics = {"max_dr": max_dr, "dE_over_E": de, "tol_dr": tol_dr, "tol_E": tol_e}
    return ("PASS" if ok else "FAIL"), f"max_dr={max_dr:.2e} (<{tol_dr:.0e}), dE/E={de:.2e} (<{tol_e:.0e})", st1, metrics


def _check_plummer_conservation() -> Tuple[str, str, State, Dict[str, Any]]:
    st0 = plummer_16(seed=1337, precision="fp64", dt=0.005, eps=0.05)
    e0, p0, l0 = compute_conserved(st0)
    st1 = run_velocity_verlet(st0, steps=200, dt_step=0.005, softening_eps=0.05)
    e1, p1, l1 = compute_conserved(st1)
    de = _rel_err(e1["total"], e0["total"])
    dp = _vec_norm_diff(p1, p0)
    dl = _vec_norm_diff(l1, l0)
    tol_e = 1e-3
    ok = de < tol_e and dp < 1e-12 and dl < 1e-12
    metrics = {"dE_over_E": de, "dP": dp, "dL": dl, "tol_E": tol_e}
    return ("PASS" if ok else "FAIL"), f"dE/E={de:.2e} (<{tol_e:.0e}), |dP|={dp:.2e}, |dL|={dl:.2e}", st1, metrics


def _check_contact_elastic_e1() -> Tuple[str, str, State, Dict[str, Any]]:
    st0 = build_two_sphere_collision(v_impact=1.0, radius=0.25, separation_gap=0.05, mass=0.5)
    _, p0, _ = compute_conserved(st0)
    e0 = total_mechanical_energy(st0, e_spring=0.0, use_gravity=False)
    params = ContactParams(k_n=500.0, e_n=1.0, c_adh=0.0, use_gravity=False)
    res = run_ssdem_verlet(st0, steps=1600, dt_step=0.0002, softening_eps=0.0, params=params)
    _, p1, _ = compute_conserved(res.state)
    e1 = total_mechanical_energy(res.state, e_spring=res.e_spring_final, use_gravity=False)
    dp = _vec_norm_diff(p1, p0)
    de = _rel_err(e1, e0)
    v_after = float(res.state.velocities[1, 0] - res.state.velocities[0, 0])
    e_meas = abs(v_after / 1.0)
    ok = dp < 1e-13 and de < 1e-4 and abs(e_meas - 1.0) < 1e-3
    metrics = {"dP": dp, "dE_over_E": de, "e_meas": e_meas}
    return ("PASS" if ok else "FAIL"), f"e_meas={e_meas:.4f}, dE/E={de:.2e} (<1e-04), |dP|={dp:.2e}", res.state, metrics


def _check_contact_inelastic_e05() -> Tuple[str, str, State, Dict[str, Any]]:
    target_e = 0.5
    st0 = build_two_sphere_collision(v_impact=1.0, radius=0.25, separation_gap=0.05, mass=0.5)
    _, p0, _ = compute_conserved(st0)
    e0 = total_mechanical_energy(st0, e_spring=0.0, use_gravity=False)
    params = ContactParams(k_n=500.0, e_n=target_e, c_adh=0.0, use_gravity=False)
    res = run_ssdem_verlet(st0, steps=2000, dt_step=0.0002, softening_eps=0.0, params=params)
    _, p1, _ = compute_conserved(res.state)
    e1_mech = total_mechanical_energy(res.state, e_spring=res.e_spring_final, use_gravity=False)
    e_bal = _rel_err(e1_mech + res.e_diss, e0)
    dp = _vec_norm_diff(p1, p0)
    v_after = float(res.state.velocities[1, 0] - res.state.velocities[0, 0])
    e_meas = abs(v_after / 1.0)
    ok = dp < 1e-13 and abs(e_meas - target_e) < 0.03 and e_bal < 0.02
    metrics = {"dP": dp, "e_meas": e_meas, "target_e": target_e, "e_diss": res.e_diss, "e_balance_rel": e_bal}
    return (
        "PASS" if ok else "FAIL",
        f"e_meas={e_meas:.3f} (target {target_e:.2f}), E_bal={e_bal:.2e}, |dP|={dp:.2e}",
        res.state,
        metrics,
    )


def _check_contact_cohesion_capture_vs_escape() -> Tuple[str, str, State, Dict[str, Any]]:
    params = ContactParams(k_n=500.0, e_n=0.5, c_adh=2.0, use_gravity=False)
    # Low-velocity impact sticks / stays bound in contact
    st_low = build_two_sphere_collision(v_impact=0.25, radius=0.25, separation_gap=0.02, mass=0.5)
    res_low = run_ssdem_verlet(st_low, steps=1000, dt_step=0.0005, softening_eps=0.0, params=params)
    d_low = float(np.linalg.norm(res_low.state.positions[1] - res_low.state.positions[0]))
    captured = d_low <= (res_low.state.radii[0] + res_low.state.radii[1]) + 1e-3

    # High-velocity impact separates cleanly
    st_hi = build_two_sphere_collision(v_impact=2.0, radius=0.25, separation_gap=0.02, mass=0.5)
    res_hi = run_ssdem_verlet(st_hi, steps=1000, dt_step=0.0005, softening_eps=0.0, params=params)
    d_hi = float(np.linalg.norm(res_hi.state.positions[1] - res_hi.state.positions[0]))
    escaped = d_hi > (res_hi.state.radii[0] + res_hi.state.radii[1]) + 0.05

    ok = captured and escaped
    metrics = {"d_low": d_low, "captured": captured, "d_hi": d_hi, "escaped": escaped}
    return (
        "PASS" if ok else "FAIL",
        f"low_v d={d_low:.3f} (captured={captured}), high_v d={d_hi:.3f} (escaped={escaped})",
        res_low.state,
        metrics,
    )




def _check_contact_oblique_friction_spin() -> Tuple[str, str, State, Dict[str, Any]]:
    st0 = build_oblique_two_sphere_collision(v_normal=1.0, v_tangential=0.8, radius=0.25, separation_gap=0.05, mass=0.5)
    w0 = np.zeros_like(st0.positions, dtype=np.float64)
    _, p0, _ = compute_conserved(st0)
    l0_tot = total_angular_momentum_with_spin(st0, w0)
    params = ContactParams(k_n=500.0, e_n=0.7, c_adh=0.0, mu_s=0.5, mu_r=0.0, gamma_t=25.0, use_gravity=False)
    res = run_ssdem_verlet(st0, steps=2000, dt_step=0.0002, softening_eps=0.0, params=params, initial_omega=w0)
    _, p1, _ = compute_conserved(res.state)
    l1_tot = total_angular_momentum_with_spin(res.state, res.omega)
    dp = _vec_norm_diff(p1, p0)
    dl_tot = _vec_norm_diff(l1_tot, l0_tot)
    ok = res.max_omega > 0.1 and dp < 1e-13 and dl_tot < 1e-12
    metrics = {"max_omega": res.max_omega, "e_spin": res.e_spin_final, "dP": dp, "dL_tot": dl_tot}
    return (
        "PASS" if ok else "FAIL",
        f"max_w={res.max_omega:.3f}, E_spin={res.e_spin_final:.2e}, |dP|={dp:.1e}, |dL_tot|={dl_tot:.1e}",
        res.state,
        metrics,
    )


def _check_contact_rolling_resistance() -> Tuple[str, str, State, Dict[str, Any]]:
    # Start two spheres barely overlapping with opposite initial spin about z
    st0 = build_two_sphere_collision(v_impact=0.0, radius=0.25, separation_gap=-0.01, mass=0.5)
    w0 = np.array([[0.0, 0.0, 2.0], [0.0, 0.0, -2.0]], dtype=np.float64)
    _, p0, _ = compute_conserved(st0)
    l0_tot = total_angular_momentum_with_spin(st0, w0)
    params = ContactParams(k_n=500.0, e_n=0.5, c_adh=0.0, mu_s=0.0, mu_r=0.2, gamma_r=2.0, use_gravity=False)
    res_mid = run_ssdem_verlet(st0, steps=100, dt_step=0.0002, softening_eps=0.0, params=params, initial_omega=w0)
    res_end = run_ssdem_verlet(st0, steps=400, dt_step=0.0002, softening_eps=0.0, params=params, initial_omega=w0)
    dw0 = float(np.linalg.norm(w0[1] - w0[0]))
    dw_mid = float(np.linalg.norm(res_mid.omega[1] - res_mid.omega[0]))
    dw_end = float(np.linalg.norm(res_end.omega[1] - res_end.omega[0]))
    _, p1, _ = compute_conserved(res_end.state)
    l1_tot = total_angular_momentum_with_spin(res_end.state, res_end.omega)
    dp = _vec_norm_diff(p1, p0)
    dl_tot = _vec_norm_diff(l1_tot, l0_tot)
    ok = (dw_end < dw_mid < dw0) and dp < 1e-13 and dl_tot < 1e-12
    metrics = {"dw0": dw0, "dw_mid": dw_mid, "dw_end": dw_end, "dP": dp, "dL_tot": dl_tot}
    return (
        "PASS" if ok else "FAIL",
        f"d_omega: {dw0:.2f}->{dw_mid:.2f}->{dw_end:.2f}, |dP|={dp:.1e}, |dL_tot|={dl_tot:.1e}",
        res_end.state,
        metrics,
    )


def _check_rebound_diff() -> Tuple[str, str, State | None, Dict[str, Any]]:
    if not HAS_REBOUND:
        return "SKIP", "rebound not installed here (run in math_lab\\.venv for IAS15 cross-check)", None, {}
    st0 = kepler_two_body(eccentricity=0.0, precision="fp64", dt=0.005, eps=0.0)
    steps = 1257
    vv = run_velocity_verlet(st0, steps=steps, dt_step=0.005, softening_eps=0.0)
    rb = run_rebound_ias15(st0, steps=steps, dt_step=0.005, softening_eps=0.0)
    assert rb is not None
    max_dr = float(np.max(np.linalg.norm(vv.positions - rb.positions, axis=1)))
    tol_dr = 1e-3
    ok = max_dr < tol_dr
    metrics = {"rebound_version": REBOUND_VERSION, "max_dr": max_dr, "tol_dr": tol_dr}
    return ("PASS" if ok else "FAIL"), f"REBOUND {REBOUND_VERSION} IAS15 max_dr={max_dr:.2e} (<{tol_dr:.0e})", vv, metrics


def main() -> int:
    parser = argparse.ArgumentParser(description="rubble-bench Phase 3 health check")
    parser.add_argument("--debug-step", type=int, default=None, help="Print a single step snapshot as JSON and exit")
    parser.add_argument("--no-dump-on-fail", action="store_true", help="Disable writing runs/fail_<test>.json on failure")
    args = parser.parse_args()

    if args.debug_step is not None:
        st0 = kepler_two_body(eccentricity=0.0, precision="fp64", dt=0.005, eps=0.0)
        st = run_velocity_verlet(st0, steps=args.debug_step, dt_step=0.005, softening_eps=0.0)
        print(json.dumps(state_to_snapshot_dict(st), indent=2, ensure_ascii=True))
        return 0

    runs_dir = Path("runs")
    dump_on_fail = not args.no_dump_on_fail

    checks: List[Tuple[str, Callable[[], Tuple[str, str, State | None, Dict[str, Any]]]]] = [
        ("nan_inf_check", _check_nan_inf),
        ("determinism_same_seed", _check_determinism),
        ("snapshot_roundtrip_hash", _check_snapshot_roundtrip_hash),
        ("kepler_circular_e0_fp64", lambda: _check_kepler(0.0, "fp64", 1257, 0.005, 1e-6, 1e-12)),
        ("kepler_circular_e0_fp32", lambda: _check_kepler(0.0, "fp32", 1257, 0.005, 1e-3, 1e-3)),
        ("kepler_eccentric_e05_fp64", lambda: _check_kepler(0.5, "fp64", 6283, 0.001, 1e-4, 1e-12)),
        ("kepler_eccentric_e05_fp32", lambda: _check_kepler(0.5, "fp32", 6283, 0.001, 1e-2, 1e-2)),
        ("figure_eight_period_fp64", _check_fig8),
        ("plummer_16_conservation", _check_plummer_conservation),
        ("contact_elastic_e1", _check_contact_elastic_e1),
        ("contact_inelastic_e05", _check_contact_inelastic_e05),
        ("contact_cohesion_capture_vs_escape", _check_contact_cohesion_capture_vs_escape),
        ("contact_oblique_friction_spin", _check_contact_oblique_friction_spin),
        ("contact_rolling_resistance", _check_contact_rolling_resistance),
        ("rebound_ias15_diff", _check_rebound_diff),
    ]

    t0 = time.perf_counter()
    print("rubble-bench v0.8.0 - Phase 5c Health Check")
    print("=" * 94)
    n_pass = n_fail = n_skip = 0
    for name, fn in checks:
        status, detail, state, metrics = fn()
        _print_row(status, name, detail)
        if status == "PASS":
            n_pass += 1
        elif status == "SKIP":
            n_skip += 1
        else:
            n_fail += 1
            if dump_on_fail:
                dump_path = _dump_fail(name, state, metrics, runs_dir)
                print(f"       -> saved freeze-frame dump to {dump_path}")

    elapsed = time.perf_counter() - t0
    print("=" * 94)
    print(f"Summary: {n_pass} PASS, {n_fail} FAIL, {n_skip} SKIP  ({elapsed:.2f}s)")
    if n_fail == 0:
        print("Phase 5c Python reference health check PASSED.")
        return 0
    print("Phase 5c Python reference health check FAILED.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
