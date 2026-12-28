"""One-command plain-English Phase 0 health check for rubble-bench.

Usage (from C:\\rubble-bench):
    python -m python_ref.check
    python python_ref/check.py
    python python_ref/check.py --debug-step 5
    python python_ref/check.py --no-dump-on-fail
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

# Allow direct execution via `python python_ref/check.py`
if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from python_ref.fixtures import figure_eight_three_body, kepler_two_body, plummer_16
from python_ref.integrators import (
    SimulationState,
    compute_accelerations,
    compute_diagnostics,
    has_non_finite,
    integrate,
    state_to_snapshot,
    step_velocity_verlet,
)
from python_ref.rebound_ref import REBOUND_AVAILABLE, integrate_with_rebound

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_RUNS_DIR = REPO_ROOT / "runs"


def write_failure_dump(
    test_name: str,
    state: SimulationState,
    metrics: dict[str, Any],
    runs_dir: Path = DEFAULT_RUNS_DIR,
) -> Path:
    """Write a freeze-frame JSON dump to ``runs/fail_<test>.json``."""
    runs_dir.mkdir(parents=True, exist_ok=True)
    dump_path = runs_dir / f"fail_{test_name}.json"
    payload = state_to_snapshot(state)
    payload["failed_test"] = test_name
    payload["divergence_metrics"] = metrics
    dump_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return dump_path


def _rel_energy_error(e_now: float, e_ref: float) -> float:
    return abs(e_now - e_ref) / max(abs(e_ref), 1e-15)


def _vec_norm(v: list[float] | np.ndarray) -> float:
    arr = np.asarray(v, dtype=np.float64)
    return float(np.linalg.norm(arr))


def _print_result(
    status: str,
    name: str,
    detail: str,
    dump_path: Path | None = None,
) -> None:
    line = f"[{status:<4}] {name:<32} | {detail}"
    print(line)
    if dump_path is not None:
        print(f"       -> freeze-frame dump saved to: {dump_path}")


def run_debug_step(step_target: int) -> int:
    """Advance the default Kepler e=0.5 fixture to step N and print one tick."""
    if step_target < 0:
        print("Error: --debug-step must be >= 0", file=sys.stderr)
        return 2

    state, expected = kepler_two_body(eccentricity=0.5)
    dt = expected["period"] / 2000.0
    state.dt = dt
    acc = compute_accelerations(state.positions, state.masses, state.softening_eps)

    for _ in range(step_target):
        acc = step_velocity_verlet(state, dt, acc)

    snap = state_to_snapshot(state)
    print(f"Debug snapshot: kepler_two_body (e=0.5, fp64) at step {snap['step']}")
    print(json.dumps(snap, indent=2))
    return 0


def run_all_checks(dump_on_fail: bool = True, runs_dir: Path = DEFAULT_RUNS_DIR) -> int:
    """Run all Phase 0 verification tests and return 0 if all non-skipped pass."""
    t_start = time.perf_counter()
    failures = 0
    passes = 0
    skips = 0

    print("rubble-bench v0.1.0 - Phase 0 Health Check")
    print("=" * 78)

    # 1. NaN / Inf check
    p16_init, _ = plummer_16(seed=42)
    p16_after = integrate(p16_init, dt=0.005, n_steps=200, precision="fp64")
    nan_ok = not has_non_finite(p16_after)
    if nan_ok:
        passes += 1
        _print_result("PASS", "nan_inf_check", "all values finite after 200 steps (plummer_16 fp64)")
    else:
        failures += 1
        dp = write_failure_dump("nan_inf_check", p16_after, {"has_non_finite": True}, runs_dir) if dump_on_fail else None
        _print_result("FAIL", "nan_inf_check", "detected NaN or Inf in simulation state", dp)

    # 2. Determinism check (same seed = bit-identical output)
    a_init, _ = plummer_16(seed=1337)
    b_init, _ = plummer_16(seed=1337)
    a_end = integrate(a_init, dt=0.005, n_steps=100, precision="fp64")
    b_end = integrate(b_init, dt=0.005, n_steps=100, precision="fp64")
    pos_exact = bool(np.array_equal(a_end.positions, b_end.positions))
    vel_exact = bool(np.array_equal(a_end.velocities, b_end.velocities))
    if pos_exact and vel_exact:
        passes += 1
        _print_result("PASS", "determinism_same_seed", "bit-identical pos & vel (seed=1337, 100 steps)")
    else:
        failures += 1
        max_diff = float(np.max(np.abs(a_end.positions - b_end.positions)))
        dp = write_failure_dump("determinism_same_seed", a_end, {"max_pos_diff": max_diff}, runs_dir) if dump_on_fail else None
        _print_result("FAIL", "determinism_same_seed", f"max_pos_diff={max_diff:.3e} (expected 0)", dp)

    # 3. Kepler two-body: circular (e=0) and eccentric (e=0.5), fp64 vs fp32
    for label, ecc, n_steps, e_tol_64, l_tol_64, e_tol_32, l_tol_32 in [
        ("kepler_circular_e0", 0.0, 2000, 1e-6, 1e-12, 1e-3, 1e-3),
        ("kepler_eccentric_e05", 0.5, 4000, 1e-4, 1e-12, 1e-2, 1e-2),
    ]:
        k_init, k_exp = kepler_two_body(eccentricity=ecc)
        dt = k_exp["period"] / n_steps
        d0 = compute_diagnostics(k_init.positions, k_init.velocities, k_init.masses, 0.0)
        e0 = d0["energy"]["total"]
        l0 = _vec_norm(d0["angular_momentum"])

        k64 = integrate(k_init, dt=dt, n_steps=n_steps, precision="fp64")
        d64 = compute_diagnostics(k64.positions, k64.velocities, k64.masses, 0.0)
        de64 = _rel_energy_error(d64["energy"]["total"], e0)
        dl64 = abs(_vec_norm(d64["angular_momentum"]) - l0) / max(l0, 1e-15)

        if de64 < e_tol_64 and dl64 < l_tol_64:
            passes += 1
            _print_result(
                "PASS",
                f"{label}_fp64",
                f"dE/E={de64:.2e} (<{e_tol_64:.0e}), dL/L={dl64:.2e} (<{l_tol_64:.0e})",
            )
        else:
            failures += 1
            dp = write_failure_dump(
                f"{label}_fp64",
                k64,
                {"rel_energy_error": de64, "rel_ang_mom_error": dl64, "e_tol": e_tol_64, "l_tol": l_tol_64},
                runs_dir,
            ) if dump_on_fail else None
            _print_result(
                "FAIL",
                f"{label}_fp64",
                f"dE/E={de64:.2e} (lim {e_tol_64:.0e}), dL/L={dl64:.2e} (lim {l_tol_64:.0e})",
                dp,
            )

        k32 = integrate(k_init, dt=dt, n_steps=n_steps, precision="fp32")
        d32 = compute_diagnostics(k32.positions, k32.velocities, k32.masses, 0.0)
        de32 = _rel_energy_error(d32["energy"]["total"], e0)
        dl32 = abs(_vec_norm(d32["angular_momentum"]) - l0) / max(l0, 1e-15)

        if de32 < e_tol_32 and dl32 < l_tol_32:
            passes += 1
            _print_result(
                "PASS",
                f"{label}_fp32",
                f"dE/E={de32:.2e} (<{e_tol_32:.0e}), dL/L={dl32:.2e} (<{l_tol_32:.0e})",
            )
        else:
            failures += 1
            dp = write_failure_dump(
                f"{label}_fp32",
                k32,
                {"rel_energy_error": de32, "rel_ang_mom_error": dl32, "e_tol": e_tol_32, "l_tol": l_tol_32},
                runs_dir,
            ) if dump_on_fail else None
            _print_result(
                "FAIL",
                f"{label}_fp32",
                f"dE/E={de32:.2e} (lim {e_tol_32:.0e}), dL/L={dl32:.2e} (lim {l_tol_32:.0e})",
                dp,
            )

    # 4. Figure-eight 3-body periodic orbit return check
    f8_init, f8_exp = figure_eight_three_body()
    f8_steps = 4000
    f8_dt = f8_exp["period"] / f8_steps
    f8_d0 = compute_diagnostics(f8_init.positions, f8_init.velocities, f8_init.masses, 0.0)
    f8_end = integrate(f8_init, dt=f8_dt, n_steps=f8_steps, precision="fp64")
    f8_d1 = compute_diagnostics(f8_end.positions, f8_end.velocities, f8_end.masses, 0.0)
    f8_pos_err = float(np.max(np.linalg.norm(f8_end.positions - f8_init.positions, axis=1)))
    f8_de = _rel_energy_error(f8_d1["energy"]["total"], f8_d0["energy"]["total"])
    f8_pos_tol = 1e-3
    f8_e_tol = 1e-5
    if f8_pos_err < f8_pos_tol and f8_de < f8_e_tol:
        passes += 1
        _print_result(
            "PASS",
            "figure_eight_period_fp64",
            f"max_dr={f8_pos_err:.2e} (<{f8_pos_tol:.0e}), dE/E={f8_de:.2e} (<{f8_e_tol:.0e})",
        )
    else:
        failures += 1
        dp = write_failure_dump(
            "figure_eight_period_fp64",
            f8_end,
            {"max_pos_return_error": f8_pos_err, "rel_energy_error": f8_de},
            runs_dir,
        ) if dump_on_fail else None
        _print_result(
            "FAIL",
            "figure_eight_period_fp64",
            f"max_dr={f8_pos_err:.2e} (lim {f8_pos_tol:.0e}), dE/E={f8_de:.2e} (lim {f8_e_tol:.0e})",
            dp,
        )

    # 5. Plummer-16 conservation check (energy, momentum, angular momentum)
    p0 = compute_diagnostics(p16_init.positions, p16_init.velocities, p16_init.masses, p16_init.softening_eps)
    p1 = compute_diagnostics(p16_after.positions, p16_after.velocities, p16_after.masses, p16_after.softening_eps)
    p_de = _rel_energy_error(p1["energy"]["total"], p0["energy"]["total"])
    p_dp = float(np.linalg.norm(np.asarray(p1["momentum"]) - np.asarray(p0["momentum"])))
    p_dl = float(np.linalg.norm(np.asarray(p1["angular_momentum"]) - np.asarray(p0["angular_momentum"])))
    p_e_tol, p_p_tol, p_l_tol = 1e-3, 1e-12, 1e-12
    if p_de < p_e_tol and p_dp < p_p_tol and p_dl < p_l_tol:
        passes += 1
        _print_result(
            "PASS",
            "plummer_16_conservation",
            f"dE/E={p_de:.2e} (<{p_e_tol:.0e}), |dP|={p_dp:.2e}, |dL|={p_dl:.2e}",
        )
    else:
        failures += 1
        dp = write_failure_dump(
            "plummer_16_conservation",
            p16_after,
            {"rel_energy_error": p_de, "momentum_drift": p_dp, "ang_mom_drift": p_dl},
            runs_dir,
        ) if dump_on_fail else None
        _print_result(
            "FAIL",
            "plummer_16_conservation",
            f"dE/E={p_de:.2e}, |dP|={p_dp:.2e}, |dL|={p_dl:.2e}",
            dp,
        )

    # 6. Optional REBOUND IAS15 cross-check
    if REBOUND_AVAILABLE:
        reb_init, reb_exp = kepler_two_body(eccentricity=0.5)
        reb_res = integrate_with_rebound(reb_init, t_end=reb_exp["period"], integrator="ias15")
        if reb_res["status"] == "ok":
            vv_end = integrate(reb_init, dt=reb_exp["period"] / 4000.0, n_steps=4000, precision="fp64")
            pos_diff = float(np.max(np.linalg.norm(vv_end.positions - reb_res["positions"], axis=1)))
            reb_tol = 1e-3
            if pos_diff < reb_tol:
                passes += 1
                _print_result(
                    "PASS",
                    "rebound_ias15_diff",
                    f"REBOUND {reb_res['rebound_version']} max_dr={pos_diff:.2e} (<{reb_tol:.0e})",
                )
            else:
                failures += 1
                dp = write_failure_dump(
                    "rebound_ias15_diff",
                    vv_end,
                    {"rebound_max_pos_diff": pos_diff, "tol": reb_tol},
                    runs_dir,
                ) if dump_on_fail else None
                _print_result(
                    "FAIL",
                    "rebound_ias15_diff",
                    f"max_dr={pos_diff:.2e} (lim {reb_tol:.0e})",
                    dp,
                )
        else:
            skips += 1
            _print_result("SKIP", "rebound_ias15_diff", str(reb_res.get("reason", "unavailable")))
    else:
        skips += 1
        _print_result(
            "SKIP",
            "rebound_ias15_diff",
            "rebound not installed here (run in math_lab\\.venv for IAS15 cross-check)",
        )

    elapsed = time.perf_counter() - t_start
    print("=" * 78)
    print(f"Summary: {passes} PASS, {failures} FAIL, {skips} SKIP  ({elapsed:.2f}s)")
    if failures > 0:
        print("One or more checks FAILED. Inspect the JSON dump(s) in runs/ to debug.")
        return 1
    print("Phase 0 Python reference health check PASSED.")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run the rubble-bench Phase 0 plain-English health check."
    )
    parser.add_argument(
        "--dump-on-fail",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Write a freeze-frame JSON snapshot to runs/fail_<test>.json on failure (default: ON).",
    )
    parser.add_argument(
        "--debug-step",
        type=int,
        default=None,
        metavar="N",
        help="Inspect a single tick of kepler_two_body (e=0.5, fp64) at step N and exit.",
    )
    args = parser.parse_args(argv)

    if args.debug_step is not None:
        return run_debug_step(args.debug_step)

    return run_all_checks(dump_on_fail=args.dump_on_fail)


if __name__ == "__main__":
    raise SystemExit(main())
