"""Cross-language parity harness for rubble-bench Phase 1 (v0.2.0).

Runs identical deterministic fixtures (kepler_e0, kepler_e05, fig8, plummer16) across:
  - Python fp64 vs. Python fp32
  - Rust fp64   vs. Python fp64 (if rust_core binary is built)
  - Rust fp32   vs. Python fp32 (if rust_core binary is built)
  - REBOUND IAS15 vs. Python fp64 (if `rebound` is installed)

Prints crisp plain-English PASS / FAIL / SKIP lines with max_dr, max_dv, dE/E, and dL/L.
Writes `runs/parity_fail_<name>.json` on failure when --dump-on-fail is enabled (default ON).
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from .fixtures import DEFAULT_FIXTURE_CONFIGS, build_fixture
from .integrators import run_velocity_verlet
from .rebound_ref import HAS_REBOUND, REBOUND_VERSION, run_rebound_ias15
from .snapshot import load_snapshot, state_to_snapshot_dict


FIXTURE_ORDER = ("kepler_e0", "kepler_e05", "fig8", "plummer16")

# Conservative parity tolerances per comparison family.
TOLERANCES: Dict[str, Dict[str, float]] = {
    "py64_vs_py32": {"max_dr": 5e-2, "max_dv": 5e-2, "dE_over_E": 5e-2, "dL_over_L": 5e-2},
    "rust64_vs_py64": {"max_dr": 1e-11, "max_dv": 1e-11, "dE_over_E": 1e-11, "dL_over_L": 1e-11},
    "rust32_vs_py32": {"max_dr": 5e-4, "max_dv": 5e-4, "dE_over_E": 5e-4, "dL_over_L": 5e-4},
    "rebound_vs_py64": {"max_dr": 5e-2, "max_dv": 5e-2, "dE_over_E": 1e-3, "dL_over_L": 1e-9},
}


def _vec_norm(v: List[float]) -> float:
    return math.sqrt(sum(float(x) * float(x) for x in v))


def _vec_diff_norm(a: List[float], b: List[float]) -> float:
    return math.sqrt(sum((float(x) - float(y)) ** 2 for x, y in zip(a, b)))


def _compare_snapshots(
    ref: Dict[str, Any],
    cand: Dict[str, Any],
    tol: Dict[str, float],
) -> Tuple[bool, Dict[str, Any]]:
    pos_r = np.asarray(ref["positions"], dtype=np.float64)
    pos_c = np.asarray(cand["positions"], dtype=np.float64)
    vel_r = np.asarray(ref["velocities"], dtype=np.float64)
    vel_c = np.asarray(cand["velocities"], dtype=np.float64)

    dr_vec = np.linalg.norm(pos_c - pos_r, axis=1)
    dv_vec = np.linalg.norm(vel_c - vel_r, axis=1)
    max_dr = float(np.max(dr_vec))
    max_dv = float(np.max(dv_vec))

    e_ref = float(ref["energy"]["total"])
    e_cand = float(cand["energy"]["total"])
    de = abs(e_cand - e_ref) / max(abs(e_ref), 1e-30)

    l_ref = ref["angular_momentum"]
    l_cand = cand["angular_momentum"]
    l_norm = _vec_norm(l_ref)
    l_abs_diff = _vec_diff_norm(l_cand, l_ref)
    # Zero-angular-momentum orbits (such as figure-eight) use absolute |dL| instead of dividing by ~0.
    l_is_zero = l_norm < 1e-9
    dl = l_abs_diff if l_is_zero else (l_abs_diff / l_norm)

    ok = (
        math.isfinite(max_dr)
        and math.isfinite(max_dv)
        and math.isfinite(de)
        and math.isfinite(dl)
        and max_dr <= tol["max_dr"]
        and max_dv <= tol["max_dv"]
        and de <= tol["dE_over_E"]
        and dl <= tol["dL_over_L"]
    )

    particle_diffs = []
    for i in range(pos_r.shape[0]):
        particle_diffs.append(
            {
                "index": i,
                "dr": float(dr_vec[i]),
                "dv": float(dv_vec[i]),
                "ref_pos": pos_r[i].tolist(),
                "cand_pos": pos_c[i].tolist(),
                "ref_vel": vel_r[i].tolist(),
                "cand_vel": vel_c[i].tolist(),
            }
        )

    report = {
        "max_dr": max_dr,
        "max_dv": max_dv,
        "dE_over_E": de,
        "dL_over_L": dl,
        "dL_is_abs": l_is_zero,
        "tolerances": tol,
        "particle_diffs": particle_diffs,
    }
    return ok, report


def _find_rust_binary(repo_root: Path) -> Optional[Path]:
    candidates = [
        repo_root / "rust_core" / "target" / "debug" / "rubble_bench_core.exe",
        repo_root / "rust_core" / "target" / "debug" / "rubble_bench_core",
        repo_root / "rust_core" / "target" / "release" / "rubble_bench_core.exe",
        repo_root / "rust_core" / "target" / "release" / "rubble_bench_core",
    ]
    for path in candidates:
        if path.is_file():
            return path
    return None


def _run_rust_snapshot(
    rust_bin: Path,
    fixture: str,
    precision: str,
    steps: int,
    dt: float,
    eps: float,
    seed: int,
    out_path: Path,
) -> Dict[str, Any]:
    cmd = [
        str(rust_bin),
        "--fixture", fixture,
        "--precision", precision,
        "--steps", str(steps),
        "--dt", repr(dt),
        "--eps", repr(eps),
        "--seed", str(seed),
        "--emit-snapshot", str(out_path),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Rust binary failed (rc={proc.returncode}): {proc.stderr.strip() or proc.stdout.strip()}"
        )
    return load_snapshot(out_path)


def _dump_parity_fail(
    runs_dir: Path,
    name: str,
    ref: Dict[str, Any],
    cand: Dict[str, Any],
    report: Dict[str, Any],
) -> Path:
    runs_dir.mkdir(parents=True, exist_ok=True)
    out = runs_dir / f"parity_fail_{name}.json"
    payload = {
        "check_name": name,
        "summary": {
            "max_dr": report["max_dr"],
            "max_dv": report["max_dv"],
            "dE_over_E": report["dE_over_E"],
            "dL_over_L": report["dL_over_L"],
            "dL_is_abs": report["dL_is_abs"],
            "tolerances": report["tolerances"],
        },
        "particle_diffs": report["particle_diffs"],
        "reference_snapshot": ref,
        "candidate_snapshot": cand,
    }
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    return out


def _print_result(status: str, label: str, detail: str) -> None:
    print(f"[{status:4s}] {label:<30s} | {detail}")


def _fmt_metrics(report: Dict[str, Any]) -> str:
    l_label = "|dL|" if report.get("dL_is_abs") else "dL/L"
    return (
        f"max_dr={report['max_dr']:.2e}, "
        f"max_dv={report['max_dv']:.2e}, "
        f"dE/E={report['dE_over_E']:.2e}, "
        f"{l_label}={report['dL_over_L']:.2e}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description="rubble-bench Phase 1 cross-language parity harness")
    parser.add_argument(
        "--fixture",
        choices=list(FIXTURE_ORDER) + ["all"],
        default="all",
        help="Run one fixture or all four (default: all)",
    )
    parser.add_argument(
        "--no-dump-on-fail",
        action="store_true",
        help="Disable writing runs/parity_fail_<name>.json on failure",
    )
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    runs_dir = repo_root / "runs"
    dump_on_fail = not args.no_dump_on_fail
    rust_bin = _find_rust_binary(repo_root)

    fixtures = list(FIXTURE_ORDER) if args.fixture == "all" else [args.fixture]

    t0 = time.perf_counter()
    print("rubble-bench v0.8.1 - Phase 5d Cross-Language Parity Harness")
    print("=" * 98)
    n_pass = n_fail = n_skip = 0

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)

        for fx in fixtures:
            cfg = DEFAULT_FIXTURE_CONFIGS[fx]
            steps = int(cfg["steps"])
            dt = float(cfg["dt"])
            eps = float(cfg["eps"])
            seed = int(cfg["seed"])

            st0_64 = build_fixture(fx, precision="fp64", seed=seed, dt=dt, eps=eps)
            st0_32 = build_fixture(fx, precision="fp32", seed=seed, dt=dt, eps=eps)

            py64 = state_to_snapshot_dict(run_velocity_verlet(st0_64, steps=steps, dt_step=dt, softening_eps=eps))
            py32 = state_to_snapshot_dict(run_velocity_verlet(st0_32, steps=steps, dt_step=dt, softening_eps=eps))

            # 1. Python fp64 vs Python fp32
            label = f"{fx}:py64_vs_py32"
            ok, rep = _compare_snapshots(py64, py32, TOLERANCES["py64_vs_py32"])
            _print_result("PASS" if ok else "FAIL", label, _fmt_metrics(rep))
            if ok:
                n_pass += 1
            else:
                n_fail += 1
                if dump_on_fail:
                    p = _dump_parity_fail(runs_dir, f"{fx}_py64_vs_py32", py64, py32, rep)
                    print(f"       -> saved parity diff to {p}")

            # 2. Rust fp64 vs Python fp64
            label_r64 = f"{fx}:rust64_vs_py64"
            if rust_bin is None:
                _print_result("SKIP", label_r64, "rust binary not built (run `cargo build` in rust_core/)")
                n_skip += 1
            else:
                r64_path = tmp_dir / f"{fx}_rust_fp64.json"
                r64 = _run_rust_snapshot(rust_bin, fx, "fp64", steps, dt, eps, seed, r64_path)
                ok, rep = _compare_snapshots(py64, r64, TOLERANCES["rust64_vs_py64"])
                _print_result("PASS" if ok else "FAIL", label_r64, _fmt_metrics(rep))
                if ok:
                    n_pass += 1
                else:
                    n_fail += 1
                    if dump_on_fail:
                        p = _dump_parity_fail(runs_dir, f"{fx}_rust64_vs_py64", py64, r64, rep)
                        print(f"       -> saved parity diff to {p}")

            # 3. Rust fp32 vs Python fp32
            label_r32 = f"{fx}:rust32_vs_py32"
            if rust_bin is None:
                _print_result("SKIP", label_r32, "rust binary not built (run `cargo build` in rust_core/)")
                n_skip += 1
            else:
                r32_path = tmp_dir / f"{fx}_rust_fp32.json"
                r32 = _run_rust_snapshot(rust_bin, fx, "fp32", steps, dt, eps, seed, r32_path)
                ok, rep = _compare_snapshots(py32, r32, TOLERANCES["rust32_vs_py32"])
                _print_result("PASS" if ok else "FAIL", label_r32, _fmt_metrics(rep))
                if ok:
                    n_pass += 1
                else:
                    n_fail += 1
                    if dump_on_fail:
                        p = _dump_parity_fail(runs_dir, f"{fx}_rust32_vs_py32", py32, r32, rep)
                        print(f"       -> saved parity diff to {p}")

            # 4. REBOUND IAS15 vs Python fp64
            label_rb = f"{fx}:rebound_vs_py64"
            if not HAS_REBOUND:
                _print_result("SKIP", label_rb, "rebound not installed (run in math_lab\\.venv for IAS15)")
                n_skip += 1
            else:
                rb_state = run_rebound_ias15(st0_64, steps=steps, dt_step=dt, softening_eps=eps)
                assert rb_state is not None
                rb_snap = state_to_snapshot_dict(rb_state)
                ok, rep = _compare_snapshots(rb_snap, py64, TOLERANCES["rebound_vs_py64"])
                _print_result("PASS" if ok else "FAIL", label_rb, f"IAS15 {REBOUND_VERSION} | {_fmt_metrics(rep)}")
                if ok:
                    n_pass += 1
                else:
                    n_fail += 1
                    if dump_on_fail:
                        p = _dump_parity_fail(runs_dir, f"{fx}_rebound_vs_py64", rb_snap, py64, rep)
                        print(f"       -> saved parity diff to {p}")

    elapsed = time.perf_counter() - t0
    print("=" * 98)
    print(f"Summary: {n_pass} PASS, {n_fail} FAIL, {n_skip} SKIP  ({elapsed:.2f}s)")
    if n_fail == 0:
        print("Phase 5d parity check PASSED (all runnable checks within tolerance).")
        return 0
    print("Phase 5d parity check FAILED.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
