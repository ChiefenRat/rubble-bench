"""Systematic convergence & softening sweep driver for rubble-bench Phase 2 (v0.3.0).

Writes immutable, structured benchmark datasets to `runs/sweeps/<sweep_id>/`:
  - results.csv   (tidy tabular dataset ready for analysis, plotting, or Zenodo)
  - manifest.json (versions, git commit, seeds, CLI args, SHA-256 of results.csv, guardrails)
  - report.md     (human-readable summary tables + preliminary convergence notes)

Usage:
    python -m python_ref.sweep --mode quick
    python -m python_ref.sweep --mode full
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from . import __version__
from .fixtures import build_fixture
from .integrators import compute_conserved, run_velocity_verlet
from .rebound_ref import HAS_REBOUND, REBOUND_VERSION, run_rebound_ias15
from .snapshot import load_snapshot, state_to_snapshot_dict

FIXTURE_ORDER = ("kepler_e0", "kepler_e05", "fig8", "plummer16")

CSV_COLUMNS = (
    "sweep_id",
    "sweep_type",
    "fixture",
    "engine",
    "precision",
    "seed",
    "dt",
    "steps",
    "time_code",
    "softening_eps",
    "dE_over_E",
    "dL_over_L",
    "dL_is_abs",
    "max_dr_vs_ref",
    "max_dr_vs_ias15",
    "virial_q0",
    "virial_q1",
    "virial_drift",
    "elapsed_ms",
)

HARDWARE_BUDGET = {
    "ram_cap_gb": 6.0,
    "nvme_active_data_cap_gb": 35.0,
    "system_ram_gb": 16.0,
    "gpu_vram_gb": 8.0,
    "gpu_note": "RTX 4060 reserved for Phase 3+",
}


def _find_rust_binary(repo_root: Path) -> Tuple[Optional[Path], Optional[str]]:
    """Prefer release binary, then debug binary."""
    candidates = [
        (repo_root / "rust_core" / "target" / "release" / "rubble_bench_core.exe", "release"),
        (repo_root / "rust_core" / "target" / "release" / "rubble_bench_core", "release"),
        (repo_root / "rust_core" / "target" / "debug" / "rubble_bench_core.exe", "debug"),
        (repo_root / "rust_core" / "target" / "debug" / "rubble_bench_core", "debug"),
    ]
    for path, profile in candidates:
        if path.is_file():
            return path, profile
    return None, None


def _get_git_commit(repo_root: Path) -> Optional[str]:
    try:
        proc = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0:
            val = proc.stdout.strip()
            return val if val else None
    except Exception:
        pass
    return None


def _get_rustc_version() -> Optional[str]:
    try:
        proc = subprocess.run(
            ["rustc", "--version"],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0:
            return proc.stdout.strip()
    except Exception:
        pass
    return None


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _vec_norm(v: List[float]) -> float:
    return math.sqrt(sum(float(x) * float(x) for x in v))


def _vec_diff_norm(a: List[float], b: List[float]) -> float:
    return math.sqrt(sum((float(x) - float(y)) ** 2 for x, y in zip(a, b)))


def _virial_ratio(energy: Dict[str, float]) -> float:
    pe = abs(float(energy["potential"]))
    if pe < 1e-30:
        return 0.0
    return (2.0 * float(energy["kinetic"])) / pe


def _max_dr(a_pos: List[List[float]], b_pos: List[List[float]]) -> float:
    pa = np.asarray(a_pos, dtype=np.float64)
    pb = np.asarray(b_pos, dtype=np.float64)
    return float(np.max(np.linalg.norm(pa - pb, axis=1)))


def _run_rust_snapshot(
    rust_bin: Path,
    fixture: str,
    precision: str,
    steps: int,
    dt: float,
    eps: float,
    seed: int,
    out_path: Path,
) -> Tuple[Dict[str, Any], float]:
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
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    if proc.returncode != 0:
        raise RuntimeError(
            f"Rust binary failed (rc={proc.returncode}): {proc.stderr.strip() or proc.stdout.strip()}"
        )
    return load_snapshot(out_path), elapsed_ms


def _run_python_snapshot(
    fixture: str,
    precision: str,
    steps: int,
    dt: float,
    eps: float,
    seed: int,
) -> Tuple[Dict[str, Any], float]:
    st0 = build_fixture(fixture, precision=precision, seed=seed, dt=dt, eps=eps)
    t0 = time.perf_counter()
    st1 = run_velocity_verlet(st0, steps=steps, dt_step=dt, softening_eps=eps)
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    return state_to_snapshot_dict(st1), elapsed_ms


def _conserved_metrics(snap0: Dict[str, Any], snap1: Dict[str, Any]) -> Tuple[float, float, bool, float, float, float]:
    e0 = float(snap0["energy"]["total"])
    e1 = float(snap1["energy"]["total"])
    de = abs(e1 - e0) / max(abs(e0), 1e-30)

    l0 = snap0["angular_momentum"]
    l1 = snap1["angular_momentum"]
    l_norm = _vec_norm(l0)
    l_abs_diff = _vec_diff_norm(l1, l0)
    l_is_zero = l_norm < 1e-9
    dl = l_abs_diff if l_is_zero else (l_abs_diff / l_norm)

    q0 = _virial_ratio(snap0["energy"])
    q1 = _virial_ratio(snap1["energy"])
    return de, dl, l_is_zero, q0, q1, abs(q1 - q0)


def _format_float_csv(val: Optional[float]) -> str:
    if val is None or not math.isfinite(val):
        return ""
    return f"{val:.12e}"


def _write_report_md(
    out_path: Path,
    sweep_id: str,
    mode: str,
    engine_label: str,
    rebound_used: bool,
    rows: List[Dict[str, Any]],
) -> None:
    lines: List[str] = [
        f"# rubble-bench Phase 2 Sweep Report — `{sweep_id}`",
        "",
        f"- **Mode:** `{mode}`",
        f"- **Engine:** `{engine_label}`",
        f"- **REBOUND IAS15:** `{'yes (' + str(REBOUND_VERSION) + ')' if rebound_used else 'skipped (not installed)'}`",
        f"- **Total rows:** `{len(rows)}`",
        "",
        "## Timestep (`dt`) Convergence Summary (seed = first seed)",
        "",
        "| Fixture | Precision | `dt` | `steps` | `dE/E` | `max_dr_vs_ref` | `max_dr_vs_ias15` | `elapsed_ms` |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]

    dt_rows = [r for r in rows if r["sweep_type"] == "dt_sweep"]
    first_seed = dt_rows[0]["seed"] if dt_rows else None
    for r in dt_rows:
        if r["seed"] != first_seed:
            continue
        ias = f"{r['max_dr_vs_ias15']:.2e}" if r["max_dr_vs_ias15"] is not None else "n/a"
        lines.append(
            f"| {r['fixture']} | {r['precision']} | {r['dt']:.4g} | {r['steps']} "
            f"| {r['dE_over_E']:.2e} | {r['max_dr_vs_ref']:.2e} | {ias} | {r['elapsed_ms']:.2f} |"
        )

    lines.extend(
        [
            "",
            "## Softening (`eps`) Sweep on `plummer16`",
            "",
            "| Precision | Seed | `eps` | `dE/E` | `dL/L` | `max_dr_vs_eps0` | `virial_drift` | `elapsed_ms` |",
            "| --- | --- | --- | --- | --- | --- | --- | --- |",
        ]
    )
    for r in rows:
        if r["sweep_type"] != "eps_sweep":
            continue
        lines.append(
            f"| {r['precision']} | {r['seed']} | {r['softening_eps']:.3g} "
            f"| {r['dE_over_E']:.2e} | {r['dL_over_L']:.2e} | {r['max_dr_vs_ref']:.2e} "
            f"| {r['virial_drift']:.2e} | {r['elapsed_ms']:.2f} |"
        )

    lines.extend(
        [
            "",
            "Run `python -m python_ref.analyze runs/sweeps/" + sweep_id + "` to compute empirical convergence orders `p` and verify the Phase 2 exit gate.",
            "",
        ]
    )
    out_path.write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="rubble-bench Phase 2 convergence & softening sweep driver")
    parser.add_argument(
        "--mode",
        choices=["quick", "full"],
        default="quick",
        help="quick (~seconds) or full (deeper multi-seed sweep, still lightweight)",
    )
    parser.add_argument(
        "--sweep-id",
        default=None,
        help="Optional custom sweep directory name under runs/sweeps/",
    )
    parser.add_argument(
        "--force-python",
        action="store_true",
        help="Force Python engine even if Rust binary is built",
    )
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    rust_bin, rust_profile = (None, None) if args.force_python else _find_rust_binary(repo_root)
    if rust_bin is not None:
        engine_label = f"rust_{rust_profile}"
    else:
        engine_label = "python_ref"

    if args.mode == "quick":
        dt_values = [0.02, 0.01, 0.005, 0.0025, 0.00125]
        t_target = 1.6
        seeds = [1337]
        eps_values = [0.0, 0.01, 0.05, 0.1, 0.25]
        eps_dt = 0.005
        eps_steps = 200
    else:
        dt_values = [0.02, 0.01, 0.005, 0.0025, 0.00125, 0.000625]
        t_target = 3.2
        seeds = [1337, 2026, 4242]
        eps_values = [0.0, 0.01, 0.05, 0.1, 0.25]
        eps_dt = 0.0025
        eps_steps = 600

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    sweep_id = args.sweep_id or f"phase2_{args.mode}_{stamp}"
    out_dir = repo_root / "runs" / "sweeps" / sweep_id
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"rubble-bench v{__version__} - Phase 2 Sweep Driver ({args.mode})")
    print(f"Sweep ID : {sweep_id}")
    print(f"Engine   : {engine_label}" + ("" if rust_bin else " (Rust binary not built; falling back cleanly to Python)"))
    print(f"REBOUND  : {'IAS15 ' + str(REBOUND_VERSION) if HAS_REBOUND else 'not installed (using high-res fp64 ref)'}")
    print("=" * 88)

    t_start = time.perf_counter()
    rows: List[Dict[str, Any]] = []

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)

        # 1. Timestep (dt) convergence sweep across all 4 fixtures
        for fx in FIXTURE_ORDER:
            fx_seeds = seeds if fx == "plummer16" else [0]
            default_eps = 0.05 if fx == "plummer16" else 0.0

            for seed in fx_seeds:
                # High-resolution fp64 Velocity-Verlet reference at dt_ref = min(dt)/4
                dt_ref = dt_values[-1] / 4.0
                steps_ref = int(round(t_target / dt_ref))
                if rust_bin is not None:
                    ref_snap, _ = _run_rust_snapshot(
                        rust_bin, fx, "fp64", steps_ref, dt_ref, default_eps, seed, tmp_dir / "ref.json"
                    )
                else:
                    ref_snap, _ = _run_python_snapshot(fx, "fp64", steps_ref, dt_ref, default_eps, seed)

                ias_snap: Optional[Dict[str, Any]] = None
                if HAS_REBOUND:
                    st0_rb = build_fixture(fx, precision="fp64", seed=seed, dt=dt_ref, eps=default_eps)
                    rb_state = run_rebound_ias15(st0_rb, steps=steps_ref, dt_step=dt_ref, softening_eps=default_eps)
                    if rb_state is not None:
                        ias_snap = state_to_snapshot_dict(rb_state)

                for prec in ("fp64", "fp32"):
                    for dt_val in dt_values:
                        steps = int(round(t_target / dt_val))
                        st0 = build_fixture(fx, precision=prec, seed=seed, dt=dt_val, eps=default_eps)
                        snap0 = state_to_snapshot_dict(st0)

                        if rust_bin is not None:
                            snap1, elapsed_ms = _run_rust_snapshot(
                                rust_bin, fx, prec, steps, dt_val, default_eps, seed, tmp_dir / "cand.json"
                            )
                        else:
                            snap1, elapsed_ms = _run_python_snapshot(fx, prec, steps, dt_val, default_eps, seed)

                        de, dl, l_is_zero, q0, q1, vdrift = _conserved_metrics(snap0, snap1)
                        dr_ref = _max_dr(snap1["positions"], ref_snap["positions"])
                        dr_ias = _max_dr(snap1["positions"], ias_snap["positions"]) if ias_snap is not None else None

                        rows.append(
                            {
                                "sweep_id": sweep_id,
                                "sweep_type": "dt_sweep",
                                "fixture": fx,
                                "engine": engine_label,
                                "precision": prec,
                                "seed": seed,
                                "dt": dt_val,
                                "steps": steps,
                                "time_code": float(snap1["time_code"]),
                                "softening_eps": default_eps,
                                "dE_over_E": de,
                                "dL_over_L": dl,
                                "dL_is_abs": l_is_zero,
                                "max_dr_vs_ref": dr_ref,
                                "max_dr_vs_ias15": dr_ias,
                                "virial_q0": q0,
                                "virial_q1": q1,
                                "virial_drift": vdrift,
                                "elapsed_ms": elapsed_ms,
                            }
                        )
            print(f"[DONE] dt_sweep   | {fx:<10s} | {len(fx_seeds)} seed(s) x 2 precisions x {len(dt_values)} dt values")

        # 2. Softening (eps) sweep on plummer16
        for seed in seeds:
            for prec in ("fp64", "fp32"):
                # Reference for eps sweep = eps=0.0 at same seed/precision
                if rust_bin is not None:
                    eps0_snap, _ = _run_rust_snapshot(
                        rust_bin, "plummer16", prec, eps_steps, eps_dt, 0.0, seed, tmp_dir / "eps0.json"
                    )
                else:
                    eps0_snap, _ = _run_python_snapshot("plummer16", prec, eps_steps, eps_dt, 0.0, seed)

                for eps_val in eps_values:
                    st0 = build_fixture("plummer16", precision=prec, seed=seed, dt=eps_dt, eps=eps_val)
                    snap0 = state_to_snapshot_dict(st0)

                    if rust_bin is not None:
                        snap1, elapsed_ms = _run_rust_snapshot(
                            rust_bin, "plummer16", prec, eps_steps, eps_dt, eps_val, seed, tmp_dir / "eps_cand.json"
                        )
                    else:
                        snap1, elapsed_ms = _run_python_snapshot("plummer16", prec, eps_steps, eps_dt, eps_val, seed)

                    de, dl, l_is_zero, q0, q1, vdrift = _conserved_metrics(snap0, snap1)
                    dr_eps0 = _max_dr(snap1["positions"], eps0_snap["positions"])

                    rows.append(
                        {
                            "sweep_id": sweep_id,
                            "sweep_type": "eps_sweep",
                            "fixture": "plummer16",
                            "engine": engine_label,
                            "precision": prec,
                            "seed": seed,
                            "dt": eps_dt,
                            "steps": eps_steps,
                            "time_code": float(snap1["time_code"]),
                            "softening_eps": eps_val,
                            "dE_over_E": de,
                            "dL_over_L": dl,
                            "dL_is_abs": l_is_zero,
                            "max_dr_vs_ref": dr_eps0,
                            "max_dr_vs_ias15": None,
                            "virial_q0": q0,
                            "virial_q1": q1,
                            "virial_drift": vdrift,
                            "elapsed_ms": elapsed_ms,
                        }
                    )
        print(f"[DONE] eps_sweep  | plummer16  | {len(seeds)} seed(s) x 2 precisions x {len(eps_values)} eps values")

    # Write results.csv
    csv_path = out_dir / "results.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(CSV_COLUMNS))
        writer.writeheader()
        for r in rows:
            out_row = {
                "sweep_id": r["sweep_id"],
                "sweep_type": r["sweep_type"],
                "fixture": r["fixture"],
                "engine": r["engine"],
                "precision": r["precision"],
                "seed": str(r["seed"]),
                "dt": _format_float_csv(r["dt"]),
                "steps": str(r["steps"]),
                "time_code": _format_float_csv(r["time_code"]),
                "softening_eps": _format_float_csv(r["softening_eps"]),
                "dE_over_E": _format_float_csv(r["dE_over_E"]),
                "dL_over_L": _format_float_csv(r["dL_over_L"]),
                "dL_is_abs": "true" if r["dL_is_abs"] else "false",
                "max_dr_vs_ref": _format_float_csv(r["max_dr_vs_ref"]),
                "max_dr_vs_ias15": _format_float_csv(r["max_dr_vs_ias15"]),
                "virial_q0": _format_float_csv(r["virial_q0"]),
                "virial_q1": _format_float_csv(r["virial_q1"]),
                "virial_drift": _format_float_csv(r["virial_drift"]),
                "elapsed_ms": f"{r['elapsed_ms']:.4f}",
            }
            writer.writerow(out_row)

    csv_sha256 = _sha256_file(csv_path)

    # Write report.md
    report_path = out_dir / "report.md"
    _write_report_md(report_path, sweep_id, args.mode, engine_label, HAS_REBOUND, rows)

    total_sec = time.perf_counter() - t_start

    # Write manifest.json
    manifest = {
        "schema_version": "1.0",
        "rubble_bench_version": __version__,
        "sweep_id": sweep_id,
        "mode": args.mode,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(total_sec, 4),
        "git_commit": _get_git_commit(repo_root),
        "engine": engine_label,
        "rust_binary": str(rust_bin) if rust_bin else None,
        "versions": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": str(np.__version__),
            "rebound": str(REBOUND_VERSION) if HAS_REBOUND else None,
            "rustc": _get_rustc_version(),
        },
        "cli_args": {
            "mode": args.mode,
            "force_python": args.force_python,
            "sweep_id": args.sweep_id,
        },
        "parameters": {
            "dt_values": dt_values,
            "t_target": t_target,
            "seeds": seeds,
            "eps_values": eps_values,
            "eps_dt": eps_dt,
            "eps_steps": eps_steps,
        },
        "row_count": len(rows),
        "results_csv_sha256": csv_sha256,
        "hardware_budget": HARDWARE_BUDGET,
    }
    manifest_path = out_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")

    print("=" * 88)
    print(f"Wrote {len(rows)} rows in {total_sec:.2f}s -> {out_dir}")
    print(f"  results.csv   (sha256={csv_sha256[:12]}...)")
    print(f"  manifest.json")
    print(f"  report.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
