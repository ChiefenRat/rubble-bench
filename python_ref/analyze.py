"""Convergence-order analyzer for rubble-bench Phase 2 (v0.3.0).

Reads `results.csv` from any sweep directory (`runs/sweeps/<sweep_id>/`) and computes:
  - Empirical convergence order `p` via log-log OLS regression of error vs. `dt`.
  - Phase 2 exit gate verification: fp64 Velocity-Verlet achieves ~2nd order (1.8 <= p <= 2.2).
  - Exact `dt` where fp32 saturates at its single-precision rounding floor.

Writes `summary.json` next to `results.csv`.

Usage:
    python -m python_ref.analyze runs/sweeps/<sweep_id>
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np


def _log_log_slope(dts: List[float], errs: List[float]) -> Optional[Tuple[float, float]]:
    """Return (slope, r_squared) of log10(err) vs log10(dt), or None if insufficient points."""
    pairs = [(d, e) for d, e in zip(dts, errs) if d > 0.0 and e > 0.0 and math.isfinite(d) and math.isfinite(e)]
    if len(pairs) < 3:
        return None
    x = np.log10(np.array([p[0] for p in pairs], dtype=np.float64))
    y = np.log10(np.array([p[1] for p in pairs], dtype=np.float64))
    mx = float(np.mean(x))
    my = float(np.mean(y))
    ss_xx = float(np.sum((x - mx) ** 2))
    if ss_xx < 1e-30:
        return None
    slope = float(np.sum((x - mx) * (y - my)) / ss_xx)
    intercept = my - slope * mx
    y_hat = slope * x + intercept
    ss_res = float(np.sum((y - y_hat) ** 2))
    ss_tot = float(np.sum((y - my) ** 2))
    r2 = 1.0 - (ss_res / ss_tot) if ss_tot > 1e-30 else 1.0
    return slope, r2


def _detect_fp32_floor(dts: List[float], errs: List[float]) -> Dict[str, Any]:
    """Sort coarse->fine dt and flag where fp32 stops improving (local slope < 0.5 or error rises)."""
    pairs = sorted(zip(dts, errs), key=lambda p: p[0], reverse=True)
    floor_dt: Optional[float] = None
    floor_err: Optional[float] = None
    min_pair = min(pairs, key=lambda p: p[1])

    for i in range(1, len(pairs)):
        dt_prev, err_prev = pairs[i - 1]
        dt_curr, err_curr = pairs[i]
        if err_prev <= 0.0 or err_curr <= 0.0:
            continue
        local_slope = math.log(err_prev / err_curr) / math.log(dt_prev / dt_curr)
        if local_slope < 0.5:
            floor_dt = dt_curr
            floor_err = err_curr
            break

    return {
        "saturated": floor_dt is not None,
        "saturation_dt": floor_dt,
        "saturation_error": floor_err,
        "min_error_dt": min_pair[0],
        "min_error": min_pair[1],
    }


def _load_csv_rows(csv_path: Path) -> List[Dict[str, str]]:
    with csv_path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _parse_opt_float(raw: str) -> Optional[float]:
    if raw is None or raw.strip() == "":
        return None
    val = float(raw)
    return val if math.isfinite(val) else None


def main() -> int:
    parser = argparse.ArgumentParser(description="rubble-bench Phase 2 convergence order analyzer")
    parser.add_argument(
        "target",
        help="Path to sweep directory (containing results.csv) or directly to results.csv",
    )
    parser.add_argument("--min-order", type=float, default=1.8, help="Lower bound for fp64 2nd-order gate (default: 1.8)")
    parser.add_argument("--max-order", type=float, default=2.2, help="Upper bound for fp64 2nd-order gate (default: 2.2)")
    args = parser.parse_args()

    target = Path(args.target)
    csv_path = target / "results.csv" if target.is_dir() else target
    if not csv_path.is_file():
        print(f"error: could not find results.csv at {csv_path}")
        return 1

    out_dir = csv_path.parent
    raw_rows = _load_csv_rows(csv_path)
    dt_rows = [r for r in raw_rows if r.get("sweep_type") == "dt_sweep"]
    if not dt_rows:
        print(f"error: no dt_sweep rows found in {csv_path}")
        return 1

    # Group by (fixture, precision, seed)
    groups: Dict[Tuple[str, str, int], List[Dict[str, Any]]] = {}
    for r in dt_rows:
        key = (r["fixture"], r["precision"], int(r["seed"]))
        groups.setdefault(key, []).append(
            {
                "dt": float(r["dt"]),
                "dE_over_E": float(r["dE_over_E"]),
                "max_dr_vs_ref": _parse_opt_float(r.get("max_dr_vs_ref", "")),
                "max_dr_vs_ias15": _parse_opt_float(r.get("max_dr_vs_ias15", "")),
            }
        )

    print("rubble-bench v0.3.0 - Phase 2 Convergence Order Analysis")
    print(f"Source: {csv_path}")
    print("=" * 94)

    summary_entries: List[Dict[str, Any]] = []
    n_pass = n_fail = 0

    for (fx, prec, seed) in sorted(groups.keys()):
        pts = sorted(groups[(fx, prec, seed)], key=lambda p: p["dt"], reverse=True)
        dts = [p["dt"] for p in pts]
        des = [p["dE_over_E"] for p in pts]
        drs_ref = [p["max_dr_vs_ref"] for p in pts]
        drs_ias = [p["max_dr_vs_ias15"] for p in pts]

        use_ias = all(v is not None for v in drs_ias)
        pos_errs = [float(v) for v in (drs_ias if use_ias else drs_ref) if v is not None]
        pos_label = "max_dr_vs_ias15" if use_ias else "max_dr_vs_ref"

        de_fit = _log_log_slope(dts, des)
        dr_fit = _log_log_slope(dts, pos_errs)

        p_de = de_fit[0] if de_fit else None
        r2_de = de_fit[1] if de_fit else None
        p_dr = dr_fit[0] if dr_fit else None
        r2_dr = dr_fit[1] if dr_fit else None

        floor_info: Optional[Dict[str, Any]] = None
        if prec == "fp32":
            floor_info = _detect_fp32_floor(dts, pos_errs)
            status = "PASS"
            n_pass += 1
            if floor_info["saturated"]:
                detail = (
                    f"p({pos_label})={p_dr:.2f}, fp32 floor at dt={floor_info['saturation_dt']:.4g} "
                    f"(err={floor_info['saturation_error']:.2e})"
                )
            else:
                detail = (
                    f"p({pos_label})={p_dr:.2f}, min_err={floor_info['min_error']:.2e} "
                    f"at dt={floor_info['min_error_dt']:.4g}"
                )
        else:
            ok = p_dr is not None and (args.min_order <= p_dr <= args.max_order)
            status = "PASS" if ok else "FAIL"
            if ok:
                n_pass += 1
            else:
                n_fail += 1
            p_de_str = f"{p_de:.2f}" if p_de is not None else "n/a"
            p_dr_str = f"{p_dr:.2f}" if p_dr is not None else "n/a"
            r2_str = f"{r2_dr:.4f}" if r2_dr is not None else "n/a"
            detail = f"p({pos_label})={p_dr_str} (R2={r2_str}), p(dE/E)={p_de_str} [gate {args.min_order:.1f}-{args.max_order:.1f}]"

        label = f"{fx}:{prec}:s{seed}"
        print(f"[{status:4s}] {label:<24s} | {detail}")

        summary_entries.append(
            {
                "fixture": fx,
                "precision": prec,
                "seed": seed,
                "status": status,
                "position_metric": pos_label,
                "order_pos": p_dr,
                "r2_pos": r2_dr,
                "order_dE": p_de,
                "r2_dE": r2_de,
                "fp32_floor": floor_info,
            }
        )

    print("=" * 94)
    print(f"Summary: {n_pass} PASS, {n_fail} FAIL")

    summary = {
        "source_csv": str(csv_path.name),
        "gate_fp64_order_range": [args.min_order, args.max_order],
        "pass_count": n_pass,
        "fail_count": n_fail,
        "gate_passed": n_fail == 0,
        "results": summary_entries,
    }
    summary_path = out_dir / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"Wrote {summary_path}")

    if n_fail == 0:
        print("Phase 2 convergence gate PASSED.")
        return 0
    print("Phase 2 convergence gate FAILED.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
