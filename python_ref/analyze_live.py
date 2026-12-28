"""Zero-dependency analyzer for rubble-bench live recordings (`runs/live_*`).

Usage:
    python -m python_ref.analyze_live [runs_dir]

Handles both:
  - v2.0.1 recordings (orbital `angular_momentum` only)
  - v2.1.0 recordings (`omegas`, `angular_momentum_spin`, `angular_momentum_total`, `e_diss`)

Prints a summary table and writes `<runs_dir>/live_report.csv`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional


def _vec_norm_diff(a: List[float], b: List[float]) -> float:
    return math.sqrt(sum((float(x) - float(y)) ** 2 for x, y in zip(a, b)))


def _max_omega_from_frame(frame: Dict[str, Any]) -> Optional[float]:
    omegas = frame.get("omegas")
    if not isinstance(omegas, list) or not omegas:
        return None
    best = 0.0
    for w in omegas:
        wn = math.sqrt(float(w[0]) ** 2 + float(w[1]) ** 2 + float(w[2]) ** 2)
        if wn > best:
            best = wn
    return best


def _analyze_recording_dir(rec_dir: Path) -> Optional[Dict[str, Any]]:
    step_files = sorted(rec_dir.glob("step_*.json"))
    if not step_files:
        return None

    meta: Dict[str, Any] = {}
    meta_path = rec_dir / "meta.json"
    if meta_path.is_file():
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
        except Exception:
            meta = {}

    summary: Dict[str, Any] = {}
    sum_path = rec_dir / "summary.json"
    if sum_path.is_file():
        try:
            summary = json.loads(sum_path.read_text(encoding="utf-8"))
        except Exception:
            summary = {}

    first = json.loads(step_files[0].read_text(encoding="utf-8"))
    last = json.loads(step_files[-1].read_text(encoding="utf-8"))

    scenario = str(meta.get("scenario") or summary.get("scenario") or "unknown")
    n_start = len(first.get("masses", []))
    n_end = len(last.get("masses", []))
    t_start = float(first.get("time_code", 0.0))
    t_end = float(last.get("time_code", 0.0))

    e0 = float(first.get("energy", {}).get("total", 0.0))
    e1 = float(last.get("energy", {}).get("total", 0.0))
    e_diss = float(last["e_diss"]) if "e_diss" in last else (float(summary["e_diss"]) if "e_diss" in summary else None)

    p0 = first.get("momentum", [0.0, 0.0, 0.0])
    p1 = last.get("momentum", [0.0, 0.0, 0.0])
    dp = _vec_norm_diff(p1, p0) if n_start == n_end else float(summary.get("dP", _vec_norm_diff(p1, p0)))

    l_orb0 = first.get("angular_momentum", [0.0, 0.0, 0.0])
    l_orb1 = last.get("angular_momentum", [0.0, 0.0, 0.0])
    dl_orb = _vec_norm_diff(l_orb1, l_orb0) if n_start == n_end else float(summary.get("dL_orb", _vec_norm_diff(l_orb1, l_orb0)))

    dl_tot: Optional[float] = None
    if "angular_momentum_total" in first and "angular_momentum_total" in last:
        dl_tot = _vec_norm_diff(last["angular_momentum_total"], first["angular_momentum_total"])
    elif "dL_tot" in summary:
        dl_tot = float(summary["dL_tot"])

    max_w: Optional[float] = None
    if "max_omega" in summary:
        max_w = float(summary["max_omega"])
    else:
        max_w = _max_omega_from_frame(last)

    impactors = summary.get("impactors_spawned")
    if impactors is None and n_end > n_start and (n_end - n_start) % 19 == 0:
        impactors = (n_end - n_start) // 19

    return {
        "folder": rec_dir.name,
        "scenario": scenario,
        "frames": len(step_files),
        "n_start": n_start,
        "n_end": n_end,
        "impactors": "" if impactors is None else int(impactors),
        "t_start": t_start,
        "t_end": t_end,
        "e_start": e0,
        "e_end": e1,
        "e_diss": e_diss,
        "dP": dp,
        "dL_orb": dl_orb,
        "dL_tot": dl_tot,
        "max_omega": max_w,
        "has_spin": "omegas" in last or "angular_momentum_total" in last,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Analyze rubble-bench live recording folders (runs/live_*)")
    parser.add_argument("runs_dir", nargs="?", default="runs", help="Directory containing live_* folders (default: runs)")
    args = parser.parse_args()

    runs_dir = Path(args.runs_dir)
    if not runs_dir.is_dir():
        print(f"error: directory not found: {runs_dir}")
        return 1

    rec_dirs = sorted(p for p in runs_dir.iterdir() if p.is_dir() and p.name.startswith("live_"))
    rows: List[Dict[str, Any]] = []
    for rd in rec_dirs:
        info = _analyze_recording_dir(rd)
        if info is not None:
            rows.append(info)

    if not rows:
        print(f"No live_* recordings with step_*.json found in {runs_dir}")
        return 0

    header = (
        f"{'Folder':<18s} {'Scenario':<17s} {'Fr':>5s} {'N_s->N_e':>10s} {'t_s->t_e':>13s} "
        f"{'E_tot':>10s} {'E_diss':>9s} {'|dP|':>9s} {'|dL_orb|':>9s} {'|dL_tot|':>9s} {'max|w|':>8s}"
    )
    print("rubble-bench v2.1.0 - Live Recording Analyzer")
    print("=" * len(header))
    print(header)
    print("-" * len(header))
    for r in rows:
        n_str = f"{r['n_start']}->{r['n_end']}"
        t_str = f"{r['t_start']:.1f}->{r['t_end']:.1f}"
        ed_str = "n/a" if r["e_diss"] is None else f"{r['e_diss']:.2e}"
        dlt_str = "n/a" if r["dL_tot"] is None else f"{r['dL_tot']:.2e}"
        mw_str = "n/a" if r["max_omega"] is None else f"{r['max_omega']:.2f}"
        print(
            f"{r['folder']:<18s} {r['scenario']:<17s} {r['frames']:>5d} {n_str:>10s} {t_str:>13s} "
            f"{r['e_end']:>10.3f} {ed_str:>9s} {r['dP']:>9.2e} {r['dL_orb']:>9.2e} {dlt_str:>9s} {mw_str:>8s}"
        )
    print("=" * len(header))

    out_csv = runs_dir / "live_report.csv"
    cols = [
        "folder", "scenario", "frames", "n_start", "n_end", "impactors",
        "t_start", "t_end", "e_start", "e_end", "e_diss", "dP", "dL_orb", "dL_tot", "max_omega", "has_spin",
    ]
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({
                **r,
                "t_start": f"{r['t_start']:.6f}",
                "t_end": f"{r['t_end']:.6f}",
                "e_start": f"{r['e_start']:.10e}",
                "e_end": f"{r['e_end']:.10e}",
                "e_diss": "" if r["e_diss"] is None else f"{r['e_diss']:.10e}",
                "dP": f"{r['dP']:.10e}",
                "dL_orb": f"{r['dL_orb']:.10e}",
                "dL_tot": "" if r["dL_tot"] is None else f"{r['dL_tot']:.10e}",
                "max_omega": "" if r["max_omega"] is None else f"{r['max_omega']:.6f}",
            })
    print(f"Wrote {out_csv} ({len(rows)} recording(s)).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
