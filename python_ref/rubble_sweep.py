"""Two-cluster rubble-pile collision sweep driver for rubble-bench Phase 3 (v0.4.0).

Writes immutable structured output to `runs/rubble_sweeps/<sweep_id>/`:
  - results.csv
  - manifest.json
  - report.md

Usage:
    python -m python_ref.rubble_sweep --mode quick
    python -m python_ref.rubble_sweep --mode full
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
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

from . import __version__
from .contact import (
    ContactParams,
    build_rubble_pair,
    classify_collision_outcome,
    run_ssdem_verlet,
    total_mechanical_energy,
)
from .integrators import compute_conserved

CSV_COLUMNS = (
    "sweep_id",
    "seed",
    "v_imp",
    "impact_b",
    "e_n",
    "k_n",
    "c_adh",
    "dt",
    "steps",
    "outcome",
    "m_lr_frac",
    "m_slr_frac",
    "n_fragments",
    "n_contacts_peak",
    "e_diss",
    "energy_balance_rel",
    "dP",
    "dL",
    "elapsed_ms",
)

HARDWARE_BUDGET = {
    "ram_cap_gb": 6.0,
    "nvme_active_data_cap_gb": 35.0,
    "system_ram_gb": 16.0,
    "gpu_vram_gb": 8.0,
    "gpu_note": "RTX 4060 reserved for Phase 4+",
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _vec_diff_norm(a: List[float], b: List[float]) -> float:
    return math.sqrt(sum((float(x) - float(y)) ** 2 for x, y in zip(a, b)))


def _get_git_commit(repo_root: Path) -> Optional[str]:
    try:
        proc = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0 and proc.stdout.strip():
            return proc.stdout.strip()
    except Exception:
        pass
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description="rubble-bench Phase 3 two-cluster collision sweep")
    parser.add_argument("--mode", choices=["quick", "full"], default="quick")
    parser.add_argument("--sweep-id", default=None)
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    if args.mode == "quick":
        v_imp_values = [0.4, 1.0, 2.2]
        b_values = [0.0, 0.45]
        e_n_values = [0.5]
        seeds = [1337]
        steps = 600
        dt = 0.0025
        k_n = 200.0
        c_adh = 0.05
    else:
        v_imp_values = [0.25, 0.6, 1.0, 1.6, 2.5]
        b_values = [0.0, 0.25, 0.5, 0.75]
        e_n_values = [0.3, 0.6, 0.9]
        seeds = [1337, 2026]
        steps = 900
        dt = 0.002
        k_n = 250.0
        c_adh = 0.05

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    sweep_id = args.sweep_id or f"rubble_{args.mode}_{stamp}"
    out_dir = repo_root / "runs" / "rubble_sweeps" / sweep_id
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"rubble-bench v{__version__} - Phase 3 Rubble-Pile Collision Sweep ({args.mode})")
    print(f"Sweep ID: {sweep_id}")
    print("=" * 94)

    t_start = time.perf_counter()
    rows: List[Dict[str, Any]] = []
    outcome_counts: Dict[str, int] = {}

    for seed in seeds:
        for e_n in e_n_values:
            params = ContactParams(k_n=k_n, e_n=e_n, c_adh=c_adh, use_gravity=True)
            for v_imp in v_imp_values:
                for b in b_values:
                    st0 = build_rubble_pair(
                        seed=seed, v_imp=v_imp, impact_b=b, n_per_cluster=12, particle_radius=0.12, dt=dt, eps=0.04
                    )
                    _, p0, l0 = compute_conserved(st0)
                    e0 = total_mechanical_energy(st0, e_spring=0.0, use_gravity=True)

                    t0 = time.perf_counter()
                    res = run_ssdem_verlet(st0, steps=steps, dt_step=dt, softening_eps=0.04, params=params)
                    elapsed_ms = (time.perf_counter() - t0) * 1000.0

                    _, p1, l1 = compute_conserved(res.state)
                    e1_mech = total_mechanical_energy(res.state, e_spring=res.e_spring_final, use_gravity=True)
                    e_bal = abs((e1_mech + res.e_diss) - e0) / max(abs(e0), 1e-30)
                    dp = _vec_diff_norm(p1, p0)
                    dl = _vec_diff_norm(l1, l0)
                    cls = classify_collision_outcome(res.state)

                    outcome = str(cls["outcome"])
                    outcome_counts[outcome] = outcome_counts.get(outcome, 0) + 1

                    row = {
                        "sweep_id": sweep_id,
                        "seed": seed,
                        "v_imp": v_imp,
                        "impact_b": b,
                        "e_n": e_n,
                        "k_n": k_n,
                        "c_adh": c_adh,
                        "dt": dt,
                        "steps": steps,
                        "outcome": outcome,
                        "m_lr_frac": float(cls["m_lr_frac"]),
                        "m_slr_frac": float(cls["m_slr_frac"]),
                        "n_fragments": int(cls["n_fragments"]),
                        "n_contacts_peak": res.n_contacts_peak,
                        "e_diss": res.e_diss,
                        "energy_balance_rel": e_bal,
                        "dP": dp,
                        "dL": dl,
                        "elapsed_ms": elapsed_ms,
                    }
                    rows.append(row)
                    print(
                        f"[{outcome:<23s}] s={seed} v={v_imp:.2f} b={b:.2f} e_n={e_n:.2f} | "
                        f"M_lr={row['m_lr_frac']:.2f} M_slr={row['m_slr_frac']:.2f} frags={row['n_fragments']:2d} "
                        f"contacts_pk={row['n_contacts_peak']:2d} E_diss={row['e_diss']:.2e} dP={dp:.1e}"
                    )

    csv_path = out_dir / "results.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(CSV_COLUMNS))
        writer.writeheader()
        for r in rows:
            writer.writerow(
                {
                    **{k: r[k] for k in CSV_COLUMNS},
                    "m_lr_frac": f"{r['m_lr_frac']:.6f}",
                    "m_slr_frac": f"{r['m_slr_frac']:.6f}",
                    "e_diss": f"{r['e_diss']:.12e}",
                    "energy_balance_rel": f"{r['energy_balance_rel']:.12e}",
                    "dP": f"{r['dP']:.12e}",
                    "dL": f"{r['dL']:.12e}",
                    "elapsed_ms": f"{r['elapsed_ms']:.2f}",
                }
            )

    csv_sha = _sha256_file(csv_path)
    total_sec = time.perf_counter() - t_start

    report_lines = [
        f"# rubble-bench Phase 3 Rubble-Pile Collision Report — `{sweep_id}`",
        "",
        f"- **Mode:** `{args.mode}` (`{len(rows)}` runs in `{total_sec:.2f}s`)",
        f"- **Outcome counts:** `{outcome_counts}`",
        "",
        "| Seed | `v_imp` | `b` | `e_n` | Outcome | `M_lr/M` | `M_slr/M` | Frags | Peak Contacts | `E_diss` | `|dP|` |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in rows:
        report_lines.append(
            f"| {r['seed']} | {r['v_imp']:.2f} | {r['impact_b']:.2f} | {r['e_n']:.2f} | {r['outcome']} "
            f"| {r['m_lr_frac']:.2f} | {r['m_slr_frac']:.2f} | {r['n_fragments']} | {r['n_contacts_peak']} "
            f"| {r['e_diss']:.2e} | {r['dP']:.1e} |"
        )
    (out_dir / "report.md").write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    manifest = {
        "schema_version": "1.0",
        "rubble_bench_version": __version__,
        "sweep_id": sweep_id,
        "mode": args.mode,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(total_sec, 4),
        "git_commit": _get_git_commit(repo_root),
        "versions": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": str(np.__version__),
        },
        "parameters": {
            "v_imp_values": v_imp_values,
            "b_values": b_values,
            "e_n_values": e_n_values,
            "seeds": seeds,
            "steps": steps,
            "dt": dt,
            "k_n": k_n,
            "c_adh": c_adh,
        },
        "outcome_counts": outcome_counts,
        "row_count": len(rows),
        "results_csv_sha256": csv_sha,
        "hardware_budget": HARDWARE_BUDGET,
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")

    print("=" * 94)
    print(f"Wrote {len(rows)} rows in {total_sec:.2f}s -> {out_dir}")
    print(f"  results.csv   (sha256={csv_sha[:12]}...)")
    print(f"  outcome_counts: {outcome_counts}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
