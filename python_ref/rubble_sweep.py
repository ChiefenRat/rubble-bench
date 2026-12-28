"""Two-cluster rubble-pile collision sweep driver for rubble-bench Phase 5b (v0.7.0).

Supports:
  - --mode quick          : Fast frictionless vs. frictional check (8 rows)
  - --mode full           : Multi-seed granular grid (96 rows)
  - --mode boundary-quick : Fast disruption-boundary smoke check (16 rows, <15s)
  - --mode boundary       : Full phase-boundary sweep v_imp=1.5..5.0 x b=0..0.70 (128 rows)

Includes automatic anti-tunneling `dt` tightening when `v_imp >= 3.0` (`dt = 0.0015`).
Writes immutable structured output to `runs/rubble_sweeps/<sweep_id>/`:
  - results.csv
  - manifest.json
  - report.md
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
    total_angular_momentum_with_spin,
    total_mechanical_energy,
)
from .integrators import compute_conserved

CSV_COLUMNS = (
    "sweep_id",
    "engine",
    "seed",
    "v_imp",
    "impact_b",
    "e_n",
    "k_n",
    "c_adh",
    "mu_s",
    "mu_r",
    "dt",
    "steps",
    "outcome",
    "m_lr_frac",
    "m_slr_frac",
    "n_fragments",
    "n_contacts_peak",
    "e_diss",
    "spin_energy_final",
    "max_omega",
    "energy_balance_rel",
    "dP",
    "dL_tot",
    "elapsed_ms",
)

HARDWARE_BUDGET = {
    "ram_cap_gb": 6.0,
    "nvme_active_data_cap_gb": 35.0,
    "system_ram_gb": 16.0,
    "gpu_vram_gb": 8.0,
    "gpu_note": "RTX 4060 reserved for GPU compute / Godot 4.8 viewer",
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


def _select_dt_and_steps(v_imp: float, base_dt: float, t_end: float) -> tuple[float, int]:
    """Anti-tunneling guard: tighten dt to 0.0015 whenever v_imp >= 3.0."""
    use_dt = min(base_dt, 0.0015) if v_imp >= 3.0 else base_dt
    steps = max(1, int(round(t_end / use_dt)))
    return use_dt, steps


def main() -> int:
    parser = argparse.ArgumentParser(description="rubble-bench Phase 5b two-cluster collision sweep")
    parser.add_argument(
        "--mode",
        choices=["quick", "full", "boundary-quick", "boundary"],
        default="quick",
    )
    parser.add_argument("--sweep-id", default=None)
    parser.add_argument("--mu-s", type=float, default=None, help="Override sliding friction coefficient")
    parser.add_argument("--mu-r", type=float, default=None, help="Override rolling resistance coefficient")
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    override_friction = (
        [(args.mu_s, 0.0 if args.mu_r is None else args.mu_r)]
        if args.mu_s is not None
        else None
    )

    if args.mode == "quick":
        v_imp_values = [0.6, 1.4]
        b_values = [0.0, 0.45]
        e_n_values = [0.5]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        seeds = [1337]
        base_dt = 0.0025
        t_end = 1.5
        k_n = 200.0
        c_adh = 0.05
    elif args.mode == "full":
        v_imp_values = [0.4, 0.9, 1.5, 2.2]
        b_values = [0.0, 0.25, 0.5]
        e_n_values = [0.4, 0.7]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        seeds = [1337, 2026]
        base_dt = 0.002
        t_end = 1.6
        k_n = 250.0
        c_adh = 0.05
    elif args.mode == "boundary-quick":
        v_imp_values = [1.5, 2.5, 3.5, 5.0]
        b_values = [0.0, 0.50]
        e_n_values = [0.5]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        seeds = [1337]
        base_dt = 0.0025
        t_end = 1.5
        k_n = 200.0
        c_adh = 0.05
    else:  # boundary
        v_imp_values = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
        b_values = [0.0, 0.25, 0.50, 0.70]
        e_n_values = [0.5]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        seeds = [1337, 2026]
        base_dt = 0.0025
        t_end = 1.5
        k_n = 200.0
        c_adh = 0.05

    engine = "python_ref_ssdem_fp64"
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    sweep_id = args.sweep_id or f"rubble_{args.mode.replace('-', '_')}_{stamp}"
    out_dir = repo_root / "runs" / "rubble_sweeps" / sweep_id
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"rubble-bench v{__version__} - Phase 5b Rubble-Pile Sweep ({args.mode})")
    print(f"Sweep ID: {sweep_id}")
    print(f"Engine  : {engine} (anti-tunneling guard: dt=0.0015 when v_imp >= 3.0)")
    print("=" * 112)

    t_start = time.perf_counter()
    rows: List[Dict[str, Any]] = []
    outcome_counts: Dict[str, int] = {}

    for seed in seeds:
        for (mu_s, mu_r) in friction_pairs:
            for e_n in e_n_values:
                params = ContactParams(
                    k_n=k_n,
                    e_n=e_n,
                    c_adh=c_adh,
                    mu_s=mu_s,
                    mu_r=mu_r,
                    use_gravity=True,
                )
                for v_imp in v_imp_values:
                    dt_use, steps_use = _select_dt_and_steps(v_imp, base_dt, t_end)
                    for b in b_values:
                        st0 = build_rubble_pair(
                            seed=seed,
                            v_imp=v_imp,
                            impact_b=b,
                            n_per_cluster=12,
                            particle_radius=0.12,
                            dt=dt_use,
                            eps=0.04,
                        )
                        w0 = np.zeros_like(st0.positions, dtype=np.float64)
                        _, p0, _ = compute_conserved(st0)
                        l0_tot = total_angular_momentum_with_spin(st0, w0)
                        e0 = total_mechanical_energy(st0, e_spring=0.0, use_gravity=True, e_spin=0.0)

                        t0 = time.perf_counter()
                        res = run_ssdem_verlet(
                            st0,
                            steps=steps_use,
                            dt_step=dt_use,
                            softening_eps=0.04,
                            params=params,
                            initial_omega=w0,
                        )
                        elapsed_ms = (time.perf_counter() - t0) * 1000.0

                        _, p1, _ = compute_conserved(res.state)
                        l1_tot = total_angular_momentum_with_spin(res.state, res.omega)
                        e1_mech = total_mechanical_energy(
                            res.state,
                            e_spring=res.e_spring_final,
                            use_gravity=True,
                            e_spin=res.e_spin_final,
                        )
                        e_bal = abs((e1_mech + res.e_diss) - e0) / max(abs(e0), 1e-30)
                        dp = _vec_diff_norm(p1, p0)
                        dl_tot = _vec_diff_norm(l1_tot, l0_tot)
                        cls = classify_collision_outcome(res.state)

                        outcome = str(cls["outcome"])
                        outcome_counts[outcome] = outcome_counts.get(outcome, 0) + 1

                        row = {
                            "sweep_id": sweep_id,
                            "engine": engine,
                            "seed": seed,
                            "v_imp": v_imp,
                            "impact_b": b,
                            "e_n": e_n,
                            "k_n": k_n,
                            "c_adh": c_adh,
                            "mu_s": mu_s,
                            "mu_r": mu_r,
                            "dt": dt_use,
                            "steps": steps_use,
                            "outcome": outcome,
                            "m_lr_frac": float(cls["m_lr_frac"]),
                            "m_slr_frac": float(cls["m_slr_frac"]),
                            "n_fragments": int(cls["n_fragments"]),
                            "n_contacts_peak": res.n_contacts_peak,
                            "e_diss": res.e_diss,
                            "spin_energy_final": res.e_spin_final,
                            "max_omega": res.max_omega,
                            "energy_balance_rel": e_bal,
                            "dP": dp,
                            "dL_tot": dl_tot,
                            "elapsed_ms": elapsed_ms,
                        }
                        rows.append(row)
                        print(
                            f"[{outcome:<23s}] s={seed} v={v_imp:.2f} b={b:.2f} mu=({mu_s:.2f},{mu_r:.2f}) dt={dt_use:.4f} | "
                            f"M_lr={row['m_lr_frac']:.2f} M_slr={row['m_slr_frac']:.2f} frags={row['n_fragments']:2d} "
                            f"E_diss={row['e_diss']:.2e} dL_tot={dl_tot:.1e}"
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
                    "spin_energy_final": f"{r['spin_energy_final']:.12e}",
                    "max_omega": f"{r['max_omega']:.8e}",
                    "energy_balance_rel": f"{r['energy_balance_rel']:.12e}",
                    "dP": f"{r['dP']:.12e}",
                    "dL_tot": f"{r['dL_tot']:.12e}",
                    "elapsed_ms": f"{r['elapsed_ms']:.2f}",
                }
            )

    csv_sha = _sha256_file(csv_path)
    total_sec = time.perf_counter() - t_start

    report_lines = [
        f"# rubble-bench Phase 5b Rubble-Pile Report — `{sweep_id}`",
        "",
        f"- **Mode:** `{args.mode}` (`{len(rows)}` runs in `{total_sec:.2f}s`)",
        f"- **Engine:** `{engine}`",
        f"- **Outcome counts:** `{outcome_counts}`",
        "",
        "| `v_imp` | `b` | `mu_s` | `mu_r` | `dt` | Outcome | `M_lr/M` | `M_slr/M` | Frags | `E_diss` | `E_spin` | `dL_tot` |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in rows:
        report_lines.append(
            f"| {r['v_imp']:.2f} | {r['impact_b']:.2f} | {r['mu_s']:.2f} | {r['mu_r']:.2f} | {r['dt']:.4f} | {r['outcome']} "
            f"| {r['m_lr_frac']:.2f} | {r['m_slr_frac']:.2f} | {r['n_fragments']} | {r['e_diss']:.2e} "
            f"| {r['spin_energy_final']:.2e} | {r['dL_tot']:.1e} |"
        )
    (out_dir / "report.md").write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    manifest = {
        "schema_version": "1.0",
        "rubble_bench_version": __version__,
        "sweep_id": sweep_id,
        "mode": args.mode,
        "engine": engine,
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
            "friction_pairs": friction_pairs,
            "seeds": seeds,
            "base_dt": base_dt,
            "anti_tunnel_dt": 0.0015,
            "anti_tunnel_v_threshold": 3.0,
            "t_end": t_end,
            "k_n": k_n,
            "c_adh": c_adh,
        },
        "outcome_counts": outcome_counts,
        "row_count": len(rows),
        "results_csv_sha256": csv_sha,
        "hardware_budget": HARDWARE_BUDGET,
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")

    print("=" * 112)
    print(f"Wrote {len(rows)} rows in {total_sec:.2f}s -> {out_dir}")
    print(f"  results.csv   (sha256={csv_sha[:12]}...)")
    print(f"  outcome_counts: {outcome_counts}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
