"""Two-cluster rubble-pile collision sweep driver for rubble-bench Phase 5d (v0.8.1).

Supports:
  - --mode quick             : Fast frictionless vs. frictional check (8 rows)
  - --mode full              : Multi-seed granular grid (96 rows)
  - --mode boundary-quick    : Fast disruption-boundary smoke check (16 rows)
  - --mode boundary          : Full phase-boundary sweep v_imp=1.5..5.0 x b=0..0.70 (128 rows)
  - --mode oblique-quick     : Fast b=0.50 multi-seed smoke check (16 rows)
  - --mode oblique-check     : Focused high-res b=0.50 test, v=2.0..4.0 x 5 seeds (80 rows)
  - --mode convergence-quick : Fast N=24,48 cross-N convergence check at matched v/v_esc (16 rows)
  - --mode convergence       : Cross-N convergence sweep N=24,48,96 at v/v_esc=0.8..2.2 (144 rows)

CLI scaling & normalization options:
  - --n-per-pile <N>                         (default: 12 -> N=24 total; ignored in convergence modes)
  - --scale-pile none|volume|shell-area      (default: shell-area for convergence*, none for legacy)
  - --v-unit code|vesc                       (default: vesc for convergence*, code for legacy)
  - --seeds 1337,2026,42,7,99                (comma-separated override)
  - --engine python_ref_ssdem_fp64|rust_release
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
from .contact import (
    ContactParams,
    build_rubble_pair,
    classify_collision_outcome,
    pile_geometry_metrics,
    run_ssdem_verlet,
    scaled_contact_params,
    scaled_particle_radius,
    specific_impact_energy,
    total_angular_momentum_with_spin,
    total_mechanical_energy,
)
from .integrators import compute_conserved
from .snapshot import load_snapshot, snapshot_dict_to_state

CSV_COLUMNS = (
    "sweep_id",
    "engine",
    "n_per_pile",
    "n_total",
    "scale_pile",
    "particle_radius",
    "seed",
    "v_imp",
    "r_pile",
    "v_esc",
    "v_imp_over_vesc",
    "q_r",
    "impact_b",
    "e_n",
    "k_n",
    "k_n_eff",
    "c_adh",
    "c_adh_eff",
    "mu_s",
    "mu_r",
    "init_overlaps",
    "e_spring0",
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


def _find_rust_release_binary(repo_root: Path) -> Optional[Path]:
    for cand in (
        repo_root / "rust_core" / "target" / "release" / "rubble_bench_core.exe",
        repo_root / "rust_core" / "target" / "release" / "rubble_bench_core",
    ):
        if cand.is_file():
            return cand
    return None


def _select_dt_and_steps(v_imp: float, base_dt: float, t_end: float) -> Tuple[float, int]:
    """Anti-tunneling guard: tighten dt to 0.0015 whenever v_imp >= 3.0."""
    use_dt = min(base_dt, 0.0015) if v_imp >= 3.0 else base_dt
    steps = max(1, int(round(t_end / use_dt)))
    return use_dt, steps


def _parse_seeds(raw: Optional[str], default: List[int]) -> List[int]:
    if raw is None or raw.strip() == "":
        return default
    return [int(part.strip()) for part in raw.split(",") if part.strip()]


def _run_case_rust(
    rust_bin: Path,
    tmp_dir: Path,
    n_per_pile: int,
    particle_radius: float,
    seed: int,
    v_imp: float,
    b: float,
    e_n: float,
    k_n_eff: float,
    c_adh_eff: float,
    mu_s: float,
    mu_r: float,
    dt_use: float,
    steps_use: int,
) -> Dict[str, Any]:
    snap_path = tmp_dir / "rust_final.json"
    cmd = [
        str(rust_bin),
        "--fixture", "rubble_pair",
        "--n-per-pile", str(n_per_pile),
        "--particle-radius", repr(particle_radius),
        "--seed", str(seed),
        "--v-imp", repr(v_imp),
        "--impact-b", repr(b),
        "--e-n", repr(e_n),
        "--k-n", repr(k_n_eff),
        "--c-adh", repr(c_adh_eff),
        "--mu-s", repr(mu_s),
        "--mu-r", repr(mu_r),
        "--dt", repr(dt_use),
        "--eps", "0.04",
        "--steps", str(steps_use),
        "--emit-snapshot", str(snap_path),
    ]
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    if proc.returncode != 0:
        raise RuntimeError(
            f"Rust rubble_pair failed (rc={proc.returncode}): {proc.stderr.strip() or proc.stdout.strip()}"
        )
    summary = json.loads(proc.stdout.strip())
    final_state = snapshot_dict_to_state(load_snapshot(snap_path))
    cls = classify_collision_outcome(final_state)
    return {
        "r_pile": float(summary["r_pile"]),
        "v_esc": float(summary["v_esc"]),
        "v_imp_over_vesc": float(summary["v_imp_over_vesc"]),
        "q_r": float(summary["q_r"]),
        "init_overlaps": int(summary["init_overlaps"]),
        "e_spring0": float(summary["e_spring0"]),
        "outcome": str(cls["outcome"]),
        "m_lr_frac": float(cls["m_lr_frac"]),
        "m_slr_frac": float(cls["m_slr_frac"]),
        "n_fragments": int(cls["n_fragments"]),
        "n_contacts_peak": int(summary["n_contacts_peak"]),
        "e_diss": float(summary["e_diss"]),
        "spin_energy_final": float(summary["e_spin"]),
        "max_omega": float(summary["max_omega"]),
        "energy_balance_rel": float(summary["energy_balance_rel"]),
        "dP": float(summary["dP"]),
        "dL_tot": float(summary["dL_tot"]),
        "elapsed_ms": elapsed_ms,
    }


def _run_case_python(
    n_per_pile: int,
    particle_radius: float,
    seed: int,
    v_imp: float,
    b: float,
    e_n: float,
    k_n_eff: float,
    c_adh_eff: float,
    mu_s: float,
    mu_r: float,
    dt_use: float,
    steps_use: int,
) -> Dict[str, Any]:
    params = ContactParams(
        k_n=k_n_eff,
        e_n=e_n,
        c_adh=c_adh_eff,
        mu_s=mu_s,
        mu_r=mu_r,
        use_gravity=True,
    )
    st0 = build_rubble_pair(
        seed=seed,
        v_imp=v_imp,
        impact_b=b,
        n_per_cluster=n_per_pile,
        particle_radius=particle_radius,
        dt=dt_use,
        eps=0.04,
    )
    geom = pile_geometry_metrics(st0, n_per_pile, k_n=k_n_eff)
    r_pile = 0.5 * (float(geom["r_pile1"]) + float(geom["r_pile2"]))
    v_esc = float(geom["v_esc"])
    q_r = specific_impact_energy(v_imp, float(geom["m_pile1"]), float(geom["m_pile2"]))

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
    return {
        "r_pile": r_pile,
        "v_esc": v_esc,
        "v_imp_over_vesc": v_imp / max(v_esc, 1e-12),
        "q_r": q_r,
        "init_overlaps": int(geom["init_overlaps"]),
        "e_spring0": float(geom["e_spring0"]),
        "outcome": str(cls["outcome"]),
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


def main() -> int:
    parser = argparse.ArgumentParser(description="rubble-bench Phase 5d two-cluster collision sweep")
    parser.add_argument(
        "--mode",
        choices=[
            "quick",
            "full",
            "boundary-quick",
            "boundary",
            "oblique-quick",
            "oblique-check",
            "convergence-quick",
            "convergence",
        ],
        default="quick",
    )
    parser.add_argument("--n-per-pile", type=int, default=12, help="Particles per rubble pile (default: 12 -> N=24)")
    parser.add_argument(
        "--scale-pile",
        choices=["none", "volume", "shell-area"],
        default=None,
        help="Resolution scaling for r_p, k_n, and c_adh (default: shell-area for convergence*, none otherwise)",
    )
    parser.add_argument(
        "--v-unit",
        choices=["code", "vesc"],
        default=None,
        help="Velocity units (default: vesc for convergence*, code otherwise)",
    )
    parser.add_argument("--seeds", type=str, default=None, help="Comma-separated seed list (e.g. 1337,2026,42,7,99)")
    parser.add_argument(
        "--engine",
        choices=["python_ref_ssdem_fp64", "rust_release"],
        default="python_ref_ssdem_fp64",
        help="Simulation backend (default: python_ref_ssdem_fp64)",
    )
    parser.add_argument("--sweep-id", default=None)
    parser.add_argument("--mu-s", type=float, default=None, help="Override sliding friction coefficient")
    parser.add_argument("--mu-r", type=float, default=None, help="Override rolling resistance coefficient")
    args = parser.parse_args()

    if args.n_per_pile < 1:
        print("error: --n-per-pile must be >= 1")
        return 1

    repo_root = Path(__file__).resolve().parent.parent
    override_friction = (
        [(args.mu_s, 0.0 if args.mu_r is None else args.mu_r)]
        if args.mu_s is not None
        else None
    )

    is_conv = args.mode in ("convergence", "convergence-quick")
    scale_pile = args.scale_pile if args.scale_pile is not None else ("shell-area" if is_conv else "none")
    v_unit = args.v_unit if args.v_unit is not None else ("vesc" if is_conv else "code")

    if args.mode == "quick":
        n_per_pile_list = [args.n_per_pile]
        v_list = [0.6, 1.4]
        b_values = [0.0, 0.45]
        e_n_values = [0.5]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        default_seeds = [1337]
        base_dt, t_end, k_n, c_adh = 0.0025, 1.5, 200.0, 0.05
    elif args.mode == "full":
        n_per_pile_list = [args.n_per_pile]
        v_list = [0.4, 0.9, 1.5, 2.2]
        b_values = [0.0, 0.25, 0.5]
        e_n_values = [0.4, 0.7]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        default_seeds = [1337, 2026]
        base_dt, t_end, k_n, c_adh = 0.002, 1.6, 250.0, 0.05
    elif args.mode == "boundary-quick":
        n_per_pile_list = [args.n_per_pile]
        v_list = [1.5, 2.5, 3.5, 5.0]
        b_values = [0.0, 0.50]
        e_n_values = [0.5]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        default_seeds = [1337]
        base_dt, t_end, k_n, c_adh = 0.0025, 1.5, 200.0, 0.05
    elif args.mode == "boundary":
        n_per_pile_list = [args.n_per_pile]
        v_list = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0]
        b_values = [0.0, 0.25, 0.50, 0.70]
        e_n_values = [0.5]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        default_seeds = [1337, 2026]
        base_dt, t_end, k_n, c_adh = 0.0025, 1.5, 200.0, 0.05
    elif args.mode == "oblique-quick":
        n_per_pile_list = [args.n_per_pile]
        v_list = [2.0, 2.5, 3.0, 3.5]
        b_values = [0.50]
        e_n_values = [0.5]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        default_seeds = [1337, 2026]
        base_dt, t_end, k_n, c_adh = 0.0025, 1.5, 200.0, 0.05
    elif args.mode == "oblique-check":
        n_per_pile_list = [args.n_per_pile]
        v_list = [2.0, 2.25, 2.5, 2.75, 3.0, 3.25, 3.5, 4.0]
        b_values = [0.50]
        e_n_values = [0.5]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        default_seeds = [1337, 2026, 42, 7, 99]
        base_dt, t_end, k_n, c_adh = 0.0025, 1.5, 200.0, 0.05
    elif args.mode == "convergence-quick":
        n_per_pile_list = [12, 24]
        v_list = [1.0, 1.4, 1.8, 2.2]
        b_values = [0.50]
        e_n_values = [0.5]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        default_seeds = [1337]
        base_dt, t_end, k_n, c_adh = 0.0025, 1.5, 200.0, 0.05
    else:  # convergence
        n_per_pile_list = [12, 24, 48]
        v_list = [0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2]
        b_values = [0.50]
        e_n_values = [0.5]
        friction_pairs = override_friction or [(0.0, 0.0), (0.5, 0.05)]
        default_seeds = [1337, 2026, 42]
        base_dt, t_end, k_n, c_adh = 0.0025, 1.5, 200.0, 0.05

    seeds = _parse_seeds(args.seeds, default_seeds)
    rust_bin: Optional[Path] = None
    engine = args.engine
    if engine == "rust_release":
        rust_bin = _find_rust_release_binary(repo_root)
        if rust_bin is None:
            print("warning: rust release binary not found; falling back to python_ref_ssdem_fp64")
            engine = "python_ref_ssdem_fp64"

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    if args.sweep_id:
        sweep_id = args.sweep_id
    elif is_conv:
        sweep_id = f"rubble_{args.mode.replace('-', '_')}_{scale_pile}_{stamp}"
    else:
        sweep_id = f"rubble_{args.mode.replace('-', '_')}_n{2 * args.n_per_pile}_{stamp}"
    out_dir = repo_root / "runs" / "rubble_sweeps" / sweep_id
    out_dir.mkdir(parents=True, exist_ok=True)

    n_totals = [2 * np_val for np_val in n_per_pile_list]
    print(f"rubble-bench v{__version__} - Phase 5d Rubble-Pile Sweep ({args.mode})")
    print(f"Sweep ID : {sweep_id}")
    print(f"Engine   : {engine} | N={n_totals} | scale={scale_pile} | v_unit={v_unit} | seeds={seeds}")
    print("=" * 124)

    t_start = time.perf_counter()
    rows: List[Dict[str, Any]] = []
    outcome_counts: Dict[str, int] = {}

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        for n_per_pile in n_per_pile_list:
            r_p = scaled_particle_radius(n_per_pile, base_radius=0.12, scale_pile=scale_pile)
            k_n_eff, c_adh_eff = scaled_contact_params(k_n, c_adh, n_per_pile, scale_pile=scale_pile)
            for seed in seeds:
                # Compute exact v_esc for this (n_per_pile, seed, scale_pile) geometry
                probe = build_rubble_pair(
                    seed=seed,
                    v_imp=0.0,
                    impact_b=b_values[0],
                    n_per_cluster=n_per_pile,
                    particle_radius=r_p,
                    dt=base_dt,
                    eps=0.04,
                )
                probe_geom = pile_geometry_metrics(probe, n_per_pile, k_n=k_n_eff)
                v_esc_ref = float(probe_geom["v_esc"])

                for (mu_s, mu_r) in friction_pairs:
                    for e_n in e_n_values:
                        for v_val in v_list:
                            v_imp = v_val * v_esc_ref if v_unit == "vesc" else v_val
                            dt_use, steps_use = _select_dt_and_steps(v_imp, base_dt, t_end)
                            for b in b_values:
                                if engine == "rust_release" and rust_bin is not None:
                                    res = _run_case_rust(
                                        rust_bin, tmp_dir, n_per_pile, r_p, seed, v_imp, b, e_n,
                                        k_n_eff, c_adh_eff, mu_s, mu_r, dt_use, steps_use,
                                    )
                                else:
                                    res = _run_case_python(
                                        n_per_pile, r_p, seed, v_imp, b, e_n,
                                        k_n_eff, c_adh_eff, mu_s, mu_r, dt_use, steps_use,
                                    )

                                outcome = res["outcome"]
                                outcome_counts[outcome] = outcome_counts.get(outcome, 0) + 1
                                row = {
                                    "sweep_id": sweep_id,
                                    "engine": engine,
                                    "n_per_pile": n_per_pile,
                                    "n_total": 2 * n_per_pile,
                                    "scale_pile": scale_pile,
                                    "particle_radius": r_p,
                                    "seed": seed,
                                    "v_imp": v_imp,
                                    "impact_b": b,
                                    "e_n": e_n,
                                    "k_n": k_n,
                                    "k_n_eff": k_n_eff,
                                    "c_adh": c_adh,
                                    "c_adh_eff": c_adh_eff,
                                    "mu_s": mu_s,
                                    "mu_r": mu_r,
                                    "dt": dt_use,
                                    "steps": steps_use,
                                    **res,
                                }
                                rows.append(row)
                                print(
                                    f"[{outcome:<23s}] N={2*n_per_pile:<2d} s={seed:<4d} v/ve={row['v_imp_over_vesc']:.2f} "
                                    f"b={b:.2f} mu=({mu_s:.2f},{mu_r:.2f}) ov0={row['init_overlaps']:<2d} | "
                                    f"M_lr={row['m_lr_frac']:.2f} Q_R={row['q_r']:.2f} dL_tot={row['dL_tot']:.1e}"
                                )

    csv_path = out_dir / "results.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(CSV_COLUMNS))
        writer.writeheader()
        for r in rows:
            writer.writerow(
                {
                    **{k: r[k] for k in CSV_COLUMNS},
                    "particle_radius": f"{r['particle_radius']:.6f}",
                    "v_imp": f"{r['v_imp']:.6f}",
                    "r_pile": f"{r['r_pile']:.6f}",
                    "v_esc": f"{r['v_esc']:.6f}",
                    "v_imp_over_vesc": f"{r['v_imp_over_vesc']:.6f}",
                    "q_r": f"{r['q_r']:.6f}",
                    "k_n_eff": f"{r['k_n_eff']:.6f}",
                    "c_adh_eff": f"{r['c_adh_eff']:.6f}",
                    "e_spring0": f"{r['e_spring0']:.6e}",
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
        f"# rubble-bench Phase 5d Rubble-Pile Report — `{sweep_id}`",
        "",
        f"- **Mode:** `{args.mode}` (`{len(rows)}` runs in `{total_sec:.2f}s`)",
        f"- **Engine:** `{engine}` | **N:** `{n_totals}` | **Scale:** `{scale_pile}` | **v_unit:** `{v_unit}`",
        f"- **Seeds:** `{seeds}`",
        f"- **Outcome counts:** `{outcome_counts}`",
        "",
        "| N | Seed | `v/v_esc` | `v_imp` | `Q_R` | `r_p` | `ov0` | Outcome | `M_lr/M` | Frags | `dL_tot` |",
        "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in rows:
        report_lines.append(
            f"| {r['n_total']} | {r['seed']} | {r['v_imp_over_vesc']:.2f} | {r['v_imp']:.2f} | {r['q_r']:.2f} "
            f"| {r['particle_radius']:.4f} | {r['init_overlaps']} | {r['outcome']} "
            f"| {r['m_lr_frac']:.2f} | {r['n_fragments']} | {r['dL_tot']:.1e} |"
        )
    (out_dir / "report.md").write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    manifest = {
        "schema_version": "1.0",
        "rubble_bench_version": __version__,
        "sweep_id": sweep_id,
        "mode": args.mode,
        "engine": engine,
        "n_per_pile_list": n_per_pile_list,
        "scale_pile": scale_pile,
        "v_unit": v_unit,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(total_sec, 4),
        "git_commit": _get_git_commit(repo_root),
        "versions": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": str(np.__version__),
        },
        "parameters": {
            "v_list": v_list,
            "v_unit": v_unit,
            "b_values": b_values,
            "e_n_values": e_n_values,
            "friction_pairs": friction_pairs,
            "seeds": seeds,
            "base_dt": base_dt,
            "anti_tunnel_dt": 0.0015,
            "anti_tunnel_v_threshold": 3.0,
            "t_end": t_end,
            "k_n_base": k_n,
            "c_adh_base": c_adh,
        },
        "outcome_counts": outcome_counts,
        "row_count": len(rows),
        "results_csv_sha256": csv_sha,
        "hardware_budget": HARDWARE_BUDGET,
    }
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")

    print("=" * 124)
    print(f"Wrote {len(rows)} rows in {total_sec:.2f}s -> {out_dir}")
    print(f"  results.csv   (sha256={csv_sha[:12]}...)")
    print(f"  outcome_counts: {outcome_counts}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
