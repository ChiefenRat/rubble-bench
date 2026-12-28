"""Cross-N resolution convergence SVG plotter for rubble-bench Phase 5d (v0.8.1).

Zero external dependencies (pure Python stdlib). Reads any convergence sweep
`results.csv` and writes:
  - `plot_convergence.svg`     : M_lr / M_tot vs v_imp / v_esc overlaid for N=24, 48, 96
  - `convergence_summary.json` : interpolated v*/v_esc per (N, friction) with seed uncertainty
"""

from __future__ import annotations

import argparse
import csv
import html
import json
import math
import statistics
from pathlib import Path
from typing import Dict, List, Optional, Tuple

N_COLORS = {
    24: "#38bdf8",
    48: "#f59e0b",
    96: "#a855f7",
}
FALLBACK_COLORS = ["#22c55e", "#ef4444", "#06b6d4", "#ec4899"]


def _interp_vstar(xs: List[float], ys: List[float], thresh: float = 0.5) -> Optional[float]:
    for i in range(len(xs) - 1):
        y0, y1 = ys[i], ys[i + 1]
        if y0 >= thresh >= y1 and y0 != y1:
            t = (y0 - thresh) / (y0 - y1)
            return xs[i] + t * (xs[i + 1] - xs[i])
    return None


def _color_for_n(n_tot: int, idx: int) -> str:
    return N_COLORS.get(n_tot, FALLBACK_COLORS[idx % len(FALLBACK_COLORS)])


def main() -> int:
    parser = argparse.ArgumentParser(description="Plot cross-N rubble-pile convergence (pure stdlib SVG)")
    parser.add_argument("sweep_dir", help="Path to runs/rubble_sweeps/<sweep_id>")
    args = parser.parse_args()

    sweep_dir = Path(args.sweep_dir)
    csv_path = sweep_dir / "results.csv"
    if not csv_path.is_file():
        print(f"error: {csv_path} not found")
        return 1

    with csv_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        print("error: results.csv is empty")
        return 1

    n_totals = sorted({int(r.get("n_total", 2 * int(r["n_per_pile"]))) for r in rows})
    frictions = sorted({(float(r["mu_s"]), float(r["mu_r"])) for r in rows})
    seeds = sorted({int(r["seed"]) for r in rows})
    b_vals = sorted({float(r["impact_b"]) for r in rows})
    scale_pile = rows[0].get("scale_pile", "unknown")

    # Group by (mu_s, mu_r, n_total, round(v/v_esc, 2)) -> list of (seed, m_lr_frac)
    grouped: Dict[Tuple[float, float, int, float], List[Tuple[int, float]]] = {}
    for r in rows:
        n_tot = int(r.get("n_total", 2 * int(r["n_per_pile"])))
        mu_s = float(r["mu_s"])
        mu_r = float(r["mu_r"])
        v_ratio = round(float(r["v_imp_over_vesc"]), 2)
        seed = int(r["seed"])
        mlr = float(r["m_lr_frac"])
        grouped.setdefault((mu_s, mu_r, n_tot, v_ratio), []).append((seed, mlr))

    all_vr = sorted({k[3] for k in grouped})
    x_min = min(all_vr)
    x_max = max(all_vr)
    if x_max == x_min:
        x_max = x_min + 0.5

    # Compute summary table
    summary_table: List[Dict[str, object]] = []
    for (mu_s, mu_r) in frictions:
        for n_tot in n_totals:
            vrs = sorted({k[3] for k in grouped if k[0] == mu_s and k[1] == mu_r and k[2] == n_tot})
            means = [statistics.fmean(m for _, m in grouped[(mu_s, mu_r, n_tot, v)]) for v in vrs]
            vstar_mean_curve = _interp_vstar(vrs, means, 0.5)

            per_seed: List[Dict[str, object]] = []
            for s in seeds:
                svrs, svals = [], []
                for v in vrs:
                    hits = [m for sd, m in grouped[(mu_s, mu_r, n_tot, v)] if sd == s]
                    if hits:
                        svrs.append(v)
                        svals.append(statistics.fmean(hits))
                sv = _interp_vstar(svrs, svals, 0.5)
                if sv is not None:
                    per_seed.append({"seed": s, "v_star_over_vesc": sv})

            vals = [float(d["v_star_over_vesc"]) for d in per_seed]
            summary_table.append(
                {
                    "n_total": n_tot,
                    "mu_s": mu_s,
                    "mu_r": mu_r,
                    "v_star_over_vesc_mean_curve": vstar_mean_curve,
                    "v_star_over_vesc_seed_mean": statistics.fmean(vals) if vals else None,
                    "v_star_over_vesc_seed_std": statistics.stdev(vals) if len(vals) >= 2 else (0.0 if len(vals) == 1 else None),
                    "v_star_per_seed": per_seed,
                    "mlr_min": min(means) if means else None,
                    "mlr_max": max(means) if means else None,
                }
            )

    summary = {
        "source_csv": "results.csv",
        "row_count": len(rows),
        "n_totals": n_totals,
        "scale_pile": scale_pile,
        "impact_b": b_vals,
        "seeds": seeds,
        "v_over_vesc_values": all_vr,
        "convergence_table": summary_table,
        "plot": "plot_convergence.svg",
    }
    (sweep_dir / "convergence_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Build side-by-side SVG
    n_panels = len(frictions)
    pw = 340
    ph = 270
    gap = 48
    ml = 62
    mr = 135
    mt = 68
    mb = 56
    width = ml + n_panels * pw + (n_panels - 1) * gap + mr
    height = mt + ph + mb

    def map_x(px0: float, vr: float) -> float:
        return px0 + (vr - x_min) / (x_max - x_min) * pw

    def map_y(yval: float) -> float:
        return mt + ph - yval * ph

    elems: List[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" font-family="system-ui, -apple-system, Segoe UI, sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#0f172a"/>',
        f'<text x="{width / 2:.1f}" y="26" fill="#f8fafc" font-size="16" font-weight="700" text-anchor="middle">'
        f'Cross-N Convergence: M_lr / M_tot vs. v_imp / v_esc (scale={html.escape(scale_pile)})</text>',
        f'<text x="{width / 2:.1f}" y="44" fill="#94a3b8" font-size="11" text-anchor="middle">'
        f'b={b_vals[0]:.2f}  |  N={n_totals}  |  seeds={len(seeds)}</text>',
    ]

    for p_idx, (mu_s, mu_r) in enumerate(frictions):
        px0 = ml + p_idx * (pw + gap)
        title = f"mu_s={mu_s:.2f}, mu_r={mu_r:.2f}"
        elems.append(f'<rect x="{px0}" y="{mt}" width="{pw}" height="{ph}" fill="#1e293b" stroke="#334155" stroke-width="1"/>')
        elems.append(f'<text x="{px0 + pw / 2:.1f}" y="{mt - 10}" fill="#e2e8f0" font-size="12.5" font-weight="600" text-anchor="middle">{html.escape(title)}</text>')

        # Horizontal gridlines
        for yt in (0.0, 0.25, 0.5, 0.75, 1.0):
            yy = map_y(yt)
            stroke = "#eab308" if yt == 0.5 else "#334155"
            dash = ' stroke-dasharray="5,4"' if yt == 0.5 else ' stroke-dasharray="2,3"'
            sw = "1.4" if yt == 0.5 else "0.8"
            elems.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0 + pw}" y2="{yy:.1f}" stroke="{stroke}" stroke-width="{sw}"{dash}/>')
            if p_idx == 0:
                elems.append(f'<text x="{px0 - 8}" y="{yy + 4:.1f}" fill="#cbd5e1" font-size="11" text-anchor="end">{yt:.2f}</text>')

        # Vertical gridlines & x-ticks
        for vr in all_vr:
            xx = map_x(px0, vr)
            elems.append(f'<line x1="{xx:.1f}" y1="{mt}" x2="{xx:.1f}" y2="{mt + ph}" stroke="#334155" stroke-width="0.6" stroke-dasharray="2,3"/>')
            elems.append(f'<text x="{xx:.1f}" y="{mt + ph + 16}" fill="#cbd5e1" font-size="10.5" text-anchor="middle">{vr:.2f}</text>')

        elems.append(f'<text x="{px0 + pw / 2:.1f}" y="{mt + ph + 38}" fill="#cbd5e1" font-size="11.5" text-anchor="middle">v_imp / v_esc</text>')

        # Curves per N
        for n_idx, n_tot in enumerate(n_totals):
            col = _color_for_n(n_tot, n_idx)
            vrs = sorted({k[3] for k in grouped if k[0] == mu_s and k[1] == mu_r and k[2] == n_tot})
            if not vrs:
                continue
            pts_mean: List[Tuple[float, float]] = []
            pts_upper: List[Tuple[float, float]] = []
            pts_lower: List[Tuple[float, float]] = []
            has_band = False
            for vr in vrs:
                ms = [m for _, m in grouped[(mu_s, mu_r, n_tot, vr)]]
                mu = statistics.fmean(ms)
                sd = statistics.stdev(ms) if len(ms) >= 2 else 0.0
                if sd > 0.0:
                    has_band = True
                xx = map_x(px0, vr)
                pts_mean.append((xx, map_y(mu)))
                pts_upper.append((xx, map_y(min(1.0, mu + sd))))
                pts_lower.append((xx, map_y(max(0.0, mu - sd))))

            if has_band and len(pts_upper) >= 2:
                poly = " ".join(f"{x:.1f},{y:.1f}" for x, y in (pts_upper + list(reversed(pts_lower))))
                elems.append(f'<polygon points="{poly}" fill="{col}" fill-opacity="0.16" stroke="none"/>')

            for (xm, _), (_, yu), (_, yl) in zip(pts_mean, pts_upper, pts_lower):
                if abs(yl - yu) > 0.5:
                    elems.append(f'<line x1="{xm:.1f}" y1="{yu:.1f}" x2="{xm:.1f}" y2="{yl:.1f}" stroke="{col}" stroke-width="1.0" stroke-opacity="0.7"/>')

            d_path = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_mean)
            elems.append(f'<polyline points="{d_path}" fill="none" stroke="{col}" stroke-width="2.2"/>')
            for x, y in pts_mean:
                elems.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{col}" stroke="#0f172a" stroke-width="0.9"/>')

    # Y-axis label
    elems.append(
        f'<text x="18" y="{mt + ph / 2:.1f}" fill="#cbd5e1" font-size="12" text-anchor="middle" '
        f'transform="rotate(-90 18 {mt + ph / 2:.1f})">M_lr / M_tot</text>'
    )

    # Right-margin legend
    lx = ml + n_panels * pw + (n_panels - 1) * gap + 18
    ly = mt + 14
    for n_idx, n_tot in enumerate(n_totals):
        col = _color_for_n(n_tot, n_idx)
        elems.append(f'<line x1="{lx}" y1="{ly}" x2="{lx + 24}" y2="{ly}" stroke="{col}" stroke-width="2.5"/>')
        elems.append(f'<circle cx="{lx + 12}" cy="{ly}" r="3.4" fill="{col}"/>')
        elems.append(f'<text x="{lx + 32}" y="{ly + 4}" fill="#e2e8f0" font-size="11.5">N = {n_tot}</text>')
        ly += 24
    # Threshold legend entry
    ly += 10
    elems.append(f'<line x1="{lx}" y1="{ly}" x2="{lx + 24}" y2="{ly}" stroke="#eab308" stroke-width="1.5" stroke-dasharray="5,4"/>')
    elems.append(f'<text x="{lx + 32}" y="{ly + 4}" fill="#fde047" font-size="11">M_lr/M = 0.5</text>')
    elems.append(f'<text x="{lx + 32}" y="{ly + 18}" fill="#94a3b8" font-size="10">(v*/v_esc)</text>')

    elems.append("</svg>")
    out_svg = sweep_dir / "plot_convergence.svg"
    out_svg.write_text("\n".join(elems) + "\n", encoding="utf-8")

    # Console report
    print("rubble-bench Phase 5d - Cross-N Convergence Analysis")
    print(f"Source: {csv_path}  (scale={scale_pile}, seeds={seeds})")
    print("=" * 94)
    for row in summary_table:
        v_mc = row["v_star_over_vesc_mean_curve"]
        v_sm = row["v_star_over_vesc_seed_mean"]
        v_ss = row["v_star_over_vesc_seed_std"]
        n_s = len(row["v_star_per_seed"])  # type: ignore[arg-type]
        if v_sm is not None:
            v_str = f"v*/v_esc = {v_sm:.3f} +/- {v_ss:.3f} (n={n_s}, curve={v_mc:.3f})" if v_mc is not None else f"v*/v_esc = {v_sm:.3f} +/- {v_ss:.3f} (n={n_s})"
        else:
            v_str = "v*/v_esc = not crossed"
        print(
            f"N={row['n_total']:<2d}  mu=({row['mu_s']:.2f}, {row['mu_r']:.2f})  |  {v_str:<46s}  "
            f"(M_lr {row['mlr_min']:.2f}..{row['mlr_max']:.2f})"
        )
    print("=" * 94)
    print(f"Wrote convergence_summary.json, plot_convergence.svg -> {sweep_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
