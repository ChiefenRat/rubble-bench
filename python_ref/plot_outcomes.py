"""Phase 5b disruption-threshold (v*) analyzer and zero-dependency SVG plot generator.

Reads any `runs/rubble_sweeps/<sweep_id>/results.csv` and writes next to it:
  - boundary_summary.json  (interpolated v* per (b, mu_s, mu_r) and friction shift delta_v*)
  - plot_mlr_vs_v.svg      (M_lr/M_tot vs v_imp curves comparing frictionless vs. frictional)
  - plot_phase_map.svg     (side-by-side 2D (v_imp, b) outcome phase maps)

Uses pure Python stdlib for SVG generation so it always works offline with zero extra packages.

Usage:
    python -m python_ref.plot_outcomes runs/rubble_sweeps/<sweep_id>
"""

from __future__ import annotations

import argparse
import csv
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

OUTCOME_COLORS = {
    "merger": "#2b8a3e",
    "hit_and_run": "#f08c00",
    "partial_disruption": "#e67700",
    "catastrophic_disruption": "#c92a2a",
}

B_COLORS = ["#1971c2", "#2f9e44", "#e8590c", "#7048e8", "#0c8599"]


def _load_rows(csv_path: Path) -> List[Dict[str, str]]:
    with csv_path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _interpolate_v_star(points: List[Tuple[float, float]], threshold: float = 0.5) -> Optional[float]:
    """Linearly interpolate v_imp where M_lr/M_tot crosses `threshold` downward."""
    pts = sorted(points, key=lambda p: p[0])
    for i in range(1, len(pts)):
        v0, m0 = pts[i - 1]
        v1, m1 = pts[i]
        if m0 >= threshold and m1 <= threshold and abs(m1 - m0) > 1e-12:
            frac = (threshold - m0) / (m1 - m0)
            return v0 + frac * (v1 - v0)
    return None


def _write_mlr_svg(
    out_path: Path,
    curve_means: Dict[Tuple[float, float, float], List[Tuple[float, float]]],
    v_vals: List[float],
    b_vals: List[float],
    f_pairs: List[Tuple[float, float]],
) -> None:
    w, h = 760, 440
    pad_l, pad_r, pad_t, pad_b = 70, 210, 48, 56
    pw = w - pad_l - pad_r
    ph = h - pad_t - pad_b

    v_min = min(v_vals)
    v_max = max(v_vals)
    v_span = max(v_max - v_min, 1e-6)

    def sx(v: float) -> float:
        return pad_l + ((v - v_min) / v_span) * pw

    def sy(m: float) -> float:
        return pad_t + (1.0 - max(0.0, min(1.0, m))) * ph

    elems: List[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#0f172a"/>',
        f'<rect x="{pad_l}" y="{pad_t}" width="{pw}" height="{ph}" fill="#1e293b" stroke="#475569" stroke-width="1"/>',
        f'<text x="{pad_l + pw / 2:.1f}" y="28" fill="#f8fafc" font-family="sans-serif" font-size="16" font-weight="bold" text-anchor="middle">Largest Remnant Mass Fraction (M_lr / M_tot) vs. Impact Speed</text>',
        f'<text x="{pad_l + pw / 2:.1f}" y="{h - 16}" fill="#cbd5e1" font-family="sans-serif" font-size="13" text-anchor="middle">Impact Velocity v_imp (code units)</text>',
        f'<text x="20" y="{pad_t + ph / 2:.1f}" fill="#cbd5e1" font-family="sans-serif" font-size="13" text-anchor="middle" transform="rotate(-90 20 {pad_t + ph / 2:.1f})">M_lr / M_tot</text>',
    ]

    # Y grid
    for y_tick in (0.0, 0.25, 0.5, 0.75, 1.0):
        yy = sy(y_tick)
        dash = ' stroke-dasharray="6,4"' if abs(y_tick - 0.5) < 1e-6 else ' stroke-dasharray="2,4"'
        col = "#f59e0b" if abs(y_tick - 0.5) < 1e-6 else "#334155"
        elems.append(f'<line x1="{pad_l}" y1="{yy:.1f}" x2="{pad_l + pw}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.2"{dash}/>')
        elems.append(f'<text x="{pad_l - 8}" y="{yy + 4:.1f}" fill="#cbd5e1" font-family="sans-serif" font-size="11" text-anchor="end">{y_tick:.2f}</text>')
    elems.append(f'<text x="{pad_l + 6}" y="{sy(0.5) - 6:.1f}" fill="#fbbf24" font-family="sans-serif" font-size="11">M_lr/M = 0.5 (v* threshold)</text>')

    # X grid
    for v_tick in v_vals:
        xx = sx(v_tick)
        elems.append(f'<line x1="{xx:.1f}" y1="{pad_t}" x2="{xx:.1f}" y2="{pad_t + ph}" stroke="#334155" stroke-width="1" stroke-dasharray="2,4"/>')
        elems.append(f'<text x="{xx:.1f}" y="{pad_t + ph + 18}" fill="#cbd5e1" font-family="sans-serif" font-size="11" text-anchor="middle">{v_tick:.2f}</text>')

    # Curves
    leg_y = pad_t + 16
    for bi, b in enumerate(b_vals):
        color = B_COLORS[bi % len(B_COLORS)]
        for (mu_s, mu_r) in f_pairs:
            pts = curve_means.get((b, mu_s, mu_r), [])
            if not pts:
                continue
            pts_sorted = sorted(pts, key=lambda p: p[0])
            poly = " ".join(f"{sx(v):.1f},{sy(m):.1f}" for v, m in pts_sorted)
            is_fric = mu_s > 0.0 or mu_r > 0.0
            dash_attr = "" if is_fric else ' stroke-dasharray="6,4"'
            elems.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.4"{dash_attr} points="{poly}"/>')
            for v, m in pts_sorted:
                elems.append(f'<circle cx="{sx(v):.1f}" cy="{sy(m):.1f}" r="3.5" fill="{color}" stroke="#0f172a" stroke-width="1"/>')

            label = f"b={b:.2f} mu=({mu_s:.2f},{mu_r:.2f})"
            lx = pad_l + pw + 16
            elems.append(f'<line x1="{lx}" y1="{leg_y - 4}" x2="{lx + 24}" y2="{leg_y - 4}" stroke="{color}" stroke-width="2.4"{dash_attr}/>')
            elems.append(f'<text x="{lx + 30}" y="{leg_y}" fill="#e2e8f0" font-family="sans-serif" font-size="11">{html.escape(label)}</text>')
            leg_y += 20

    elems.append("</svg>\n")
    out_path.write_text("\n".join(elems), encoding="utf-8")


def _write_phase_map_svg(
    out_path: Path,
    grid_outcomes: Dict[Tuple[float, float, float, float], str],
    v_vals: List[float],
    b_vals: List[float],
    f_pairs: List[Tuple[float, float]],
) -> None:
    n_panels = max(1, len(f_pairs))
    panel_w = 340
    panel_h = 260
    gap = 48
    pad_l, pad_r, pad_t, pad_b = 64, 28, 60, 88
    w = pad_l + n_panels * panel_w + (n_panels - 1) * gap + pad_r
    h = pad_t + panel_h + pad_b

    cw = panel_w / max(len(v_vals), 1)
    ch = panel_h / max(len(b_vals), 1)

    elems: List[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#0f172a"/>',
        f'<text x="{w / 2:.1f}" y="28" fill="#f8fafc" font-family="sans-serif" font-size="16" font-weight="bold" text-anchor="middle">Rubble-Pile Collision Outcome Phase Map (v_imp vs. b)</text>',
    ]

    for pi, (mu_s, mu_r) in enumerate(f_pairs):
        px = pad_l + pi * (panel_w + gap)
        title = f"mu_s={mu_s:.2f}, mu_r={mu_r:.2f}"
        elems.append(f'<text x="{px + panel_w / 2:.1f}" y="{pad_t - 10}" fill="#e2e8f0" font-family="sans-serif" font-size="13" font-weight="bold" text-anchor="middle">{html.escape(title)}</text>')
        for vi, v in enumerate(v_vals):
            for bi, b in enumerate(b_vals):
                outcome = grid_outcomes.get((mu_s, mu_r, v, b), "merger")
                col = OUTCOME_COLORS.get(outcome, "#64748b")
                x = px + vi * cw
                y = pad_t + (len(b_vals) - 1 - bi) * ch
                elems.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{cw - 2:.1f}" height="{ch - 2:.1f}" rx="3" fill="{col}" stroke="#0f172a" stroke-width="1"/>')
                short = {
                    "merger": "M",
                    "hit_and_run": "H&R",
                    "partial_disruption": "PD",
                    "catastrophic_disruption": "CD",
                }.get(outcome, "?")
                elems.append(f'<text x="{x + (cw - 2) / 2:.1f}" y="{y + (ch - 2) / 2 + 4:.1f}" fill="#f8fafc" font-family="sans-serif" font-size="11" font-weight="bold" text-anchor="middle">{html.escape(short)}</text>')
            elems.append(f'<text x="{px + vi * cw + (cw - 2) / 2:.1f}" y="{pad_t + panel_h + 18}" fill="#cbd5e1" font-family="sans-serif" font-size="11" text-anchor="middle">{v:.1f}</text>')

        elems.append(f'<text x="{px + panel_w / 2:.1f}" y="{pad_t + panel_h + 36}" fill="#cbd5e1" font-family="sans-serif" font-size="12" text-anchor="middle">v_imp</text>')
        if pi == 0:
            for bi, b in enumerate(b_vals):
                y = pad_t + (len(b_vals) - 1 - bi) * ch + (ch - 2) / 2 + 4
                elems.append(f'<text x="{px - 8}" y="{y:.1f}" fill="#cbd5e1" font-family="sans-serif" font-size="11" text-anchor="end">{b:.2f}</text>')
            elems.append(f'<text x="18" y="{pad_t + panel_h / 2:.1f}" fill="#cbd5e1" font-family="sans-serif" font-size="12" text-anchor="middle" transform="rotate(-90 18 {pad_t + panel_h / 2:.1f})">impact_b</text>')

    # Legend bar
    ly = h - 22
    lx = pad_l
    for name, col in OUTCOME_COLORS.items():
        elems.append(f'<rect x="{lx}" y="{ly - 11}" width="14" height="14" rx="2" fill="{col}"/>')
        elems.append(f'<text x="{lx + 20}" y="{ly}" fill="#e2e8f0" font-family="sans-serif" font-size="11">{name}</text>')
        lx += 165 if "catastrophic" in name else 135

    elems.append("</svg>\n")
    out_path.write_text("\n".join(elems), encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Analyze rubble-pile disruption boundary and generate SVG plots")
    parser.add_argument("target", help="Sweep directory containing results.csv or direct CSV path")
    args = parser.parse_args()

    target = Path(args.target)
    csv_path = target / "results.csv" if target.is_dir() else target
    if not csv_path.is_file():
        print(f"error: could not find results.csv at {csv_path}")
        return 1

    out_dir = csv_path.parent
    raw_rows = _load_rows(csv_path)
    if not raw_rows:
        print(f"error: no rows in {csv_path}")
        return 1

    v_vals = sorted({float(r["v_imp"]) for r in raw_rows})
    b_vals = sorted({float(r["impact_b"]) for r in raw_rows})
    f_pairs = sorted({(float(r["mu_s"]), float(r["mu_r"])) for r in raw_rows})

    grouped_mlr: Dict[Tuple[float, float, float, float], List[float]] = defaultdict(list)
    grouped_outcomes: Dict[Tuple[float, float, float, float], List[str]] = defaultdict(list)
    for r in raw_rows:
        b = float(r["impact_b"])
        mu_s = float(r["mu_s"])
        mu_r = float(r["mu_r"])
        v = float(r["v_imp"])
        grouped_mlr[(b, mu_s, mu_r, v)].append(float(r["m_lr_frac"]))
        grouped_outcomes[(mu_s, mu_r, v, b)].append(r["outcome"])

    curve_means: Dict[Tuple[float, float, float], List[Tuple[float, float]]] = defaultdict(list)
    for (b, mu_s, mu_r, v), vals in grouped_mlr.items():
        curve_means[(b, mu_s, mu_r)].append((v, sum(vals) / len(vals)))

    mode_outcomes: Dict[Tuple[float, float, float, float], str] = {}
    for k, outs in grouped_outcomes.items():
        mode_outcomes[k] = Counter(outs).most_common(1)[0][0]

    v_star_table: List[Dict[str, Any]] = []
    v_star_map: Dict[Tuple[float, float, float], Optional[float]] = {}

    print("rubble-bench Phase 5b - Disruption Boundary Analysis (M_lr/M_tot = 0.5)")
    print(f"Source: {csv_path}")
    print("=" * 84)

    for b in b_vals:
        for (mu_s, mu_r) in f_pairs:
            pts = curve_means.get((b, mu_s, mu_r), [])
            vs = _interpolate_v_star(pts, threshold=0.5)
            v_star_map[(b, mu_s, mu_r)] = vs
            vs_str = f"{vs:.3f}" if vs is not None else "not crossed"
            min_m = min((m for _, m in pts), default=1.0)
            max_m = max((m for _, m in pts), default=1.0)
            print(f"b={b:.2f}  mu=({mu_s:.2f}, {mu_r:.2f})  |  v* = {vs_str:<12s} (M_lr range {min_m:.2f}..{max_m:.2f})")
            v_star_table.append(
                {
                    "impact_b": b,
                    "mu_s": mu_s,
                    "mu_r": mu_r,
                    "v_star": vs,
                    "mlr_min": min_m,
                    "mlr_max": max_m,
                }
            )

    friction_shifts: List[Dict[str, Any]] = []
    if len(f_pairs) >= 2:
        f0 = f_pairs[0]
        f1 = f_pairs[1]
        print("-" * 84)
        for b in b_vals:
            v0 = v_star_map.get((b, f0[0], f0[1]))
            v1 = v_star_map.get((b, f1[0], f1[1]))
            if v0 is not None and v1 is not None:
                dv = v1 - v0
                print(f"Friction shift at b={b:.2f}: delta_v* = {dv:+.3f} ({v0:.3f} -> {v1:.3f})")
                friction_shifts.append({"impact_b": b, "v_star_frictionless": v0, "v_star_frictional": v1, "delta_v_star": dv})
            else:
                print(f"Friction shift at b={b:.2f}: boundary not crossed in both series")

    mlr_svg = out_dir / "plot_mlr_vs_v.svg"
    phase_svg = out_dir / "plot_phase_map.svg"
    _write_mlr_svg(mlr_svg, curve_means, v_vals, b_vals, f_pairs)
    _write_phase_map_svg(phase_svg, mode_outcomes, v_vals, b_vals, f_pairs)

    summary = {
        "source_csv": csv_path.name,
        "row_count": len(raw_rows),
        "v_imp_values": v_vals,
        "b_values": b_vals,
        "friction_pairs": [list(p) for p in f_pairs],
        "v_star_table": v_star_table,
        "friction_shifts": friction_shifts,
        "plots": [mlr_svg.name, phase_svg.name],
    }
    summary_path = out_dir / "boundary_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")

    print("=" * 84)
    print(f"Wrote {summary_path.name}, {mlr_svg.name}, {phase_svg.name} -> {out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
