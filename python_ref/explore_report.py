"""Zero-dependency streaming Discovery Report & SVG Map for rubble-bench v3.6.0 Explorer.

Usage:
    python -m python_ref.explore_report <explore_dir>

Reads `<explore_dir>/results.csv` in a single streaming pass (constant RAM, safe for
multi-million-row overnight runs) plus `<explore_dir>/manifest.json`, and writes:
  - `<explore_dir>/DISCOVERY_REPORT.md`
  - `<explore_dir>/plot_explore_map.svg`
"""

from __future__ import annotations

import argparse
import csv
import heapq
import html
import json
import math
import random
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple


RESERVOIR_SIZE = 10_000
MAX_S2_PLOT = 1_200
MAX_S1_PLOT = 500
MAX_SUSPECT_PLOT = 200


def _safe_float(val: Any, default: float = 0.0) -> float:
    try:
        return float(val)
    except (TypeError, ValueError):
        return default


def _percentile(sorted_vals: List[float], q: float) -> float:
    if not sorted_vals:
        return 0.0
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    pos = max(0.0, min(1.0, q)) * (len(sorted_vals) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(sorted_vals) - 1)
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def _interp_color(val: float) -> str:
    """Blue (low) -> Amber (mid) -> Crimson (high) for [0, 1]."""
    t = max(0.0, min(1.0, val))
    if t < 0.5:
        u = t * 2.0
        r = int(56 + u * (245 - 56))
        g = int(189 + u * (158 - 189))
        b = int(248 + u * (11 - 248))
    else:
        u = (t - 0.5) * 2.0
        r = int(245 + u * (220 - 245))
        g = int(158 + u * (38 - 158))
        b = int(11 + u * (38 - 11))
    return f"#{r:02x}{g:02x}{b:02x}"


def _reservoir_push(
    buf: List[Any], item: Any, seen: int, cap: int, rng: random.Random
) -> None:
    if len(buf) < cap:
        buf.append(item)
    else:
        j = rng.randrange(seen)
        if j < cap:
            buf[j] = item


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Generate streaming discovery report & SVG map for rubble-bench v3.6.0 explorer"
    )
    parser.add_argument("explore_dir", help="Path to runs/explore_<campaign>_<ts>")
    args = parser.parse_args()

    out_dir = Path(args.explore_dir)
    csv_path = out_dir / "results.csv"
    man_path = out_dir / "manifest.json"
    if not csv_path.is_file():
        print(f"error: {csv_path} not found")
        return 1

    manifest: Dict[str, Any] = {}
    if man_path.is_file():
        manifest = json.loads(man_path.read_text(encoding="utf-8"))

    rng = random.Random(2026)

    campaign: Optional[str] = manifest.get("campaign")
    total_rows = 0
    verified_count = 0
    suspect_count = 0
    friction_suspect_count = 0
    stage1_all = 0
    stage2_all = 0
    max_dp = 0.0
    max_dl = 0.0

    # Welford online stats for primary metric across all verified runs
    p_min = math.inf
    p_max = -math.inf
    p_mean = 0.0
    p_m2 = 0.0

    # Active counters
    n_active_primary = 0
    n_active_extra = 0

    # Subgroup online sums/counts: key -> [sum, count]
    sg: Dict[str, List[float]] = {
        "low_mu": [0.0, 0.0],
        "high_mu": [0.0, 0.0],
        "low_c": [0.0, 0.0],
        "high_c": [0.0, 0.0],
        "retro": [0.0, 0.0],
        "pro": [0.0, 0.0],
        "sub_crit": [0.0, 0.0],
        "sup_crit": [0.0, 0.0],
    }

    best_beta_row: Optional[Dict[str, str]] = None
    best_beta_val = -math.inf

    # Bounded structures
    primary_reservoir: List[float] = []
    stage1_plot: List[Tuple[float, float, float]] = []
    stage2_plot: List[Tuple[float, float, float]] = []
    suspect_plot: List[Tuple[float, float]] = []
    s1_seen = 0
    s2_seen = 0
    susp_seen = 0
    top10_heap: List[Tuple[float, int, Dict[str, str]]] = []
    real_ej_heap: List[Tuple[float, int, Dict[str, str]]] = []
    real_ej_count = 0
    real_ej_max_beta = -math.inf
    rebound_count = 0
    rebound_max_beta = -math.inf
    heap_tie = 0
    dtap_amp_n = 0
    dtap_cush_n = 0
    dtap_db_sum = 0.0

    with csv_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for r in reader:
            total_rows += 1
            if campaign is None:
                if _safe_float(r.get("q_over_r_roche")) > 0.0:
                    campaign = "roche_breakup"
                elif _safe_float(r.get("v_imp")) > 0.0:
                    campaign = "ejecta_beta"
                else:
                    campaign = "spin_breakup"
            if campaign == "roche_breakup":
                x_key, y_key = "q_over_r_roche", "mu_s"
            elif campaign in ("spin_breakup", "spin_breakup_n500"):
                x_key, y_key = "spin0", "c_adh"
            else:
                x_key, y_key = "v_imp", "c_adh"

            stage = int(_safe_float(r.get("stage"), 1.0))
            if stage == 1:
                stage1_all += 1
            else:
                stage2_all += 1

            flag = r.get("flag", "")
            if flag != "VERIFIED":
                if flag == "SUSPECT_FRICTION_INSTABILITY":
                    friction_suspect_count += 1
                else:
                    suspect_count += 1
                susp_seen += 1
                _reservoir_push(
                    suspect_plot,
                    (_safe_float(r.get(x_key)), _safe_float(r.get(y_key))),
                    susp_seen,
                    MAX_SUSPECT_PLOT,
                    rng,
                )
                continue

            verified_count += 1
            prim = _safe_float(r.get("primary_metric"))
            score = _safe_float(r.get("anomaly_score"))
            dp = _safe_float(r.get("dP"))
            dl = _safe_float(r.get("dL_tot"))
            if dp > max_dp:
                max_dp = dp
            if dl > max_dl:
                max_dl = dl

            # Welford update
            if prim < p_min:
                p_min = prim
            if prim > p_max:
                p_max = prim
            delta = prim - p_mean
            p_mean += delta / verified_count
            p_m2 += delta * (prim - p_mean)

            _reservoir_push(primary_reservoir, prim, verified_count, RESERVOIR_SIZE, rng)

            # Top-10 min-heap
            heap_tie += 1
            entry = (score, heap_tie, r)
            if len(top10_heap) < 10:
                heapq.heappush(top10_heap, entry)
            elif score > top10_heap[0][0]:
                heapq.heapreplace(top10_heap, entry)

            # Campaign-specific online stats
            mu_s = _safe_float(r.get("mu_s"))
            c_adh = _safe_float(r.get("c_adh"))
            if campaign == "roche_breakup":
                if prim > 0.0:
                    n_active_primary += 1
                if int(_safe_float(r.get("fragments"), 1.0)) > 1:
                    n_active_extra += 1
                if mu_s < 0.3:
                    sg["low_mu"][0] += prim
                    sg["low_mu"][1] += 1.0
                elif mu_s > 0.6:
                    sg["high_mu"][0] += prim
                    sg["high_mu"][1] += 1.0
                if c_adh < 0.008:
                    sg["low_c"][0] += prim
                    sg["low_c"][1] += 1.0
                elif c_adh > 0.015:
                    sg["high_c"][0] += prim
                    sg["high_c"][1] += 1.0
                spin0 = _safe_float(r.get("spin0"))
                if spin0 < -0.15:
                    sg["retro"][0] += prim
                    sg["retro"][1] += 1.0
                elif spin0 > 0.15:
                    sg["pro"][0] += prim
                    sg["pro"][1] += 1.0
            elif campaign in ("spin_breakup", "spin_breakup_n500"):
                if prim > 0.0:
                    n_active_primary += 1
                if int(_safe_float(r.get("fragments"), 1.0)) > 1:
                    n_active_extra += 1
                if mu_s < 0.3:
                    sg["low_mu"][0] += prim
                    sg["low_mu"][1] += 1.0
                elif mu_s > 0.6:
                    sg["high_mu"][0] += prim
                    sg["high_mu"][1] += 1.0
                if c_adh < 0.02:
                    sg["low_c"][0] += prim
                    sg["low_c"][1] += 1.0
                elif c_adh > 0.05:
                    sg["high_c"][0] += prim
                    sg["high_c"][1] += 1.0
                spin0 = _safe_float(r.get("spin0"))
                if spin0 < 1.0:
                    sg["sub_crit"][0] += prim
                    sg["sub_crit"][1] += 1.0
                elif spin0 > 1.2:
                    sg["sup_crit"][0] += prim
                    sg["sup_crit"][1] += 1.0
            else:
                m_ej_val = _safe_float(r.get("m_ej_frac"))
                frags_val = int(_safe_float(r.get("fragments"), 1.0))
                if m_ej_val > 0.0:
                    n_active_primary += 1
                if prim > 1.0:
                    n_active_extra += 1
                ej_thresh = 0.002 if campaign == "ejecta_beta_n500" else (0.004 if campaign in ("ejecta_beta_hires", "ejecta_double_tap") else 0.01)
                if m_ej_val > ej_thresh and frags_val >= 2:
                    real_ej_count += 1
                    if prim > real_ej_max_beta:
                        real_ej_max_beta = prim
                    ej_entry = (prim, heap_tie, r)
                    if len(real_ej_heap) < 10:
                        heapq.heappush(real_ej_heap, ej_entry)
                    elif prim > real_ej_heap[0][0]:
                        heapq.heapreplace(real_ej_heap, ej_entry)
                elif m_ej_val == 0.0 and frags_val == 1:
                    rebound_count += 1
                    if prim > rebound_max_beta:
                        rebound_max_beta = prim
                if prim > best_beta_val:
                    best_beta_val = prim
                    best_beta_row = r
                if campaign == "ejecta_double_tap":
                    db_val = _safe_float(r.get("secondary_metric"))
                    dtap_db_sum += db_val
                    if db_val > 0.0:
                        dtap_amp_n += 1
                    elif db_val < 0.0:
                        dtap_cush_n += 1
                if c_adh < 0.04:
                    sg["low_c"][0] += prim
                    sg["low_c"][1] += 1.0
                elif c_adh > 0.10:
                    sg["high_c"][0] += prim
                    sg["high_c"][1] += 1.0

            # Bounded SVG point buffers
            pt = (_safe_float(r.get(x_key)), _safe_float(r.get(y_key)), prim)
            if stage == 1:
                s1_seen += 1
                _reservoir_push(stage1_plot, pt, s1_seen, MAX_S1_PLOT, rng)
            else:
                s2_seen += 1
                _reservoir_push(stage2_plot, pt, s2_seen, MAX_S2_PLOT, rng)

    if total_rows == 0:
        print("error: results.csv is empty")
        return 1

    campaign = campaign or "roche_breakup"
    top10 = [e[2] for e in sorted(top10_heap, key=lambda x: x[0], reverse=True)]
    primary_reservoir.sort()
    p_std = math.sqrt(p_m2 / (verified_count - 1)) if verified_count >= 2 else 0.0
    n_v = max(verified_count, 1)
    q_note = (
        f"approx. from `{len(primary_reservoir):,}`-row reservoir"
        if verified_count > RESERVOIR_SIZE
        else "exact"
    )

    dist_lines: List[str] = []
    findings_lines: List[str] = []
    if verified_count > 0:
        if campaign == "roche_breakup":
            dist_lines.append(
                f"- **`mass_loss` distribution (`n={verified_count:,}` verified, {q_note}):** "
                f"min `{p_min:.3f}` | p50 `{_percentile(primary_reservoir, 0.50):.3f}` | "
                f"p90 `{_percentile(primary_reservoir, 0.90):.3f}` | max **`{p_max:.3f}`**"
            )
            dist_lines.append(
                f"- **Active disruption rate:** `{n_active_primary:,}/{verified_count:,}` "
                f"(**{100.0 * n_active_primary / n_v:.1f}%**) with `mass_loss > 0`; "
                f"`{n_active_extra:,}/{verified_count:,}` (**{100.0 * n_active_extra / n_v:.1f}%**) with `fragments > 1`"
            )
            if sg["low_mu"][1] > 0 and sg["high_mu"][1] > 0:
                lm = sg["low_mu"][0] / sg["low_mu"][1]
                hm = sg["high_mu"][0] / sg["high_mu"][1]
                findings_lines.append(
                    f"- **Friction effect (`mu_s < 0.3` vs `> 0.6`):** mean mass loss `{lm:.3f}` vs `{hm:.3f}` (`delta = {hm - lm:+.3f}`)."
                )
            if sg["low_c"][1] > 0 and sg["high_c"][1] > 0:
                lc = sg["low_c"][0] / sg["low_c"][1]
                hc = sg["high_c"][0] / sg["high_c"][1]
                findings_lines.append(
                    f"- **Cohesion effect (`c_adh < 0.008` vs `> 0.015`):** mean mass loss `{lc:.3f}` vs `{hc:.3f}` (`delta = {hc - lc:+.3f}`)."
                )
            if sg["retro"][1] > 0 and sg["pro"][1] > 0:
                rt = sg["retro"][0] / sg["retro"][1]
                pr = sg["pro"][0] / sg["pro"][1]
                findings_lines.append(
                    f"- **Spin effect (retrograde `<-0.15` vs prograde `>+0.15`):** mean mass loss `{rt:.3f}` vs `{pr:.3f}` (`delta = {pr - rt:+.3f}`)."
                )
        elif campaign in ("spin_breakup", "spin_breakup_n500"):
            dist_lines.append(
                f"- **`mass_loss` distribution (`n={verified_count:,}` verified, {q_note}):** "
                f"min `{p_min:.3f}` | p50 `{_percentile(primary_reservoir, 0.50):.3f}` | "
                f"p90 `{_percentile(primary_reservoir, 0.90):.3f}` | max **`{p_max:.3f}`**"
            )
            dist_lines.append(
                f"- **Active shedding rate:** `{n_active_primary:,}/{verified_count:,}` "
                f"(**{100.0 * n_active_primary / n_v:.1f}%**) with `mass_loss > 0`; "
                f"`{n_active_extra:,}/{verified_count:,}` (**{100.0 * n_active_extra / n_v:.1f}%**) with `fragments > 1`"
            )
            if sg["sub_crit"][1] > 0 and sg["sup_crit"][1] > 0:
                sc = sg["sub_crit"][0] / sg["sub_crit"][1]
                hc_sp = sg["sup_crit"][0] / sg["sup_crit"][1]
                findings_lines.append(
                    f"- **Spin regime (`spin0 < 1.0` vs `> 1.2` omega_c):** mean mass loss `{sc:.3f}` vs `{hc_sp:.3f}` (`delta = {hc_sp - sc:+.3f}`)."
                )
            if sg["low_c"][1] > 0 and sg["high_c"][1] > 0:
                lc = sg["low_c"][0] / sg["low_c"][1]
                hc = sg["high_c"][0] / sg["high_c"][1]
                findings_lines.append(
                    f"- **Cohesion effect (`c_adh < 0.02` vs `> 0.05`):** mean mass loss `{lc:.3f}` vs `{hc:.3f}` (`delta = {hc - lc:+.3f}`)."
                )
            if sg["low_mu"][1] > 0 and sg["high_mu"][1] > 0:
                lm = sg["low_mu"][0] / sg["low_mu"][1]
                hm = sg["high_mu"][0] / sg["high_mu"][1]
                findings_lines.append(
                    f"- **Friction effect (`mu_s < 0.3` vs `> 0.6`):** mean mass loss `{lm:.3f}` vs `{hm:.3f}` (`delta = {hm - lm:+.3f}`)."
                )
        else:
            dist_lines.append(
                f"- **`beta` distribution (`n={verified_count:,}` verified, {q_note}):** "
                f"min `{p_min:.3f}` | p50 `{_percentile(primary_reservoir, 0.50):.3f}` | "
                f"p90 `{_percentile(primary_reservoir, 0.90):.3f}` | max **`{p_max:.3f}`**"
            )
            dist_lines.append(
                f"- **Active ejecta rate:** `{n_active_primary:,}/{verified_count:,}` "
                f"(**{100.0 * n_active_primary / n_v:.1f}%**) with `m_ej > 0`; "
                f"`{n_active_extra:,}/{verified_count:,}` (**{100.0 * n_active_extra / n_v:.1f}%**) with `beta > 1.0`"
            )
            rej_max = f"`{real_ej_max_beta:.3f}`" if real_ej_count > 0 else "`n/a`"
            reb_max = f"`{rebound_max_beta:.3f}`" if rebound_count > 0 else "`n/a`"
            ej_lbl = "0.002" if campaign == "ejecta_beta_n500" else ("0.004" if campaign in ("ejecta_beta_hires", "ejecta_double_tap") else "0.01")
            dist_lines.append(
                f"- **Real ejecta (`m_ej > {ej_lbl}`, `frags >= 2`):** `{real_ej_count:,}/{verified_count:,}` "
                f"(**{100.0 * real_ej_count / n_v:.1f}%**), max `beta =` {rej_max}"
            )
            dist_lines.append(
                f"- **Pure elastic rebounds (`m_ej == 0`, `frags == 1`):** `{rebound_count:,}/{verified_count:,}` "
                f"(**{100.0 * rebound_count / n_v:.1f}%**), max `beta =` {reb_max} (excluded from real-ejecta table)"
            )
            if best_beta_row is not None:
                findings_lines.append(
                    f"- **Momentum enhancement `beta` (verified):** mean `{p_mean:.3f}`, std `{p_std:.3f}`, max **`{p_max:.3f}`** "
                    f"(`v_imp={_safe_float(best_beta_row['v_imp']):.2f}`, `b={_safe_float(best_beta_row['impact_b']):.2f}`, "
                    f"`mu_s={_safe_float(best_beta_row['mu_s']):.2f}`, `c_adh={_safe_float(best_beta_row['c_adh']):.3f}`)."
                )
            if campaign == "ejecta_double_tap":
                findings_lines.append(
                    f"- **Double-tap response (`delta_beta = beta_2 - beta_1`):** mean `{dtap_db_sum / n_v:+.3f}`; "
                    f"**{dtap_amp_n:,}/{verified_count:,}** (**{100.0 * dtap_amp_n / n_v:.1f}%**) amplified (`delta_beta > 0`), "
                    f"**{dtap_cush_n:,}/{verified_count:,}** (**{100.0 * dtap_cush_n / n_v:.1f}%**) cushioned (`delta_beta < 0`)."
                )
            if sg["low_c"][1] > 0 and sg["high_c"][1] > 0:
                lc = sg["low_c"][0] / sg["low_c"][1]
                hc = sg["high_c"][0] / sg["high_c"][1]
                findings_lines.append(
                    f"- **Cohesion effect on `beta` (`c_adh < 0.04` vs `> 0.10`):** mean `{lc:.3f}` vs `{hc:.3f}`."
                )

    elapsed = _safe_float(manifest.get("elapsed_sec"))
    rate_str = f" (`{total_rows / elapsed:.1f} runs/s`)" if elapsed > 1e-6 else ""
    md: List[str] = [
        f"# rubble-bench v3.6.0 Discovery Report — `{campaign}`",
        "",
        f"- **Directory:** `{out_dir}`",
        f"- **Total runs:** `{total_rows:,}` (`Stage 1 = {stage1_all:,}`, `Stage 2 = {stage2_all:,}`)",
        f"- **Verified vs. Suspect:** **`{verified_count:,} VERIFIED`**, `{suspect_count:,} SUSPECT_NUMERICAL`, `{friction_suspect_count:,} SUSPECT_FRICTION_INSTABILITY` (tolerance `1e-9`)",
        f"- **Max verified drift:** `|dP| = {max_dp:.2e}`, `|dL_tot| = {max_dl:.2e}`",
        f"- **Elapsed:** `{elapsed:.2f}s` on `{manifest.get('threads', '?')}` thread(s){rate_str}",
        "",
        "## Distribution Diagnostics (Calibration Health)",
        "",
    ]
    md.extend(dist_lines or ["- No verified runs available."])
    md.extend([
        "",
        "## Key Measured Shifts (Verified Runs Only)",
        "",
    ])
    md.extend(findings_lines or ["- No subgroup comparisons had enough verified samples."])
    md.extend([
        "",
        "## Top 10 Ranked Verified Candidates",
        "",
    ])
    if campaign == "roche_breakup":
        md.append("| Rank | Run | Stage | `q/R_roche` | `mu_s` | `c_adh` | `spin0` | `mass_loss` | `M_lr` | Frags | `score` | `|dL_tot|` |")
        md.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        for idx, r in enumerate(top10, 1):
            md.append(
                f"| {idx} | {r['run_id']} | {r['stage']} | {_safe_float(r['q_over_r_roche']):.3f} "
                f"| {_safe_float(r['mu_s']):.2f} | {_safe_float(r['c_adh']):.4f} | {_safe_float(r['spin0']):+.2f} "
                f"| {_safe_float(r['primary_metric']):.3f} | {_safe_float(r['m_lr_frac']):.3f} "
                f"| {r['fragments']} | {_safe_float(r['anomaly_score']):.3f} | {_safe_float(r['dL_tot']):.1e} |"
            )
    elif campaign in ("spin_breakup", "spin_breakup_n500"):
        md.append("| Rank | Run | Stage | `spin0` | `c_adh` | `mu_s` | `mu_r` | `mass_loss` | `M_lr` | Frags | `score` | `|dL_tot|` |")
        md.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        for idx, r in enumerate(top10, 1):
            md.append(
                f"| {idx} | {r['run_id']} | {r['stage']} | {_safe_float(r['spin0']):.3f} "
                f"| {_safe_float(r['c_adh']):.4f} | {_safe_float(r['mu_s']):.2f} | {_safe_float(r['mu_r']):.3f} "
                f"| {_safe_float(r['primary_metric']):.3f} | {_safe_float(r['m_lr_frac']):.3f} "
                f"| {r['fragments']} | {_safe_float(r['anomaly_score']):.3f} | {_safe_float(r['dL_tot']):.1e} |"
            )
    else:
        md.append("| Rank | Run | Stage | `v_imp` | `b` | `mu_s` | `c_adh` | `beta_tot` | `delta_beta` | `m_ej` | Frags | `score` | `|dL_tot|` |" if campaign == "ejecta_double_tap" else "| Rank | Run | Stage | `v_imp` | `b` | `mu_s` | `c_adh` | `beta` | `beta-1` | `m_ej` | Frags | `score` | `|dL_tot|` |")
        md.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        for idx, r in enumerate(top10, 1):
            md.append(
                f"| {idx} | {r['run_id']} | {r['stage']} | {_safe_float(r['v_imp']):.2f} "
                f"| {_safe_float(r['impact_b']):.2f} | {_safe_float(r['mu_s']):.2f} | {_safe_float(r['c_adh']):.3f} "
                f"| {_safe_float(r['primary_metric']):.3f} | {_safe_float(r['secondary_metric']):+.3f} "
                f"| {_safe_float(r['m_ej_frac']):.3f} | {r['fragments']} | {_safe_float(r['anomaly_score']):.3f} | {_safe_float(r['dL_tot']):.1e} |"
            )

    if campaign in ("ejecta_beta", "ejecta_beta_hires", "ejecta_beta_n500", "ejecta_double_tap") and real_ej_heap:
        real_top10 = [e[2] for e in sorted(real_ej_heap, key=lambda x: x[0], reverse=True)]
        md.extend([
            "",
            f"## Top 10 Verified Real-Ejecta Candidates (`m_ej > {ej_lbl}`, `Frags >= 2`)",
            "",
            "| Rank | Run | Stage | `v_imp` | `b` | `mu_s` | `c_adh` | `beta` | `beta-1` | `m_ej` | Frags | `|dL_tot|` |",
            "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |",
        ])
        for idx, r in enumerate(real_top10, 1):
            md.append(
                f"| {idx} | {r['run_id']} | {r['stage']} | {_safe_float(r['v_imp']):.2f} "
                f"| {_safe_float(r['impact_b']):.2f} | {_safe_float(r['mu_s']):.2f} | {_safe_float(r['c_adh']):.3f} "
                f"| {_safe_float(r['primary_metric']):.3f} | {_safe_float(r['secondary_metric']):+.3f} "
                f"| {_safe_float(r['m_ej_frac']):.3f} | {r['fragments']} | {_safe_float(r['dL_tot']):.1e} |"
            )

    md.extend([
        "",
        "## Replay Top Anomalies in Godot 4.8",
        "",
        "```powershell",
        f"<Godot_v4.8.exe> --path C:\\rubble-bench\\viewer -- --series {out_dir}\\replays\\top_1",
        "```",
        "",
    ])
    (out_dir / "DISCOVERY_REPORT.md").write_text("\n".join(md), encoding="utf-8")

    # Build dark-theme zero-dependency SVG scatter map from bounded reservoirs
    w, h = 760, 440
    ml, mr, mt, mb = 68, 172, 58, 56
    pw, ph = w - ml - mr, h - mt - mb

    if campaign == "roche_breakup":
        x_key, y_key = "q_over_r_roche", "mu_s"
        x_label, y_label = "q / R_roche (periapsis / fluid Roche limit)", "Sliding Friction mu_s"
        x_min, x_max = 0.25, 1.15
        y_min, y_max = 0.00, 1.00
        ref_x = 1.0
        ref_label = "Fluid Roche (1.0)"
        metric_name = "mass_loss_frac"
        c_max = 1.0
    elif campaign in ("spin_breakup", "spin_breakup_n500"):
        x_key, y_key = "spin0", "c_adh"
        x_label, y_label = "Initial Spin spin0 (units of critical omega_c)", "Cohesion c_adh"
        x_min, x_max = 0.35, 2.25
        y_min, y_max = 0.00, 0.085
        ref_x = 1.0
        ref_label = "Fluid omega_c (1.0)"
        metric_name = "mass_loss_frac"
        c_max = 1.0
    else:
        x_key, y_key = "v_imp", "c_adh"
        x_label, y_label = "Impact Speed v_imp (code units)", "Cohesion c_adh"
        x_min, x_max = 1.0, 7.6
        y_min, y_max = 0.00, 0.16
        ref_x = None
        ref_label = ""
        metric_name = "beta"
        c_max = max(1.5, p_max if verified_count > 0 else 1.5)

    def mx(x: float) -> float:
        return ml + (x - x_min) / max(x_max - x_min, 1e-9) * pw

    def my(y: float) -> float:
        return mt + ph - (y - y_min) / max(y_max - y_min, 1e-9) * ph

    s2_note = f" (reservoir {len(stage2_plot)}/{s2_seen:,})" if s2_seen > len(stage2_plot) else ""

    elems: List[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" font-family="system-ui, -apple-system, Segoe UI, sans-serif">',
        f'<rect width="{w}" height="{h}" fill="#0f172a"/>',
        f'<text x="{w / 2:.1f}" y="26" fill="#f8fafc" font-size="16" font-weight="700" text-anchor="middle">'
        f'rubble-bench v3.6.0 Explorer Map — {html.escape(campaign)}</text>',
        f'<text x="{w / 2:.1f}" y="44" fill="#94a3b8" font-size="11" text-anchor="middle">'
        f'{verified_count:,} verified  |  {suspect_count:,} num-suspect  |  {friction_suspect_count:,} fric-suspect  |  color = {html.escape(metric_name)}{html.escape(s2_note)}</text>',
        f'<rect x="{ml}" y="{mt}" width="{pw}" height="{ph}" fill="#1e293b" stroke="#334155" stroke-width="1"/>',
    ]

    for i in range(5):
        xt = x_min + (x_max - x_min) * (i / 4.0)
        xx = mx(xt)
        elems.append(f'<line x1="{xx:.1f}" y1="{mt}" x2="{xx:.1f}" y2="{mt + ph}" stroke="#334155" stroke-width="0.7" stroke-dasharray="2,3"/>')
        elems.append(f'<text x="{xx:.1f}" y="{mt + ph + 16}" fill="#cbd5e1" font-size="10.5" text-anchor="middle">{xt:.2f}</text>')
        yt = y_min + (y_max - y_min) * (i / 4.0)
        yy = my(yt)
        elems.append(f'<line x1="{ml}" y1="{yy:.1f}" x2="{ml + pw}" y2="{yy:.1f}" stroke="#334155" stroke-width="0.7" stroke-dasharray="2,3"/>')
        elems.append(f'<text x="{ml - 8}" y="{yy + 4:.1f}" fill="#cbd5e1" font-size="10.5" text-anchor="end">{yt:.2f}</text>')

    if ref_x is not None:
        rx = mx(ref_x)
        elems.append(f'<line x1="{rx:.1f}" y1="{mt}" x2="{rx:.1f}" y2="{mt + ph}" stroke="#eab308" stroke-width="1.6" stroke-dasharray="6,4"/>')

    s2_r = "2.8" if s2_seen > 300 else "3.8"
    s2_op = "0.38" if s2_seen > 300 else "0.68"
    for x, y, prim in stage2_plot:
        col = _interp_color(prim / max(c_max, 1e-6))
        elems.append(f'<circle cx="{mx(x):.1f}" cy="{my(y):.1f}" r="{s2_r}" fill="{col}" fill-opacity="{s2_op}"/>')

    for x, y, prim in stage1_plot:
        col = _interp_color(prim / max(c_max, 1e-6))
        elems.append(f'<circle cx="{mx(x):.1f}" cy="{my(y):.1f}" r="4.4" fill="{col}" fill-opacity="0.92" stroke="#0f172a" stroke-width="1.0"/>')

    for r in top10[:3]:
        cx = mx(_safe_float(r[x_key]))
        cy = my(_safe_float(r[y_key]))
        col = _interp_color(_safe_float(r["primary_metric"]) / max(c_max, 1e-6))
        elems.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="7.0" fill="{col}" fill-opacity="1.0" stroke="#fde047" stroke-width="2.0"/>')

    for x, y in suspect_plot:
        elems.append(f'<text x="{mx(x):.1f}" y="{my(y) + 4:.1f}" fill="#ef4444" font-size="11" font-weight="700" text-anchor="middle">x</text>')

    elems.append(f'<text x="{ml + pw / 2:.1f}" y="{mt + ph + 38}" fill="#cbd5e1" font-size="11.5" text-anchor="middle">{html.escape(x_label)}</text>')
    elems.append(
        f'<text x="18" y="{mt + ph / 2:.1f}" fill="#cbd5e1" font-size="11.5" text-anchor="middle" '
        f'transform="rotate(-90 18 {mt + ph / 2:.1f})">{html.escape(y_label)}</text>'
    )

    lx = ml + pw + 18
    ly = mt + 18
    elems.append(f'<circle cx="{lx + 6}" cy="{ly}" r="4.4" fill="#38bdf8" stroke="#0f172a" stroke-width="1.0"/>')
    elems.append(f'<text x="{lx + 18}" y="{ly + 4}" fill="#e2e8f0" font-size="11">Stage 1 (Halton)</text>')
    ly += 24
    elems.append(f'<circle cx="{lx + 6}" cy="{ly}" r="3.2" fill="#f59e0b" fill-opacity="0.65"/>')
    elems.append(f'<text x="{lx + 18}" y="{ly + 4}" fill="#e2e8f0" font-size="11">Stage 2 (Zoom+Halton)</text>')
    ly += 24
    elems.append(f'<circle cx="{lx + 6}" cy="{ly}" r="6.0" fill="#dc2626" stroke="#fde047" stroke-width="2.0"/>')
    elems.append(f'<text x="{lx + 18}" y="{ly + 4}" fill="#fde047" font-size="11">Top 3 Verified</text>')
    ly += 24
    elems.append(f'<text x="{lx + 6}" y="{ly + 4}" fill="#ef4444" font-size="11" font-weight="700" text-anchor="middle">x</text>')
    elems.append(f'<text x="{lx + 18}" y="{ly + 4}" fill="#fca5a5" font-size="11">SUSPECT_NUMERICAL</text>')
    if ref_x is not None:
        ly += 24
        elems.append(f'<line x1="{lx}" y1="{ly}" x2="{lx + 14}" y2="{ly}" stroke="#eab308" stroke-width="1.6" stroke-dasharray="4,3"/>')
        elems.append(f'<text x="{lx + 18}" y="{ly + 4}" fill="#fde047" font-size="10.5">{html.escape(ref_label)}</text>')

    elems.append("</svg>")
    svg_path = out_dir / "plot_explore_map.svg"
    svg_path.write_text("\n".join(elems) + "\n", encoding="utf-8")

    print(f"Wrote {out_dir / 'DISCOVERY_REPORT.md'} and {svg_path}")
    print(f"  Verified: {verified_count:,} | Suspect: {suspect_count:,} | Top score: {_safe_float(top10[0]['anomaly_score']):.3f}" if top10 else "  No verified runs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
