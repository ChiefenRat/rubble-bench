# rubble-bench `v3.0.4` — Verified 2.41M-Run Dataset & Findings Update

Release `v3.0.4` publishes the verified `v3.0.3` 2-hour autonomous explorer datasets (`2,409,074` total verified runs, **`0 SUSPECT_NUMERICAL`**, **`0 SUSPECT_FRICTION_INSTABILITY`**) and appends the corresponding `F-009` / `F-010` confirmations to `FINDINGS.md`.

- **Physics code:** Zero changes from `v3.0.3` (zero external Rust crates, built with Rust `1.101.0`).
- **Viewer:** `viewer/` (`C:\rubble-bench\viewer\project.godot`) unchanged.
- **Citation / DOI:** `10.5281/zenodo.25707906` (`ChiefenRat/rubble-bench`).

## Highlights

### 1. `roche_breakup` — `1,008,952` verified runs (`146.0 runs/s`, `6,912.90s`)
- `0` numerical suspects, `0` friction instabilities, `max |dP| = 5.93e-15`, `max |dL_tot| = 1.22e-14`.
- `mass_loss`: min `0.000` | p50 `0.443` | p90 `0.608` | max `0.861` (`78.8%` disrupting).
- **Friction (`mu_s < 0.3` vs `> 0.6`):** `0.371` vs `0.323` (`delta = -0.049`) — confirms the `v3.0.2` high-`mu_s` shattering spike was an explicit damping overshoot artifact; resolved friction slightly stabilizes tidal stripping.
- **Cohesion (`c_adh < 0.008` vs `> 0.015`):** `0.437` vs `0.007` (`delta = -0.429`).
- **Spin (retrograde `<-0.15` vs prograde `>+0.15`):** `0.234` vs `0.430` (`delta = +0.196`).
- Top 10 candidates sit right on the 50/50 transition cliff (`mass_loss = 0.506`, `M_lr = 0.494`, `score = 2.217`, `17–23` fragments).

### 2. `ejecta_beta` — `1,400,122` verified runs (`202.5 runs/s`, `6,912.78s`)
- `0` numerical suspects, `0` friction instabilities, `max |dP| = 1.45e-15`, `max |dL_tot| = 1.76e-15`.
- `beta`: min `0.141` | p50 `0.589` | p90 `0.983` | max `1.398` (pure elastic rebound, `12.6%`).
- **Real ejecta (`m_ej > 0.01`, `frags >= 2`):** `1,223,952` (`87.4%`), with `104,402` (`7.5%`) achieving `beta > 1.0`.
- **Real-ejecta peak:** `beta = 1.348` (`v_imp = 4.49`, `b = 0.28`, `mu_s = 0.87`, `c_adh = 0.085`, `m_ej = 0.011`, `2` fragments, `|dL_tot| = 1.0e-16`), top 10 clustered at `v_imp = 3.94–5.11`, `b = 0.26–0.32`, `mu_s = 0.59–0.90`.
- Heavy shattering (`mu_s = 0.01`, `m_ej = 0.506`, `35–41` fragments) drops `beta` to `0.23–0.40`; cohesion (`c_adh < 0.04` vs `> 0.10`) raises mean `beta` from `0.607` to `0.831`.

## Attached Release Assets
- `roche_breakup_v3_0_3_1009k.parquet` — Zstd-compressed full `roche_breakup` sweep (`1,008,952` rows).
- `ejecta_beta_v3_0_3_1400k.parquet` — Zstd-compressed full `ejecta_beta` sweep (`1,400,122` rows).

## Replay Top Anomalies in Godot 4.8
```powershell
<Godot_v4.8.exe> --path C:\rubble-bench\viewer -- --series C:\rubble-bench\runs\explore_roche_breakup_1798476878\replays\top_1
<Godot_v4.8.exe> --path C:\rubble-bench\viewer -- --series C:\rubble-bench\runs\explore_ejecta_beta_1798506418\replays\top_1
```
