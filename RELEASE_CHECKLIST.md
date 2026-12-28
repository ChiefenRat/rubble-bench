# Release Checklist — `rubble-bench v1.0.0` (Windows PowerShell)

Use these steps to publish `rubble-bench v1.0.0` to GitHub and mint a citable DOI on Zenodo. Nothing below touches `C:\MathematicalTheoremSolver\project.godot` or overwrites `C:\rubble-bench\viewer\project.godot` or your local `FINDINGS.md`.

## 1. Extract Release Kit & Review Diff

```powershell
# Extract docs only (no physics files, no viewer/, no FINDINGS.md)
Expand-Archive -Path "$env:USERPROFILE\Downloads\rubble_bench_v1_0_0_release_kit.zip" -DestinationPath "C:\rubble-bench" -Force
cd C:\rubble-bench
git status
git diff --stat
```

## 2. Final Pre-Tag Verification

```powershell
cd C:\rubble-bench\rust_core
cargo test
cd C:\rubble-bench
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.check
C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe -m python_ref.parity
```

Confirm `.gitignore` excludes `runs/`, `rust_core/target/`, `__pycache__/`, and `*.pyc` before committing.

## 3. Commit & Tag `v1.0.0`

```powershell
cd C:\rubble-bench
git add README.md TECHNICAL_NOTE.md CITATION.cff CHANGELOG.md RELEASE_CHECKLIST.md X_POST_DRAFT.md
git status
git commit -m "Release rubble-bench v1.0.0 (public docs, technical note, CFF)"
git tag -a v1.0.0 -m "rubble-bench v1.0.0 — verified fp64/fp32, SSDEM & cross-N convergence"
```

## 4. Push to GitHub

After creating an empty public repository named `rubble-bench` on GitHub:

```powershell
git remote add origin https://github.com/<your-username>/rubble-bench.git
git branch -M main
git push -u origin main
git push origin v1.0.0
```

(If `origin` already exists, skip `git remote add` and run `git push origin main v1.0.0`.)

## 5. Attach Verified Datasets & SVGs to the GitHub Release

On GitHub → **Releases → Draft a new release → Choose tag `v1.0.0`**, paste the abstract from `TECHNICAL_NOTE.md`, and attach:
- `runs\sweeps\phase2_full_20261228T035701Z\results.csv` (`sha256=8ff4a32ee68b...`)
- `runs\rubble_sweeps\rubble_p5a_full_20261228T052414Z\results.csv` (`sha256=541a8d9b83f9...`)
- `runs\rubble_sweeps\rubble_boundary_20261228T053405Z\results.csv` (`sha256=a763c6fd3d00...`) + `plot_phase_map.svg` + `plot_mlr_vs_v.svg`
- `runs\rubble_sweeps\rubble_oblique_check_n24_20261228T055100Z\results.csv`
- `runs\rubble_sweeps\rubble_oblique_check_n48_20261228T055141Z\results.csv` (`sha256=962e20cfd8ea...`)
- `runs\rubble_sweeps\rubble_convergence_shell-area_20261228T060358Z\results.csv` (`sha256=b006566b6e93...`) + `plot_convergence.svg`

## 6. Connect Zenodo for a Citable DOI

1. Sign in to [zenodo.org](https://zenodo.org) with your GitHub account.
2. Go to **GitHub** settings inside Zenodo and toggle **`rubble-bench` ON**.
3. Publish (or re-release) tag `v1.0.0` on GitHub — Zenodo automatically archives the snapshot, reads `CITATION.cff`, and mints a permanent DOI.
4. Optionally upload the same verified `results.csv` files and SVG plots directly to the Zenodo record if you want them indexed alongside the code tarball.
