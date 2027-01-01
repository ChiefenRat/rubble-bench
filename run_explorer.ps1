# One-click runner for rubble-bench v3.6.0 Autonomous Multi-Core Hypothesis Explorer
# Example:
#   .\run_explorer.ps1 -Campaign roche_breakup -Minutes 2 -Threads 16
#   .\run_explorer.ps1 -Campaign ejecta_beta -Minutes 240 -Threads 16

param(
    [ValidateSet("roche_breakup", "ejecta_beta", "ejecta_beta_hires", "ejecta_beta_n500", "ejecta_double_tap", "spin_breakup", "spin_breakup_n500")]
    [string]$Campaign = "roche_breakup",
    [double]$Minutes = 2.0,
    [int]$Threads = 16,
    [int]$Seed = 2026,
    [string]$PythonExe = "C:\MathematicalTheoremSolver\math_lab\.venv\Scripts\python.exe"
)

$Root = Split-Path -Parent $MyInvocation.MyCommand.Path
$RustExe = Join-Path $Root "rust_core\target\release\rubble_bench_core.exe"

if (-not (Test-Path $RustExe)) {
    Write-Host "Rust release binary not found. Building rust_core..." -ForegroundColor Yellow
    Push-Location (Join-Path $Root "rust_core")
    cargo build --release
    if ($LASTEXITCODE -ne 0) { Pop-Location; exit 1 }
    Pop-Location
}

$BudgetSec = [math]::Max(5, [int][math]::Round($Minutes * 60.0))
$Stamp = [int][double]::Parse((Get-Date -UFormat %s))
$OutDir = Join-Path $Root "runs\explore_${Campaign}_${Stamp}"

Write-Host "Launching rubble-bench v3.6.0 Explorer: $Campaign | ${BudgetSec}s | $Threads threads" -ForegroundColor Cyan
Write-Host "Output directory: $OutDir" -ForegroundColor Gray
& $RustExe --explore $Campaign --threads $Threads --budget-sec $BudgetSec --out-dir $OutDir --seed $Seed
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

if (Test-Path $PythonExe) {
    & $PythonExe -m python_ref.explore_report $OutDir
} else {
    python -m python_ref.explore_report $OutDir
}

Write-Host ""
Write-Host "Report : $OutDir\DISCOVERY_REPORT.md" -ForegroundColor Green
Write-Host "Plot   : $OutDir\plot_explore_map.svg" -ForegroundColor Green
Write-Host "Replay : <Godot_v4.8.exe> --path C:\rubble-bench\viewer -- --series $OutDir\replays\top_1" -ForegroundColor Yellow
