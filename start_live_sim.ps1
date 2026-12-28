# One-click launcher for rubble-bench v2.1.0 Live Interactive Simulation (Windows)
# Starts the zero-dependency Rust fp64 TCP server in a background window and opens
# the Godot 4.8 Forward+ viewer connected live to 127.0.0.1:9009.

param(
    [ValidateSet("filled_impact", "tidal_disruption", "accretion_disk", "binary_merger")]
    [string]$Scenario = "filled_impact",
    [int]$Port = 9009,
    [string]$GodotExe = ""
)

$Root = Split-Path -Parent $MyInvocation.MyCommand.Path
$RustExe = Join-Path $Root "rust_core\target\release\rubble_bench_core.exe"
$ViewerProj = Join-Path $Root "viewer"

if (-not (Test-Path $RustExe)) {
    Write-Host "Rust release binary not found. Building rust_core..." -ForegroundColor Yellow
    Push-Location (Join-Path $Root "rust_core")
    cargo build --release
    if ($LASTEXITCODE -ne 0) { Pop-Location; exit 1 }
    Pop-Location
}

Write-Host "Starting rubble_bench_core --live --port $Port --scenario $Scenario ..." -ForegroundColor Cyan
Start-Process -FilePath $RustExe -ArgumentList "--live", "--port", "$Port", "--scenario", "$Scenario" -WorkingDirectory $Root
Start-Sleep -Milliseconds 600

if ([string]::IsNullOrWhiteSpace($GodotExe)) {
    $cmd = Get-Command godot, godot4, "Godot_v4.8*" -ErrorAction SilentlyContinue | Select-Object -First 1
    if ($null -ne $cmd) {
        $GodotExe = $cmd.Source
    }
}

if (-not [string]::IsNullOrWhiteSpace($GodotExe) -and (Test-Path $GodotExe)) {
    Write-Host "Launching Godot viewer: $ViewerProj\project.godot" -ForegroundColor Green
    Start-Process -FilePath $GodotExe -ArgumentList "--path", $ViewerProj, "--", "--live", "--port", "$Port"
} else {
    Write-Host "Rust server is running on 127.0.0.1:$Port!" -ForegroundColor Green
    Write-Host "Open C:\rubble-bench\viewer\project.godot in Godot 4.8, run the project, and click 'Connect Live'." -ForegroundColor Yellow
    Write-Host "Or pass -GodotExe 'C:\path\to\Godot_v4.8.exe' to launch both automatically." -ForegroundColor Gray
}
