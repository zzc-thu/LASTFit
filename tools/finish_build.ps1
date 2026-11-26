$ErrorActionPreference='Stop'
& (Join-Path $PSScriptRoot 'build_windows.ps1') -BuildName 'build_gcl' -OnlySources @('Shared_GCL_Maps.f90')
if($LASTEXITCODE -ne 0){throw 'Production build failed'}
$v4=Split-Path -Parent (Split-Path -Parent (Split-Path -Parent $PSScriptRoot))
& (Join-Path $v4 'results/C02_repair/code/build_gcl.ps1') -LinkOnly
if($LASTEXITCODE -ne 0){throw 'C02 build failed'}
& (Join-Path $v4 'results/C02_repair/code/run_gcl.ps1') -SuiteName 'probe_02' -OnlyCases @('m1_move1_L1_np1','m4_move1_L1_np1')
if($LASTEXITCODE -ne 0){throw 'C02 probes failed'}
