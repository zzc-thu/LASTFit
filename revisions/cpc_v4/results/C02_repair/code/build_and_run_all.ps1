$ErrorActionPreference='Stop'
& (Join-Path $PSScriptRoot 'build_gcl.ps1') -LinkOnly -Exe native_gcl_acceptance.exe
if($LASTEXITCODE -ne 0){throw 'Grid driver build failed'}
& (Join-Path $PSScriptRoot 'run_gcl.ps1') -SuiteName acceptance_03 -Executable native_gcl_acceptance.exe
if($LASTEXITCODE -ne 0){throw 'Grid suite failed'}
& (Join-Path $PSScriptRoot 'build_gcl.ps1') -Driver native_gcl_control.f90 -Exe native_gcl_control.exe
if($LASTEXITCODE -ne 0){throw 'Control driver build failed'}
& (Join-Path $PSScriptRoot 'run_gcl.ps1') -SuiteName affine_control_static -OnlyCases @('m1_move0_L1_np1') -Executable native_gcl_control.exe -DriverFile native_gcl_control.f90
& (Join-Path $PSScriptRoot 'run_gcl.ps1') -SuiteName affine_control_moving -OnlyCases @('m1_move1_L1_np1') -Executable native_gcl_control.exe -DriverFile native_gcl_control.f90
