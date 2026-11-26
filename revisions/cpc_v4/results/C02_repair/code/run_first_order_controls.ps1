$ErrorActionPreference='Stop'
& (Join-Path $PSScriptRoot 'build_gcl.ps1') -Driver native_gcl_first_order.f90 -Exe native_gcl_first_order.exe
if($LASTEXITCODE -ne 0){throw 'First-order control build failed'}
& (Join-Path $PSScriptRoot 'run_gcl.ps1') -SuiteName first_order_controls -OnlyCases @('m1_move1_L1_np1','m1_move1_L1_np4','m4_move1_L1_np1','m4_move1_L1_np4') -Executable native_gcl_first_order.exe -DriverFile native_gcl_first_order.f90
