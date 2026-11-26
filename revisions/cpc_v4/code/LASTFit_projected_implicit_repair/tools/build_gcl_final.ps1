$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
& (Join-Path $PSScriptRoot 'build_windows.ps1') -BuildName build_gcl -OnlySources @('Unified_Primal.f90','Unified_Primal_d.f90')
if($LASTEXITCODE -ne 0){throw 'Shared ALE operator compile failed'}
foreach($obj in @('Calculate_Jaco.obj','Unified_Primal.obj','Unified_Primal_d.obj')){
 Copy-Item -LiteralPath (Join-Path $repo "build_gcl/$obj") -Destination (Join-Path $repo "build_taylor/$obj") -Force
}
& (Join-Path $PSScriptRoot 'build_operator.ps1') -BuildName build_taylor -FrozenProductionObjects -Driver 'tests/native_taylor.f90'
if($LASTEXITCODE -ne 0){throw 'Taylor build failed'}
& (Join-Path $PSScriptRoot 'run_native_suite.ps1') -BuildName build_taylor -SuiteName acceptance_gcl_03
