$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
$source=Join-Path $repo 'build_gcl'
$target=Join-Path $repo 'build_taylor'
if(Test-Path -LiteralPath $target){throw 'Taylor build exists; preserve it and choose a new build name.'}
New-Item -ItemType Directory -Path $target | Out-Null
foreach($p in Get-ChildItem -LiteralPath $source -File | Where-Object {$_.Extension -in @('.obj','.mod')}){
 Copy-Item -LiteralPath $p.FullName -Destination (Join-Path $target $p.Name)
}
& (Join-Path $PSScriptRoot 'build_operator.ps1') -BuildName build_taylor -FrozenProductionObjects -Driver 'tests/native_taylor.f90'
if($LASTEXITCODE -ne 0){throw 'Taylor driver build failed'}
& (Join-Path $PSScriptRoot 'run_native_suite.ps1') -BuildName build_taylor -SuiteName acceptance_gcl_01
if($LASTEXITCODE -ne 0){throw 'Taylor suite failed'}
