$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
$build=Join-Path $repo 'build_taylor_resolved'
if(Test-Path -LiteralPath $build){throw 'Preserve previous resolved test build.'}
New-Item -ItemType Directory -Path $build | Out-Null
foreach($p in Get-ChildItem -LiteralPath (Join-Path $repo 'build_gcl') -File | Where-Object {$_.Extension -in @('.obj','.mod')}){
 Copy-Item -LiteralPath $p.FullName -Destination (Join-Path $build $p.Name)
}
& (Join-Path $PSScriptRoot 'build_operator.ps1') -BuildName build_taylor_resolved -FrozenProductionObjects -Driver 'tests/native_taylor_resolved.f90'
if($LASTEXITCODE -ne 0){throw 'Resolved fixture build failed'}
& (Join-Path $PSScriptRoot 'run_native_suite.ps1') -BuildName build_taylor_resolved -SuiteName acceptance_gcl_04 -FixtureSource 'tests/native_taylor_resolved.f90' -UpstreamDirectionScale 10
