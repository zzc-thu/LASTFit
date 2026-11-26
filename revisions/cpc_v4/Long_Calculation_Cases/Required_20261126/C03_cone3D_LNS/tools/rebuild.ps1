$ErrorActionPreference='Stop'
$caseDir=Split-Path -Parent $PSScriptRoot
$target=Join-Path $caseDir 'rebuild_source'
if(Test-Path -LiteralPath $target){throw 'Preserve existing build; use another case copy'}
Expand-Archive -LiteralPath (Join-Path $caseDir 'source.zip') -DestinationPath $target
& (Join-Path $target 'tools/build_windows.ps1') -BuildName build_checked
if($LASTEXITCODE -ne 0){throw 'Checked solver build failed'}
& (Join-Path $target 'tools/link_native_driver.ps1') -Driver 'tests/production_probe.f90' -BuildName build_checked -ExeName production_probe.exe
Write-Output 'Independent checked build complete. Frozen bin/ was not replaced. Verify exact state/RHS before adopting an optimized build.'
