$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
& (Join-Path $PSScriptRoot 'build_windows.ps1') -BuildName build_gcl -OnlySources @('Calculate_Jaco.f90')
if($LASTEXITCODE -ne 0){throw 'Geometry adapter compile failed'}
Copy-Item -LiteralPath (Join-Path $repo 'build_gcl/Calculate_Jaco.obj') -Destination (Join-Path $repo 'build_taylor/Calculate_Jaco.obj') -Force
$objects=@(Get-Content -LiteralPath (Join-Path $repo 'src/Makefile') | ForEach-Object {if($_ -match '^\s+\$\(FC\).* -c ([A-Za-z0-9_]+\.f90)'){$Matches[1].Replace('.f90','.obj')}} | Where-Object {$_ -ne 'main.obj'} | Select-Object -Unique)
$objects+=@('production_reference.obj','native_taylor.obj')
$objects=@($objects|Sort-Object)
Push-Location (Join-Path $repo 'build_taylor')
try{& mpiifort.bat /nologo /Od /fpp /heap-arrays /traceback /Qmkl /check:bounds '/exe:operator_test.exe' @objects '/link' '/STACK:67108864' >> operator_build.log 2>&1
 if($LASTEXITCODE -ne 0){throw 'Taylor relink failed'}
}finally{Pop-Location}
& (Join-Path $PSScriptRoot 'run_native_suite.ps1') -BuildName build_taylor -SuiteName acceptance_gcl_02
