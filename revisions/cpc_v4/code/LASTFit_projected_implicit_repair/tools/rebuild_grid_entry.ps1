$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
$build=Join-Path $repo 'build_clean'
$flags=@('/nologo','/Od','/fpp','/heap-arrays','/traceback','/Qmkl','/check:bounds')
Push-Location $build
try{
 & mpiifort.bat @flags /c (Join-Path $repo 'src/Initial_Grid.f90') (Join-Path $repo 'tests/native_case_preflight.f90') >> grid_rebuild.log 2>&1
 if($LASTEXITCODE -ne 0){Get-Content grid_rebuild.log -Tail 40;throw 'Grid entry compilation failed'}
 $objects=@(Get-Content -LiteralPath (Join-Path $repo 'src/Makefile')|ForEach-Object{if($_ -match '^\s+\$\(FC\).* -c ([A-Za-z0-9_]+\.f90)'){$Matches[1].Replace('.f90','.obj')}}|Select-Object -Unique)
 & mpiifort.bat @flags '/exe:SFSolver.exe' @objects '/link' '/STACK:67108864' >> grid_rebuild.log 2>&1
 if($LASTEXITCODE -ne 0){Get-Content grid_rebuild.log -Tail 40;throw 'Production relink failed'}
 $testObjects=@($objects|Where-Object{$_ -ne 'main.obj'})+@('native_case_preflight.obj')
 & mpiifort.bat @flags '/exe:case_preflight.exe' @testObjects '/link' '/STACK:67108864' >> grid_rebuild.log 2>&1
 if($LASTEXITCODE -ne 0){Get-Content grid_rebuild.log -Tail 40;throw 'Preflight relink failed'}
 Write-Output 'Production and preflight grid entry rebuilt.'
}finally{Pop-Location}
