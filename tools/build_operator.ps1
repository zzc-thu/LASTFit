param([string]$Driver='',[switch]$Link,[string[]]$Additional=@(),[string]$BuildName='build_gcl',[switch]$FrozenProductionObjects)
$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
$build=Join-Path $repo $BuildName
if(-not(Test-Path -LiteralPath (Join-Path $build 'sf_cfd_global.mod'))){throw 'Build the production solver in this BuildName first.'}
$flags=@('/nologo','/Od','/fpp','/heap-arrays','/traceback','/Qmkl','/check:bounds')
Push-Location $build
try {
  foreach($source in @('Shared_Linear_Maps.f90','Shared_Boundary.f90','Unified_Primal.f90','Shared_Boundary_d.f90','Unified_Primal_d.f90')+$Additional) {
    $sourcePath=Join-Path $repo "src/$source"
    $objectPath=Join-Path $build ($source.Replace('.f90','.obj'))
    if($FrozenProductionObjects){if(-not(Test-Path -LiteralPath $objectPath)){throw "Frozen object missing: $source"};continue}
    if((Test-Path -LiteralPath $objectPath) -and (Get-Item $objectPath).LastWriteTime -gt (Get-Item $sourcePath).LastWriteTime){continue}
    Write-Output "Compiling $source"
    & mpiifort.bat @flags /c $sourcePath >> operator_build.log 2>&1
    if($LASTEXITCODE -ne 0){Get-Content operator_build.log -Tail 45;throw "Compile failed: $source"}
  }
  if($Driver){
    & mpiifort.bat @flags /c (Join-Path $repo 'tests/production_reference.f90') >> operator_build.log 2>&1
    if($LASTEXITCODE -ne 0){Get-Content operator_build.log -Tail 45;throw 'Reference compile failed'}
    & mpiifort.bat @flags /c (Join-Path $repo $Driver) >> operator_build.log 2>&1
    if($LASTEXITCODE -ne 0){Get-Content operator_build.log -Tail 45;throw 'Driver compile failed'}
    $declared=@(Get-Content -LiteralPath (Join-Path $repo 'src/Makefile') | ForEach-Object {if($_ -match '^\s+\$\(FC\).* -c ([A-Za-z0-9_]+\.f90)'){$Matches[1].Replace('.f90','.obj')}})
    $objects=@($declared | Where-Object {$_ -ne 'main.obj'} | Select-Object -Unique)
    $objects+='production_reference.obj'
    $objects+=([IO.Path]::GetFileNameWithoutExtension($Driver)+'.obj')
    & mpiifort.bat @flags '/exe:operator_test.exe' @objects '/link' '/STACK:67108864' >> operator_build.log 2>&1
    if($LASTEXITCODE -ne 0){Get-Content operator_build.log -Tail 45;throw 'Link failed'}
  }
} finally {Pop-Location}
