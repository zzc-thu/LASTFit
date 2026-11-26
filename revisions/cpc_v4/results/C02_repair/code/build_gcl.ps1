param([switch]$LinkOnly,[string]$Driver='native_gcl.f90',[string]$Exe='native_gcl.exe')
$ErrorActionPreference='Stop'
$code=$PSScriptRoot
$case=Split-Path -Parent $code
$v4=Split-Path -Parent (Split-Path -Parent $case)
$repo=Join-Path $v4 'code/LASTFit_gcl_repair'
$objectsDir=Join-Path $repo 'build_gcl'
$build=Join-Path $case 'build'
New-Item -ItemType Directory -Path $build -Force | Out-Null
$flags=@('/nologo','/Od','/fpp','/heap-arrays','/traceback','/Qmkl','/check:bounds',('/I'+$objectsDir))
Push-Location $build
try{
 if(-not $LinkOnly){
  $ErrorActionPreference='Continue'
  & mpiifort.bat @flags /c (Join-Path $code $Driver) > build.log 2>&1
  $ErrorActionPreference='Stop'
  if($LASTEXITCODE -ne 0){Get-Content build.log -Tail 35;throw 'C02 driver compile failed'}
 }
 $sources=@(Get-Content -LiteralPath (Join-Path $repo 'src/Makefile') | ForEach-Object {if($_ -match '^\s+\$\(FC\).* -c ([A-Za-z0-9_]+\.f90)'){$Matches[1]}} | Select-Object -Unique)
 $objects=@($sources | Where-Object {$_ -ne 'main.f90'} | ForEach-Object {$_.Replace('.f90','.obj')})
 # Intel's internal IPO linker loses absolute Unicode object filenames here.
 # Link verified local copies by basename, preserving production build inputs.
 foreach($object in $objects){Copy-Item -LiteralPath (Join-Path $objectsDir $object) -Destination (Join-Path $build $object) -Force}
 $ErrorActionPreference='Continue'
 # Match the production link ordering and MPI wrapper with local basenames.
 $driverObject=[IO.Path]::GetFileNameWithoutExtension($Driver)+'.obj'
 $linkObjects=@(@($driverObject)+$objects | Sort-Object)
 Write-Output "C02 linking $($linkObjects.Count) objects; first $($linkObjects[0])"
 & mpiifort.bat @flags "/exe:$Exe" @linkObjects '/link' '/STACK:67108864' >> build.log 2>&1
 $ErrorActionPreference='Stop'
 if($LASTEXITCODE -ne 0){Get-Content build.log -Tail 35;throw 'C02 link failed'}
 Write-Output "Built $build/$Exe without changing production objects."
}finally{Pop-Location}
