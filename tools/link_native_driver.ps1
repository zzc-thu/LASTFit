param([string]$Driver,[string]$BuildName='build_clean',[string]$ExeName='case_preflight.exe')
$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
$build=Join-Path $repo $BuildName
$flags=@('/nologo','/Od','/fpp','/heap-arrays','/traceback','/Qmkl','/check:bounds')
Push-Location $build
try{
 & mpiifort.bat @flags /c (Join-Path $repo $Driver) >> native_link.log 2>&1
 if($LASTEXITCODE -ne 0){Get-Content native_link.log -Tail 35;throw 'Driver compile failed'}
 $objects=@(Get-Content -LiteralPath (Join-Path $repo 'src/Makefile')|ForEach-Object{if($_ -match '^\s+\$\(FC\).* -c ([A-Za-z0-9_]+\.f90)'){$Matches[1].Replace('.f90','.obj')}}|Where-Object{$_ -ne 'main.obj'}|Select-Object -Unique)
 $objects+=([IO.Path]::GetFileNameWithoutExtension($Driver)+'.obj')
 & mpiifort.bat @flags "/exe:$ExeName" @objects '/link' '/STACK:67108864' >> native_link.log 2>&1
 if($LASTEXITCODE -ne 0){Get-Content native_link.log -Tail 35;throw 'Driver link failed'}
 Write-Output "Linked $build/$ExeName"
}finally{Pop-Location}
