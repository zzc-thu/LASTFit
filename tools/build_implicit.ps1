param([switch]$CleanBuild,[string]$BuildName='build_implicit',[string]$Driver='')
$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
$build=Join-Path $repo $BuildName
New-Item -ItemType Directory -Path $build -Force | Out-Null
$lines=Get-Content -LiteralPath (Join-Path $repo 'src/Makefile')
$sources=@($lines | ForEach-Object {if($_ -match '^\s+\$\(FC\).* -c ([A-Za-z0-9_]+\.f90)'){$Matches[1]}})
$deps=@{}
foreach($line in $lines){if($line -match '^([A-Za-z0-9_]+)\.o:\s*(.*)$'){$deps[$Matches[1]+'.f90']=@([regex]::Matches($Matches[2],'([A-Za-z0-9_]+)\.o')|ForEach-Object{$_.Groups[1].Value+'.f90'})}}
$order=[Collections.Generic.List[string]]::new()
$seen=[Collections.Generic.HashSet[string]]::new([StringComparer]::OrdinalIgnoreCase)
function Visit([string]$name){if($seen.Contains($name)){return};foreach($dep in $deps[$name]){if($dep -in $sources){Visit $dep}};[void]$seen.Add($name);$order.Add($name)}
foreach($source in $sources){Visit $source}
$flags=@('/nologo','/Od','/fpp','/heap-arrays','/traceback','/Qmkl','/check:bounds')
$compile=if($CleanBuild){@($order)}else{@('Module_CFD.f90','Shared_Production.f90','Module_DPLUR.f90','Module_Krylov.f90','Module_LNS.f90','main.f90')}
Push-Location $build
try{
  # One compiler-wrapper invocation, preserving module dependency order.
  $inputs=@($compile | ForEach-Object {Join-Path $repo "src/$_"})
  & mpiifort.bat @flags /c @inputs >> implicit_build.log 2>&1
  if($LASTEXITCODE -ne 0){Get-Content implicit_build.log -Tail 45;throw 'Implicit compilation failed'}
  if($Driver){
    & mpiifort.bat @flags /c (Join-Path $repo $Driver) >> implicit_build.log 2>&1
    if($LASTEXITCODE -ne 0){Get-Content implicit_build.log -Tail 45;throw 'Driver compilation failed'}
  }
  $objects=@($order | Where-Object {-not $Driver -or $_ -ne 'main.f90'} | ForEach-Object {$_.Replace('.f90','.obj')})
  $exe=if($Driver){'implicit_test.exe'}else{'SFSolver.exe'}
  if($Driver){$objects+=([IO.Path]::GetFileNameWithoutExtension($Driver)+'.obj')}
  & mpiifort.bat @flags "/exe:$exe" @objects '/link' '/STACK:67108864' >> implicit_build.log 2>&1
  if($LASTEXITCODE -ne 0){Get-Content implicit_build.log -Tail 45;throw 'Implicit link failed'}
  Write-Output "Build passed: $build/$exe"
}finally{Pop-Location}
