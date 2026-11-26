param([string]$BuildName='build_optimized_R18',[string]$Driver='', [switch]$CoreOnly, [switch]$SkipCompile,[string[]]$OnlySources=@())
$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
$build=Join-Path $repo $BuildName
New-Item -ItemType Directory -Path $build -Force | Out-Null
$makefile=Get-Content -LiteralPath (Join-Path $repo 'src/Makefile')
$sources=@($makefile | ForEach-Object {if($_ -match '^\s+\$\(FC\).* -c ([A-Za-z0-9_]+\.f90)'){$Matches[1]}})
$dependencies=@{}
foreach($line in $makefile){if($line -match '^([A-Za-z0-9_]+)\.o:\s*(.*)$'){$dependencies[$Matches[1]+'.f90']=@([regex]::Matches($Matches[2],'([A-Za-z0-9_]+)\.o')|ForEach-Object{$_.Groups[1].Value+'.f90'})}}
$ordered=[Collections.Generic.List[string]]::new()
$visited=[Collections.Generic.HashSet[string]]::new([StringComparer]::OrdinalIgnoreCase)
function Visit([string]$name){if($visited.Contains($name)){return};foreach($dependency in $dependencies[$name]){if($dependency -in $sources){Visit $dependency}};[void]$visited.Add($name);$ordered.Add($name)}
foreach($name in $sources){Visit $name}
$flags=@('/nologo','/O2','/fp:precise','/fpp','/heap-arrays','/traceback','/Qmkl')
Push-Location $build
try{
 if(-not $SkipCompile){foreach($source in $ordered){if($CoreOnly -and $source -eq 'main.f90'){continue};if($OnlySources.Count -and $source -notin $OnlySources){continue};Write-Output "Compiling $source"; $ErrorActionPreference='Continue'; & mpiifort.bat @flags /c (Join-Path $repo "src/$source") >> build.log 2>&1; $ErrorActionPreference='Stop';if($LASTEXITCODE -ne 0){Get-Content build.log -Tail 30;throw "Compile failed: $source"}}}
 if($Driver){& mpiifort.bat @flags /c (Join-Path $repo $Driver) >> build.log 2>&1;if($LASTEXITCODE -ne 0){Get-Content build.log -Tail 30;throw 'Driver compile failed'}}
 # Link only declared production units; a previous native-test build may have
 # left a second MAIN and reference objects in this directory.
 $objects=@($ordered | Where-Object {(-not $Driver -or $_ -ne 'main.f90')} | ForEach-Object {$_.Replace('.f90','.obj')})
 if($Driver){$objects+=([IO.Path]::GetFileNameWithoutExtension($Driver)+'.obj')}
 $exe=if($Driver){'operator_test.exe'}else{'SFSolver.exe'}
 & mpiifort.bat @flags "/exe:$exe" @objects '/link' '/STACK:67108864' >> build.log 2>&1
 if($LASTEXITCODE -ne 0){Get-Content build.log -Tail 30;throw 'Link failed'}
 Write-Output "Build passed: $build\$exe"
}finally{Pop-Location}
