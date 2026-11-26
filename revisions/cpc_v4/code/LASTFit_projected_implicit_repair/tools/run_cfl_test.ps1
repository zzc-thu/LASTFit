$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
$v4=Split-Path -Parent (Split-Path -Parent $repo)
$build=Join-Path $repo 'build_cfl'
New-Item -ItemType Directory -Path $build -Force | Out-Null
$sources=@(Get-Content -LiteralPath (Join-Path $repo 'src/Makefile')|ForEach-Object{if($_ -match '^\s+\$\(FC\).* -c ([A-Za-z0-9_]+\.f90)'){$Matches[1]}}|Select-Object -Unique)
$objects=@($sources|Where-Object{$_ -ne 'main.f90'}|ForEach-Object{$_.Replace('.f90','.obj')})
foreach($obj in $objects){Copy-Item -LiteralPath (Join-Path $repo "build_gcl/$obj") -Destination (Join-Path $build $obj) -Force}
foreach($m in Get-ChildItem -LiteralPath (Join-Path $repo 'build_gcl') -Filter '*.mod'){Copy-Item -LiteralPath $m.FullName -Destination (Join-Path $build $m.Name) -Force}
Push-Location $build
try{
 & mpiifort.bat /nologo /Od /fpp /heap-arrays /traceback /Qmkl /check:bounds /c (Join-Path $repo 'tests/native_cfl.f90') > build.log 2>&1
 if($LASTEXITCODE -ne 0){Get-Content build.log -Tail 25;throw 'CFL driver compile failed'}
 $linkObjects=@(@($objects)+@('native_cfl.obj')|Sort-Object)
 & mpiifort.bat /nologo /Od /heap-arrays /traceback /Qmkl /check:bounds /exe:native_cfl.exe @linkObjects /link /STACK:67108864 >> build.log 2>&1
 if($LASTEXITCODE -ne 0){Get-Content build.log -Tail 25;throw 'CFL driver link failed'}
}finally{Pop-Location}
$env:I_MPI_FABRICS='shm';$env:OMP_NUM_THREADS='1';$env:MKL_NUM_THREADS='1'
$mpi='C:\Program Files (x86)\Intel\oneAPI\mpi\2021.11\bin\mpiexec.exe'
foreach($model in @(1,4)){foreach($ranks in @(1,4)){
 $path=Join-Path $v4 "results/CFL_contract/m${model}_np${ranks}"
 if(Test-Path -LiteralPath $path){throw 'Preserve existing CFL evidence; select a new suite name.'}
 New-Item -ItemType Directory -Path $path -Force | Out-Null
 Push-Location $path
 try{& $mpi -n $ranks (Join-Path $build 'native_cfl.exe') $model 0 5 2 > run.log 2>&1
  if($LASTEXITCODE -ne 0){Get-Content run.log -Tail 20;throw 'CFL contract failed'}
 }finally{Pop-Location}
 Write-Output "CFL contract completed model=$model ranks=$ranks"
}}
