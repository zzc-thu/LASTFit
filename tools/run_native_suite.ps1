param([string]$SuiteName='acceptance',[string]$BuildName='build_repaired',[string[]]$OnlyCases=@(),[string]$FixtureSource='tests/native_taylor.f90',[double]$UpstreamDirectionScale=1,[int]$MaxSecondsPerCase=180)
$ErrorActionPreference='Stop'
function Get-Sha256([string]$Path){
 $stream=[IO.File]::OpenRead($Path)
 $algorithm=[Security.Cryptography.SHA256]::Create()
 try{return [BitConverter]::ToString($algorithm.ComputeHash($stream)).Replace('-','').ToLower()}
 finally{$stream.Dispose();$algorithm.Dispose()}
}
$repo=Split-Path -Parent $PSScriptRoot
$v4=Split-Path -Parent (Split-Path -Parent $repo)
$exe=Join-Path $repo "$BuildName/operator_test.exe"
$mpi='C:\Program Files (x86)\Intel\oneAPI\mpi\2021.11\bin\mpiexec.exe'
$results=Join-Path $v4 "results/operator_taylor/$SuiteName"
if(Test-Path -LiteralPath $results){throw 'Refusing to overwrite an existing suite; choose a new SuiteName.'}
New-Item -ItemType Directory -Path $results -Force | Out-Null
$env:I_MPI_FABRICS='shm'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$cases=@(
 @{name='model1_low_np1';model=1;high=0;np=1;scheme=5;twall=2},
 @{name='model4_low_np1';model=4;high=0;np=1;scheme=5;twall=2},
 @{name='model1_low_np2';model=1;high=0;np=2;scheme=5;twall=2},
 @{name='model4_low_np2';model=4;high=0;np=2;scheme=5;twall=2},
 @{name='model1_low_np4';model=1;high=0;np=4;scheme=5;twall=2},
 @{name='model4_low_np4';model=4;high=0;np=4;scheme=5;twall=2},
 @{name='model1_high_np1';model=1;high=1;np=1;scheme=5;twall=2},
 @{name='model4_high_np1';model=4;high=1;np=1;scheme=5;twall=2},
 @{name='model1_high_np4';model=1;high=1;np=4;scheme=5;twall=2},
 @{name='model4_high_np4';model=4;high=1;np=4;scheme=5;twall=2},
 @{name='model4_adiabatic_np1';model=4;high=0;np=1;scheme=5;twall=-1},
 @{name='model1_first_order_np1';model=1;high=0;np=1;scheme=1;twall=2},
 @{name='model4_first_order_np1';model=4;high=0;np=1;scheme=1;twall=2}
)
if($OnlyCases.Count){$cases=@($cases | Where-Object {$_.name -in $OnlyCases});if(-not $cases.Count){throw 'No requested cases match the native suite.'}}
$hashes=@{}
foreach($file in @(Get-ChildItem (Join-Path $repo 'src') -Filter '*.f90')+@(Get-ChildItem (Join-Path $repo 'tests') -Filter '*.f90')){
 $key=$file.FullName.Substring($repo.Length+1)
 $hashes[$key]=Get-Sha256 $file.FullName
}
$protected=@{}
foreach($file in Get-ChildItem (Join-Path $v4 'Figure') -File){$protected[$file.Name]=Get-Sha256 $file.FullName}
$metadata=[ordered]@{baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13';exe_sha256=(Get-Sha256 $exe);source_sha256=$hashes;figures_before=$protected;cases=$cases;compiler_flags='/Od /check:bounds /traceback /heap-arrays';fixture='Synthetic smooth parabola / elliptic paraboloid, not a converged production flow';grid_regular=@(25,17,16);grid_polar=@(24,17,16);taylor_steps='10**(-k), k=0..7';directions=@('Q','H','V','Q+H+V','upstream state and material-time derivative');ghost_seeds='Intentionally inconsistent; overwritten by real MPI and polar maps';frequency_policy='No post-processing, scientific figures, sampling settings or frequency parameters changed';completed=$false}
$metadata['active_fixture']=$FixtureSource
$metadata['upstream_direction_scale']=$UpstreamDirectionScale
$metadata | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $results 'suite_metadata.json') -Encoding utf8
foreach($case in $cases){
 $where=Join-Path $results $case.name
 New-Item -ItemType Directory -Path $where -Force | Out-Null
 $case | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $where 'case.json') -Encoding utf8
 Write-Output "Running $($case.name)"
 Push-Location $where
 try{
  $startInfo=New-Object Diagnostics.ProcessStartInfo
  $startInfo.FileName=$mpi
  $startInfo.Arguments='-n '+$case.np+' "'+$exe+'" '+$case.model+' '+$case.high+' '+$case.scheme+' '+$case.twall
  $startInfo.WorkingDirectory=$where
  $startInfo.UseShellExecute=$false
  $startInfo.CreateNoWindow=$true
  $startInfo.RedirectStandardOutput=$true
  $startInfo.RedirectStandardError=$true
  $process=New-Object Diagnostics.Process
  $process.StartInfo=$startInfo
  [void]$process.Start()
  $stdout=$process.StandardOutput.ReadToEndAsync()
  $stderr=$process.StandardError.ReadToEndAsync()
  if(-not $process.WaitForExit($MaxSecondsPerCase*1000)){
    & taskkill.exe /PID $process.Id /T /F | Out-Null
    throw "Native Taylor case timed out: $($case.name)"
  }
  $returnCode=$process.ExitCode
  [IO.File]::WriteAllText((Join-Path $where 'run.log'),$stdout.Result+"`r`n"+$stderr.Result)
  $process.Dispose()
  if($returnCode -ne 0){Get-Content -LiteralPath run.log -Tail 28;throw "Native case failed ($returnCode): $($case.name)"}
  foreach($name in @('taylor.csv','equivalence.csv','coverage.csv','outlet_contract.csv','lns_entry.csv','stage_smoke.csv','base.bin','joint_jvp.bin')){if(-not(Test-Path -LiteralPath $name)){throw "Missing $name in $($case.name)"}}
  Write-Output "Completed $($case.name)"
 }finally{Pop-Location}
}
foreach($entry in $hashes.GetEnumerator()){
 if((Get-Sha256 (Join-Path $repo $entry.Key)) -ne $entry.Value){throw "Source changed while running: $($entry.Key)"}
}
foreach($entry in $protected.GetEnumerator()){
 if((Get-Sha256 (Join-Path $v4 "Figure/$($entry.Key)")) -ne $entry.Value){throw "Scientific figure changed: $($entry.Key)"}
}
$metadata.completed=$true
$metadata | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $results 'suite_metadata.json') -Encoding utf8
Write-Output "Native suite completed: $results"
