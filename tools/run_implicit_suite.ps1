param([string]$SuiteName='acceptance_01',[string]$BuildName='build_clean',[int]$MaxSecondsPerCase=180,[string[]]$OnlyCases=@())
$ErrorActionPreference='Stop'
function Get-Sha256([string]$Path){
 $stream=[IO.File]::OpenRead($Path);$hash=[Security.Cryptography.SHA256]::Create()
 try{return [BitConverter]::ToString($hash.ComputeHash($stream)).Replace('-','').ToLower()}
 finally{$stream.Dispose();$hash.Dispose()}
}
$repo=Split-Path -Parent $PSScriptRoot
$v4=Split-Path -Parent (Split-Path -Parent $repo)
$out=Join-Path $v4 "results/implicit_native/$SuiteName"
if(Test-Path -LiteralPath $out){throw 'Refusing to overwrite an existing native suite'}
New-Item -ItemType Directory -Path $out | Out-Null
$exe=Join-Path $repo "$BuildName/implicit_test.exe"
$mpi='C:\Program Files (x86)\Intel\oneAPI\mpi\2021.11\bin\mpiexec.exe'
$env:I_MPI_FABRICS='shm';$env:OMP_NUM_THREADS='1';$env:MKL_NUM_THREADS='1'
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
if($OnlyCases.Count){$cases=@($cases|Where-Object{$_.name -in $OnlyCases})}
$hashes=@{}
foreach($f in @(Get-ChildItem (Join-Path $repo 'src') -Filter '*.f90')+@(Get-ChildItem (Join-Path $repo 'tests') -Filter '*.f90')){$hashes[$f.FullName.Substring($repo.Length+1)]=(Get-Sha256 $f.FullName)}
$manifest=[ordered]@{baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13';parent='LASTFit_gcl_repair';source=$repo;exe_sha256=(Get-Sha256 $exe);source_hashes=$hashes;cases=$cases;max_seconds_per_case=$MaxSecondsPerCase;grid_regular=@(13,9,8);grid_polar=@(12,9,8);scope='Native implicit algebra/adapters and one-step admissibility/cache checks; not production convergence';frequency_frozen=$true;completed=$false;records=@()}
$record=Join-Path $out 'run_manifest.json'
$manifest|ConvertTo-Json -Depth 8|Set-Content -LiteralPath $record -Encoding utf8
foreach($case in $cases){
 $dir=Join-Path $out $case.name;New-Item -ItemType Directory -Path $dir|Out-Null
 $info=New-Object Diagnostics.ProcessStartInfo
 $info.FileName=$mpi
 $info.Arguments="-n $($case.np) `"$exe`" $($case.model) $($case.high) $($case.scheme) $($case.twall)"
 $info.WorkingDirectory=$dir;$info.UseShellExecute=$false;$info.CreateNoWindow=$true
 $info.RedirectStandardOutput=$true;$info.RedirectStandardError=$true
 $process=New-Object Diagnostics.Process;$process.StartInfo=$info
 $timer=[Diagnostics.Stopwatch]::StartNew();[void]$process.Start()
 $stdout=$process.StandardOutput.ReadToEndAsync();$stderr=$process.StandardError.ReadToEndAsync()
 if(-not $process.WaitForExit($MaxSecondsPerCase*1000)){
   # Stop only this dedicated native-test launch tree.
   & taskkill.exe /PID $process.Id /T /F | Out-Null
   throw "Native case timed out: $($case.name)"
 }
 $timer.Stop()
 [IO.File]::WriteAllText((Join-Path $dir 'stdout.log'),$stdout.Result)
 [IO.File]::WriteAllText((Join-Path $dir 'stderr.log'),$stderr.Result)
 $manifest.records+=@{case=$case.name;exit_code=$process.ExitCode;elapsed_seconds=$timer.Elapsed.TotalSeconds}
 $manifest|ConvertTo-Json -Depth 8|Set-Content -LiteralPath $record -Encoding utf8
 Write-Output "$($case.name): exit $($process.ExitCode), $([math]::Round($timer.Elapsed.TotalSeconds,2)) s"
 if($process.ExitCode -ne 0){Get-Content -LiteralPath (Join-Path $dir 'stdout.log') -Tail 16;Get-Content -LiteralPath (Join-Path $dir 'stderr.log') -Tail 20;throw 'Native implicit test failed'}
}
$manifest.completed=$true
$manifest|ConvertTo-Json -Depth 8|Set-Content -LiteralPath $record -Encoding utf8
