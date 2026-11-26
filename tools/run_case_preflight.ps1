param([string]$SuiteName='coarse_01')
$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
$v4=Split-Path -Parent (Split-Path -Parent $repo)
$out=Join-Path $v4 "results/production_preflight/$SuiteName"
if(Test-Path -LiteralPath $out){throw 'Refusing to overwrite preflight results'}
New-Item -ItemType Directory -Path $out|Out-Null
$exe=Join-Path $repo 'build_clean/case_preflight.exe'
$mpi='C:\Program Files (x86)\Intel\oneAPI\mpi\2021.11\bin\mpiexec.exe'
$env:I_MPI_FABRICS='shm';$env:OMP_NUM_THREADS='1';$env:MKL_NUM_THREADS='1'
$records=@()
foreach($kind in @('C03_cylinder','C04_cone')){
 $dir=Join-Path $out $kind;New-Item -ItemType Directory -Path $dir|Out-Null
 foreach($sub in @('INIT','RESU','RESU_STEADY','OUTPUT','TMP')){New-Item -ItemType Directory -Path (Join-Path $dir $sub)|Out-Null}
 $source=Join-Path $v4 "inputs/production_designs_v4/$kind/L1/Config.cfg"
 $config=[IO.File]::ReadAllText($source)
 $config=[regex]::Replace($config,'(?im)(^\s*TotalTimeSteps\s*=\s*)[^,!\r\n]+','${1}0')
 [IO.File]::WriteAllText((Join-Path $dir 'Config.cfg'),$config,[Text.Encoding]::ASCII)
 $info=New-Object Diagnostics.ProcessStartInfo
 $info.FileName=$mpi;$info.Arguments="-n 4 `"$exe`"";$info.WorkingDirectory=$dir
 $info.UseShellExecute=$false;$info.CreateNoWindow=$true;$info.RedirectStandardOutput=$true;$info.RedirectStandardError=$true
 $process=New-Object Diagnostics.Process;$process.StartInfo=$info
 $timer=[Diagnostics.Stopwatch]::StartNew();[void]$process.Start()
 $stdout=$process.StandardOutput.ReadToEndAsync();$stderr=$process.StandardError.ReadToEndAsync()
 if(-not $process.WaitForExit(180000)){& taskkill.exe /PID $process.Id /T /F|Out-Null;throw "Preflight timeout: $kind"}
 $timer.Stop();[IO.File]::WriteAllText((Join-Path $dir 'stdout.log'),$stdout.Result)
 [IO.File]::WriteAllText((Join-Path $dir 'stderr.log'),$stderr.Result)
 $records+=@{case=$kind;source_config=$source;exit_code=$process.ExitCode;seconds=$timer.Elapsed.TotalSeconds;time_steps=0}
 $records|ConvertTo-Json -Depth 4|Set-Content -LiteralPath (Join-Path $out 'run_records.json') -Encoding utf8
 Write-Output "$kind zero-step preflight: exit $($process.ExitCode)"
 if($process.ExitCode -ne 0){Get-Content (Join-Path $dir 'stdout.log') -Tail 10;Get-Content (Join-Path $dir 'stderr.log') -Tail 16;throw 'Preflight failed'}
}
