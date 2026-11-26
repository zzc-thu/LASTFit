param([string]$SuiteName='coarse_03')
$ErrorActionPreference='Stop'
$v4=Split-Path -Parent $PSScriptRoot
$repo=Join-Path $v4 'code/LASTFit_implicit_repair'
$out=Join-Path $v4 "results/production_preflight/$SuiteName"
if(Test-Path -LiteralPath $out){throw 'Refusing to overwrite preflight results'}
New-Item -ItemType Directory -Path $out|Out-Null
$exe=Join-Path $repo 'build_clean/case_preflight.exe'
$mpi='C:\Program Files (x86)\Intel\oneAPI\mpi\2021.11\bin\mpiexec.exe'
$env:I_MPI_FABRICS='shm';$env:OMP_NUM_THREADS='1';$env:MKL_NUM_THREADS='1'
$cases=@(
 @{kind='cylinder';source='inputs/production_designs_v4/C03_cylinder/L1/Config.cfg';grid=@(51,31,20)},
 @{kind='cone';source='inputs/production_designs_v4/C04_cone/L1/Config.cfg';grid=@(60,76,20)},
 @{kind='parabola';source='code/LASTFit_dd59ee8e59a3_baseline/example/parabolic_nonlinear/Config.cfg';grid=@(81,51,8)},
 @{kind='hifire_compact';source='code/LASTFit_dd59ee8e59a3_baseline/example/hifire5_acoustic/Config.cfg';grid=@(90,41,40)}
)
$records=@()
function Replace-Value([string]$text,[string]$key,[string]$value){
 $pat='(?im)(^\s*'+[regex]::Escape($key)+'\s*=\s*)[^,!\r\n]+'
 if(-not [regex]::IsMatch($text,$pat)){return $text}
 return [regex]::Replace($text,$pat,{param($m)$m.Groups[1].Value+$value}.GetNewClosure())
}
foreach($case in $cases){foreach($ranks in @(1,4)){
 $name="$($case.kind)_np$ranks";$dir=Join-Path $out $name;New-Item -ItemType Directory -Path $dir|Out-Null
 foreach($sub in @('INIT','RESU','RESU_STEADY','OUTPUT','TMP')){New-Item -ItemType Directory -Path (Join-Path $dir $sub)|Out-Null}
 $source=Join-Path $v4 $case.source
 if(-not(Test-Path -LiteralPath $source)){$source=Join-Path $v4 "inputs/preflight_reference/$($case.kind)/Config.cfg"}
 $config=[IO.File]::ReadAllText($source)
 $vals=@{TotalTimeSteps='0';IF_Continue_Calculate='0';AnalysisType='1';Select_Kind_Solver='3';Select_Kind_Precon_Solver='0';Nx=[string]$case.grid[0];Ny=[string]$case.grid[1];Nz=[string]$case.grid[2];npx0='1';npz0='1'}
 if($ranks -eq 4){$vals.npx0='2';$vals.npz0='2'}
 foreach($key in $vals.Keys){$config=Replace-Value $config $key $vals[$key]}
 [IO.File]::WriteAllText((Join-Path $dir 'Config.cfg'),$config,[Text.Encoding]::ASCII)
 $info=New-Object Diagnostics.ProcessStartInfo
 $info.FileName=$mpi;$info.Arguments="-n $ranks `"$exe`"";$info.WorkingDirectory=$dir
 $info.UseShellExecute=$false;$info.CreateNoWindow=$true;$info.RedirectStandardOutput=$true;$info.RedirectStandardError=$true
 $process=New-Object Diagnostics.Process;$process.StartInfo=$info
 $timer=[Diagnostics.Stopwatch]::StartNew();[void]$process.Start()
 $stdout=$process.StandardOutput.ReadToEndAsync();$stderr=$process.StandardError.ReadToEndAsync()
 if(-not $process.WaitForExit(180000)){& taskkill.exe /PID $process.Id /T /F|Out-Null;throw "Preflight timeout: $name"}
 $timer.Stop();[IO.File]::WriteAllText((Join-Path $dir 'stdout.log'),$stdout.Result)
 [IO.File]::WriteAllText((Join-Path $dir 'stderr.log'),$stderr.Result)
 $records+=@{case=$name;source_config=$case.source;grid=$case.grid;ranks=$ranks;exit_code=$process.ExitCode;seconds=$timer.Elapsed.TotalSeconds;time_steps=0}
 $records|ConvertTo-Json -Depth 4|Set-Content -LiteralPath (Join-Path $out 'run_records.json') -Encoding utf8
 Write-Output "$name zero-step preflight: exit $($process.ExitCode)"
 if($process.ExitCode -ne 0){Get-Content (Join-Path $dir 'stdout.log') -Tail 10;Get-Content (Join-Path $dir 'stderr.log') -Tail 16;throw 'Preflight failed'}
}}
