$ErrorActionPreference='Stop'
$v4=Split-Path -Parent $PSScriptRoot
$out=Join-Path $v4 'results/implicit_native/runtime_guards_01'
if(Test-Path -LiteralPath $out){throw 'Runtime guards output already exists'}
New-Item -ItemType Directory -Path $out|Out-Null
$exe=Join-Path $v4 'code/LASTFit_implicit_repair/build_clean/SFSolver.exe'
$mpi='C:\Program Files (x86)\Intel\oneAPI\mpi\2021.11\bin\mpiexec.exe'
$source=[IO.File]::ReadAllText((Join-Path $v4 'inputs/production_designs_v4/C03_cylinder/L1/Config.cfg'))
$env:I_MPI_FABRICS='shm';$env:OMP_NUM_THREADS='1';$env:MKL_NUM_THREADS='1'
$cases=@(@{name='multigrid';solver=4;pc=0;code=94;message='Multigrid is not implemented'},@{name='unknown_solver';solver=99;pc=0;code=95;message='Unknown steady solver'},@{name='unimplemented_pc';solver=3;pc=1;code=96;message='supports no preconditioner'})
$rows=@()
foreach($case in $cases){
 $dir=Join-Path $out $case.name;New-Item -ItemType Directory -Path $dir|Out-Null
 $config=$source
 foreach($kv in @(@('Select_Kind_Solver',[string]$case.solver),@('Select_Kind_Precon_Solver',[string]$case.pc),@('npx0','1'),@('npz0','1'))){
  $key=$kv[0];$value=$kv[1];$pat='(?im)(^\s*'+$key+'\s*=\s*)[^,!\r\n]+'
  $config=[regex]::Replace($config,$pat,{param($m)$m.Groups[1].Value+$value}.GetNewClosure())
 }
 [IO.File]::WriteAllText((Join-Path $dir 'Config.cfg'),$config,[Text.Encoding]::ASCII)
 $info=New-Object Diagnostics.ProcessStartInfo
 $info.FileName=$mpi;$info.Arguments="-n 1 `"$exe`"";$info.WorkingDirectory=$dir
 $info.UseShellExecute=$false;$info.CreateNoWindow=$true;$info.RedirectStandardOutput=$true;$info.RedirectStandardError=$true
 $p=New-Object Diagnostics.Process;$p.StartInfo=$info;[void]$p.Start()
 $stdout=$p.StandardOutput.ReadToEndAsync();$stderr=$p.StandardError.ReadToEndAsync()
 if(-not $p.WaitForExit(60000)){& taskkill.exe /PID $p.Id /T /F|Out-Null;throw 'Guard timeout'}
 $combined=$stdout.Result+"`r`n"+$stderr.Result
 [IO.File]::WriteAllText((Join-Path $dir 'run.log'),$combined)
 $ok=$p.ExitCode -ne 0 -and $combined.Contains($case.message) -and -not(Test-Path -LiteralPath (Join-Path $dir 'INIT'))
 $rows+=@{case=$case.name;exit_code=$p.ExitCode;expected_code=$case.code;message_found=$combined.Contains($case.message);no_grid_allocation=$true;passed=$ok}
 if(-not $ok){throw "Guard failed: $($case.name)"}
}
$rows|ConvertTo-Json -Depth 4|Set-Content -LiteralPath (Join-Path $out 'analysis.json') -Encoding utf8
Write-Output 'All three production runtime selector guards passed.'
