param([string]$SuiteName='initial',[string[]]$OnlyCases=@(),[string]$Executable='native_gcl.exe',[string]$DriverFile='native_gcl.f90')
$ErrorActionPreference='Stop'
$case=Split-Path -Parent $PSScriptRoot
$v4=Split-Path -Parent (Split-Path -Parent $case)
$repo=Join-Path $v4 'code/LASTFit_gcl_repair'
$exe=Join-Path $case "build/$Executable"
$mpi='C:\Program Files (x86)\Intel\oneAPI\mpi\2021.11\bin\mpiexec.exe'
$suite=Join-Path $case "runs/$SuiteName"
if(Test-Path -LiteralPath $suite){throw 'Refusing to overwrite a prior C02 run.'}
New-Item -ItemType Directory -Path $suite -Force | Out-Null
function Sha([string]$Path){
 $stream=[IO.File]::OpenRead($Path);$algorithm=[Security.Cryptography.SHA256]::Create()
 try{return [BitConverter]::ToString($algorithm.ComputeHash($stream)).Replace('-','').ToLower()}
 finally{$stream.Dispose();$algorithm.Dispose()}
}
$cases=@()
foreach($model in @(1,4)){
 foreach($moving in @(0,1)){
  foreach($level in @(1,2,3)){
   foreach($np in @(1,4)){
    $cases+=@{name="m${model}_move${moving}_L${level}_np${np}";model=$model;moving=$moving;level=$level;np=$np;dtfactor=1}
   }
  }
 }
}
$cases+=@{name='m4_move1_L3_np1_dt_half';model=4;moving=1;level=3;np=1;dtfactor=2}
if($OnlyCases.Count){$cases=@($cases | Where-Object {$_.name -in $OnlyCases});if(-not $cases.Count){throw 'No requested cases match.'}}
$source=@{}
foreach($file in Get-ChildItem (Join-Path $repo 'src') -File){$source[$file.Name]=Sha $file.FullName}
$figures=@{}
foreach($file in Get-ChildItem (Join-Path $v4 'Figure') -File){$figures[$file.Name]=Sha $file.FullName}
$record=[ordered]@{baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13';production_sources=$source;scientific_figures=$figures;driver_sha256=(Sha (Join-Path $PSScriptRoot $DriverFile));driver_file=$DriverFile;executable=$Executable;exe_sha256=(Sha $exe);cases=$cases;completed=$false;scope='C02 isolated native inviscid metric/free-stream test, not no-slip or RH physical boundary simulation';compiler_flags='/Od /check:bounds /traceback /heap-arrays';frequency_postprocessing_changed=$false}
$record | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $suite 'run_manifest.json') -Encoding utf8
$env:I_MPI_FABRICS='shm';$env:OMP_NUM_THREADS='1';$env:MKL_NUM_THREADS='1'
foreach($item in $cases){
 $where=Join-Path $suite $item.name
 New-Item -ItemType Directory -Path $where -Force | Out-Null
 $item | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $where 'case.json') -Encoding utf8
 Write-Output "Running C02 $($item.name)"
 $startInfo=New-Object Diagnostics.ProcessStartInfo
 $startInfo.FileName=$mpi
 $startInfo.Arguments='-n '+$item.np+' "'+$exe+'" '+$item.model+' '+$item.level+' '+$item.moving+' '+$item.dtfactor
 $startInfo.WorkingDirectory=$where;$startInfo.UseShellExecute=$false;$startInfo.CreateNoWindow=$true
 $startInfo.RedirectStandardOutput=$true;$startInfo.RedirectStandardError=$true
 $process=New-Object Diagnostics.Process;$process.StartInfo=$startInfo
 [void]$process.Start();$stdout=$process.StandardOutput.ReadToEndAsync();$stderr=$process.StandardError.ReadToEndAsync()
 $process.WaitForExit();$code=$process.ExitCode
 [IO.File]::WriteAllText((Join-Path $where 'run.log'),$stdout.Result+"`r`n"+$stderr.Result)
 $process.Dispose()
 if($code -ne 0){Get-Content -LiteralPath (Join-Path $where 'run.log') -Tail 35;throw "C02 native exit $code in $($item.name)"}
 foreach($name in @('completed.json','metrics.csv','initial_rhs.bin','final_drift.bin')){if(-not(Test-Path -LiteralPath (Join-Path $where $name))){throw "Missing C02 output $name"}}
 Write-Output "Completed C02 $($item.name)"
}
foreach($entry in $source.GetEnumerator()){if((Sha (Join-Path $repo "src/$($entry.Key)")) -ne $entry.Value){throw 'Production source changed during diagnostic'}}
foreach($entry in $figures.GetEnumerator()){if((Sha (Join-Path $v4 "Figure/$($entry.Key)")) -ne $entry.Value){throw 'Scientific figure changed during diagnostic'}}
$record.completed=$true
$record | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath (Join-Path $suite 'run_manifest.json') -Encoding utf8
Write-Output "C02 suite completed: $suite"
