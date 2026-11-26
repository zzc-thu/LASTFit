param(
 [ValidateSet('Verify','Prepare','Preflight','Pilot','Run','CheckpointProbe')][string]$Action='Verify',
 [string]$Python='', [string]$MpiExe='', [int]$PilotSteps=200, [int]$PilotMaxSeconds=300,
 [switch]$AllowOversubscription
)
$ErrorActionPreference='Stop'
$caseDir=$PSScriptRoot
function Invoke-Helper([string]$Verb) {
 & $Python -B -S (Join-Path $caseDir 'tools/case_tools.py') $Verb --case $caseDir
 if($LASTEXITCODE -ne 0){throw "Case check failed: $Verb"}
}
function Get-Sha([string]$p){
 $s=[IO.File]::OpenRead($p);$h=[Security.Cryptography.SHA256]::Create()
 try{return [BitConverter]::ToString($h.ComputeHash($s)).Replace('-','').ToLower()}
 finally{$s.Dispose();$h.Dispose()}
}
if(-not $Python){
 $pc=Get-Command python -ErrorAction SilentlyContinue
 if($pc){$Python=$pc.Source}elseif(Test-Path -LiteralPath 'E:\Tools\Python312\python.exe'){$Python='E:\Tools\Python312\python.exe'}else{throw 'Set -Python to a real Python 3 executable'}
}
Invoke-Helper 'verify'
$meta=Get-Content -LiteralPath (Join-Path $caseDir 'case.json') -Raw -Encoding UTF8|ConvertFrom-Json
if($Action -eq 'Verify'){return}
if($Action -eq 'Prepare'){Invoke-Helper 'prepare';return}
if(-not $MpiExe){
 $mc=Get-Command mpiexec -ErrorAction SilentlyContinue
 if($mc){$MpiExe=$mc.Source}else{$MpiExe='C:\Program Files (x86)\Intel\oneAPI\mpi\2021.11\bin\mpiexec.exe'}
}
if(-not(Test-Path -LiteralPath $MpiExe)){throw 'Set -MpiExe to an installed compatible MPI launcher'}
if(-not $AllowOversubscription -and $meta.ranks -gt [Environment]::ProcessorCount){throw 'MPI ranks exceed local CPU count. Run this case on the intended machine/cluster.'}
$env:OMP_NUM_THREADS='1';$env:MKL_NUM_THREADS='1'
$env:I_MPI_PIN='1'
# Do not force shared-memory-only fabrics: the large HIFiRE job may span nodes.
$exe=Join-Path $caseDir 'bin/SFSolver.exe'
$where=$caseDir;$limit=0
switch($Action){
 'Preflight' {
   Invoke-Helper 'preflight-input'
   $where=Join-Path $caseDir 'checks/preflight';$exe=Join-Path $caseDir 'bin/production_probe.exe';$limit=$PilotMaxSeconds
 }
 'CheckpointProbe' {
   Invoke-Helper 'checkpoint-input'
   $where=Join-Path $caseDir 'checks/checkpoint_probe';$exe=Join-Path $caseDir 'bin/production_probe.exe';$limit=$PilotMaxSeconds
 }
 'Run' {Invoke-Helper 'run-check'}
 'Pilot' {
   if($meta.hard_holds.Count){throw ('Unresolved prerequisites: '+($meta.hard_holds -join '; '))}
   if($meta.baseflow_case){Invoke-Helper 'prepare'}
   $where=Join-Path $caseDir 'checks/pilot'
   if(Test-Path -LiteralPath $where){throw 'Preserve previous pilot; use another case copy'}
   [void](New-Item -ItemType Directory -Path $where)
   foreach($name in @('INIT','RESU','RESU_STEADY','OUTPUT','TMP','LNSResults','CheckFiles')){[void](New-Item -ItemType Directory -Path (Join-Path $where $name))}
   $txt=[IO.File]::ReadAllText((Join-Path $caseDir 'Config.cfg'))
   foreach($key in @('TotalTimeSteps','LNS_STEPS_MAX')){$txt=[regex]::Replace($txt,'(?im)(^\s*'+$key+'\s*=\s*)[^,!\r\n]+',('${1}'+$PilotSteps))}
   $txt=[regex]::Replace($txt,'(?im)(^\s*StepsWriteData\s*=\s*)[^,!\r\n]+',('${1}'+$PilotSteps))
   [IO.File]::WriteAllText((Join-Path $where 'Config.cfg'),$txt,[Text.Encoding]::ASCII)
   if($meta.baseflow_case){foreach($sub in @('RESU','RESU_STEADY')){Get-ChildItem -LiteralPath (Join-Path $caseDir $sub) -Filter 'SF_Results*.*sfg' | Copy-Item -Destination (Join-Path $where $sub)}}
   $limit=$PilotMaxSeconds
 }
}
$info=New-Object Diagnostics.ProcessStartInfo
$info.FileName=$MpiExe;$info.Arguments='-n '+$meta.ranks+' "'+$exe+'"';$info.WorkingDirectory=$where
$info.UseShellExecute=$false;$info.CreateNoWindow=$true;$info.RedirectStandardOutput=$true;$info.RedirectStandardError=$true
$proc=New-Object Diagnostics.Process;$proc.StartInfo=$info
$timer=[Diagnostics.Stopwatch]::StartNew();[void]$proc.Start()
$stdout=$proc.StandardOutput.ReadToEndAsync();$stderr=$proc.StandardError.ReadToEndAsync()
$peakSampledBytes=0L;$timedOut=$false
while(-not $proc.WaitForExit(1000)){
 # Record sampled sum of working sets for this launch tree, not a machine-wide peak.
 $tree=@($proc.Id)
 $rows=@(Get-CimInstance Win32_Process -Property ProcessId,ParentProcessId -ErrorAction SilentlyContinue)
 do{$old=$tree.Count;$tree=@($tree+@($rows|Where-Object{$_.ParentProcessId -in $tree}|ForEach-Object{[int]$_.ProcessId})|Select-Object -Unique)}while($tree.Count -gt $old)
 $sum=0L
 foreach($pid0 in $tree){try{$sum+=(Get-Process -Id $pid0 -ErrorAction Stop).WorkingSet64}catch{}}
 if($sum -gt $peakSampledBytes){$peakSampledBytes=$sum}
 if($limit -gt 0 -and $timer.Elapsed.TotalSeconds -ge $limit){
   & taskkill.exe /PID $proc.Id /T /F | Out-Null;$timedOut=$true;break
 }
}
$proc.WaitForExit();$timer.Stop()
[IO.File]::WriteAllText((Join-Path $where 'stdout.log'),$stdout.Result)
[IO.File]::WriteAllText((Join-Path $where 'stderr.log'),$stderr.Result)
$record=[ordered]@{action=$Action;case=$meta.case_id;config_sha256=(Get-Sha (Join-Path $caseDir 'Config.cfg'));run_config_sha256=(Get-Sha (Join-Path $where 'Config.cfg'));exe_sha256=(Get-Sha $exe);ranks=$meta.ranks;mpi_launcher=$MpiExe;wall_seconds=$timer.Elapsed.TotalSeconds;sampled_tree_working_set_max_bytes=$peakSampledBytes;memory_measurement='Sampled ~1s visible launcher-descendant working sets. MPI-service-owned ranks may be absent; shared pages may be counted more than once. This is not total MPI-job peak RSS; measure that separately on the target platform.';exit_code=$proc.ExitCode;timed_out=$timedOut;machine=$env:COMPUTERNAME;logical_cpus=[Environment]::ProcessorCount;completed_at=(Get-Date).ToString('o')}
$record | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $where 'run_record.json') -Encoding utf8
if($timedOut -or $proc.ExitCode -ne 0){throw "Native run failed/timed out: $where. Inspect stdout.log and stderr.log."}
if($Action -eq 'Preflight'){Invoke-Helper 'validate-probe'}
Write-Output "Completed $Action; numerical acceptance is separate: $where"
