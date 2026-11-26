param([switch]$Resume,[string]$Record='F:\article\博士\cpc\cpc_v4\revision\external_job_pause_20261126.json')
$ErrorActionPreference='Stop'
Add-Type @'
using System;
using System.Runtime.InteropServices;
public static class ResearchProcessPause {
 [DllImport("kernel32.dll", SetLastError=true)] public static extern IntPtr OpenProcess(uint a,bool b,int p);
 [DllImport("kernel32.dll")] public static extern bool CloseHandle(IntPtr h);
 [DllImport("ntdll.dll")] public static extern uint NtSuspendProcess(IntPtr h);
 [DllImport("ntdll.dll")] public static extern uint NtResumeProcess(IntPtr h);
 [DllImport("psapi.dll",SetLastError=true)] public static extern bool EmptyWorkingSet(IntPtr h);
}
'@
if($Resume){
 $saved=Get-Content -LiteralPath $Record -Raw -Encoding UTF8|ConvertFrom-Json
 foreach($v in @($saved.processes)|Sort-Object order -Descending){
  if(-not $v.suspended){continue}
  $p=Get-Process -Id $v.pid -ErrorAction SilentlyContinue
  if(-not $p){throw "Paused process is absent; cannot restore live state: $($v.pid)"}
  if($p.StartTime.ToUniversalTime().Ticks -ne ([DateTime]$v.start_utc).ToUniversalTime().Ticks){throw 'PID identity changed; refusing resume'}
  $h=[ResearchProcessPause]::OpenProcess(0x1F0FFF,$false,$v.pid)
  if($h -eq [IntPtr]::Zero){throw 'Cannot open paused process'}
  try{$status=[ResearchProcessPause]::NtResumeProcess($h);if($status -ne 0){throw "Resume failed: $status"}}finally{[void][ResearchProcessPause]::CloseHandle($h)}
 }
 $saved.status='resumed';$saved|Add-Member -NotePropertyName resumed_utc -NotePropertyValue ([DateTime]::UtcNow.ToString('o')) -Force
 $saved|ConvertTo-Json -Depth 8|Set-Content -LiteralPath $Record -Encoding UTF8
 Write-Output 'External research job resumed with the same PID/start-time identities.'
 return
}
if(Test-Path -LiteralPath $Record){throw 'Preserve existing pause record; inspect it instead of suspending twice'}
$all=@(Get-CimInstance Win32_Process)
$roots=@($all|Where-Object {$_.Name -eq 'python.exe' -and $_.CommandLine -like '*E:\LastFit2\active_runtime_20261123*' -and ($_.CommandLine -like '*watch_actual_convergence_20261126.py*' -or $_.CommandLine -like '*continue_physical_kinematic_FGMRES_20261126.py*')})
if($roots.Count -ne 2){throw 'Expected exact two known Python controllers; inspect live job first'}
$selected=[Collections.Generic.HashSet[int]]::new()
foreach($p in $roots){[void]$selected.Add([int]$p.ProcessId)}
do{$old=$selected.Count;foreach($p in $all){if($selected.Contains([int]$p.ParentProcessId)){[void]$selected.Add([int]$p.ProcessId)}}}while($old -ne $selected.Count)
$ranks=@($all|Where-Object {$_.Name -eq 'SFSolver.exe' -and $_.ExecutablePath -like 'E:\LastFit2\active_runtime_20261123\*'})
if($ranks.Count -ne 4){throw 'Expected exact four known native ranks; inspect before suspension'}
foreach($p in $ranks){
 [void]$selected.Add([int]$p.ProcessId)
 $parent=$all|Where-Object ProcessId -eq $p.ParentProcessId
 if($parent.Name -eq 'hydra_pmi_proxy.exe'){
  $children=@($all|Where-Object ParentProcessId -eq $parent.ProcessId)
  if(@($children|Where-Object {$_.ExecutablePath -notlike 'E:\LastFit2\active_runtime_20261123\*'}).Count -ne 0){throw 'MPI proxy has unrelated children'}
  [void]$selected.Add([int]$parent.ProcessId)
 }
}
$entries=@();$i=0
$ordered=$all|Where-Object {$selected.Contains([int]$_.ProcessId)}|Sort-Object @{E={if($_.CommandLine -like '*watch_actual*'){0}elseif($_.Name -eq 'python.exe'){1}elseif($_.Name -eq 'SFSolver.exe'){4}else{2}}}
foreach($p in $ordered){$native=Get-Process -Id $p.ProcessId;$entries+= [pscustomobject]@{pid=[int]$p.ProcessId;name=$p.Name;path=$p.ExecutablePath;command=$p.CommandLine;start_utc=$native.StartTime.ToUniversalTime().ToString('o');order=$i;suspended=$false;working_set_before=$native.WorkingSet64;cpu_before=$native.CPU};$i++}
$result=[ordered]@{status='suspending';user_authorized=$true;created_utc=[DateTime]::UtcNow.ToString('o');method='NtSuspendProcess, then trim working set; no termination, checkpoint overwrite or data deletion';processes=$entries;resume_command='powershell -ExecutionPolicy Bypass -File F:\article\博士\cpc\cpc_v4\revision\pause_external_research_job.ps1 -Resume'}
$result|ConvertTo-Json -Depth 8|Set-Content -LiteralPath $Record -Encoding UTF8
foreach($v in $entries){
 $h=[ResearchProcessPause]::OpenProcess(0x1F0FFF,$false,$v.pid)
 if($h -eq [IntPtr]::Zero){throw "OpenProcess failed: $($v.pid)"}
 try{
  $status=[ResearchProcessPause]::NtSuspendProcess($h);if($status -ne 0){throw "Suspend failed: $($v.pid), $status"}
  $v.suspended=$true;[void][ResearchProcessPause]::EmptyWorkingSet($h)
 }finally{[void][ResearchProcessPause]::CloseHandle($h)}
 $result|ConvertTo-Json -Depth 8|Set-Content -LiteralPath $Record -Encoding UTF8
}
Start-Sleep -Seconds 2
foreach($v in $entries){$p=Get-Process -Id $v.pid;if([math]::Abs($p.CPU-$v.cpu_before) -gt 3){throw 'Unexpected activity after suspend; inspect record'};$v|Add-Member -NotePropertyName working_set_after -NotePropertyValue $p.WorkingSet64}
$result.status='paused_live_state_preserved';$result|ConvertTo-Json -Depth 8|Set-Content -LiteralPath $Record -Encoding UTF8
$entries|Select-Object pid,name,suspended,working_set_before,working_set_after|Format-Table -AutoSize
