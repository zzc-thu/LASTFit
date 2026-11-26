$ErrorActionPreference='Stop'
$repo=Split-Path -Parent $PSScriptRoot
$v4=Split-Path -Parent (Split-Path -Parent $repo)
$java=Join-Path $v4 'tools/jre8/jdk8u512-b09-jre/bin/java.exe'
$tapenade=Join-Path $v4 'tools/tapenade_3.16'
# GCL primal is maintained directly. Never rerun the C01 source preparer here.
$head='sf_coupled_primal(r shockac shocknormalx shocknormaly shocknormalz shockxtau q_boundary)/(ucons_in shockh_in shockv_in rho_free u_free v_free w_free p_free rho_pert_tau u_pert_tau v_pert_tau w_pert_tau p_pert_tau)'
Push-Location (Join-Path $repo 'src')
try{
 $started=Get-Date
 & $java "-Dtapenade_home=$tapenade" -jar (Join-Path $tapenade 'build/libs/tapenade-3.16.jar') -d -head $head -O . Unified_Primal.f90 Shared_Boundary.f90 Shared_GCL.f90 > (Join-Path $PSScriptRoot 'ad_generation.log') 2>&1
 $messages=Get-Content -LiteralPath (Join-Path $PSScriptRoot 'ad_generation.log') -Raw
 if($messages -match 'Syntax error|Interrupted analysis|Uncaught exception|not found'){throw $messages}
 foreach($name in @('Unified_Primal_d.f90','Shared_Boundary_d.f90','Shared_GCL_d.f90')){
  if((Get-Item -LiteralPath $name).LastWriteTime -lt $started){throw "Stale generated file: $name"}
 }
 $hashes=@{}
 foreach($name in @('Unified_Primal.f90','Shared_Boundary.f90','Shared_Linear_Maps.f90','Shared_GCL.f90','Shared_GCL_Maps.f90','Shared_GCL_d.f90','Unified_Primal_d.f90','Shared_Boundary_d.f90')){
   $hashes[$name]=(Get-FileHash -LiteralPath $name -Algorithm SHA256).Hash.ToLower()
 }
 $provenance=[ordered]@{baseline='dd59ee8e59a3f64d52fc3c64f78ac8c1cfb01b13';generator='Tapenade 3.16 (develop), 20 Nov 2026 17:12';mode='forward tangent';head=$head;local_generation=$true;source_uploads=$false;jar_sha256=(Get-FileHash (Join-Path $tapenade 'build/libs/tapenade-3.16.jar') -Algorithm SHA256).Hash.ToLower();files=$hashes;manual_generated_algebra_edits=$false}
 $provenance | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath (Join-Path $PSScriptRoot 'ad_provenance.json') -Encoding utf8
 Write-Output 'Shared tangent regenerated locally.'
}finally{Pop-Location}
