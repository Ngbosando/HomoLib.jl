param([switch]$CheckPlates,[switch]$ClosedAir,[switch]$ExportMeshes)
$ErrorActionPreference='Stop'
$src=$PSScriptRoot
$result='D:\Logiciels\labyrinth_gbms_work\refinement'
$project='C:\Users\installadm\Desktop\Julia\Dev\HomoLib'
$julia='C:\Users\installadm\.julia\juliaup\julia-1.12.5+0.x64.w64.mingw32\bin\julia.exe'
$env:JULIA_DEPOT_PATH='C:\Users\installadm\.julia'
# Chaque étape terminée est réutilisée ; les processus lourds sont successifs
# pour rester dans les 8 Go. Fermer un calcul en cours n'efface pas ses caches.
New-Item -ItemType Directory -Path $result -Force | Out-Null
& (Join-Path $src 'run_refinement_solid.ps1')
if($CheckPlates){& (Join-Path $src 'run_plate_refinement.ps1')}
& $julia "--project=$project" --startup-file=no --threads=2 (Join-Path $src 'evaluate_solid_convergence.jl')
if($LASTEXITCODE -ne 0){throw 'Response evaluation failed'}
python (Join-Path $src 'plot_mesh_convergence.py')
if($LASTEXITCODE -ne 0){throw 'Convergence plot failed'}
if($ExportMeshes){
 $study='C:\Users\installadm\Desktop\Julia\Dev\HomoLib\Example\code\studies\Labyrinthine metamaterial'
 $levels=@(@{N=311368;File=(Join-Path $study 'results\h2.5_p4.0_nf180\quarter_tet10.msh')},@{N=469737;File=(Join-Path $study 'results\h2.0_p4.0_nf180\quarter_tet10.msh')})
 if($CheckPlates){$levels+=@{N=[int](Get-Content -LiteralPath (Join-Path $result 'mesh_h2_plate2p8\nodes.txt'));File=(Join-Path $result 'mesh_h2_plate2p8\quarter_tet10.msh')}}
 foreach($level in $levels){
  $env:LAB_SOLID_NODES=[string]$level.N
  $env:LAB_RESPONSE_MESH=$level.File
  $env:LAB_MESH_EXPORT_OUT=Join-Path $result "ansys_mesh_$($level.N)"
  if(-not(Test-Path -LiteralPath (Join-Path $env:LAB_MESH_EXPORT_OUT 'validation_export.txt'))){
   & $julia "--project=$project" --startup-file=no --threads=2 (Join-Path $src 'export_refined_ansys.jl')
   if($LASTEXITCODE -ne 0){throw 'Mesh export failed'}
  }
 }
}
if($ClosedAir){
 & (Join-Path $src 'run_air_cases.ps1') -SolidLevels 469737 -Cases closed -UsePlateMesh:$CheckPlates
 python (Join-Path $src 'plot_transmission_air.py')
 if($LASTEXITCODE -ne 0){throw 'Coupled plot failed'}
}
