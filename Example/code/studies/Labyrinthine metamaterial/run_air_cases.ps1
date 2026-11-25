param([int[]]$SolidLevels=@(469737),[ValidateSet('closed','open')][string[]]$Cases=@('closed'),[switch]$FineAir,[switch]$UsePlateMesh)
$ErrorActionPreference='Stop'
$taskRoot='D:\Logiciels\labyrinth_gbms_work'
$sourceRoot=$PSScriptRoot
$refineRoot=Join-Path $taskRoot 'refinement'
$studyPath='C:\Users\installadm\Desktop\Julia\Dev\HomoLib\Example\code\studies\Labyrinthine metamaterial'
$projectPath='C:\Users\installadm\Desktop\Julia\Dev\HomoLib'
$juliaPath='C:\Users\installadm\.julia\juliaup\julia-1.12.5+0.x64.w64.mingw32\bin\julia.exe'
$env:JULIA_DEPOT_PATH='C:\Users\installadm\.julia'
$env:LAB_AIR_MAX_BLOCKS='12'
function Invoke-Stage([string]$script,[string[]]$stage,[string]$log) {
 Write-Output "$(Get-Date -Format s) $script $stage"
 # Les avertissements Gmsh ne sont pas des codes de sortie en erreur.
 $savedPreference=$ErrorActionPreference
 try { $ErrorActionPreference='Continue'
 & $juliaPath "--project=$projectPath" --startup-file=no --threads=2 (Join-Path $sourceRoot $script) @stage *> (Join-Path $refineRoot $log)
 } finally { $ErrorActionPreference=$savedPreference }
 if ($LASTEXITCODE -ne 0) { throw "Air refinement stage failed; see $log" }
}
if($UsePlateMesh){$SolidLevels=@([int](Get-Content -LiteralPath (Join-Path $refineRoot 'mesh_h2_plate2p8\nodes.txt')))}
foreach ($nodeCount in $SolidLevels) {
 $label=[string]$nodeCount
 $env:LAB_SOLID_NODES=$label
 if($UsePlateMesh){
  $env:LAB_RESPONSE_MESH=Join-Path $refineRoot 'mesh_h2_plate2p8\quarter_tet10.msh'
  $env:LAB_RESPONSE_OUT=Join-Path $refineRoot 'guided_plate_refined'
 } else {
  $meshFolder=switch ($nodeCount) { 311368 {'h2.5_p4.0_nf180'} 469737 {'h2.0_p4.0_nf180'} default { throw 'Unknown solid mesh' } }
  $env:LAB_RESPONSE_MESH=Join-Path $studyPath "results\$meshFolder\quarter_tet10.msh"
  $env:LAB_RESPONSE_OUT=Join-Path $refineRoot "guided_$label"
 }
 if (-not (Test-Path -LiteralPath (Join-Path $env:LAB_RESPONSE_OUT 'basis_converged.txt'))) { throw "Solid $label not completed" }
 $testName=if($FineAir) {"fsi_${label}_fineair"} else {"fsi_${label}_originalair"}
 $env:LAB_AIR_CACHE_ROOT=Join-Path $refineRoot $testName
 $env:LAB_AIR_RESULT_ROOT=$env:LAB_AIR_CACHE_ROOT
 foreach ($caseName in $Cases) {
  $cache=Join-Path $env:LAB_AIR_CACHE_ROOT "air_$caseName"
  New-Item -ItemType Directory -Path $cache -Force | Out-Null
  if (-not (Test-Path -LiteralPath (Join-Path $cache 'mesh.jls'))) {
   if ($FineAir) {
    $env:LAB_AIR_MESH_SCALE='0.75'
    Invoke-Stage 'mesh_labyrinth_air.jl' @($caseName) "${testName}_${caseName}_mesh.log"
   } else {
    Copy-Item -LiteralPath (Join-Path $taskRoot "air_$caseName\mesh.jls") -Destination (Join-Path $cache 'mesh.jls')
   }
  }
  # Conserver aussi le véritable maillage de pression, pas seulement ses courbes.
  if(-not(Test-Path -LiteralPath (Join-Path $cache 'air_pressure_only.msh'))){
   $originalMesh=Join-Path $taskRoot "air_$caseName\air_pressure_only.msh"
   if(-not $FineAir -and (Test-Path -LiteralPath $originalMesh)){
    Copy-Item -LiteralPath $originalMesh -Destination (Join-Path $cache 'air_pressure_only.msh')
   } else {
    Invoke-Stage 'export_pressure_meshes.jl' @($caseName) "${testName}_${caseName}_export_mesh.log"
   }
  }
  if (-not (Test-Path -LiteralPath (Join-Path $cache 'assembled.jls'))) {
   Invoke-Stage 'labyrinth_air_solver.jl' @('prepare',$caseName) "${testName}_${caseName}_prepare.log"
  }
  if (-not (Test-Path -LiteralPath (Join-Path $cache 'basis_converged.txt'))) {
   Invoke-Stage 'labyrinth_air_solver.jl' @('solve',$caseName) "${testName}_${caseName}_solve.log"
  }
 }
}
Write-Output 'AIR REFINEMENT COMPLETE'
