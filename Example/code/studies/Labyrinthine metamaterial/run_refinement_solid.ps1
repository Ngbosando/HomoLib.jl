$ErrorActionPreference='Stop'
$taskRoot='D:\Logiciels\labyrinth_gbms_work'
$sourceRoot=$PSScriptRoot
$resultRoot=Join-Path $taskRoot 'refinement'
$studyPath='C:\Users\installadm\Desktop\Julia\Dev\HomoLib\Example\code\studies\Labyrinthine metamaterial'
$projectPath='C:\Users\installadm\Desktop\Julia\Dev\HomoLib'
$juliaPath='C:\Users\installadm\.julia\juliaup\julia-1.12.5+0.x64.w64.mingw32\bin\julia.exe'
$env:JULIA_DEPOT_PATH='C:\Users\installadm\.julia'
$env:LAB_SAVE_BASIS='1'
$env:LAB_PLATE_BC='Ux=Uz=0 on both external plate faces; Uy free'
$env:LAB_SOLID_MAX_BASIS='128'
$env:LAB_RESPONSE_MAX_NODES='1000000'
Set-Content -LiteralPath (Join-Path $resultRoot 'solid_pipeline_pid.txt') -Value $PID
foreach ($level in @(@{Nodes=311368;Mesh='h2.5_p4.0_nf180'},@{Nodes=469737;Mesh='h2.0_p4.0_nf180'})) {
 $label=[string]$level.Nodes
 $env:LAB_RESPONSE_CACHE=Join-Path $resultRoot "solid_$label"
 $env:LAB_RESPONSE_OUT=Join-Path $resultRoot "guided_$label"
 $env:LAB_RESPONSE_MESH=Join-Path $studyPath "results\$($level.Mesh)\quarter_tet10.msh"
 foreach ($stageName in @('assemble','solve')) {
  if ($stageName -eq 'assemble' -and (Test-Path -LiteralPath (Join-Path $env:LAB_RESPONSE_CACHE 'operators.jls'))) { continue }
  if ($stageName -eq 'solve' -and (Test-Path -LiteralPath (Join-Path $env:LAB_RESPONSE_OUT 'basis_converged.txt'))) { continue }
  if ($stageName -eq 'solve' -and -not (Test-Path -LiteralPath (Join-Path $env:LAB_RESPONSE_CACHE 'permutation.jls'))) {
   # Les avertissements Gmsh ne sont pas des codes de sortie en erreur.
   $savedPreference=$ErrorActionPreference
   try { $ErrorActionPreference='Continue'
   & $juliaPath "--project=$projectPath" --startup-file=no --threads=2 (Join-Path $sourceRoot 'prepare_nodal_ordering.jl') *> (Join-Path $resultRoot "solid_${label}_ordering.log")
   } finally { $ErrorActionPreference=$savedPreference }
   if ($LASTEXITCODE -ne 0) { throw "Nodal ordering failed for $label" }
  }
  Write-Output "$(Get-Date -Format s) $label $stageName"
  # Les avertissements Gmsh ne sont pas des codes de sortie en erreur.
  $savedPreference=$ErrorActionPreference
  try { $ErrorActionPreference='Continue'
  & $juliaPath "--project=$projectPath" --startup-file=no --threads=2 (Join-Path $sourceRoot 'run_refined_transmission.jl') $stageName *> (Join-Path $resultRoot "solid_${label}_${stageName}.log")
  } finally { $ErrorActionPreference=$savedPreference }
  if ($LASTEXITCODE -ne 0) { throw "Refinement $label $stageName failed; see log" }
 }
}
Write-Output 'SOLID REFINEMENT COMPLETE'
