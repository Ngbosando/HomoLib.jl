$ErrorActionPreference='Stop'
$sourceRoot=$PSScriptRoot
$taskRoot='D:\Logiciels\labyrinth_gbms_work'
$resultRoot=Join-Path $taskRoot 'refinement'
$projectPath='C:\Users\installadm\Desktop\Julia\Dev\HomoLib'
$juliaPath='C:\Users\installadm\.julia\juliaup\julia-1.12.5+0.x64.w64.mingw32\bin\julia.exe'
$env:JULIA_DEPOT_PATH='C:\Users\installadm\.julia'
$env:LAB_RESPONSE_MESH_DIR=Join-Path $resultRoot 'mesh_h2_plate2p8'
$env:LAB_RESPONSE_MESH=Join-Path $env:LAB_RESPONSE_MESH_DIR 'quarter_tet10.msh'
$env:LAB_RESPONSE_CACHE=Join-Path $resultRoot 'solid_plate_refined'
$env:LAB_RESPONSE_OUT=Join-Path $resultRoot 'guided_plate_refined'
$env:LAB_RESPONSE_MAX_NODES='1000000'
$env:LAB_SOLID_MAX_BASIS='128'
$env:LAB_SAVE_BASIS='1'
$env:LAB_PLATE_BC='Ux=Uz=0 on both external plate faces; Uy free'
if(-not(Test-Path -LiteralPath (Join-Path $env:LAB_RESPONSE_MESH_DIR 'nodes.txt'))) {
 # Les avertissements Gmsh ne sont pas des codes de sortie en erreur.
 $savedPreference=$ErrorActionPreference
 try { $ErrorActionPreference='Continue'
 & $juliaPath "--project=$projectPath" --startup-file=no --threads=2 (Join-Path $sourceRoot 'mesh_plate_refinement.jl') *> (Join-Path $resultRoot 'plate_mesh.log')
 } finally { $ErrorActionPreference=$savedPreference }
 if($LASTEXITCODE -ne 0){throw 'Plate refinement meshing failed'}
}
foreach($stageName in @('assemble','solve')) {
 if($stageName -eq 'assemble' -and (Test-Path -LiteralPath (Join-Path $env:LAB_RESPONSE_CACHE 'operators.jls'))){continue}
 if($stageName -eq 'solve' -and (Test-Path -LiteralPath (Join-Path $env:LAB_RESPONSE_OUT 'basis_converged.txt'))){continue}
 Write-Output "$(Get-Date -Format s) plate refinement $stageName"
 # Les avertissements Gmsh ne sont pas des codes de sortie en erreur.
 $savedPreference=$ErrorActionPreference
 try { $ErrorActionPreference='Continue'
 & $juliaPath "--project=$projectPath" --startup-file=no --threads=2 (Join-Path $sourceRoot 'run_refined_transmission.jl') $stageName *> (Join-Path $resultRoot "plate_${stageName}.log")
 } finally { $ErrorActionPreference=$savedPreference }
 if($LASTEXITCODE -ne 0){throw "Plate refinement $stageName failed"}
}
'PLATE REFINEMENT COMPLETE'
