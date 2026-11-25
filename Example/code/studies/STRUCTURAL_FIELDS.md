# Modal shapes and stress maps

Run from the HomoLib project. Each entry point is independent; including a file
does not start a calculation or open Gmsh.

```julia
include("Example/code/studies/bladed_disk/bladed_disk_fig15_fields.jl")
fig15 = BladedDiskFig15Fields.main()

include("Example/code/studies/aicraft/aas_stiffened_cylinder_fields.jl")
cylinder = AASCylinderFields.main()

include("Example/code/studies/aicraft/fuselage_fields_gbms.jl")
fuselage = FuselageFieldsGBMS.main()
```

Fig.15 now defaults to Cyclic-GBMS-LCC with reconstruction on the physical mesh,
not a full physical FE solve. The cylinder entry point keeps its existing FE
implementation and completed results. Run cases sequentially to limit memory
consumption. No existing WFEM/DSM kernel is modified.

For Fig.15, the six displayed modes are now the most participating in the actual
FRF force distribution within 0--5000 Hz. The forced independent cyclic harmonics
are searched over the entire band. Degenerate eigenspaces and conjugate doublets
are oriented along the projected force before ranking. The ranking is by actual
load participation, not frequency or uniform translational effective mass.
Only the forced harmonics are solved for the stress field.
The sector CB basis is retained for reconstruction; the LCC interface basis uses
the benchmark settings. No previous FRF error is assumed to validate stresses.

## Outputs

The case directories are respectively `bladed_disk/figure/fig15/fields_cyclic_gbms_lcc`,
`aicraft/figure/fig8/fields` and `aicraft/figure/fig12/fields`, relative to this file.
After a successful run, each contains:

- `most_participating_modes.png` (Fig.15): the six strongest load-participating
  modes in descending participation order, with frequencies and display scales.
  The cylinder's existing `first_six_elastic_modes.png` still shows its first six
  elastic modes; its modal selection is not relabeled as participation ranking.
- `modal_mass_participation.png` and `modal_mass_table.png`: directional and actual
  load participation, including cumulative directional percentages.
- `harmonic_stress.png`: harmonic peak equivalent stress in MPa.
- Fig.15 also has `stress_per_ring.png` with a common logarithmic MPa scale,
  and `P36_1_stress.vtu`, `P36_2_stress.vtu`, `P60_stress.vtu` for separate
  inspection of the three physical rings without occlusion by their neighbours.
- `mode_1.vtu` through `mode_6.vtu`, and `harmonic_stress.vtu`: physical displacement
  fields and element stress for inspection in ParaView.
- `elastic_modes.pvd`: load all six modes together. The PVD step is the mode
  number, not time or frequency (doublets may have identical frequencies).
  Each VTU includes `frequency_Hz`, `mode_index` and directional mass percentages
  in Field Data. The coordinates are now predeformed for visualization;
  `reference_position` contains the undeformed coordinates. Use
  `peak_equivalent_stress_Pa` for harmonic stress coloring.
- `animation/mode_1.pvd` through `mode_6.pvd` and
  `animation/harmonic_stress.pvd`: 48 real phase frames over one full period,
  including the closing frame. These times are seconds, not mode numbers.
  No Warp By Vector is required: the peak visual movement is 6% of the model
  extent, with one scale fixed throughout each animation. The first frame is
  the displacement peak phase. Remove any existing Warp filter to avoid applying
  deformation twice. `display_deformation_scale`, `geometry_predeformed`,
  `displacement_display` and `reference_position` identify the applied visual
  deformation; physical displacements remain unscaled. Stress coloring is
  `equivalent_stress_Pa`, evaluated from the instantaneous real stress tensor.
  The full volume mesh is retained for Fig.15; animation files use Float32 to
  limit disk space. Static solved fields and the numerical cache retain Float64.
  For shells, the animated tensor is the critical Gauss-point/layer sample
  retained by peak stress recovery; it is not an instantaneous envelope over all
  shell layers. Tetrahedral stresses are constant within each linear element.
- `fields.jls` and `analysis.txt`: numerical results, modal residuals, exclusions,
  mass orthogonality and calculation assumptions.

The cylinder also exports `stiffeners_stress.png/.vtu` for axial plus bending
normal stress in the beam stiffeners; this is not a full beam von Mises criterion.

Existing caches can be re-exported without another solve:

```julia
include("Example/code/studies/structural_fields.jl")
StructuralFields.export_paraview_cache(
    "Example/code/studies/aicraft/figure/fig8/fields/fields.jls";
    kind=:quad, stride=6)
```

## Stress and modal conventions

The structures use their existing free-free conditions and loads. Modes are
mass normalized. Rigid/quasi-rigid modes are detected using both frequency and
projection onto geometric rigid motions. Inspect the excluded modes and residuals
in `analysis.txt`; a modal deformation is not a physically loaded displacement.

Uniform translational effective masses are divided by the full directional mass,
not by the sum over the six displayed modes. For a free-free model, elastic modes
normally have almost zero uniform translational participation. The separate
actual-load measure is `abs2(phi' * F) / ((phi' * M * phi) * (F' * (M \ F)))`.
It is also not renormalized over six modes.

For Fig.15, the default stress map is evaluated at the resonance frequency of
the most load-participating mode. The cylinder currently retains its first
elastic frequency. Both use the existing loss factor and force distribution.
Select another positive frequency
explicitly, for example `AASCylinderFields.main(stress_frequency_hz=100.0)`.
This is one harmonic solution, not a maximum over the frequency band. Equivalent
stress is maximized over harmonic phase, and for shells over sampled Gauss points
and layer faces. Display amplifications are never used for stress recovery or
mass participation. Composite-skin von Mises is only a visualization measure, not a
laminate failure criterion. Point loads/ties can produce mesh-dependent local peaks.

## Fuselage FE versus GBMS

The default sweep is `20.0:0.5:200.0` Hz. The FE and GBMS models use the same full
assembled matrices, conditions, right-end opposed forces and observation. The
GBMS transformation uses fixed-interface modes and a reduced LCC boundary basis,
enriched by rigid traces and load/observation traces. The head and door zone are
included as super-elements; neither is omitted from the reference.

`full_vs_gbms_frf_error.png` overlays both mobility FRFs and plots the complex
relative FRF error below them. A denominator floor of `1e-12` times the maximum
reference amplitude is used near zeros. `full_vs_gbms_timing.png` separates common
assembly, reduction preparation and frequency-sweep time. Time reduction is
`100 * (1 - t_GBMS / t_FE)` for the sweep; negative values mean a slowdown.
One-frequency solver warmups are excluded. Setup may include compilation overhead.
Checkpoint files save progress but do not yet implement automatic resume.

Use `FuselageFieldsGBMS.main(compare_frf=false)` for fields only. Change `nfixed`,
`n_bar` and `frequencies` explicitly for convergence studies; a coarse test is not
a full-band accuracy validation.

## Fig. 15 geometry caveat

Current status: cylinder outputs and Fig.15 Cyclic-GBMS-LCC outputs have been
produced and their numerical residuals/export files checked. Fig.15 uses the
standard LCC basis plus static port traces unless `interface_bases` supplies
enriched benchmark bases in the same mesh/DOF ordering. Its previous full-band
benchmark accuracy is not assumed. The fuselage remains deferred.

The corrected Fig.15 run has 12708 reduced DOF and 1059 DOF per cyclic block.
Its display mesh contains 127344 nodes (sector duplicates retained) and 336900
linear tetrahedra. Setup, participating-mode extraction and the harmonic solve
took 98.2, 6.05 and 6.37 seconds. Images and 336 volumetric animation VTUs took
669.9 seconds to export; that is postprocessing, not mechanical solution time.
The selected frequencies are 115.177, 489.196, 544.605, 1370.891, 2665.915 and
4436.670 Hz, ordered by descending actual-load participation. Their maximum
reduced modal residual is 4.21e-9. The existing force/loss factor give peak
equivalent stresses of 135.0, 135.1 and 3.779 MPa on the three rings at 115.177 Hz.
These local peaks remain mesh/point-tie dependent and are not failure predictions.
The previous selection of six modes near 56.37 Hz was unsuitable for inspecting
this load: their participation was negligible. It has been replaced with the
full-band load ranking described above. New timings and the selected frequencies
are written to `analysis.txt`. The stress map is one excited resonance, not the
maximum over a frequency sweep. The numerical cache is saved before plotting or
animation export, so rendering can be repeated without another mechanical solve.

The current default P60 has a blade-foot line contact, not a bonded surface.
This was checked on both the coarse test mesh and the reference mesh (584 nodes,
1752 DOF per sector). On the latter, the blade and foot contain 1184 and 273
tetrahedra and share only four collinear nodes at x=0.13 m, y=0. This produces an
extra free hinge rotation per blade. Increasing the modal cutoff would hide the
defect, not repair the connection.

The optional `main_physical_fe` path checks face connectivity and stops before a
full physical assembly. The default reduced cyclic path retains the existing
geometry, reports the connection issue, and separates numerical zero directions
from the elastic spectrum. These exclusions include mechanisms, not only rigid
body motions. The zero threshold derives from the mass-whitened stiffness scale
and is recorded for every harmonic. This is not a repair of the geometry.

The new report separates setup, modal solution, one-frequency harmonic solution,
and reconstruction/export times. Directional participation uses the physical
sector mass totals. Actual-load participation uses the reduced mass inverse and
is identified as such. Reported eigenvector residuals are reduced-system checks,
not estimates of the error against a full physical FE model.

Inspect `bladed_disk/figure/fig15/mesh_diagnostic/P60_reference_connection.vtu`
in ParaView: color by `connected_volume`; `hinge_rotation` shows the analytical
blade-only mechanism. This is a mesh diagnostic, not one of the six elastic modes.

The historical `p60_fig5_calibre()` constructor is absent from the current source.
The new driver provisionally uses the existing `p60_fig5_parameters()` constructor,
without changing the shared geometry or comparison script. Its exact parameters
are written to `analysis.txt`. Supply `p60_geometry=...` to `main` to use another
validated geometry. This default is not claimed to recover the missing calibrated
geometry. The original 36 P36/P36 and 12 P36/P60 translational ties are retained.

## Verification

```powershell
julia --project=. test/structural_fields.jl
julia --project=. test/fuselage_fields_gbms.jl
julia --project=. test/bladed_disk_fig15_fields.jl
julia --project=. test/bladed_disk_fig15_cyclic_fields.jl
julia --project=. test/fig15_participating_fields.jl
julia --project=. test/fig15_cyclic_exports.jl
```

Test artifacts are isolated under `test/output/structural_fields`; they are not
the production figures. The tests check analytic modal/stress cases, physical
assembly, modal residuals, field exports and shared-model FE/GBMS projection.
