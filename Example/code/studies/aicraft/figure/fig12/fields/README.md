# Fuselage: Full FE and GBMS Super-Elements

For the additional **full FE versus WFEM + GBMS** comparison, use
`fuselage_wfe_gbms_compare.jl`; its outputs and formulation are documented in
`../wfe_gbms/README.md`. The calculation described below is assembled GBMS,
without WFE wave propagation.

Run from the HomoLib project:

```julia
include("Example/code/studies/aicraft/fuselage_fields_gbms.jl")
results = FuselageFieldsGBMS.main()
```

## Physical Problem

- Existing parabolic head, stiffened cylinders and two-door junction, unchanged.
- Free-free shell model; two opposed vertical forces of 1 N at the right end.
- Observation: vertical displacement at the first loaded node. The FRF plot
  converts it to velocity mobility, with the same force normalization for FE
  and GBMS.
- Complete grid: 20 to 200 Hz, step 0.2 Hz (901 frequencies), loss factor 0.01.
- Harmonic displacement and stress maps: 123 Hz.
- Current mesh: 5,257 nodes, 31,542 shell DOFs. The article uses 5,431 nodes,
  32,586 DOFs. This is the existing approximate CAD, not the original ANSYS mesh.

## Reduction and Checks

GBMS combines fixed-interface CB interior modes with LCC interface modes. The
default retains 80 interior modes per regular cell, 350 in the head and 114 in
the door junction. The LCC cutoff is 800 Hz (`n_bar=4`). Rigid, force and observation traces supplement the interface
basis. FE and GBMS use identical physical matrices, loads and observations.
Interior residual directions are added only where necessary to represent the
six physical rigid-motion vectors exactly; their counts are in `analysis.txt`.

Internal dynamic condensation and axial block elimination solve the complete
projected model, with no global sparse LU. Internal coordinates are recovered.
The same local factorization is used for modal inverse iteration, with multiple
right-hand sides and repeated eigenvalues retained by block iteration.
The reported DOF count includes interior coordinates, not just the Schur boundary.
This assembled super-element calculation is not labelled WFE or cyclic.
Both left and right LCC traces are retained before SVD: the MAC filter is not
allowed to discard merely similar, but distinct, interface directions.
LCC alone was inaccurate for this geometry. It is enriched with normalized real
and imaginary boundary responses from the validated full-interface CB model
at 92 frequencies (20:2:200 Hz and 123 Hz). FE responses are never used to train
this basis. Snapshots use the retained-interface contribution; static CB
extension supplies unshared frame nodes at the head face. Snapshot generation
and its reference preparation are included in
GBMS setup cost. This is a load-adapted basis, not a guarantee for arbitrary loads.
Current reduction: 14,029 retained DOFs, 55.52% fewer than physical FE.

FRF times are measured wall-clock solve times after a warm-up. Checkpoint
writes and plot generation are outside these timings. Reused caches retain
the original measured setup and solve times; cache loading is not presented
as a zero-cost calculation.

The six exported elastic modes are ranked by coupling to the actual force,
after searching the complete 0-200 Hz band. Repeated eigenspaces are oriented
along the force. Mass percentages use the full physical mass, not a six-mode
subtotal. Uniform translational effective masses are near zero for free-free
elastic modes; the actual-load participation is also reported.
Mode labels 1-6 denote participation rank, not the first six frequencies.
The search covered 254 elastic modes below 200 Hz and reached 273.83 Hz.
Selected frequencies, in participation order: 189.618, 86.749, 177.931,
185.743, 179.212 and 33.107 Hz. Actual-load participations are respectively
1.1756%, 0.4798%, 0.1791%, 0.1352%, 0.1238% and 0.1126%.
The table's residual is the projected GBMS eigenproblem residual, at most
6.44e-11. Full physical FE residuals are 6.7% to 13.8%: these are reconstructed
GBMS modes, not exact FE eigenvectors. The small FRF error does not by itself
validate the full physical eigenproblem. No full FE modal analysis is claimed.

## Results

Complete 901-frequency run on the same physical model:

| Method | Retained DOFs | Setup [s] | FRF [s] | Total [s] | FRF time reduction |
| --- | ---: | ---: | ---: | ---: | ---: |
| Full FE | 31,542 | 49.355 | 1,849.667 | 1,899.022 | 0% |
| GBMS super-elements | 14,029 | 2,115.701 | 1,496.501 | 3,612.202 | 19.094% |

The complete complex FRF relative L2 error is 0.05497%. The maximum pointwise
FRF error is 1.499% at 107 Hz. The
complex translational displacement field at 123 Hz has relative L2 error
0.04269%. Setup includes the historical measured CB snapshot preparation;
it was not remeasured using the newer block solver. The first calculation
including setup is slower than FE. The 19.094% saving applies to the FRF
sweep with a prepared basis, not to total runtime.

- `full_FE_frf.png`: completed 901-point FE reference (measured solve: 1849.7 s).
- `full_vs_gbms_frf_error.png`: full FRFs and complex relative error underneath.
- `full_vs_gbms_timing.png`: setup, complete FRF time, total and time reduction.
- `full_vs_gbms_displacement_123Hz.png`: FE/GBMS real vertical displacement,
  common color and deformation scales, gray undeformed reference.
- `full_vs_gbms_stress_123Hz.png`: FE/GBMS peak von Mises stress, common scale.
- `most_participating_modes.png`, `modal_mass_participation.png`, `modal_mass_table.png`.
- `harmonic_stress.png` and `analysis.txt`.

## ParaView

Open a `.pvd` collection from `animation/`: `mode_1.pvd` through `mode_6.pvd`,
`harmonic_stress.pvd`, or `full_FE_123Hz.pvd`. Each contains 48 phase frames over
one period. Static `.vtu` files are also exported.

The geometry is already visually deformed: no extra Warp By Vector filter is
needed. One constant display factor per animation sets the peak displacement
to 6% of the model length. The animation starts at peak motion. Physical
displacements and stresses remain unchanged; `reference_position` and
`display_deformation_scale` retain the reference geometry and visual factor.

## Numerical Caches

`.jls` files are Julia Serialization caches, readable with
`using Serialization; data = deserialize(path)`. Their signatures check the
physical problem and reduction parameters before reuse. The complete FE
reference is saved independently, so changing GBMS settings does not require
repeating FE. Checkpoint files retain partial sweeps but are not substituted
for complete results. PNGs are the directly viewable output.

## Verification

After generating the results, run:

```julia
include("test/fuselage_final_verify.jl")
```

The integrated verification passes 164 assertions: exact Galerkin projection,
empty projection blocks, block-chain solves, rigid-motion preservation,
repeated-mode load selection, common physical FE/GBMS data and ParaView
animation scaling. It reuses the completed FRFs and does not rerun the
901-frequency sweep. Physical FE modal residuals are reported separately
from projected GBMS residuals, with the limitation noted above.
