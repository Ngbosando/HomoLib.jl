# Fuselage: Full FE Versus WFEM + GBMS

```julia
include("Example/code/studies/aicraft/fuselage_wfe_gbms_compare.jl")
result = FuselageWFEGBMS.main()
```

The physical mesh, shell matrices, free-free conditions, two opposed right-end
forces and observation are exactly those of `fuselage_fields_gbms.jl`. The
complete FE reference in `../fields/fe_reference.jls` is reused, not recomputed.
The complete frequency grid is 20:0.2:200 Hz (901 points).

GBMS reduces both the internal fixed-interface coordinates (384 to 80 per
regular cell) and the interfaces (288 to 248 per regular interface). The existing
LCC basis includes the already validated CB response enrichment. These are the
same reduced physical spaces as the assembled GBMS calculation, not new bases
trained against FE results.

WFEM is then applied to the reduced periodic cell. Existing Alvaro functions
compute one complete wave spectrum per frequency. The same spectrum supplies
the two periodic DSM super-elements. Independent eigenvectors are retained even
when their eigenvalues coincide; eigenvalue-only dispersion filtering is not
appropriate for this complete forced-response basis. No frequency is nudged.
The WFEM/DSM library implementations are unchanged.

Wave coordinates are equilibrated with a common static interface energy metric
before the Alvaro calculation. The DSM is transformed back afterwards. The
small floor in the scaling weights limits the coordinate condition number; it
does not modify physical stiffness, mass, damping or the GBMS subspace.

The head, door junction and two exceptional end cells use local dynamic
condensation. The first cell contains extra unshared frame coordinates; the last
has additional load/observation traces. They are not assumed identical to the
periodic reference cell. Thus 29 + 1 cells remain in P1 and 9 + 1 in P2, exactly
the original 30/10 counts. Only six exposed interfaces are assembled and solved
by block elimination. The 1,434-DOF coupled solve is a dynamic condensation of
the 14,029-DOF retained GBMS space, not a claim that GBMS itself retains only
1,434 DOFs.

Checks isolate the different approximations: local FE assembly must reproduce
the cached Galerkin matrices, periodic cells must share the same condensed
matrices, and wave condensation must reproduce the assembled GBMS response.
The final PNG error compares the complex WFEM-GBMS FRF with the full FE FRF.

Outputs:

- `full_vs_wfe_gbms_frf_error.png`: complete FRFs with relative error below.
- `full_vs_wfe_gbms_timing.png`: preparation, complete FRF, total and time reduction.
- `analysis.txt`: formulation, DOF accounting and measured results.
- `complete_frf.jls`: cached numerical WFEM-GBMS response.
- `wave_context.jls`: reduced local cells; no new FE mesh.
- `wave_validation.jls`: equivalence checks against assembled GBMS.

FRF timings exclude plotting, checkpoint I/O and compilation warm-up. Preparation
includes the original cached GBMS and CB snapshot preparation, so it is not
presented as a zero-cost reduction just because its cache exists. The first-run
total and the reusable-basis FRF time are reported separately.

The mode, stress and ParaView exports in `../fields` remain results recovered
from the assembled GBMS physical basis. This file adds the requested WFE forced
response comparison; it does not relabel those earlier analyses as WFE.
