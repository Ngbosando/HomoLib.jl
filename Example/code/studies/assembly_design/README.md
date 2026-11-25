# Assembly design study

The current validated pilot runs two complete and fabricable candidates:

```text
Julia shape grammar -> engineering checks -> FreeCAD -> Gmsh -> HomoLib -> MetaExplorer
```

The candidates are two different derivations, not two thickness samples:

- `ASM_PILOT_01`: split plummer supports, continuous plate, locating bearing B,
  shoulder-pulley-spacer stack, parallel key, locknut and three-groove pulley;
- `ASM_PILOT_02`: machined split supports, twin rails, locating bearing A,
  spacer-pulley-shoulder stack, clamping hub, end plate and two-groove pulley.

Scaling to 20,000 candidates is postponed until these two complete chains have
been reviewed. The large concept sampler is balanced across categorical rules
and only uses industrial-size dimensional steps. It does not create micrometre
variants of one geometry.

The reference pulley assembly is one admissible member of the design space. It
is not a geometry that every generated concept must reproduce. The concept
grammar varies bearing housings, base construction, locating-bearing side,
shaft-stack order, torque interface, axial retention and dimensions.

FreeCAD generates the complete pulley, including hub, web, rim and V-grooves.
The analysis mesh still resolves the shaft only. Pulley mass is calculated from
the generated dimensions and applied as a translational lumped mass at its hub.
The bearing seats are radial supports and the pulley seat receives the
distributed load. Each CAD derivation is also projected directly by FreeCAD
TechDraw to an SVG image, without a Gmsh rendering surrogate.

The shaft length is an explicit 160 mm requirement. The functional stack is
placed inside that length and both end lengths are derived. A worst-case axial
dimension chain includes shaft, bearing-width, machined-length and pulley-hub
tolerances, plus the required assembly and retention lengths.

## Kinematics

The shaft axis is `x`. The default fixed-floating arrangement is represented as:

- floating bearing A: `Ty`, `Tz` restrained; `Tx` free;
- locating bearing B: `Tx`, `Ty`, `Tz` restrained;
- shaft rotation `Rx` retained as the functional motion;
- two separated radial supports restrain rigid rotations `Ry` and `Rz`;
- the base attachment restrains all six base rigid-body motions.

The concept assessment rejects a configuration without one and only one axial
locator or without a thermal-expansion path. The shaft-only FE model constrains
the mean radial translations of each bearing seat while leaving section
rotations free. One mean axial constraint locates the shaft and a zero-spin
gauge removes only the unused rigid rotation. The pulley force is applied
around the central shaft section. The analytical cross-check uses a stepped
Timoshenko beam, including bending and shear flexibility. This remains a
radial-load screening model and does not simulate the running shaft rotation.

## Prototype budget

The default exploratory envelope is deliberately broad and can be replaced
when the real workshop quotations are known:

- six prototypes in one month;
- maximum market and paid cost of `900 EUR` per prototype;
- maximum monthly paid total of `5,400 EUR`;
- bearings, housings and pulley marked as donated by default.

Every BOM keeps both the market value and the paid value. A donated component
therefore has zero paid cost but is never hidden from the total economic value.
MetaExplorer can then select a narrower range such as `300-500 EUR`. The
generated costs are screening estimates, not supplier quotations.

Before export, every concept must satisfy the dimension chain, fixed-floating
kinematics, manufacturability, cost envelope, minimum safety factor, maximum
deflection, minimum bearing life, minimum radial stiffness, critical-speed
margin and rotating-mass limit.

Generate the broad concept space without running FreeCAD, Gmsh or HomoLib for
every point:

```powershell
julia --project=. Example/code/studies/assembly_design/run_assembly_concepts.jl
```

The grammar contains `78,732` discrete combinations, including `2,916`
different component/topology-family signatures before dimensional levels are
applied. The command samples and exports `20,000` valid concepts in randomized,
reproducible order. MetaExplorer receives all `20,000` rows, not a 1,000-row
subsample. The exploratory set uses the broad `900 EUR` envelope; the two
six-prototype portfolios are reassessed with the workshop limits of `500 EUR`
paid per prototype and `3,000 EUR` paid per month.

Run the complete two-candidate pilot from the HomoLib project root:

```powershell
julia --project=. Example/code/studies/assembly_design/run_two_complete_assemblies.jl
```

The run writes two FreeCAD assemblies, STEP files, Gmsh meshes, HomoLib VTU
results, FreeCAD geometry SVG files, FRF PNG files, one line-by-line BOM, one
budget summary and a two-row MetaExplorer dataset below `output/pilot_2/`.

Run one candidate for each bearing diameter with the same 8 mm base:

```powershell
julia --project=. Example/code/studies/assembly_design/run_assembly_batch.jl
```

Run the end-to-end smoke test:

```powershell
julia --project=. Example/code/studies/assembly_design/test_assembly_design.jl
```

Outputs are written below `output/`:

- one `FCStd` assembly;
- assembly and shaft `STEP` files;
- the Gmsh shaft mesh;
- a HomoLib static `VTU` result;
- a FreeCAD TechDraw geometry SVG and radial-receptance FRF PNG;
- `meta_explorer/candidates.csv`.

The CSV contains both absolute paths and paths relative to `meta_explorer/`, so
the complete folder can be moved and opened as a dataset. It also records the
shape-rule trace, design parameters, shaft and pulley masses, radial stiffness,
critical-speed ratio, bearing life, displacement, stress, support reactions,
force-balance error, modal residual and elapsed times used for filtering and
ranking.

Base dimensions already belong to the design grammar and CAD dataset. They do
not change the current shaft-only FE response; they will become mechanical
variables when the support and base solids are added to the analysis model.

The catalog entries in `AssemblyGrammar` are initial neutral dimension sets,
not certified supplier references. A production catalog adapter will replace
them without changing the CAD, mesh, or solver interfaces.

## MetaExplorer

The laboratory MetaExplorer source is kept in `MetaExplorer/` with its original
dataset unchanged. The assembly study exports a separate compatible bundle to
`MetaExplorer/design_explorer_data/AssemblyDesign/`. Its CSV uses the native
`in:`, `out:` and `img` column conventions.

Export the already computed three-candidate batch without rerunning FreeCAD,
Gmsh or HomoLib:

```powershell
julia --project=. Example/code/studies/assembly_design/export_existing_to_metaexplorer.jl
```

Export and serve the dataset locally:

```powershell
julia --project=. Example/code/studies/assembly_design/serve_metaexplorer.jl
```

Then open:

```text
http://127.0.0.1:8765/index.html?dataset=assembly_design
```

The categorical axes use the following compact codes:

| Axis | 1 | 2 | 3 |
|---|---|---|---|
| `Support` | split plummer | two-bolt flange | machined pedestal |
| `Base` | single plate | twin feet | folded sheet |
| `FixedSide` | bearing A | bearing B | - |
| `Stack` | shoulder-pulley-spacer | spacer-pulley-shoulder | - |
| `Torque` | parallel key | clamping hub | spline |
| `Retention` | locknut | circlip | end plate |

Every row in the pilot MetaExplorer dataset is CAD-generated, meshed, solved
and accompanied by geometry and FRF images. Image paths are internal and are
not shown in the attribute panel. Rejected concepts are never exported.
