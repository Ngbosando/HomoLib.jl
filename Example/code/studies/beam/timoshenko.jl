# Fig. 9 — validation FEM/WFEM avec l'élément poutre de Timoshenko de HomoLib
#
# Remplacement du modèle continu 2D Tri6 par une poutre spatiale Lin3 :
#
#   - axe e1 : x ;
#   - axe e2 : y ;
#   - axe e3 : z ;
#   - déplacement observé : uy ;
#   - flexion associée : EI3 ;
#   - cisaillement associé : G As2.
#
# La plaque 2D en contraintes planes possède implicitement une largeur hors plan
# égale à 1 m. La section équivalente de la poutre est donc un rectangle :
#
#   largeur suivant z : B = 1 m ;
#   hauteur suivant y : T = 0.01 m.
#
# Ainsi :
#
#   S  = B*T,
#   I2 = T*B^3/12,
#   I3 = B*T^3/12.
#
# La masse totale en translation reste rho*L*T, identique au modèle 2D.
#
# IMPORTANT :
# Le test statique de Timoshenko utilisait un point de Gauss afin d'éviter le
# verrouillage en cisaillement. Ce choix ne convient pas ici : H'MH est
# quartique pour Lin3, et une intégration insuffisante produit une masse
# cohérente sous-intégrée et potentiellement singulière.
#
# La présente validation dynamique utilise donc deux points de Gauss.
# Avec 100 éléments sur 0.3 m, le verrouillage de cisaillement doit être faible.
#
# Dépendances :
#   HomoLib
#   FRF/frf.jl, pour wfem_frf
#   CairoMakie
#
# Le calcul FEM de la FRF est volontairement écrit directement avec solve! afin
# de ne dépendre d'aucune hypothèse éventuelle de fem_frf sur le nombre de DDL
# par nœud.

using HomoLib
using LinearAlgebra
using SparseArrays
using Printf
using Statistics
using Test
using CairoMakie

include(joinpath(@__DIR__, "..", "..", "FRF", "frf.jl"))


# =============================================================================
# 1. ARTICLE AND BEAM PARAMETERS
# =============================================================================

const L = 0.300
const T = 0.010

const E = 210.0e9
const NU = 0.30
const RHO = 7850.0
const ETA = 0.002

const UDRIVE = 1.0e-5

# Unit out-of-plane width of the original plane-stress model.
const BWIDTH = 1.0

const AREA = BWIDTH * T

# Local axes:
# e1 = x, e2 = y, e3 = z.
#
# I2 is bending about y and I3 is bending about z.
# The imposed/observed uy motion excites bending about z.
const I2 = T * BWIDTH^3 / 12
const I3 = BWIDTH * T^3 / 12

const KAPPA2 = 5 / 6
const KAPPA3 = 5 / 6

const G = E / (2 * (1 + NU))

# Saint-Venant torsion constant of a thin rectangular section.
# Formula for a >= b:
# J ≈ a*b^3 * [1/3 - 0.21*(b/a)*(1 - b^4/(12*a^4))].
function rectangular_torsion_constant(a::Real, b::Real)
    major = max(Float64(a), Float64(b))
    minor = min(Float64(a), Float64(b))

    major * minor^3 * (
        1 / 3 -
        0.21 * (minor / major) *
        (1 - minor^4 / (12 * major^4))
    )
end

const JTORSION =
    rectangular_torsion_constant(BWIDTH, T)

const IPOLAR = I2 + I3

# Global mesh and frequency sweep.
#
# The original Tri6 model has 100 quadratic elements along the beam length.
# We therefore use one genuine quadratic line element Lin3 per physical cell.
#
# HomoLib line-element ordering follows Gmsh:
#   Lin3 connectivity = [left endpoint, right endpoint, midpoint].
#
# Consequently, one cell already contains:
#   2 interface sections,
#   1 internal section,
#   6 internal beam DOFs.
const NCELLS = 100

const LINE_NODES_PER_ELEMENT = 3
const LINE_ELEMENT =
    Symbol("Lin$(LINE_NODES_PER_ELEMENT)")

const ELEMENTS_PER_CELL = 1
const NELEM = NCELLS * ELEMENTS_PER_CELL

# A Gauss rule with n = number of interpolation nodes exactly integrates:
#   Nᵀ M N for the consistent mass,
#   the polynomial products occurring in Bᵀ C B.
const INT_ORDER =
    LINE_NODES_PER_ELEMENT

# Total number of global geometric sections for a conforming high-order line
# mesh with shared element endpoints.
const NNODES =
    NELEM * (LINE_NODES_PER_ELEMENT - 1) + 1
const NFREQ = 3000
const FMAX = 5.0e4

const OBS_X = 0.49 * L

const FIGS =
    joinpath(@__DIR__, "figure", "fig9_timoshenko")


# =============================================================================
# 2. GENERIC LINE MESH
# =============================================================================

"""
    high_order_line_mesh(length, number_of_elements, nodes_per_element)

Create a straight conforming line mesh using the ordering expected by
`Lin2` to `Lin6` in HomoLib.

The global nodes are stored in increasing physical x order. For every element,
the connectivity is then reordered to the Gmsh convention used by HomoLib:

```text
[left endpoint, right endpoint, internal nodes from left to right]
```

Examples:

```text
Lin2: [left, right]
Lin3: [left, right, midpoint]
Lin4: [left, right, internal_1, internal_2]
```
"""
function high_order_line_mesh(
        length::Float64,
        number_of_elements::Int,
        nodes_per_element::Int)

    number_of_elements >= 1 ||
        error("number_of_elements must be positive.")

    2 <= nodes_per_element <= 6 ||
        error(
            "HomoLib line elements are implemented from Lin2 to Lin6.",
        )

    polynomial_order =
        nodes_per_element - 1

    number_of_nodes =
        number_of_elements * polynomial_order + 1

    nodes =
        zeros(Float64, number_of_nodes, 3)

    connectivity =
        Matrix{Int}(
            undef,
            number_of_elements,
            nodes_per_element,
        )

    dx =
        length / (number_of_nodes - 1)

    @inbounds for node in 1:number_of_nodes
        nodes[node, 1] =
            (node - 1) * dx
    end

    @inbounds for element in 1:number_of_elements
        left_node =
            (element - 1) * polynomial_order + 1

        right_node =
            element * polynomial_order + 1

        connectivity[element, 1] =
            left_node

        connectivity[element, 2] =
            right_node

        for local_internal in 1:polynomial_order-1
            connectivity[element, 2 + local_internal] =
                left_node + local_internal
        end
    end

    nodes, connectivity
end


# =============================================================================
# 3. TIMOSHENKO MATERIAL
# =============================================================================

const BEAM_MATERIAL = BeamMaterial3D(
    E = E,
    ν = NU,
    ρ = RHO,
    A = AREA,
    κ2 = KAPPA2,
    κ3 = KAPPA3,
    I2 = I2,
    I3 = I3,
    J = JTORSION,
    Ip = IPOLAR,
)


# =============================================================================
# 4. DIRECT COMPLEX FEM FRF
# =============================================================================

"""
    beam_frf(K, M, bcs, observation_dof, frequencies; eta)

Compute the displacement magnitude at one global beam DOF.

The dynamic stiffness is

    D(ω) = (1 + iη)K - ω²M.

Prescribed displacements are imposed by HomoLib's `DirichletBC` and `solve!`.
"""
function beam_frf(
        K::SparseMatrixCSC,
        M::SparseMatrixCSC,
        bcs,
        observation_dof::Int,
        frequencies::AbstractVector{<:Real};
        eta::Real)

    size(K) == size(M) ||
        error("K and M must have identical dimensions.")

    number_of_dofs = size(K, 1)

    response =
        fill(NaN, length(frequencies))

    rhs =
        zeros(ComplexF64, number_of_dofs)

    initial_displacement =
        zeros(ComplexF64, number_of_dofs)

    Kcomplex =
        sparse(ComplexF64.(K))

    Mcomplex =
        sparse(ComplexF64.(M))

    stiffness_factor =
        ComplexF64(1.0, eta)

    for (index, frequency) in pairs(frequencies)
        omega =
            2 * pi * Float64(frequency)

        dynamic_stiffness =
            stiffness_factor .* Kcomplex -
            omega^2 .* Mcomplex

        displacement = solve!(
            dynamic_stiffness,
            rhs,
            initial_displacement,
            bcs,
        )

        response[index] =
            abs(displacement[observation_dof])
    end

    response
end


# =============================================================================
# 5. MATRIX DIAGNOSTICS
# =============================================================================

"""
    relative_symmetry_error(A)

Return

    ||A - Aᵀ||∞ / max(||A||∞, eps())

This is preferable to `issymmetric(A)` for assembled floating-point matrices:
the latter requires bitwise equality of every mirrored coefficient.
"""
function relative_symmetry_error(
        A::AbstractMatrix)

    denominator =
        max(
            norm(A, Inf),
            eps(Float64),
        )

    norm(
        A - transpose(A),
        Inf,
    ) / denominator
end


# =============================================================================
# 6. COMPLETE BEAM FEM MESH AND ASSEMBLY
# =============================================================================

nodes, elems =
    high_order_line_mesh(
        L,
        NELEM,
        LINE_NODES_PER_ELEMENT,
    )

ndof =
    6 * size(nodes, 1)

left_node = 1
right_node = size(nodes, 1)

@printf(
    "[fig9-beam] %s: %d cells x %d element/cell = %d quadratic elements, %d sections, %d DOF\n",
    String(LINE_ELEMENT),
    NCELLS,
    ELEMENTS_PER_CELL,
    size(elems, 1),
    size(nodes, 1),
    ndof,
)

@printf(
    "[fig9-beam] section: A=%.8e, I2=%.8e, I3=%.8e, J=%.8e m^4\n",
    AREA,
    I2,
    I3,
    JTORSION,
)

geom = precompute_geometric_data(
    LINE_ELEMENT,
    INT_ORDER,
    3,
    elems,
    nodes,
    BEAM_MATERIAL;
    beam_orientation = [0.0, 1.0, 0.0],
)

asm = assemble_KMF(
    elems,
    nodes,
    BEAM_MATERIAL,
    3,
    geom;
    compute_mass = :consistent,
)

K = asm.K
M = asm.M

symmetry_error_K =
    relative_symmetry_error(K)

symmetry_error_M =
    relative_symmetry_error(M)

@printf(
    "[fig9-beam] relative symmetry: K=%.3e, M=%.3e\n",
    symmetry_error_K,
    symmetry_error_M,
)

# Translational DOF families.
dofs_x =
    collect(1:6:ndof)

dofs_y =
    collect(2:6:ndof)

dofs_z =
    collect(3:6:ndof)

mass_expected =
    RHO * AREA * L

mass_x =
    sum(M[dofs_x, dofs_x])

mass_y =
    sum(M[dofs_y, dofs_y])

mass_z =
    sum(M[dofs_z, dofs_z])

@printf(
    "[fig9-beam] translational mass: Mx=%.8f, My=%.8f, Mz=%.8f kg | expected %.8f kg\n",
    mass_x,
    mass_y,
    mass_z,
    mass_expected,
)


# =============================================================================
# 7. ARTICLE BOUNDARY CONDITIONS AND OBSERVATION
# =============================================================================

# Driven clamp at x=0:
#
#   ux = 0,
#   uy = UDRIVE,
#   uz = 0,
#   theta_x = theta_y = theta_z = 0.
#
# Fixed clamp at x=L: all six DOFs are zero.
bc_left = DirichletBC(
    [left_node],
    trues(6),
    [0.0, UDRIVE, 0.0, 0.0, 0.0, 0.0],
    6,
)

bc_right = DirichletBC(
    [right_node],
    trues(6),
    zeros(6),
    6,
)

bcs =
    [bc_left, bc_right]

obs_node =
    argmin(abs.(nodes[:, 1] .- OBS_X))

obs_dof_y =
    6 * (obs_node - 1) + 2

@printf(
    "[fig9-beam] observation x=%.6f m, node=%d, global uy DOF=%d\n",
    nodes[obs_node, 1],
    obs_node,
    obs_dof_y,
)


# =============================================================================
# 8. BASIC ASSEMBLY AND LOW-FREQUENCY VALIDATION
# =============================================================================

@testset "Fig.9 Timoshenko beam — assembly" begin
    @test LINE_ELEMENT === :Lin3
    @test size(elems, 2) == 3
    @test size(elems, 1) == NCELLS
    @test size(nodes, 1) == 2 * NCELLS + 1

    # First Lin3 element in HomoLib/Gmsh ordering:
    # left endpoint, right endpoint, midpoint.
    @test vec(elems[1, :]) == [1, 3, 2]

    @test size(K) == (ndof, ndof)
    @test size(M) == (ndof, ndof)

    # Floating-point assembly is checked relatively, not bitwise.
    @test symmetry_error_K < 1.0e-12
    @test symmetry_error_M < 1.0e-12

    @test mass_x ≈ mass_expected rtol = 1.0e-11
    @test mass_y ≈ mass_expected rtol = 1.0e-11
    @test mass_z ≈ mass_expected rtol = 1.0e-11

    @test minimum(diag(M)) > 0.0
end

let
    D0 =
        sparse(
            ComplexF64(1.0, ETA) .* ComplexF64.(K),
        )

    U0 = solve!(
        D0,
        zeros(ComplexF64, ndof),
        zeros(ComplexF64, ndof),
        bcs,
    )

    left_dofs =
        1:6

    right_dofs =
        ndof-5:ndof

    @printf(
        "[fig9-beam] check f=0: left=[%s], right max|u|=%.3e\n",
        join(
            [
                @sprintf("%.3e", abs(U0[dof]))
                for dof in left_dofs
            ],
            ", ",
        ),
        maximum(abs.(U0[right_dofs])),
    )

    @testset "Fig.9 Timoshenko beam — prescribed displacement" begin
        @test U0[1] ≈ 0.0 atol = 1.0e-14
        @test U0[2] ≈ UDRIVE atol = 1.0e-14
        @test U0[3] ≈ 0.0 atol = 1.0e-14
        @test U0[4] ≈ 0.0 atol = 1.0e-14
        @test U0[5] ≈ 0.0 atol = 1.0e-14
        @test U0[6] ≈ 0.0 atol = 1.0e-14

        @test maximum(abs.(U0[right_dofs])) <= 1.0e-14
    end
end


# =============================================================================
# 9. COMPLETE BEAM FEM FREQUENCY SWEEP
# =============================================================================

freqs =
    collect(
        range(
            0.0,
            FMAX;
            length = NFREQ,
        ),
    )

t0 =
    time()

frf =
    beam_frf(
        K,
        M,
        bcs,
        obs_dof_y,
        freqs;
        eta = ETA,
    )

@printf(
    "[fig9-beam] FEM sweep: %d frequencies in %.1f s\n",
    NFREQ,
    time() - t0,
)

@testset "Fig.9 Timoshenko beam — FEM FRF" begin
    @test length(frf) == NFREQ
    @test all(isfinite, frf)
    @test all(frf .>= 0.0)

    # The zero-frequency response is finite and bounded by the imposed motion.
    @test frf[1] >= 0.0
    @test frf[1] <= UDRIVE
end


# =============================================================================
# 10. WFEM CELL FROM THE SAME TIMOSHENKO ELEMENT
# =============================================================================

const DCELL =
    L / NCELLS

# One genuine high-order element per physical periodic cell.
#
# For Lin3:
#   connectivity position 1 -> left endpoint;
#   connectivity position 2 -> right endpoint;
#   connectivity position 3 -> midpoint.
#
# In global physical node numbering, the cell nodes remain ordered by x:
#   node 1 -> left interface;
#   node 2 -> internal midpoint;
#   node 3 -> right interface.
cnodes, celems =
    high_order_line_mesh(
        DCELL,
        ELEMENTS_PER_CELL,
        LINE_NODES_PER_ELEMENT,
    )

cgeom = precompute_geometric_data(
    LINE_ELEMENT,
    INT_ORDER,
    3,
    celems,
    cnodes,
    BEAM_MATERIAL;
    beam_orientation = [0.0, 1.0, 0.0],
)

casm = assemble_KMF(
    celems,
    cnodes,
    BEAM_MATERIAL,
    3,
    cgeom;
    compute_mass = :consistent,
)

cK =
    casm.K

cM =
    casm.M

# Node-wise beam ordering with six DOFs per section.
number_of_cell_nodes =
    size(cnodes, 1)

left_cell_node =
    1

right_cell_node =
    number_of_cell_nodes

internal_cell_nodes =
    collect(2:number_of_cell_nodes-1)

cdofL =
    collect(1:6)

right_dof_start =
    6 * (right_cell_node - 1) + 1

cdofR =
    collect(
        right_dof_start:
        right_dof_start + 5,
    )

cdofI = [
    6 * (node - 1) + component
    for node in internal_cell_nodes
    for component in 1:6
]

cnL =
    length(cdofL)

cperm =
    vcat(
        cdofL,
        cdofR,
        cdofI,
    )

cKp =
    cK[cperm, cperm]

cMp =
    cM[cperm, cperm]

cL =
    collect(1:cnL)

cR =
    collect(cnL+1:2cnL)

cI =
    collect(2cnL+1:length(cperm))

cmst =
    collect(1:2cnL)

sdamp =
    ComplexF64(1.0, ETA)

wcell = (
    dofL = cL,
    dofR = cR,
    dofI = cI,

    KMM =
        sdamp .* ComplexF64.(cKp[cmst, cmst]),

    MMM =
        Matrix(cMp[cmst, cmst]),

    KMI =
        sdamp .* ComplexF64.(cKp[cmst, cI]),

    MMI =
        Matrix(cMp[cmst, cI]),

    KIM =
        sdamp .* ComplexF64.(cKp[cI, cmst]),

    MIM =
        Matrix(cMp[cI, cmst]),

    KII =
        sdamp .* ComplexF64.(cKp[cI, cI]),

    MII =
        Matrix(cMp[cI, cI]),

    n_interface =
        cnL,

    params = (
        L = DCELL,
        a = DCELL,
        cs = sqrt(G / RHO),
    ),
)

# Driven left section of the complete beam.
cdL =
    zeros(ComplexF64, cnL)

cdL[2] =
    UDRIVE

# Observation at the y displacement of a section.
cobs_idx =
    [2]

const KOBS =
    round(Int, OBS_X / DCELL)

@printf(
    "[fig9-beam-wfem] cell=%.6f m, element=%s, nL=%d, nI=%d, KOBS=%d, xobs=%.6f m\n",
    DCELL,
    String(LINE_ELEMENT),
    cnL,
    length(cI),
    KOBS,
    KOBS * DCELL,
)

@testset "Fig.9 Timoshenko beam — internal cell DOFs" begin
    @test LINE_ELEMENT === :Lin3
    @test size(celems) == (1, 3)
    @test vec(celems[1, :]) == [1, 3, 2]
    @test internal_cell_nodes == [2]

    expected_internal_sections =
        ELEMENTS_PER_CELL *
        (LINE_NODES_PER_ELEMENT - 1) - 1

    expected_internal_dofs =
        6 * expected_internal_sections

    @test length(cdofI) ==
          expected_internal_dofs

    @test length(cI) ==
          expected_internal_dofs

    @test !isempty(cI)

    @test size(wcell.KMI) ==
          (2cnL, expected_internal_dofs)

    @test size(wcell.KIM) ==
          (expected_internal_dofs, 2cnL)

    @test size(wcell.KII) ==
          (expected_internal_dofs, expected_internal_dofs)

    @test size(wcell.MII) ==
          (expected_internal_dofs, expected_internal_dofs)

    # With both cell interfaces held fixed, the internal static stiffness must
    # be positive definite. This guarantees a well-defined static condensation.
    KII_static =
        Matrix(cKp[cI, cI])

    @test isposdef(
        Symmetric(KII_static),
    )

    # Explicit Schur complement at a non-resonant low frequency. This does not
    # duplicate the full WFEM calculation; it verifies that the internal dynamic
    # block has the expected size and can be condensed.
    test_frequency =
        10.0

    test_omega =
        2 * pi * test_frequency

    Dcell =
        sdamp .* ComplexF64.(cKp) -
        test_omega^2 .* ComplexF64.(cMp)

    DMM =
        Matrix(Dcell[cmst, cmst])

    DMI =
        Matrix(Dcell[cmst, cI])

    DIM =
        Matrix(Dcell[cI, cmst])

    DII =
        Matrix(Dcell[cI, cI])

    Dcondensed =
        DMM -
        DMI * (DII \ DIM)

    @test size(Dcondensed) ==
          (2cnL, 2cnL)

    @test all(isfinite, Dcondensed)

    # The undamped FE operators are symmetric. Hysteretic damping multiplies K
    # by a complex scalar, so the dynamic stiffness remains complex-symmetric.
    @test Dcondensed ≈
          transpose(Dcondensed) rtol = 1.0e-10 atol = 1.0e-5
end

tw =
    time()

frf_wfem = wfem_frf(
    wcell,
    freqs,
    cdL,
    NCELLS,
    KOBS,
    cobs_idx;
    nev = 2cnL,
)

@printf(
    "[fig9-beam-wfem] sweep in %.1f s; valid=%d/%d\n",
    time() - tw,
    count(isfinite, frf_wfem),
    NFREQ,
)


# =============================================================================
# 11. FEM/WFEM COMPARISON
# =============================================================================

valid_comparison =
    isfinite.(frf) .&
    isfinite.(frf_wfem) .&
    (frf .> 0.0) .&
    (frf_wfem .> 0.0)

number_of_valid_points =
    count(valid_comparison)

log_rms = if number_of_valid_points > 0
    sqrt(
        mean(
            (
                log10.(frf[valid_comparison]) .-
                log10.(frf_wfem[valid_comparison])
            ).^2,
        ),
    )
else
    Inf
end

@printf(
    "[fig9-beam] FEM/WFEM log-RMS=%.6f over %d points\n",
    log_rms,
    number_of_valid_points,
)

@testset "Fig.9 Timoshenko beam — WFEM" begin
    @test length(frf_wfem) == NFREQ

    # Keep this first validation tolerant: resonance peaks amplify tiny
    # frequency shifts in a pointwise logarithmic metric.
    @test number_of_valid_points >=
          round(Int, 0.90 * NFREQ)

    @test isfinite(log_rms)
    @test log_rms < 0.25
end


# =============================================================================
# 12. EXPORT AND FIGURE
# =============================================================================

mkpath(FIGS)

csv =
    joinpath(
        FIGS,
        "beam_fig9_timoshenko_frf.csv",
    )

open(csv, "w") do io
    println(
        io,
        "f_Hz,u_fem_beam_m,u_wfem_beam_m,drive_m",
    )

    for index in eachindex(freqs)
        @printf(
            io,
            "%.9e,%.9e,%.9e,%.9e\n",
            freqs[index],
            frf[index],
            frf_wfem[index],
            UDRIVE,
        )
    end
end

figure =
    Figure(
        size = (920, 500),
        fontsize = 14,
    )

axis = Axis(
    figure[1, 1];
    xlabel = "Frequency [kHz]",
    ylabel = "Displacement uy [m]",
    yscale = log10,
    title =
        "Fig. 9 — Timoshenko beam FEM vs WFEM",
)

valid_fem =
    isfinite.(frf) .&
    (frf .> 0.0)

lines!(
    axis,
    freqs[valid_fem] ./ 1.0e3,
    frf[valid_fem];
    linewidth = 2.2,
    label = "FEM beam HomoLib",
)

valid_wfem =
    isfinite.(frf_wfem) .&
    (frf_wfem .> 0.0)

lines!(
    axis,
    freqs[valid_wfem] ./ 1.0e3,
    frf_wfem[valid_wfem];
    linewidth = 1.2,
    linestyle = :dash,
    label = "WFEM beam HomoLib",
)

axislegend(
    axis;
    position = :rb,
)

xlims!(
    axis,
    0.0,
    FMAX / 1.0e3,
)

ylims!(
    axis,
    1.0e-8,
    1.0e-2,
)

png =
    joinpath(
        FIGS,
        "beam_fig9_timoshenko_frf.png",
    )

save(
    png,
    figure,
)

println(
    "[fig9-beam] wrote ",
    png,
    " and ",
    csv,
)
