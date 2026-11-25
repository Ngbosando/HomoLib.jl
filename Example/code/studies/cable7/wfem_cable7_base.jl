# 1. DEPENDENCIES AND WFEM INTERFACE

using LinearAlgebra
using SparseArrays
using Printf

using HomoLib: ElasticMaterial, precompute_geometric_data, assemble_KMF

include(joinpath(@__DIR__, "..", "..", "mesh", "tri_cable.jl"))
using PeriodicStructures
include(joinpath(@__DIR__, "cable7_prestress.jl"))
include(joinpath(@__DIR__, "..", "..", "common", "wave_speeds.jl"))

using PeriodicStructures: configure_wfem_backend!,
             wfem_modes,
             cms_reduce_cell,
             gbms_reduce_cell,
             forward_propagating_modes,
             compute_dispersion,
             compute_dispersion_tracked,
             normalize_wfem_formulation,
             validate_cms_reduction

using .Cable7Prestress: PrestressParams,
                        cable7_prestress_field_factory,
                        assemble_K_sigma,
                         semi_contact_length

# 2. MATERIAL AND NONDIMENSIONAL UTILITIES

steel_cs(; E::Real = 210.0e9, nu::Real = 0.3, rho::Real = 7800.0) =
    shear_velocity(; E = E, nu = nu, rho = rho)

steel_cl(; E::Real = 210.0e9, nu::Real = 0.3, rho::Real = 7800.0) =
    long_velocity(; E = E, nu = nu, rho = rho)

omega_from_Omega(Omega::Real, a::Real, cs::Real) = Omega * cs / a

frequency_hz_from_Omega(Omega::Real, a::Real, cs::Real) =
    omega_from_Omega(Omega, a, cs) / (2 * pi)

Omega_from_frequency_hz(f::Real, a::Real, cs::Real) =
    2 * pi * f * a / cs

default_wfem_formulations(; sparse::Bool = true) =
    sparse ? (:alvaro_sparse, :huang_sparse, :transfer_sparse, :zhong_sparse) :
             (:alvaro, :huang, :transfer, :zhong)

# 3. MESH TAGS AND CABLE GEOMETRY

function remap_tags(elements::Matrix{Int}, ind_BACK::Vector{Int},
                    ind_FRONT::Vector{Int}, ind_I::Vector{Int})
    used = sort(unique(vec(elements)))
    tag_to_idx = Dict(t => i for (i, t) in enumerate(used))
    new_elements = [tag_to_idx[t] for t in elements]
    new_elements = reshape(new_elements, size(elements))
    new_BACK  = [tag_to_idx[t] for t in ind_BACK]
    new_FRONT = [tag_to_idx[t] for t in ind_FRONT]
    new_I     = [tag_to_idx[t] for t in ind_I]
    return new_elements, new_BACK, new_FRONT, new_I, used
end

function resolved_cable7_geometry(; alpha_deg::Union{Nothing,Real} = nothing,
                                     cable_thickness::Union{Nothing,Real} = nothing,
                                     r_center::Union{Nothing,Real} = nothing,
                                     r_outer::Union{Nothing,Real} = nothing,
                                     helix_radius::Union{Nothing,Real} = nothing)
    p = get_params()
    rc = r_center === nothing ? Float64(p["r_center"]) : Float64(r_center)
    ro = r_outer === nothing ? Float64(p["r_outer"]) : Float64(r_outer)
    hr = helix_radius === nothing ? rc + ro : Float64(helix_radius)
    rc > 0 || error("r_center must be > 0.")
    ro > 0 || error("r_outer must be > 0.")
    hr > 0 || error("helix_radius must be > 0.")

    alpha_eff = alpha_deg === nothing ? Float64(p["alpha_deg"]) : Float64(alpha_deg)
    alpha_rad = deg2rad(alpha_eff)
    abs(cos(alpha_rad)) > 1.0e-10 ||
        error("alpha_deg = 90 is singular with the current convention. Use alpha_deg = 0 for parallel wires.")
    parallel_case = abs(alpha_rad) <= 1.0e-14
    L1 = parallel_case ? Inf : 2 * pi * hr / tan(alpha_rad)

    L = if cable_thickness !== nothing
        cable_thickness > 0 || error("cable_thickness must be > 0.")
        Float64(cable_thickness)
    elseif isfinite(L1)
        L1 / 6.0
    else
        Float64(p["t"])
    end

    twist_angle = if !isfinite(L1)
        0.0
    else
        (L / L1) * 2pi
    end

    return (
        r_center = rc,
        r_outer = ro,
        helix_radius = hr,
        alpha_deg = alpha_eff,
        p2 = L1,
        L1 = L1,
        L = L,
        twist_angle = twist_angle,
    )
end

function cable7_cell_length(; alpha_deg::Union{Nothing,Real} = nothing,
                              cable_thickness::Union{Nothing,Real} = nothing,
                              r_center::Union{Nothing,Real} = nothing,
                              r_outer::Union{Nothing,Real} = nothing,
                              helix_radius::Union{Nothing,Real} = nothing)
    return resolved_cable7_geometry(alpha_deg = alpha_deg,
                                     cable_thickness = cable_thickness,
                                     r_center = r_center,
                                     r_outer = r_outer,
                                     helix_radius = helix_radius).L
end

function prestress_pairs()
    pairs = Tuple{Int,Int}[]
    for j in 2:7
        push!(pairs, (1, j))
    end
    for k in 2:7
        push!(pairs, (k, k == 7 ? 2 : k + 1))
    end
    return pairs
end

function strand_centers(; r_center::Union{Nothing,Real} = nothing,
                           r_outer::Union{Nothing,Real} = nothing,
                           helix_radius::Union{Nothing,Real} = nothing)
    geom = resolved_cable7_geometry(r_center = r_center,
                                     r_outer = r_outer,
                                     helix_radius = helix_radius)
    centers = [(0.0, 0.0)]
    for k in 0:5
        ang = k * pi / 3
        push!(centers, (geom.helix_radius * cos(ang), geom.helix_radius * sin(ang)))
    end
    return centers
end

# 4. SCREW-COORDINATE TRANSFORM

function screw_coordinate_transform(nL::Int, nR::Int, nI::Int, twist_angle::Real)
    nL == nR || error("screw transform needs the same number of left and right dofs.")
    nL % 3 == 0 || error("screw transform expects 3 displacement dofs per boundary node.")

    n = nL + nR + nI
    rows = Int[]
    cols = Int[]
    vals = Float64[]
    sizehint!(rows, n + 4 * div(nR, 3))
    sizehint!(cols, n + 4 * div(nR, 3))
    sizehint!(vals, n + 4 * div(nR, 3))

    for i in 1:nL
        push!(rows, i); push!(cols, i); push!(vals, 1.0)
    end

    c = cos(twist_angle)
    s = sin(twist_angle)
    for j in 0:(div(nR, 3) - 1)
        b = nL + 3j
        push!(rows, b + 1); push!(cols, b + 1); push!(vals, c)
        push!(rows, b + 1); push!(cols, b + 2); push!(vals, -s)
        push!(rows, b + 2); push!(cols, b + 1); push!(vals, s)
        push!(rows, b + 2); push!(cols, b + 2); push!(vals, c)
        push!(rows, b + 3); push!(cols, b + 3); push!(vals, 1.0)
    end

    for i in (nL + nR + 1):n
        push!(rows, i); push!(cols, i); push!(vals, 1.0)
    end

    return sparse(rows, cols, vals, n, n)
end

# 5. FINITE-ELEMENT CELL ASSEMBLY

function build_cable7_cell(; element_type::Symbol = :Pri6,
                             E::Real = 210.0e9,
                             nu::Real = 0.3,
                             rho::Real = 7800.0,
                             output_file::String = "",
                             show_gui::Bool = false,
                             n_layers::Int = 1,
                             n_cyl::Int = 7,
                             element_order::Int = 1,
                             int_order::Int = 2,
                             P_0::Real = 0.0,
                             alpha_deg::Union{Nothing,Real} = nothing,
                             cable_thickness::Union{Nothing,Real} = nothing,
                             r_center::Union{Nothing,Real} = nothing,
                             r_outer::Union{Nothing,Real} = nothing,
                             helix_radius::Union{Nothing,Real} = nothing,
                             mesh_contact_h::Union{Nothing,Real} = nothing,
                             mesh_h::Union{Nothing,Real} = nothing,
                             contact_half_width::Union{Nothing,Real} = nothing,
                             contact_nodes::Union{Nothing,Int} = nothing,
                             field_sampling::Union{Nothing,Int} = nothing)

    geom_params = resolved_cable7_geometry(alpha_deg = alpha_deg,
                                            cable_thickness = cable_thickness,
                                            r_center = r_center,
                                            r_outer = r_outer,
                                            helix_radius = helix_radius)
    P_phys_mesh = if P_0 == 0
        0.0
    else
        cs0 = steel_cs(E = E, nu = nu, rho = rho)
        P_0 * rho * cs0^2 * geom_params.r_center / 1.0e5
    end
    # Mesh contact-element size (kept identical to the value passed to the mesher below).
    h_contact_mesh = mesh_contact_h === nothing ? geom_params.r_center / 40 : Float64(mesh_contact_h)
    # Auto weld half-width = Hertz semi-contact-length, which grows ∝ √P_0. Past
    # ≈0.22·h_contact_mesh the welded inter-wire band spans several element layers and
    # RIGIDIFIES the contact: the (relative-slip) torsional branch stops propagating
    # (|λ| leaves the unit circle → rejected as evanescent, so P_0≥~8 curves vanish).
    # The Hertz line-contact model itself assumes b ≪ R, so we cap the *meshing* weld
    # half-width at a resolvable fraction of the contact element size. K_σ is unaffected:
    # it still uses the full physical P_phys below.
    contact_half_width_mesh = if contact_half_width !== nothing
        contact_half_width
    elseif P_phys_mesh > 0
        min(semi_contact_length(P_phys_mesh, geom_params.r_center, E, nu),
            h_contact_mesh / 6)
    else
        contact_half_width
    end

    elements, nodes_xyz, ind_BACK, ind_FRONT, ind_I =
        generate_cable_mesh_and_retrieve_wfem_data(output_file, element_type, element_order;
                                                   n_layers = n_layers,
                                                   n_cyl = n_cyl,
                                                   show_gui = show_gui,
                                                   alpha_deg = geom_params.alpha_deg,
                                                   cable_thickness = geom_params.L,
                                                   r_center = geom_params.r_center,
                                                   r_outer = geom_params.r_outer,
                                                   helix_radius = geom_params.helix_radius,
                                                   mesh_contact_h = h_contact_mesh,
                                                   mesh_h = mesh_h === nothing ? geom_params.r_center / 4 : Float64(mesh_h),
                                                   contact_half_width = contact_half_width_mesh,
                                                   contact_nodes = contact_nodes,
                                                   field_sampling = field_sampling)

    elements, ind_BACK, ind_FRONT, ind_I, _ =
        remap_tags(elements, ind_BACK, ind_FRONT, ind_I)

    nodes = nodes_xyz isa Matrix{Float64} ? nodes_xyz : Matrix{Float64}(nodes_xyz)
    dim = 3

    mat = ElasticMaterial(dim; E = E, ν = nu, ρ = rho)
    geom = precompute_geometric_data(element_type, int_order, dim, elements, nodes, mat)

    assembled = assemble_KMF(elements, nodes, mat, dim, geom; compute_mass = :consistent)
    K, M = assembled.K, assembled.M

    if P_0 != 0
        a0 = geom_params.r_center
        P_phys = P_phys_mesh
        prm = PrestressParams(a0, E, nu, P_phys,
                              strand_centers(r_center = geom_params.r_center,
                                              r_outer = geom_params.r_outer,
                                              helix_radius = geom_params.helix_radius),
                              prestress_pairs())
        prestress_fn = cable7_prestress_field_factory(prm)
        @info "build_cable7_cell: assembling K_sigma" P_0 P_phys=round(P_phys, digits=2) b_contact=round(semi_contact_length(P_phys, a0, E, nu), digits=8)
        K = K + assemble_K_sigma(elements, nodes, mat, dim, geom, prestress_fn)
    end

    dpn = 3
    expand(idx) = vcat([(dpn * (n - 1) + 1):(dpn * n) for n in idx]...)
    dofL_global = expand(ind_BACK)
    dofR_global = expand(ind_FRONT)
    dofI_global = expand(ind_I)
    master_global = vcat(dofL_global, dofR_global)

    nL = length(dofL_global)
    nR = length(dofR_global)
    nI = length(dofI_global)

    perm = vcat(master_global, dofI_global)
    T = screw_coordinate_transform(nL, nR, nI, geom_params.twist_angle)
    # Le produit sparse*sparse de Julia ne garantit PAS des rowval tries par
    # colonne (constate sur 1.12 : K*T non canonique des que le maillage a une
    # bande de contact soudee, i.e. P_0 > 0) ; UMFPACK et factorize refusent ce
    # format ("ArgumentError: invalid matrix"). On re-canonise via findnz/sparse.
    recanon(A::SparseMatrixCSC) = (nz = findnz(A); sparse(nz[1], nz[2], nz[3],
                                                          size(A, 1), size(A, 2)))
    K = recanon(T' * (K[perm, perm] * T))
    M = recanon(T' * (M[perm, perm] * T))

    new_dofL = collect(1:nL)
    new_dofR = collect((nL + 1):(nL + nR))
    new_dofI = collect((nL + nR + 1):(nL + nR + nI))
    master = vcat(new_dofL, new_dofR)

    KMM = K[master, master]
    MMM = M[master, master]
    KMI = isempty(new_dofI) ? spzeros(length(master), 0) : K[master, new_dofI]
    KIM = isempty(new_dofI) ? spzeros(0, length(master)) : K[new_dofI, master]
    KII = isempty(new_dofI) ? spzeros(0, 0) : K[new_dofI, new_dofI]
    MMI = isempty(new_dofI) ? spzeros(length(master), 0) : M[master, new_dofI]
    MIM = isempty(new_dofI) ? spzeros(0, length(master)) : M[new_dofI, master]
    MII = isempty(new_dofI) ? spzeros(0, 0) : M[new_dofI, new_dofI]
    KII_factor = isempty(new_dofI) ? nothing : factorize(KII)

    a = geom_params.r_center
    params = (
        a = a,
        L = geom_params.L,
        r_center = geom_params.r_center,
        r_outer = geom_params.r_outer,
        helix_radius = geom_params.helix_radius,
        alpha_deg = geom_params.alpha_deg,
        twist_angle = geom_params.twist_angle,
        dof_permutation = perm,
        E = E,
        nu = nu,
        rho = rho,
        cs = steel_cs(E = E, nu = nu, rho = rho),
        cl = steel_cl(E = E, nu = nu, rho = rho),
        n_cyl = n_cyl,
        n_left = nL,
        n_right = nR,
        n_internal = nI,
    )

    return (
        K = K, M = M,
        dofL = new_dofL, dofR = new_dofR, dofI = new_dofI,
        master = vcat(new_dofL, new_dofR),
        KMM = KMM, MMM = MMM,
        KMI = KMI, KIM = KIM, KII = KII,
        MMI = MMI, MIM = MIM, MII = MII,
        KII_factor = KII_factor,
        nodes = nodes, elements = elements,
        ind_BACK = ind_BACK, ind_FRONT = ind_FRONT, ind_I = ind_I,
        params = params,
    )
end

# 6. CELL REPORTING

function print_cell_summary(cell; label::AbstractString = "cell")
    println("[$label] master=$(length(cell.master)), internal=$(length(cell.dofI)), ",
            "left/right/internal=$(cell.params.n_left)/$(cell.params.n_right)/$(cell.params.n_internal), ",
            "L=$(cell.params.L)")
    return nothing
end
