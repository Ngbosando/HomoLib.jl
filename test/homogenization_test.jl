using LinearAlgebra, SparseArrays, Statistics
using CairoMakie, Test
using HomoLib: generate_transfinite_plate_with_inclusions,
                ThermalMaterial, ElasticMaterial, 
                PiezoelectricMaterial, PoroelasticMaterial,
                assemble_KMF, PeriodicHomogenizationBC, 
                DirichletHomogenizationBC, solve!,
                plot_champ_scalaire, force_computation,
                compute_effective_property,precompute_geometric_data
using HomoLib: recover_field_values
using HomoLib: StokesMaterial, StokesMap,
               make_stokes_map, gidx, split_stokes_solution,
               stokes_velocity_dofs, pressure_nodes_indices,
               StokesPeriodicHomogenizationBC, StokesDirichletBC,
               compute_effective_property_stokes

# Mesh generation

mutable struct MeshData
    nodes::Matrix{Float64}
    elements::Matrix{Int}
    type_elem::Vector{Int}
    Nₓ::Vector{Float64}
    Nᵧ::Vector{Float64}
    boundary::Vector{Int}
    boundary_element
    boundary_inclusion::Vector{Int}
    master::Vector{Int}
    slave::Vector{Int}
end

mutable struct ElemData
    type::Symbol
    int_order::Int
    order::Int
end

function setup_mesh(; width, height, volume_fraction,   
                    n_inclusions, Elem::ElemData,
                    node_divisions, shape, output_file, voids, rdn, show_gui, to_rotate)  # Renamed activate -> voids

    ind_G, ind_D, ind_B, ind_H, ind_C,
    elements, Nₓ, Nᵧ, type_elem, _, boundary_element =
        generate_transfinite_plate_with_inclusions(
            width, height, volume_fraction,
            output_file, shape, n_inclusions,
            Elem.type, Elem.order,
            node_divisions[1], node_divisions[2];
            voids=voids,  # Pass voids parameter directly
            show_gui=show_gui,
            rdn=rdn,  # Disable randomization for reproducibility
            to_rotate=to_rotate
        )
  
    boundary_element = boundary_element
    boundary = unique(sort(vcat(ind_G, ind_D, ind_B, ind_H)))
    boundary_inclusion = ind_C
    master   = vcat(ind_G, ind_B)
    slave    = vcat(ind_D, ind_H)
    nodes    = hcat(Nₓ, Nᵧ)

    MeshData(nodes, elements, type_elem, Nₓ, Nᵧ, boundary, boundary_element, boundary_inclusion, master, slave)
end

# Thermal homogenization

function run_thermal_case(mesh::MeshData, Elem::ElemData)
    # Material definition

    mat_thermal_1 = ThermalMaterial(2, k=1.0)
    mat_thermal_2 = ThermalMaterial(2, k=5.0)
 
    dim = 2
    # Precompute data 
    Geometric_Data = precompute_geometric_data(
            Elem.type, Elem.int_order, dim,
            mesh.elements, mesh.nodes, mat_thermal_1
        );
      
        
    # Stiffness matrix
    T_thermal = assemble_KMF(
        mesh.elements,
        mesh.nodes,
        [mat_thermal_1, mat_thermal_2],
        2,
        mesh.type_elem,
        Geometric_Data
    )

    # Periodic boundary conditions
    bc = PeriodicHomogenizationBC
    coor = (mesh.master, mesh.slave)
    bc_x = bc([1.0 0.0], coor, mesh.nodes, 1, [true,true]);
    bc_y = bc([0.0 1.0], coor, mesh.nodes, 1, [true,true]);

    # Solve fields
    U1 = solve!(T_thermal.K, zeros(size(T_thermal.K,1)), zeros(size(T_thermal.K,1)), [bc_x])
    U2 = solve!(T_thermal.K, zeros(size(T_thermal.K,1)), zeros(size(T_thermal.K,1)), [bc_y])

    # Plot temperature fields
    # p1 = plot_champ_scalaire(mesh.nodes, mesh.elements, U1, Elem.type)
    # p2 = plot_champ_scalaire(mesh.nodes, mesh.elements, U2, Elem.type)

    # Recover flux and plot
    # flux_q12 = recover_field_values(
    #     mesh.elements,
    #     [mat_thermal_1, mat_thermal_2],
    #     (T=U1,),
    #     mesh.type_elem,
    #     Elem.type,
    #     Geometric_Data
    # )
    # Q1, Q2 = flux_q12.flux[:,1], flux_q12.flux[:,2]
    # p3 = plot_champ_scalaire(mesh.nodes, mesh.elements, Q1, Elem.type)
    # p4 = plot_champ_scalaire(mesh.nodes, mesh.elements, Q2, Elem.type)

    # Effective thermal conductivity
    κ_eff,_ = compute_effective_property(
        [mat_thermal_1, mat_thermal_2],
        mesh.elements,
        mesh.type_elem,
        (U=(U1, U2),),
        2,
        Geometric_Data
    )
    return κ_eff.K
end


# Elastic homogenization

function run_elastic_case(mesh::MeshData, Elem::ElemData)
    # Material definition
    
    elastic_mat1 = ElasticMaterial(2, E=1.0, ν=0.45, symmetry=:out_of_plane, stress= false)
    elastic_mat2 = ElasticMaterial(2, E=50.0, ν=0.3, symmetry=:out_of_plane, stress= false)

    dim = 2
    # Precompute data 
    Geometric_Data = precompute_geometric_data(
            Elem.type, Elem.int_order, dim,
            mesh.elements, mesh.nodes, elastic_mat1
        );
    # Stiffness matrix
    K_elast = assemble_KMF(
        mesh.elements,
        mesh.nodes,
        [elastic_mat1, elastic_mat2],
        2,
        mesh.type_elem,
        Geometric_Data
    ); 

    # Periodic BCs
    bc = PeriodicHomogenizationBC
    coor = (mesh.master, mesh.slave)
    homogenization_bc  = bc([1.0 0.0; 0.0 0.0], coor,
                                                     mesh.nodes, 2, [true,true]);
    homogenization_bc1 = bc([0.0 0.0; 0.0 1.0], coor,
                                                     mesh.nodes, 2, [true,true]);
    homogenization_bc2 = bc([0.0 1/2; 1/2 0.0], coor,
                                                     mesh.nodes, 2, [true,true]);
    homogenization_bc3 = bc([0.0 0.0; 0.0 0.0], coor,
                                                    mesh.nodes, 2, [true,true]);                                                 

    # Solve mechanical cases
    F_elast = zeros(size(K_elast.K,1))
    U_init  = zeros(size(K_elast.K,1))
    U_mech  = solve!(K_elast.K, F_elast, U_init,   [homogenization_bc])
    Umech2  = solve!(K_elast.K, F_elast, U_init,   [homogenization_bc1])
    Umech3  = solve!(K_elast.K, F_elast, U_init,   [homogenization_bc2])
    Umech4  = solve!(K_elast.K, K_elast.F, U_init, [homogenization_bc3])

    # Visualization of stress/strain
    # magn   = 0.3
    # Ux     = Umech3[1:2:end]
    # Uy     = Umech3[2:2:end]
    # Nx2    = mesh.nodes[:,1] .+ Ux*magn
    # Ny2    = mesh.nodes[:,2] .+ Uy*magn
    # nodes2 = hcat(Nx2, Ny2)

    # stress_strain = recover_field_values(
    #     mesh.elements,
    #     [elastic_mat1, elastic_mat2],
    #     (U=Umech3,),
    #     mesh.type_elem,
    #     Elem.type,
    #     Geometric_Data
    # )
    # σ₁₁, σ₂₂, σ₁₂ = stress_strain.stress[:,1], stress_strain.stress[:,2], stress_strain.stress[:,3]
    # ϵ₁₁, ϵ₂₂, ϵ₁₂ = stress_strain.strain[:,1], stress_strain.strain[:,2], stress_strain.strain[:,3]
    # plot_champ_scalaire(nodes2, mesh.elements, σ₁₁, Elem.type)
    # plot_champ_scalaire(nodes2, mesh.elements, σ₂₂, Elem.type)
    # plot_champ_scalaire(nodes2, mesh.elements, σ₁₂, Elem.type)
    # plot_champ_scalaire(nodes2, mesh.elements, ϵ₁₁, Elem.type)
    # plot_champ_scalaire(nodes2, mesh.elements, ϵ₂₂, Elem.type)
    # plot_champ_scalaire(nodes2, mesh.elements, ϵ₁₂, Elem.type)

    # Compute effective stiffness
    solver_results = (U=(U_mech, Umech2, Umech3, Umech4),)
    ℂ_eff,_ = compute_effective_property(
        [elastic_mat1, elastic_mat2],
        mesh.elements,
        mesh.type_elem,
        solver_results,
        2,
        Geometric_Data
    )
    return ℂ_eff[1]
end


# Piezoelectric homogenization

function run_piezo_case(mesh::MeshData, Elem::ElemData)
    # Material definition
    C1 = [8.0 4.4 0 4.4; 4.4 8.0 0 4.4; 0 0 3.6 0; 4.4 4.4 0 8]
    C2 = [154.837 83.237 0 82.712; 83.237 154.837 0 82.712;
          0 0 35.8 0; 82.712 82.712 0 131.39]
    e_tensor1 = zeros(3,4)
    e_tensor2 = zeros(3,4); e_tensor2[3,1:2] .= -2.120582; e_tensor2[3,4] = 9.52183
    ϵ1 = diagm(0 => [3.72e-2, 3.72e-2, 3.72e-2])
    ϵ2 = diagm(0 => [4.065, 4.065, 2.079])

    piezo_mat1 = PiezoelectricMaterial(2, C=C1, ε=ϵ1, e=e_tensor1,symmetry=:out_of_plane)
    piezo_mat2 = PiezoelectricMaterial(2, C=C2, ε=ϵ2, e=e_tensor2,symmetry=:out_of_plane)
    dim = 2
    # Precompute data 
    Geometric_Data = precompute_geometric_data(
            Elem.type, Elem.int_order, dim,
            mesh.elements, mesh.nodes, piezo_mat1
        );
    # Assemble coupled stiffness
    K_piezo,_, F = assemble_KMF(
        mesh.elements,
        mesh.nodes,
        [piezo_mat1, piezo_mat2],
        2,
        mesh.type_elem,
        Geometric_Data
    ); 
    F_u, F_ϕ =  F[:strain], F[:electric_field]   
    isapprox(K_piezo, K_piezo', rtol=1e-16) || error("K_piezo is not symmetric")
    
    # Dirichlet BC cases
    bc = PeriodicHomogenizationBC
    coor = (mesh.master, mesh.slave)
    dirichlet_u = [
        [1.0 0.0; 0.0 0.0; 0.0 0.0],
        [0.0 0.0; 0.0 1.0; 0.0 0.0],
        [0.0 0.5; 0.5 0.0; 0.0 0.0],
        [0.0 0.0; 0.0 0.0; 0.0 0.0]
    ]
    dirichlet_ϕ = [
        [0.0 0.0; 0.0 0.0; 1.0 0.0],
        [0.0 0.0; 0.0 0.0; 0.0 1.0],
        [0.0 0.0; 0.0 0.0; 0.0 0.0]
    ]
    bc_u = [bc(val, coor, mesh.nodes, 3, [true,true,true])
            for val in dirichlet_u]
    bc_ϕ = [bc(val, coor, mesh.nodes, 3, [true,true,true])
            for val in dirichlet_ϕ]

    # Solve mechanical and electric loads
    FU = zeros(size(K_piezo,1))
    U1 = solve!(K_piezo, FU, FU, [bc_u[1]])
    U2 = solve!(K_piezo, FU, FU, [bc_u[2]])
    U3 = solve!(K_piezo, FU, FU, [bc_u[3]])
    U4 = solve!(K_piezo, F_u, FU, [bc_u[4]])
    U5 = solve!(K_piezo, FU, FU, [bc_ϕ[1]])
    U6 = solve!(K_piezo, FU, FU, [bc_ϕ[2]])
    U7 = solve!(K_piezo, F_ϕ, FU, [bc_ϕ[3]])

    # Energy verification
    function verify_energy(K, U, F)
        W_int = 0.5 * U' * K * U
        W_ext = 0.5 * U' * F
        @assert abs(W_int - W_ext) < 1e-6*abs(W_ext)
    end
    verify_energy(K_piezo, U4, F_u)
    verify_energy(K_piezo, U7, F_ϕ)

    # Visualization displacement and fields
    # magn   = 0.3
    # Ux     = U1[1:3:end]; Uy = U1[2:3:end]; Up = U1[3:3:end]
    # Nx2    = mesh.nodes[:,1] .+ Ux*magn; Ny2 = mesh.nodes[:,2] .+ Uy*magn
    # nodes2 = hcat(Nx2, Ny2)
    # stress_strain = recover_field_values(
    #     mesh.elements, nodes2,
    #     [piezo_mat1, piezo_mat2],
    #     (U=U1, ϕ=U1),
    #     mesh.type_elem, Elem.type, Elem.int_order, 2,
    #     Geometric_Data
    # )
    # σ₁₁, σ₂₂, σ₁₂ = stress_strain.stress[:,1], stress_strain.stress[:,2], stress_strain.stress[:,3]
    # ϵ₁₁, ϵ₂₂, ϵ₁₂ = stress_strain.strain[:,1], stress_strain.strain[:,2], stress_strain.strain[:,3]
    # E₁, E₂, E₃   = stress_strain.elec[:,1], stress_strain.elec[:,2], stress_strain.elec[:,3]
    # plot_champ_scalaire(nodes2, mesh.elements, E₁, Elem.type)
    # plot_champ_scalaire(nodes2, mesh.elements, E₂, Elem.type)
    # plot_champ_scalaire(nodes2, mesh.elements, E₃, Elem.type)
    # plot_champ_scalaire(nodes2, mesh.elements, ϵ₁₁, Elem.type)
    # plot_champ_scalaire(nodes2, mesh.elements, ϵ₂₂, Elem.type)
    # plot_champ_scalaire(nodes2, mesh.elements, ϵ₁₂, Elem.type)

    # Compute effective piezoelectric properties
    solver_results = (
        U_mech = [U1, U2, U3, U4, U5, U6, U7],
        V_elec = [U1, U2, U3, U4, U5, U6, U7]
    )
    props,_ = compute_effective_property(
        [piezo_mat1, piezo_mat2], mesh.elements,
        mesh.type_elem, solver_results, 2,
        Geometric_Data
    );
    return (C=props.C, e=props.e, ϵ=props.ϵ)
end


# Poroelastic homogenization
 
function run_poro_case(mesh::MeshData, Elem::ElemData)
    # Material definition
    poro_mat = PoroelasticMaterial(2, E=10, ν=1/3,stress = false)
    dim = 2
    # Precompute data no poro
    Geometric_Data = precompute_geometric_data(
            Elem.type, Elem.int_order, dim,
            mesh.elements, mesh.nodes, poro_mat
        );

    # force initialisation
    border_elem = mesh.boundary_element;
    NodalForces = Dict(
    :inclusion => (fᵥ = nothing, fₜ = force_computation((x, y)  -> 1)));
    BoundaryFace = Dict(
    :inclusion => (
        element_border = border_elem[:inclusion_1],
        element_type = :Lin6,
        dim = 2,
        nodes = mesh.nodes,
        int_order = 5
    ));

    # Assemble coupled stiffness
    K_poro, _, F_u = assemble_KMF(
        mesh.elements,
        mesh.nodes,
        poro_mat,
        2,
        Geometric_Data;
        NodalForces,
        BoundaryFace
    );

    isapprox(K_poro, K_poro', rtol=1e-16) || error("K_piezo is not symmetric")

    # Dirichlet BC cases
    dirichlet_u = [
        [1.0 0.0; 0.0 0.0],
        [0.0 0.0; 0.0 1.0],
        [0.0 0.5; 0.5 0.0],
        [0.0 0.0; 0.0 0.0]
    ];
    bc = DirichletHomogenizationBC
    coor = mesh.boundary

    bc_u = [bc(val, coor, mesh.nodes, 2, [true,true])
            for val in dirichlet_u];

    # Solve mechanical loads
    F = zeros(size(K_poro,1));
    U1 = solve!(K_poro, F, F, [bc_u[1]]);
    U2 = solve!(K_poro, F, F, [bc_u[2]]);
    U3 = solve!(K_poro, F, F, [bc_u[3]]);
    U4 = solve!(K_poro, F_u, F, [bc_u[4]]);
  
    # Energy verification
    function verify_energy(K, U, F)
        W_int = 0.5 * U' * K * U
        W_ext = 0.5 * U' * F
        @assert abs(W_int - W_ext) < 1e-10*abs(W_ext)
    end
    verify_energy(K_poro, U4, F_u)
 

    # Visualization displacement and fields
  
    
    magn   = 0.3
    Ux     = U4[1:2:end]; Uy = U4[2:2:end];
    Nx2    = mesh.nodes[:,1] .+ Ux*magn; Ny2 = mesh.nodes[:,2] .+ Uy*magn;
    nodes2 = hcat(Nx2, Ny2);
    
    stress_strain = recover_field_values(
        poro_mat,
        mesh.elements,
        mesh.nodes,
        (U=U4,),
        Geometric_Data
    );
    σ₁₁, σ₂₂, σ₁₂ = stress_strain.stress[:,1], stress_strain.stress[:,2], stress_strain.stress[:,3];
    ϵ₁₁, ϵ₂₂, ϵ₁₂ = stress_strain.strain[:,1], stress_strain.strain[:,2], stress_strain.strain[:,3];

    plot_champ_scalaire(nodes2, mesh.elements, σ₁₁, Elem.type)
    plot_champ_scalaire(nodes2, mesh.elements, σ₂₂, Elem.type)
    plot_champ_scalaire(nodes2, mesh.elements, σ₁₂, Elem.type)
    plot_champ_scalaire(nodes2, mesh.elements, ϵ₁₁, Elem.type)
    plot_champ_scalaire(nodes2, mesh.elements, ϵ₂₂, Elem.type)
    plot_champ_scalaire(nodes2, mesh.elements, ϵ₁₂, Elem.type)

    # Compute effective piezoelectric properties
    # Compute effective stiffness
    solver_results = (U=(U1, U2, U3, U4),);
    
    props,volume = compute_effective_property(
        poro_mat,
        mesh.elements,
        solver_results,
        2,
        Geometric_Data
    );
    
    vf = 1-volume
    vt = vf + volume
    Id= [1,1,0]
    f = vf / vt * Id
    fs = volume / vt

    Β_eff = fs * props.Β + f
  
    S = inv(poro_mat.tensors[1])
    i_n = dot(fs * props.Β, S * Id)

    E = 10
    ν = 1/3

    λ_s = E * ν / (1 + ν) / (1 - 2 * ν)
    μ_s = E / (2 * (1 + ν))
    κ_s = λ_s + 2 * μ_s / 3
 
    b = 0.2*(1 + (3*κ_s) /(4*μ_s))
    D = 2
    kr = (κ_s .* (1 .- f)) ./ (1 .+ (f .* D .* κ_s) ./ (2 * (D - 1) * μ_s))
    br = 1 .- kr ./ κ_s
    i_nd = ( 3 * f) / (4 * μ_s)
    i_nr = (br - f) / κ_s
    return (C=props.C, B=Β_eff, b_dilute=b, b_refine=br, solid_biot = i_n,s_biot_dilute =i_nd[1], s_biot_refine=i_nr[1] )
end

# Stokes flow homogenization

function run_stokesFlow_case(mesh::MeshData, Elem::ElemData;
        mu::Float64=1.0, bc_type::Symbol=:periodic)

    dim = 2
    mat   = StokesMaterial(dim; μ=mu)
    geom  = precompute_geometric_data(Elem.type, Elem.int_order, dim,
                                      mesh.elements, mesh.nodes, mat)
    sm, _ = make_stokes_map(mesh.elements, size(mesh.nodes, 1), dim)
    n_dof = sm.n_vel + sm.n_p
    n_nodes = size(mesh.nodes, 1)
    L = maximum(mesh.nodes[:,1]) - minimum(mesh.nodes[:,1])

    # No-slip on inclusion boundary
    incl_set = Set(mesh.boundary_inclusion)
    cyl_dofs = Int[]
    cyl_vals = Float64[]
    for nd in mesh.boundary_inclusion
        push!(cyl_dofs, gidx(sm, nd, 1), gidx(sm, nd, 2))
        push!(cyl_vals, 0.0, 0.0)
    end
    bc_noslip = StokesDirichletBC(cyl_dofs, cyl_vals)

    # Precompute periodic data
    local bc_pin, bc_periodic
    if bc_type == :periodic
        vel_pairs = [(m, s) for (m, s) in zip(mesh.master, mesh.slave)
                     if !(m in incl_set) && !(s in incl_set)]
        p_pairs = filter(p -> sm.p1_map[p[1]] > 0 && sm.p1_map[p[2]] > 0, vel_pairs)

        bc_periodic = StokesPeriodicHomogenizationBC(vel_pairs, p_pairs, sm)

        outer_set = Set(mesh.boundary)
        pin_nd = first(n for n in 1:n_nodes
                       if sm.p1_map[n] > 0 && !(n in outer_set) && !(n in incl_set))
        bc_pin = StokesDirichletBC([gidx(sm, pin_nd, dim + 1)], [0.0])
    end

    # Solve for each load case (body force = e_j)
    solutions = Vector{Vector{Float64}}(undef, dim)

    for j in 1:dim
        f_macro = zeros(dim); f_macro[j] = 1.0
        res = assemble_KMF(mesh.elements, mesh.nodes, mat, dim, geom;
                           body_force=f_macro)

        if bc_type == :periodic
            bcs = [bc_noslip, bc_pin, bc_periodic]
        else
            p_dofs = Int[gidx(sm, nd, dim + 1) for nd in mesh.boundary if sm.p1_map[nd] > 0]
            if j == 1  # f = e₁ → vy = 0 on top/bottom
                wall_nds = findall(i -> isapprox(mesh.nodes[i,2], 0.0; atol=1e-8) ||
                                        isapprox(mesh.nodes[i,2], L; atol=1e-8), 1:n_nodes)
                wall_dofs = Int[gidx(sm, nd, 2) for nd in wall_nds]
            else       # f = e₂ → vx = 0 on left/right
                wall_nds = findall(i -> isapprox(mesh.nodes[i,1], 0.0; atol=1e-8) ||
                                        isapprox(mesh.nodes[i,1], L; atol=1e-8), 1:n_nodes)
                wall_dofs = Int[gidx(sm, nd, 1) for nd in wall_nds]
            end
            bc_dir = StokesDirichletBC(vcat(p_dofs, wall_dofs),
                                       zeros(length(p_dofs) + length(wall_dofs)))
            bcs = [bc_noslip, bc_dir]
        end

        solutions[j] = solve!(res.K, res.F, zeros(n_dof), bcs)
    end

    # Compute effective permeability tensor
    K_eff, _ = compute_effective_property_stokes(
        mat, mesh.elements, (V=Tuple(solutions),), geom, sm, L
    )
    return K_eff.K
end


# Run Test
# Reference: Yvonnet, Computational Homogenization of Heterogeneous Materials 
# with Finite Elements (2019), Periodic BCs, Fine Mesh

# Thermal Conductivity Tests
@testset "Thermal Conductivity Verification" begin
    # Reference values from Table 3.1 (PER columns for periodic BCs)
    ref_values = Dict(
        1e-3 => 1.000,
        0.05 => 1.0672,
        0.1 => 1.1419,
        0.2 => 1.3055,
        0.3 => 1.4989,
        0.4 => 1.7279,
        0.5 => 2.0104,
        0.6 => 2.3704,
        0.7 => 2.8643
    )
   
    # Test multiple volume fractions
    for (vf, expected_κ) in ref_values

        Elem = ElemData(:Quad36, 10, 5)  # Fine mesh
        mesh = setup_mesh(;
        width=1.0, height=1.0,
        volume_fraction=vf, n_inclusions=1,
        Elem, node_divisions=(5, 5), shape=:circle,
        output_file="Test_plate_with_inclusions_non_poro.msh",
        voids=false,  # Filled inclusions
        rdn=false,  # Disable randomization for reproducibility
        show_gui=false,  # Disable GUI for tests
        to_rotate=false  # Disable rotation for tests
        )
        
        κ_eff = run_thermal_case(mesh, Elem)
   
        @test isapprox(κ_eff[1,1], expected_κ, rtol=0.01)  # 1% tolerance
    end
end

# Elasticity Tests
@testset "Elasticity Verification" begin
    # Reference values from KUBC/PER table for f=0.6
    ref_values = (
        C1111 = (10.961, 11.608),  # (PER, KUBC)
        C1122 = (5.606, 5.495),
        C1212 = (0.955, 2.213),
        C3333 = (34.554, 34.643),
        C1133 = (5.893, 6.047)
    )
    
    Elem = ElemData(:Quad36, 10, 5)  # Fine mesh
    mesh = setup_mesh(;
        width=1.0, height=1.0,
        volume_fraction=0.6, n_inclusions=1,
        Elem, node_divisions=(5, 5), shape=:circle,
        output_file="Test_plate_with_inclusions_non_poro.msh",
        voids=false,  # Filled inclusions
        rdn=false,  # Disable randomization for reproducibility
        show_gui=false,  # Disable GUI for tests
        to_rotate=false  # Disable rotation for tests
    )
    
    C_eff = run_elastic_case(mesh, Elem)
    
    # Test periodic BC results (first value in tuples)
    @test isapprox(C_eff[1,1], ref_values.C1111[1], rtol=0.01)
    @test isapprox(C_eff[1,2], ref_values.C1122[1], rtol=0.01)
    @test isapprox(C_eff[3,3], ref_values.C1212[1], rtol=0.01)  
    @test isapprox(C_eff[4,4], ref_values.C3333[1], rtol=0.01)
    @test isapprox(C_eff[1,4], ref_values.C1133[1], rtol=0.01)
end

# Piezoelectricity Tests
@testset "Piezoelectricity Verification" begin
    # Reference values from Table 5.1 (f=0.6, fine mesh Per. b.c.)
    ref_values = (
        C = [25.36 8.71 0 11.92;
             8.71 25.36 0 11.92;
             0 0 0 0;
             11.92 11.92 0 54.62],
        e = [0 0 0 0;
             0 0 0 0;
             -0.20 -0.20 0 6.45],
        ϵ = [0.155 0 0;
             0 0.155 0;
             0 0 1.281]
    )
    
    Elem = ElemData(:Quad36, 10, 5)  # Fine mesh
    mesh = setup_mesh(;
        width=1.0, height=1.0,
        volume_fraction=0.6, n_inclusions=1,
        Elem, node_divisions=(5, 5), shape=:circle,
        output_file="Test_plate_with_inclusions_non_poro.msh",
        voids=false,  # Filled inclusionsts
        rdn=false,  # Disable randomization for reproducibility
        show_gui=false,  # Disable GUI for tests
        to_rotate=false  # Disable rotation for tests
    )

    results = run_piezo_case(mesh, Elem)

    # Test stiffness components
    @test isapprox(results.C[1,1], ref_values.C[1,1], rtol=0.01)
    @test isapprox(results.C[1,2], ref_values.C[1,2], rtol=0.01)
    @test isapprox(results.C[1,3], ref_values.C[1,3], atol=0.01)
    @test isapprox(results.C[4,4], ref_values.C[4,4], rtol=0.01)

  
    # Test piezoelectric coefficients
    @test isapprox(results.e[3,1], ref_values.e[3,1], rtol=0.02)  # e311
    @test isapprox(results.e[3,3], ref_values.e[3,3], atol=0.01)  # e312
    @test isapprox(results.e[3,4], ref_values.e[3,4], rtol=0.01)  # e333
    
    # Test dielectric coefficients
    @test isapprox(results.ϵ[1,1], ref_values.ϵ[1,1], rtol=0.01)
    @test isapprox(results.ϵ[3,3], ref_values.ϵ[3,3], rtol=0.01)
end

# Poroelasticity Tests
@testset "Poroelasticity Verification" begin
    # Analytical solution parameters
    E = 10
    ν = 1/3
    α_p = 0.7
    vf = 0.2  # Volume fraction
    
    # Analytical solutions
    λ_s = E * ν / ((1 + ν) * (1 - 2ν))
    μ_s = E / (2 * (1 + ν))
    κ_s = λ_s + 2μ_s/3
    b_analytical = α_p*(1 + (3κ_s)/(4μ_s))
    
    Elem = ElemData(:Quad36, 10, 5)  # Fine mesh
    mesh = setup_mesh(;
        width=1.0, height=1.0,
        volume_fraction=0.2, n_inclusions=1,
        Elem, node_divisions=(10, 5), shape=:circle,
        output_file="Test_plate_with_inclusions_poro.msh",
        voids=true,  # empty inclusions
        rdn=false,  # Disable randomization for reproducibility
        show_gui=false,  # Disable GUI for tests
        to_rotate=false  # Disable rotation for tests
    )
    
    results = run_poro_case(mesh, Elem)

    #  Test Biot’s tensor Compare with analytical solution
    @test isapprox(results.b_refine, results.B, rtol=0.05)
    results.solid_biot
    # Test  solid Biot modulus N with analytical solution
    @test isapprox(results.solid_biot, results.s_biot_refine, rtol=0.07)

end

# Stokes Flow Permeability Tests
@testset "Stokes Flow Verification" begin
    # Reference values from Yvonnet Table 6.1 (cylindrical obstacles)
    # R/L => (PER, LIN)  — effective permeability K11
    ref_values = Dict(
        0.1  => (PER=0.0817, LIN=0.0882),
        0.2  => (PER=0.0334, LIN=0.0379),
        0.3  => (PER=0.0111, LIN=0.0121),
    )

    L  = 1.0
    mu = 1.0

    for (RL, refs) in sort(collect(ref_values))
        vf = π * RL^2  # volume fraction from R/L

        Elem = ElemData(:Tri6, 2, 2)
        mesh = setup_mesh(;
            width=L, height=L,
            volume_fraction=vf, n_inclusions=1,
            Elem, node_divisions=(20, 20), shape=:circle,
            output_file="Test_plate_stokes.msh",
            voids=true,
            rdn=false,
            show_gui=false,
            to_rotate=false
        )

        # Periodic BCs
        K_per = run_stokesFlow_case(mesh, Elem; mu=mu, bc_type=:periodic)
        println("$K_per")
        @test isapprox(K_per[1,1], refs.PER, rtol=0.05)
        @test isapprox(K_per[1,1], K_per[2,2], rtol=0.01)  # symmetry

        # Linear (Dirichlet) BCs
        K_lin = run_stokesFlow_case(mesh, Elem; mu=mu, bc_type=:dirichlet)
        # println("$K_lin")
        @test isapprox(K_lin[1,1], refs.LIN, rtol=0.05)
    end
end

# ============================================================
# Mass Matrix Tests
# ============================================================

@testset "Mass Matrix Computation" begin

    L = 1.0
    Elem = ElemData(:Tri6, 2, 2)
    mesh = setup_mesh(;
        width=L, height=L,
        volume_fraction=0.05, n_inclusions=1,
        Elem, node_divisions=(10, 10), shape=:circle,
        output_file="Test_mass_matrix.msh",
        voids=false, rdn=false, show_gui=false, to_rotate=false
    )

    dim = 2
    n_nodes = size(mesh.nodes, 1)
    Ne = size(mesh.elements, 1)
    NN = size(mesh.elements, 2)

    # Elastic material with density
    ρ = 7800.0
    mat = ElasticMaterial(dim; E=210e3, ν=0.3, ρ=ρ)
    geom = precompute_geometric_data(Elem.type, Elem.int_order, dim,
                                      mesh.elements, mesh.nodes, mat)

    # Consistent mass matrix
    res_c = assemble_KMF(mesh.elements, mesh.nodes, mat, dim, geom;
                         compute_mass=:consistent)
    M_c = res_c.M

    @testset "Consistent mass matrix" begin
        total_dofs = dim * n_nodes
        @test size(M_c) == (total_dofs, total_dofs)
        # Symmetry (up to floating-point tolerance)
        @test norm(M_c - M_c', Inf) / norm(M_c, Inf) < 1e-12
        # Total mass = ρ * area = ρ * L²
        total_mass = sum(M_c) / dim  # Each diagonal block sums to total mass
        @test isapprox(total_mass, ρ * L^2, rtol=0.01)
        # All diagonal entries positive for consistent mass
        @test all(diag(M_c) .> 0)
    end

    # Lumped mass matrix
    res_l = assemble_KMF(mesh.elements, mesh.nodes, mat, dim, geom;
                         compute_mass=:lumped)
    M_l = res_l.M

    @testset "Lumped mass matrix" begin
        total_dofs = dim * n_nodes
        @test size(M_l) == (total_dofs, total_dofs)
        # Lumped → diagonal only
        @test nnz(M_l - spdiagm(diag(M_l))) == 0
        # Total mass conservation
        total_mass_l = sum(diag(M_l)) / dim
        @test isapprox(total_mass_l, ρ * L^2, rtol=0.01)
        # Row-sum lumping on higher-order elements (Tri6) can produce
        # negative entries at midside nodes — verify total mass is correct
        @test total_mass_l > 0
    end

    # No mass
    res_n = assemble_KMF(mesh.elements, mesh.nodes, mat, dim, geom;
                         compute_mass=false)
    @test nnz(res_n.M) == 0

    # Thermal consistent mass (capacity) matrix
    ρ_th = 2700.0; c_th = 900.0
    mat_th = ThermalMaterial(dim; k=200.0, ρ=ρ_th, c=c_th)
    geom_th = precompute_geometric_data(Elem.type, Elem.int_order, dim,
                                         mesh.elements, mesh.nodes, mat_th)

    res_th_c = assemble_KMF(mesh.elements, mesh.nodes, mat_th, dim, geom_th;
                             compute_mass=:consistent)
    M_th = res_th_c.M

    @testset "Thermal capacity matrix" begin
        n_scalar_dofs = n_nodes
        @test size(M_th) == (n_scalar_dofs, n_scalar_dofs)
        @test norm(M_th - M_th', Inf) / norm(M_th, Inf) < 1e-12
        # Total capacity = ρ*c * area
        total_cap = sum(M_th)
        @test isapprox(total_cap, ρ_th * c_th * L^2, rtol=0.01)
    end

    res_th_l = assemble_KMF(mesh.elements, mesh.nodes, mat_th, dim, geom_th;
                             compute_mass=:lumped)
    M_th_l = res_th_l.M

    @testset "Thermal lumped capacity matrix" begin
        @test nnz(M_th_l - spdiagm(diag(M_th_l))) == 0
        total_cap_l = sum(diag(M_th_l))
        @test isapprox(total_cap_l, ρ_th * c_th * L^2, rtol=0.01)
    end

end

# # ============================================================
# # Visualization: Field Recovery & Plotting
# # ============================================================

#
#     """Generate and save plots for homogenization fields"""

#     # ═════════════════════════════════════════════════════
#     # 1. THERMAL CASE
#     # ═════════════════════════════════════════════════════
#     Elem_th = ElemData(:Quad36, 10, 5)
#     mesh_th = setup_mesh(;
#         width=1.0, height=1.0,
#         volume_fraction=0.3, n_inclusions=1,
#         Elem=Elem_th, node_divisions=(5, 5), shape=:circle,
#         output_file="portfolio_thermal.msh",
#         voids=false, rdn=false, show_gui=false, to_rotate=false
#     )

#     mat_th_1 = ThermalMaterial(2, k=1.0)
#     mat_th_2 = ThermalMaterial(2, k=5.0)

#     Geometric_Data_th = precompute_geometric_data(
#         Elem_th.type, Elem_th.int_order, 2,
#         mesh_th.elements, mesh_th.nodes, mat_th_1
#     )

#     T_thermal = assemble_KMF(
#         mesh_th.elements, mesh_th.nodes,
#         [mat_th_1, mat_th_2], 2, mesh_th.type_elem,
#         Geometric_Data_th
#     )

#     # Thermal BC and solve
#     bc_th = PeriodicHomogenizationBC
#     coor_th = (mesh_th.master, mesh_th.slave)
#     bc_th_x = bc_th([1.0 0.0], coor_th, mesh_th.nodes, 1, [true,true])
#     U_thermal = solve!(T_thermal.K, zeros(size(T_thermal.K,1)),
#                        zeros(size(T_thermal.K,1)), [bc_th_x])

#     # Plot temperature field
#     p_thermal = plot_champ_scalaire(
#         mesh_th.nodes, mesh_th.elements, U_thermal, Elem_th.type;
#         title="Periodic Thermal Homogenization (κ₂/κ₁ = 5)",
#         label="Temperature (K)"
#     )

#     # ═════════════════════════════════════════════════════
#     # 2. ELASTIC CASE
#     # ═════════════════════════════════════════════════════
#     Elem_el = ElemData(:Quad36, 10, 5)
#     mesh_el = setup_mesh(;
#         width=1.0, height=1.0,
#         volume_fraction=0.4, n_inclusions=1,
#         Elem=Elem_el, node_divisions=(10, 10), shape=:circle,
#         output_file="portfolio_elastic.msh",
#         voids=false, rdn=false, show_gui=false, to_rotate=false
#     )

#     elastic_mat1 = ElasticMaterial(2, E=1.0, ν=0.45, symmetry=:out_of_plane, stress=false)
#     elastic_mat2 = ElasticMaterial(2, E=50.0, ν=0.3, symmetry=:out_of_plane, stress=false)

#     Geometric_Data_el = precompute_geometric_data(
#         Elem_el.type, Elem_el.int_order, 2,
#         mesh_el.elements, mesh_el.nodes, elastic_mat1
#     )

#     K_elast = assemble_KMF(
#         mesh_el.elements, mesh_el.nodes,
#         [elastic_mat1, elastic_mat2], 2, mesh_el.type_elem,
#         Geometric_Data_el
#     )

#     # Elastic BC and solve
#     bc_el = PeriodicHomogenizationBC
#     coor_el = (mesh_el.master, mesh_el.slave)
#     homog_bc_el = bc_el([1.0 0.0; 0.0 0.0], coor_el, mesh_el.nodes, 2, [true,true])
#     U_elastic = solve!(K_elast.K, zeros(size(K_elast.K,1)),
#                        zeros(size(K_elast.K,1)), [homog_bc_el])

#     # Recover stress field
#     # Visualization of stress/strain
#     magn   = 0.3
#     Ux     = U_elastic[1:2:end]
#     Uy     = U_elastic[2:2:end]
#     Nx2    = mesh_el.nodes[:,1] .+ Ux*magn
#     Ny2    = mesh_el.nodes[:,2] .+ Uy*magn
#     nodes2 = hcat(Nx2, Ny2)
#     stress_strain = recover_field_values(
#         [elastic_mat1, elastic_mat2],
#         mesh_el.elements,
#         mesh_el.nodes,
#         (U=U_elastic,),
#         mesh_el.type_elem,
#         Geometric_Data_el
#     )
    
#     # Plot stress components
#     σ₁₁ = stress_strain.stress[:,1]
#     σ₂₂ = stress_strain.stress[:,2]
#     σ₁₂ = stress_strain.stress[:,3]

#     p_sigma11 = plot_champ_scalaire(
#         nodes2, mesh_el.elements, σ₁₁, Elem_el.type;
#         title="Stress σ₁₁ (E₂/E₁ = 50, f = 0.4)",
#         label="σ₁₁ (MPa)"
#     )

#     p_sigma22 = plot_champ_scalaire(
#          nodes2, mesh_el.elements, σ₂₂, Elem_el.type;
#         title="Stress σ₂₂ (E₂/E₁ = 50, f = 0.4)",
#         label="σ₂₂ (MPa)"
#     )

#     p_sigma12 = plot_champ_scalaire(
#         nodes2, mesh_el.elements, σ₁₂, Elem_el.type;
#         title="Shear Stress σ₁₂ (E₂/E₁ = 50, f = 0.4)",
#         label="σ₁₂ (MPa)"
#     )

#     # ═════════════════════════════════════════════════════
#     # 3. PIEZOELECTRIC CASE
#     # ═════════════════════════════════════════════════════
#     Elem_pz = ElemData(:Quad36, 10, 5)
#     mesh_pz = setup_mesh(;
#         width=1.0, height=1.0,
#         volume_fraction=0.5, n_inclusions=1,
#         Elem=Elem_pz, node_divisions=(5, 5), shape=:circle,
#         output_file="portfolio_piezo.msh",
#         voids=false, rdn=false, show_gui=false, to_rotate=false
#     )

#     C1 = [8.0 4.4 0 4.4; 4.4 8.0 0 4.4; 0 0 3.6 0; 4.4 4.4 0 8]
#     C2 = [154.837 83.237 0 82.712; 83.237 154.837 0 82.712;
#           0 0 35.8 0; 82.712 82.712 0 131.39]
#     e_tensor1 = zeros(3,4)
#     e_tensor2 = zeros(3,4); e_tensor2[3,1:2] .= -2.120582; e_tensor2[3,4] = 9.52183
#     ϵ1 = diagm(0 => [3.72e-2, 3.72e-2, 3.72e-2])
#     ϵ2 = diagm(0 => [4.065, 4.065, 2.079])

#     piezo_mat1 = PiezoelectricMaterial(2, C=C1, ε=ϵ1, e=e_tensor1, symmetry=:out_of_plane)
#     piezo_mat2 = PiezoelectricMaterial(2, C=C2, ε=ϵ2, e=e_tensor2, symmetry=:out_of_plane)

#     Geometric_Data_pz = precompute_geometric_data(
#         Elem_pz.type, Elem_pz.int_order, 2,
#         mesh_pz.elements, mesh_pz.nodes, piezo_mat1
#     )

#     K_piezo, _, F = assemble_KMF(
#         mesh_pz.elements, mesh_pz.nodes,
#         [piezo_mat1, piezo_mat2], 2, mesh_pz.type_elem,
#         Geometric_Data_pz
#     )
#     F_u, F_ϕ =  F[:strain], F[:electric_field]
#     # Solve MECHANICAL case
#     bc_pz = PeriodicHomogenizationBC
#     coor_pz = (mesh_pz.master, mesh_pz.slave)
#     bc_pz_mech = bc_pz([0.0 0.0; 0.0 0.0; 0.0 0.0], coor_pz, mesh_pz.nodes, 3, [true,true,true])
#     U_piezo_mech = solve!(K_piezo, F_u, zeros(size(K_piezo,1)), [bc_pz_mech])

#     # Solve ELECTRIC case
#     bc_pz_elec = bc_pz([0.0 0.0; 0.0 0.0; 0.0 0.0], coor_pz, mesh_pz.nodes, 3, [true,true,true])
#     U_piezo_elec = solve!(K_piezo, F_ϕ, zeros(size(K_piezo,1)), [bc_pz_elec])

#     # Recover fields from mechanical case
#     piezo_fields_mech = recover_field_values(
#         [piezo_mat1, piezo_mat2],
#         mesh_pz.elements,
#         mesh_pz.nodes,
#         (U=U_piezo_mech,ϕ=U_piezo_mech),
#         mesh_pz.type_elem,
#         Geometric_Data_pz
#     )

#     # Recover fields from electric case
#     piezo_fields_elec = recover_field_values(
#         [piezo_mat1, piezo_mat2],
#         mesh_pz.elements,
#         mesh_pz.nodes,
#         (U=U_piezo_elec,ϕ=U_piezo_elec),
#         mesh_pz.type_elem,
#         Geometric_Data_pz
#     )

#     σ₁₁_pz = piezo_fields_mech.stress[:,1]
#     ϵ₁₁_pz = piezo_fields_mech.strain[:,1]
#     E₁_pz = piezo_fields_elec.elec_field[:,1]

#     p_pz_stress = plot_champ_scalaire(
#         mesh_pz.nodes, mesh_pz.elements, σ₁₁_pz, Elem_pz.type;
#         title="Piezo: Stress σ₁₁",
#         label="σ₁₁ (MPa)"
#     )

#     p_pz_strain = plot_champ_scalaire(
#         mesh_pz.nodes, mesh_pz.elements, ϵ₁₁_pz, Elem_pz.type;
#         title="Piezo: Strain ϵ₁₁",
#         label="ϵ₁₁"
#     )

#     p_pz_elec = plot_champ_scalaire(
#         mesh_pz.nodes, mesh_pz.elements, E₁_pz, Elem_pz.type;
#         title="Piezo: Electric Field E₁",
#         label="E₁ (V/m)"
#     )

#     # ═════════════════════════════════════════════════════
#     # 4. POROELASTIC CASE
#     # ═════════════════════════════════════════════════════
#     Elem_po = ElemData(:Quad36, 10, 5)
#     mesh_po = setup_mesh(;
#         width=1.0, height=1.0,
#         volume_fraction=0.2, n_inclusions=1,
#         Elem=Elem_po, node_divisions=(5, 5), shape=:circle,
#         output_file="portfolio_poro.msh",
#         voids=true, rdn=false, show_gui=false, to_rotate=false
#     )

#     poro_mat = PoroelasticMaterial(2, E=10, ν=1/3, stress=false)

#     Geometric_Data_po = precompute_geometric_data(
#         Elem_po.type, Elem_po.int_order, 2,
#         mesh_po.elements, mesh_po.nodes, poro_mat
#     )

#     border_elem = mesh_po.boundary_element
#     NodalForces_po = Dict(
#         :inclusion => (fᵥ = nothing, fₜ = force_computation((x, y) -> 1))
#     )
#     BoundaryFace_po = Dict(
#         :inclusion => (
#             element_border = border_elem[:inclusion_1],
#             element_type = :Lin6,
#             dim = 2,
#             nodes = mesh_po.nodes,
#             int_order = 5
#         )
#     )

#     K_poro, _, F_u_po = assemble_KMF(
#         mesh_po.elements, mesh_po.nodes, poro_mat, 2, Geometric_Data_po;
#         NodalForces=NodalForces_po, BoundaryFace=BoundaryFace_po
#     )

#     bc_po = DirichletHomogenizationBC
#     coor_po = mesh_po.boundary
#     bc_po_u = bc_po([1.0 0.0; 0.0 0.0], coor_po, mesh_po.nodes, 2, [true,true])
#     U_poro = solve!(K_poro, F_u_po, zeros(size(K_poro,1)), [bc_po_u])

#     # Recover poro fields
#     poro_fields = recover_field_values(
#         poro_mat,
#         mesh_po.elements,
#         mesh_po.nodes,
#         (U=U_poro,),
#         Geometric_Data_po
#     )

#     ϵ₁₁_po = poro_fields.strain[:,1]

#     p_po_strain = plot_champ_scalaire(
#         mesh_po.nodes, mesh_po.elements, ϵ₁₁_po, Elem_po.type;
#         title="Poroelastic: Strain ϵ₁₁",
#         label="ϵ₁₁"
#     )

#     # ═════════════════════════════════════════════════════
#     # 5. STOKES FLOW (DARCY) CASE
#     # ═════════════════════════════════════════════════════
#     Elem_st = ElemData(:Tri6, 2, 2)
#     mesh_st = setup_mesh(;
#         width=1.0, height=1.0,
#         volume_fraction=0.2, n_inclusions=1,
#         Elem=Elem_st, node_divisions=(15, 15), shape=:circle,
#         output_file="portfolio_stokes.msh",
#         voids=true, rdn=false, show_gui=false, to_rotate=false
#     )

#     mat_stokes = StokesMaterial(2; μ=1.0)
#     sm_st, _ = make_stokes_map(mesh_st.elements, size(mesh_st.nodes, 1), 2)

#     Geometric_Data_st = precompute_geometric_data(
#         Elem_st.type, Elem_st.int_order, 2,
#         mesh_st.elements, mesh_st.nodes, mat_stokes
#     )

#     res_st = assemble_KMF(
#         mesh_st.elements, mesh_st.nodes, mat_stokes, 2, Geometric_Data_st;
#         body_force=[1.0, 0.0]
#     )

#     # No-slip BC
#     incl_set_st = Set(mesh_st.boundary_inclusion)
#     cyl_dofs_st = Int[]
#     cyl_vals_st = Float64[]
#     for nd in mesh_st.boundary_inclusion
#         push!(cyl_dofs_st, gidx(sm_st, nd, 1), gidx(sm_st, nd, 2))
#         push!(cyl_vals_st, 0.0, 0.0)
#     end
#     bc_noslip_st = StokesDirichletBC(cyl_dofs_st, cyl_vals_st)

#     # Pressure pin
#     outer_set_st = Set(mesh_st.boundary)
#     n_nodes_st = size(mesh_st.nodes, 1)
#     pin_nd_st = first(n for n in 1:n_nodes_st
#                       if sm_st.p1_map[n] > 0 && !(n in outer_set_st) && !(n in incl_set_st))
#     bc_pin_st = StokesDirichletBC([gidx(sm_st, pin_nd_st, 3)], [0.0])

#     # Solve
#     n_dof_st = sm_st.n_vel + sm_st.n_p
#     U_stokes = solve!(res_st.K, res_st.F, zeros(n_dof_st), [bc_noslip_st, bc_pin_st])

#     # Extract velocity magnitude at nodes
#     V_magnitude = zeros(size(mesh_st.nodes, 1))
#     for i in 1:size(mesh_st.nodes, 1)
#         vx = U_stokes[gidx(sm_st, i, 1)]
#         vy = U_stokes[gidx(sm_st, i, 2)]
#         V_magnitude[i] = sqrt(vx^2 + vy^2)
#     end

#     # Extract pressure at ALL nodes (interpolate for non-corner nodes)
#     P_stokes = zeros(size(mesh_st.nodes, 1))
#     for i in 1:size(mesh_st.nodes, 1)
#         if sm_st.p1_map[i] > 0
#             p_idx = sm_st.n_vel + sm_st.p1_map[i]
#             P_stokes[i] = U_stokes[p_idx]
#         end
#     end

#     p_st_vmag = plot_champ_scalaire(
#         mesh_st.nodes, mesh_st.elements, V_magnitude, Elem_st.type;
#         title="Stokes Flow: Velocity Magnitude |V|",
#         label="|V| (m/s)"
#     )

#     p_st_pressure = plot_champ_scalaire(
#         mesh_st.nodes, mesh_st.elements, P_stokes, Elem_st.type;
#         title="Stokes Flow: Pressure",
#         label="p (Pa)"
#     )

#     # Use a subset of nodes to show velocity vectors (scaled stream plot)
#     p_st_vx = p_st_vmag  # Reuse magnitude plot as first Stokes output
#     p_st_vy = p_st_vmag  # Reuse magnitude plot as second Stokes output

#    
# # end 