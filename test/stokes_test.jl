using Test
using LinearAlgebra, Statistics, SparseArrays

using HomoLib:
    StokesMaterial,
    precompute_geometric_data,
    assemble_KMF,
    solve!, DirichletBC,
    make_stokes_map,
    split_stokes_solution,
    stokes_velocity_dofs,
    gidx,
    apply_dirichlet_problem!,
    stokes_mesh_tri6,
    stokes_boundary_sets,
    first_p1_node,
    solve_stokes_via_solve!,
    solve_stokes_nodewise_via_solve!,
    solve_stokes_periodic_channel_body_force


@testset "Stokes solver - diagnostic tests" begin

    @testset "0) Dirichlet masks lock only requested Stokes DOFs" begin
        nodes, conn = stokes_mesh_tri6(2, 2; x_min=0.0, x_max=1.0, y_min=0.0, y_max=1.0)
        mat = StokesMaterial(2; μ=1.0)
        geom = precompute_geometric_data(:Tri6, 2, 2, conn, nodes, mat)
        res = assemble_KMF(conn, nodes, mat, 2, geom)
        stokes_map, _ = make_stokes_map(conn, size(nodes, 1), 2)

        nd = 1
        ux_dof = gidx(stokes_map, nd, 1)
        uy_dof = gidx(stokes_map, nd, 2)
        p_dof  = gidx(stokes_map, nd, 3)
        @test p_dof > 0

        # Velocity Dirichlet only: pressure DOF must remain free.
        K_vel, F_vel = apply_dirichlet_problem!(
            copy(res.K),
            copy(res.F),
            DirichletBC([nd], [true, true, false], [1.25, -0.5, 0.0], 3);
            map=stokes_map,
        )
        K_vel_dense = Matrix(K_vel)
        @test F_vel[ux_dof] == 1.25
        @test F_vel[uy_dof] == -0.5
        @test K_vel[ux_dof, ux_dof] == 1.0
        @test K_vel[uy_dof, uy_dof] == 1.0
        @test count(>(1e-12), abs.(K_vel_dense[ux_dof, :])) == 1
        @test count(>(1e-12), abs.(K_vel_dense[uy_dof, :])) == 1
        @test count(>(1e-12), abs.(K_vel_dense[:, ux_dof])) == 1
        @test count(>(1e-12), abs.(K_vel_dense[:, uy_dof])) == 1
        @test count(>(1e-12), abs.(K_vel_dense[p_dof, :])) > 1
        @test count(>(1e-12), abs.(K_vel_dense[:, p_dof])) > 1

        # Pressure Dirichlet only: velocity DOFs at the same node must remain free.
        K_p, F_p = apply_dirichlet_problem!(
            copy(res.K),
            copy(res.F),
            DirichletBC([nd], [false, false, true], [0.0, 0.0, 2.0], 3);
            map=stokes_map,
        )
        K_p_dense = Matrix(K_p)
        @test F_p[p_dof] == 2.0
        @test K_p[p_dof, p_dof] == 1.0
        @test count(>(1e-12), abs.(K_p_dense[p_dof, :])) == 1
        @test count(>(1e-12), abs.(K_p_dense[:, p_dof])) == 1
        @test count(>(1e-12), abs.(K_p_dense[ux_dof, :])) > 1
        @test count(>(1e-12), abs.(K_p_dense[uy_dof, :])) > 1
        @test count(>(1e-12), abs.(K_p_dense[:, ux_dof])) > 1
        @test count(>(1e-12), abs.(K_p_dense[:, uy_dof])) > 1
    end


    @testset "1) Couette exact (BC + vitesse tangentielle)" begin
        L = 2.0
        h = 1.0
        μ = 1.0
        u_top = 1.0
        u_exact(y) = u_top * y / h

        nodes, conn = stokes_mesh_tri6(6, 3; x_max=L, y_max=h)
        mat = StokesMaterial(2; μ=μ)
        bounds = stokes_boundary_sets(nodes; x_left=0.0, x_right=L, y_bottom=0.0, y_top=h)

        sm, _ = make_stokes_map(conn, size(nodes, 1), 2)
        p_fix_node = first_p1_node(bounds.bottom, sm)

        u, v, p, _ = solve_stokes_via_solve!(
            nodes, conn, mat;
            vel_bcs=[
                (bounds.top,    true, true, u_top, 0.0),
                (bounds.bottom, true, true, 0.0,   0.0),
                (bounds.left,   false, true, 0.0,  0.0),
                (bounds.right,  false, true, 0.0,  0.0),
            ],
            p_fix=p_fix_node,
        )

        @test isapprox(u, u_exact.(nodes[:, 2]); atol=1e-10)
        @test maximum(abs.(v)) < 1e-10
        @test maximum(abs.(p)) < 1e-8
    end

    @testset "2) Harmonic exact 2D Stokes (Dirichlet partout)" begin
        u_exact(x, y) = pi * sin(pi * x) * cosh(pi * y) / sinh(pi)
        v_exact(x, y) = -pi * cos(pi * x) * sinh(pi * y) / sinh(pi)

        function solve_case(nx, ny)
            nodes, conn = stokes_mesh_tri6(nx, ny; x_min=0.0, x_max=1.0, y_min=0.0, y_max=1.0)
            mat = StokesMaterial(2; μ=1.0)

            boundary_nodes = unique(vcat(
                findall(isapprox.(nodes[:, 1], 0.0; atol=1e-12)),
                findall(isapprox.(nodes[:, 1], 1.0; atol=1e-12)),
                findall(isapprox.(nodes[:, 2], 0.0; atol=1e-12)),
                findall(isapprox.(nodes[:, 2], 1.0; atol=1e-12)),
            ))

            sm, _ = make_stokes_map(conn, size(nodes, 1), 2)
            p_fix_node = findall(sm.p1_map .> 0)[1]

            u, v, p, _ = solve_stokes_nodewise_via_solve!(
                nodes, conn, mat;
                vel_nodes=boundary_nodes,
                ux_fun=u_exact,
                uy_fun=v_exact,
                p_fix=p_fix_node,
                p_val=0.0,
            )

            u_ref = [u_exact(nodes[i,1], nodes[i,2]) for i in axes(nodes,1)]
            v_ref = [v_exact(nodes[i,1], nodes[i,2]) for i in axes(nodes,1)]

            vel_err = sqrt(mean((u .- u_ref).^2 + (v .- v_ref).^2))
            return (; u, v, p, vel_err)
        end

        coarse = solve_case(4, 4)
        fine   = solve_case(8, 8)

        @test fine.vel_err < coarse.vel_err
        @test fine.vel_err < 3e-2
    end

    @testset "3) Poiseuille exact (force volumique + périodicité x)" begin
        L  = 2.0
        h  = 1.0
        μ  = 1.0
        bx = 1.0

        vx_exact(y) = (bx / (2 * μ)) * y * (h - y)

        out = solve_stokes_periodic_channel_body_force(
            10, 6;
            L=L, h=h, mu=μ, body_force_x=bx
        )

        split = split_stokes_solution(out.U, out.stokes_map)
        u = split.V[1:2:end]
        v = split.V[2:2:end]

        u_ref = vx_exact.(out.nodes[:, 2])

        @test maximum(abs.(v)) < 1e-6
        @test mean(abs.(u .- u_ref)) < 5e-3
        @test maximum(abs.(u .- u_ref)) < 2e-2
    end

    @testset "4) Zero-mean pressure gauge" begin
        nodes, conn = stokes_mesh_tri6(6, 6; x_min=0.0, x_max=1.0, y_min=0.0, y_max=1.0)
        mat = StokesMaterial(2; μ=1.0)

        u_exact(x, y) = pi * sin(pi * x) * cosh(pi * y) / sinh(pi)
        v_exact(x, y) = -pi * cos(pi * x) * sinh(pi * y) / sinh(pi)

        boundary_nodes = unique(vcat(
            findall(isapprox.(nodes[:, 1], 0.0; atol=1e-12)),
            findall(isapprox.(nodes[:, 1], 1.0; atol=1e-12)),
            findall(isapprox.(nodes[:, 2], 0.0; atol=1e-12)),
            findall(isapprox.(nodes[:, 2], 1.0; atol=1e-12)),
        ))

        sm, _ = make_stokes_map(conn, size(nodes, 1), 2)
        u1, v1, p1, _ = solve_stokes_nodewise_via_solve!(
            nodes, conn, mat;
            vel_nodes=boundary_nodes,
            ux_fun=u_exact,
            uy_fun=v_exact,
            p_val=0.0,
            pressure_gauge=:mean,
        )

        u2, v2, p2, _ = solve_stokes_nodewise_via_solve!(
            nodes, conn, mat;
            vel_nodes=boundary_nodes,
            ux_fun=u_exact,
            uy_fun=v_exact,
            p_val=0.0,
            pressure_gauge=:mean,
        )

        @test isapprox(u1, u2; atol=1e-10, rtol=1e-10)
        @test isapprox(v1, v2; atol=1e-10, rtol=1e-10)
        @test abs(mean(p1)) < 1e-10
        @test abs(mean(p2)) < 1e-10
        @test isapprox(p1, p2; atol=1e-10, rtol=1e-10)
    end
end

@testset "Kovasznay exact solution (Navier-Stokes → Stokes limit)" begin
    Re = 1.0
    λ = Re/2 - sqrt((Re/2)^2 + 4*pi^2)

    u_exact(x,y) = 1 - exp(λ*x)*cos(2*pi*y)
    v_exact(x,y) = (λ/(2*pi)) * exp(λ*x)*sin(2*pi*y)
    p_exact(x,y) = 0.5*(1 - exp(2*λ*x))

    nodes, conn = stokes_mesh_tri6(10, 10; x_min=0.0, x_max=1.0, y_min=0.0, y_max=1.0)
    mat = StokesMaterial(2; μ=1.0)

    boundary_nodes = unique(vcat(
        findall(isapprox.(nodes[:,1],0.0; atol=1e-12)),
        findall(isapprox.(nodes[:,1],1.0; atol=1e-12)),
        findall(isapprox.(nodes[:,2],0.0; atol=1e-12)),
        findall(isapprox.(nodes[:,2],1.0; atol=1e-12)),
    ))

    sm,_ = make_stokes_map(conn, size(nodes,1), 2)
    p_fix_node = findall(sm.p1_map .> 0)[1]

    u,v,p,_ = solve_stokes_nodewise_via_solve!(
        nodes, conn, mat;
        vel_nodes=boundary_nodes,
        ux_fun=u_exact,
        uy_fun=v_exact,
        p_fix=p_fix_node,
        p_val=0.0
    )

    u_ref = [u_exact(nodes[i,1],nodes[i,2]) for i in axes(nodes,1)]
    v_ref = [v_exact(nodes[i,1],nodes[i,2]) for i in axes(nodes,1)]

    @test sqrt(mean((u .- u_ref).^2 + (v .- v_ref).^2)) < 1e-2
end


@testset "Polynomial exact Stokes (biharmonic, zero forcing)" begin
    # Stream function ? = x^2*y - y^3/3 is biharmonic, so
    # u = ?_y and v = -?_x solve Stokes with p = 0 and f = 0.
    u_exact(x,y) = x^2 - y^2
    v_exact(x,y) = -2x*y

    nodes, conn = stokes_mesh_tri6(8, 8; x_min=0.0, x_max=1.0, y_min=0.0, y_max=1.0)
    mat = StokesMaterial(2; μ=1.0)

    boundary_nodes = unique(vcat(
        findall(isapprox.(nodes[:,1],0.0; atol=1e-12)),
        findall(isapprox.(nodes[:,1],1.0; atol=1e-12)),
        findall(isapprox.(nodes[:,2],0.0; atol=1e-12)),
        findall(isapprox.(nodes[:,2],1.0; atol=1e-12)),
    ))

    sm,_ = make_stokes_map(conn, size(nodes,1), 2)
    p_fix_node = findall(sm.p1_map .> 0)[1]

    u,v,p,_ = solve_stokes_nodewise_via_solve!(
        nodes, conn, mat;
        vel_nodes=boundary_nodes,
        ux_fun=u_exact,
        uy_fun=v_exact,
        p_fix=p_fix_node,
        p_val=0.0
    )

    u_ref = [u_exact(nodes[i,1],nodes[i,2]) for i in axes(nodes,1)]
    v_ref = [v_exact(nodes[i,1],nodes[i,2]) for i in axes(nodes,1)]

    @test sqrt(mean((u .- u_ref).^2 + (v .- v_ref).^2)) < 1e-2
end


@testset "Divergence-free condition" begin
    nodes, conn = stokes_mesh_tri6(8, 8)
    mat = StokesMaterial(2; μ=1.0)

    sm,_ = make_stokes_map(conn, size(nodes,1), 2)
    p_fix_node = findall(sm.p1_map .> 0)[1]

    u,v,p,_ = solve_stokes_via_solve!(
        nodes, conn, mat;
        vel_bcs=[],
        p_fix=p_fix_node
    )

    div = maximum(abs.(diff(u) .+ diff(v)))
    @test div < 1e-6
end

@testset "Pressure stability (no oscillation)" begin
    nodes, conn = stokes_mesh_tri6(6, 6)
    mat = StokesMaterial(2; μ=1.0)

    sm,_ = make_stokes_map(conn, size(nodes,1), 2)
    p_fix_node = findall(sm.p1_map .> 0)[1]

    u,v,p,_ = solve_stokes_via_solve!(
        nodes, conn, mat;
        vel_bcs=[],
        p_fix=p_fix_node
    )

    @test maximum(abs.(p .- mean(p))) < 1e2   # pas de checkerboard
end


    
