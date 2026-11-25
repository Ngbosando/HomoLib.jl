using Printf

include(joinpath(@__DIR__, "..", "..", "mesh", "article_aircraft_fuselage.jl"))
include(joinpath(@__DIR__, "aircraft_article_case.jl"))

# =============================================================================
# 1. ARTICLE FRF MODEL PREPARATION
# =============================================================================

function prepare_aircraft_frf_model(; force::Real = 1.0,
                                    write_mesh::Bool = false,
                                    mesh_kwargs...)
    problem = aircraft_fuselage_article_problem()
    fuselage = article_aircraft_fuselage_gmsh(; write_mesh = write_mesh,
                                              mesh_kwargs...)
    bc = aircraft_fuselage_boundary_conditions(fuselage.nodes,
                                               fuselage.physical_nodes;
                                               force = force)

    @printf("[aircraft] nodes=%d elems=%d\n",
            size(fuselage.nodes, 1), size(fuselage.elements, 1))
    @printf("[aircraft] clamp=%d DOF | load=%d nodes | obs=%d DOF\n",
            length(bc.clamp_dofs), length(bc.load_nodes), length(bc.obs_dofs))

    return (
        problem = problem,
        mesh = fuselage,
        boundary_conditions = bc,
    )
end

# =============================================================================
# 2. STANDALONE ENTRY POINT
# =============================================================================

if abspath(PROGRAM_FILE) == @__FILE__
    prepare_aircraft_frf_model()
end
