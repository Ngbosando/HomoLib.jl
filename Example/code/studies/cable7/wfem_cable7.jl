# 1. COMPLETE STUDY CHAIN

using CairoMakie

include(joinpath(@__DIR__, "wfem_cable7_base.jl"))
include(joinpath(@__DIR__, "wfem_cable7_table1.jl"))
include(joinpath(@__DIR__, "wfem_cable7_benchmark.jl"))
include(joinpath(@__DIR__, "wfem_cable7_parallel.jl"))
include(joinpath(@__DIR__, "wfem_cable7_prestress.jl"))
include(joinpath(@__DIR__, "wfem_cable7_twisted.jl"))
include(joinpath(@__DIR__, "wfem_cable7_twisted_probe.jl"))
include(joinpath(@__DIR__, "..", "multiwire", "wfem_multiwire2010_validation.jl"))
# include(joinpath(@__DIR__, "wfem_single_twisted_wire_probe.jl"))

# 2. SCENARIO DISPATCHERS

function run_cable7_smoke(; do_table::Bool = false,
                            formulations = (:alvaro_sparse,),
                            kwargs...)
    cell = build_cable7_cell(; kwargs...)
    print_cell_summary(cell; label = "smoke")

    table = do_table ?
            run_table1_validation(cell = cell, formulations = formulations) :
            nothing

    return (table = table)
end

function run_wfem_cable7(scenario::Symbol = :smoke; kwargs...)
    if scenario in (:smoke, :quick, :check)
        return run_cable7_smoke(; kwargs...)
    elseif scenario in (:table1, :validation, :validate_table1)
        return run_table1_validation(; kwargs...)
    elseif scenario in (:benchmark, :bench, :methods, :reduction)
        return run_cable7_benchmark(; kwargs...)
    elseif scenario in (:parallel, :parallele, :parallel_dispersion)
        return run_parallel_dispersion(; kwargs...)
    elseif scenario in (:prestress, :pretension, :precontraint, :precontrainte)
        return run_prestress_validation(; kwargs...)
    elseif scenario in (:twisted_mesh, :torsade_mesh, :helical_mesh, :gmsh_mesh)
        return show_treyssede2016_fig5_mesh(; kwargs...)
    elseif scenario in (:twisted_fig4, :torsade_fig4, :fig4_static, :static_fig4)
        return run_treyssede2016_fig4_validation(; kwargs...)
    elseif scenario in (:twisted_contact_sweep, :contact_sweep, :contact_refinement)
        return run_twisted_contact_refinement_sweep(; kwargs...)
    elseif scenario in (:twisted, :torsade, :helical)
        return run_twisted_validation(; kwargs...)
    end

    error("Unknown scenario: $scenario. Use :smoke, :table1, :benchmark, :parallel_dispersion, :prestress, :twisted_mesh, :twisted_fig4, :twisted_contact_sweep, or :twisted.")
end

# 3. SCENARIO EXAMPLES

# Examples:
#   result = run_wfem_cable7(:smoke;
#       alpha_deg = 0,
#       cable_thickness = 1e-4,
#   )
# 4. STANDALONE EXAMPLE

# if abspath(PROGRAM_FILE) == @__FILE__

    # table = run_wfem_cable7(:table1;
    #     alpha_deg = 0,
    #     cable_thickness = 1e-4,
    #     show_gui = false,
    # )
#   bench = run_wfem_cable7(:benchmark;
#       formulations = (:alvaro_sparse,),
#       reductions = (:gbms),
#       n_layers = 2,
#       alpha_deg = 0,
#       cable_thickness = 1e-3,
#       show_gui = false,
#   )
#    twisted = run_wfem_cable7(:twisted;
#       element_type = :Tet4,
#       element_order = 1,
#       reduction = :gbms,
#       n_layers = 2,
#       cable_thickness = 1e-4,
#       save_fig = true,
#       check_notch = true,
#       strict_notch = false,
#       n_freq = 80,
#       show_gui = false,
#   )
#rien de plus   mesh = run_wfem_cable7(:twisted_mesh;
#       element_type = :Tet4,
#       n_layers = 4,
#       cable_thickness = 0.04008,
#       show_gui = false,
      
#   )
#   prestress = run_wfem_cable7(:prestress;
#       alpha_deg = 0,
#       cable_thickness = 1e-4,
#       check_fig8_curves = false,
#       save_fig8 = true,
#       Omega_min = 0.01,
#       Omega_max = 0.05,
#       n_freq = 9,
#       show_gui = false,
#   )
#rien de plus   run_wfem_cable7(:twisted_mesh;
#       element_type = :Tet4,
#       n_layers = 4,
#       cable_thickness = 1e-3,
#       field_sampling = 500,
#       show_gui = false,
#   )

    # Parallel reference with internal nodes.
    # parallel = run_wfem_cable7(:parallel_dispersion;
    #     element_type = :Pri6,
    #     n_layers = 4,
    #     cable_thickness = 1e-3,
    #     reduction = :gbms,
    #     Omega_min = 1e-6,
    #     Omega_max = 2.5,
    #     n_freq = 200,
    #     nfixed = 200,
    #     show_gui = false,
    #     save_fig = true,
    # )

     twisted_probe = run_twisted_highomega_probe(
        element_type = :Pri6,
        n_layers = 3,
        reduction = :gbms,
        cable_thickness = 1e-4,
        Omega_min = 1e-6,
        Omega_max = 2.0,
        n_freq = 200,
        nfixed = 200,
        nev = 120,
        show_gui = false,
        save_fig = true,
    )




    # cell = show_treyssede2008_single_wire_structure(
    #     mesh_h = 2.5e-3 / 8,
    #     n_layers = 4,
    #     turn_fraction = 1 / 12,
    #     show_gui = true,
    # );
    # res = run_treyssede2008_table2_probe(
    #     mesh_h = 2.5e-3 / 10,   # plus petit = section plus fine
    #     n_layers = 4,          # plus grand = plus de couches sur la cellule
    #     turn_fraction = 1 / 12,
    #     method = :alvaro_sparse,
    #     nev = 120,
    # );


    # fig6 = run_treyssede2008_fig6(
    #     angles = (0, 15, 30, 45, 60, 75),
    #     mesh_h = 2.5e-3 / 6,
    #     n_layers = 2,
    #     turn_fraction = 1 / 24,
    #     Omega_min = 0.02,
    #     Omega_max = 5.0,
    #     n_freq = 200,
    #     ka_max = 5.0,
    #     nev = 120,
    #     save_fig = true,
    # )


    # cell0 = build_treyssede2016_fig5_cell(
    #     element_type = :Tet4,
    #     n_layers = 4,
    #     contact_nodes = 13,
    # )

    



    #trop long probeJ = run_helical_J_twisted7_probe(
    #     element_type = :Tet4,
    #     n_layers = 4,
    #     contact_nodes = 13,
    #     Omega_min = 0.02,
    #     Omega_max = 1.8,
    #     n_freq = 40,
    #     nev = 120,
    #     condensation = :approx1,
    # )



    #  fig3 = run_multiwire2010_fig3_cylinder_diagnostic(
    #     tau_a = 0.5,
    #     cell_length_over_a = 1.0,
    #     mesh_h = 2.5e-3 / 5,
    #     n_layers = 4,
    #     Omega_min = 0.02,
    #     Omega_max = 5.0,
    #     n_freq = 150,
    #     ka_max = 6.0,
    #     nev = 40,
    #     save_fig = true,
    # )

# end
 
