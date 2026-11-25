module AssemblyDesignStudy

using CairoMakie
using Dates
using DelimitedFiles
using KrylovKit
using LinearAlgebra
using Printf
using Random
using SparseArrays
using Statistics
using TOML
using WriteVTK

import Gmsh: gmsh
import HomoLib: ElasticMaterial, assemble_KMF, precompute_geometric_data,
                recover_field_values

include("parameters.jl")
include("mechanical_rules.jl")
include("hollow_shaft_rules.jl")
include("assembly_rules.jl")
include("concept_generation.jl")
include("freecad_bridge.jl")
include("gmsh_mesh.jl")
include("homolib_solver.jl")
include("dataset_export.jl")
include("tolerance_analysis.jl")
include("pareto.jl")
include("metaexplorer_export.jl")
include("pipeline.jl")
include("rebuild_cad.jl")

export AssemblyCandidate,
       AssemblyGrammar,
       ShapeGrammarDerivation,
       PrototypeCampaign,
       PulleyInterface,
       assess_concept,
       bill_of_materials,
       cad_compatible,
       dimension_chain,
       derivation_trace,
       excitation_orders,
       export_metaexplorer_dataset,
       write_campbell_plot,
       tolerance_stack,
       lock_nut,
       chain_margin,
       monte_carlo_chain,
       tolerance_contributors,
       write_pareto_dataset,
       accepted_rows,
       write_selection_funnel,
       campbell_assessment,
       mechanical_assessment,
       hollow_shaft_assessment,
       buildability_assessment,
       assembly_sequence_assessment,
       fastener_access_assessment,
       balancing_assessment,
       torsional_assessment,
       din_key_section,
       pulley_seat_assessment,
       bearing_seat_assessment,
       shoulder_fatigue_assessment,
       interference_fit,
       shoulder_stress_concentration,
       key_assessment,
       shoulder_assessment,
       nut_clamp_assessment,
       fastener_assessment,
       standard_key_length,
       bearing_shoulder_limits,
       grammar_combination_count,
       pareto_ranks,
       pareto_compromise,
       resolved_front,
       campbell_separation,
       generate_concept_space,
       kinematic_assessment,
       nominal_candidate,
       support_masses,
       rebuild_candidate_cad,
       rebuild_selected_cad,
       write_candidate_drawing,
       run_candidate,
       run_design_study,
       write_portfolio_budget

end
