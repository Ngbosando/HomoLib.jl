using HomoLib, Test

# Fige l'API publique : un export ajouté ou retiré doit être reporté ici volontairement.
const EXPECTED_EXPORTS = Set([
    # Types d'éléments
    :Quad8, :Hex20, :Pri15,
    # Matériaux
    :ElasticMaterial, :ThermalMaterial, :PiezoelectricMaterial, :PoroelasticMaterial, :StokesMaterial, :BeamMaterial3D, :C_iso, :k_iso, :get_nstr,
    # Géométrie et intégration
    :precompute_geometric_data, :shape_functions, :integration_rule, :compute_shape_function_data, :compute_element_jacobian_data,
    # Assemblage
    :assemble_KMF, :assemble_degenerate_KMF, :normalize_degenerate_connectivity, :normalize_degenerate_mesh, :expand_degenerate_connectivity,
    # Conditions limites et résolution
    :DirichletBC, :PeriodicBC, :DirichletHomogenizationBC, :PeriodicHomogenizationBC, :StokesDirichletBC, :StokesPeriodicHomogenizationBC, :solve!,
    # Homogénéisation
    :compute_effective_property, :recover_field_values, :theorical_bound,
    # Acoustique et interaction fluide-structure
    :AcousticVolumeWorkspace, :AcousticSurfaceWorkspace, :precompute_acoustic_volume, :precompute_acoustic_surface, :acoustic_element_matrices!, :acoustic_face_integral!, :assemble_acoustic, :assemble_acoustic_boundary, :assemble_fsi, :match_mesh_nodes, :acoustic_reference,
    # Stokes
    :StokesMap, :make_stokes_map, :solve_stokes_via_solve!, :solve_stokes_nodewise_via_solve!, :solve_stokes_periodic_channel_body_force,
    # Maillage
    :plaque, :generate_transfinite_plate_with_inclusions, :cube, :build_reference_tetrahedron, :generate_irregular_quad_patch_mesh,
    # Tracés
    :plot_champ_scalaire, :plot_structure_with_centroids,
])

@testset "API publique figée" begin
    exported = Set(n for n in names(HomoLib) if n !== :HomoLib)
    @test isempty(setdiff(exported, EXPECTED_EXPORTS))   # exports non prévus
    @test isempty(setdiff(EXPECTED_EXPORTS, exported))   # exports manquants
    @test all(n -> isdefined(HomoLib, n), EXPECTED_EXPORTS)
end
