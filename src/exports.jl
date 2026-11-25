# API publique de HomoLib.
# Les autres fonctions restent accessibles avec `HomoLib.nom` ou `using HomoLib: nom`.
# Toute modification de cette liste doit aussi être reportée dans test/public_api_test.jl.

# Types d'éléments
export Quad8,
       Hex20,
       Pri15

# Matériaux
export ElasticMaterial,
       ThermalMaterial,
       PiezoelectricMaterial,
       PoroelasticMaterial,
       StokesMaterial,
       BeamMaterial3D,
       C_iso,
       k_iso,
       get_nstr

# Géométrie et intégration
export precompute_geometric_data,
       shape_functions,
       integration_rule,
       compute_shape_function_data,
       compute_element_jacobian_data

# Assemblage
export assemble_KMF,
       assemble_degenerate_KMF,
       normalize_degenerate_connectivity,
       normalize_degenerate_mesh,
       expand_degenerate_connectivity

# Conditions limites et résolution
export DirichletBC,
       PeriodicBC,
       DirichletHomogenizationBC,
       PeriodicHomogenizationBC,
       StokesDirichletBC,
       StokesPeriodicHomogenizationBC,
       solve!

# Homogénéisation
export compute_effective_property,
       recover_field_values,
       theorical_bound

# Acoustique et interaction fluide-structure
export AcousticVolumeWorkspace,
       AcousticSurfaceWorkspace,
       precompute_acoustic_volume,
       precompute_acoustic_surface,
       acoustic_element_matrices!,
       acoustic_face_integral!,
       assemble_acoustic,
       assemble_acoustic_boundary,
       assemble_fsi,
       match_mesh_nodes,
       acoustic_reference

# Stokes
export StokesMap,
       make_stokes_map,
       solve_stokes_via_solve!,
       solve_stokes_nodewise_via_solve!,
       solve_stokes_periodic_channel_body_force

# Maillage
export plaque,
       generate_transfinite_plate_with_inclusions,
       cube,
       build_reference_tetrahedron,
       generate_irregular_quad_patch_mesh

# Tracés
export plot_champ_scalaire,
       plot_structure_with_centroids
