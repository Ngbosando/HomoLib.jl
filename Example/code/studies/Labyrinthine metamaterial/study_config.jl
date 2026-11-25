"""
    solid_config(; mesh_file, cache_dir, result_dir, loss_factor=0.1, frequencies=20:5:2000, ...)

Paramètres explicites d'un cas solide. Aucun accès à ENV ni création de fichier.
Changer `result_dir` pour comparer plusieurs cas sans écraser leurs sorties.
Changer aussi `cache_dir` si le maillage, E, ν, ρ ou les contraintes changent.
"""
function solid_config(;
    study_dir = @__DIR__,
    mesh_file = joinpath(study_dir, "results", "h2.0_p4.0_nf180", "quarter_tet10.msh"),
    cache_dir = raw"D:\Logiciels\labyrinth_gbms_work\refinement\solid_469737",
    result_dir = raw"D:\Logiciels\labyrinth_gbms_work\refinement\guided_469737",
    E = 1.49e9,
    nu = 0.42,
    density = 1210.0,
    loss_factor = 0.1,
    shift_hz = 1000.0,
    frequencies = 20.0:5.0:2000.0,
    min_nodes = 120000,
    max_nodes = 1000000,
    max_basis = 128,
    save_basis = false,
    convergence_db = 0.01,
    stable_checks = 2,
    inverse_tolerance = 1e-10,
    inverse_maxiter = 10,
    factor_budget = 3.0e9,
    assembly_chunk = 1500,
    projection_block = 8,
    blas_threads = 2,
    plate_boundary = "Ux=Uz=0 on both external plate faces; Uy free",
)
    all(isfinite, (E, nu, density, loss_factor, shift_hz)) ||
        throw(ArgumentError("Material parameters must be finite"))
    E > 0 && -1 < nu < 0.5 && density > 0 || throw(ArgumentError("Invalid elastic material"))
    loss_factor >= 0 && shift_hz > 0 || throw(ArgumentError("Invalid loss factor or shift"))
    !isempty(frequencies) && all(x -> isfinite(x) && x > 0, frequencies) ||
        throw(ArgumentError("Frequencies must be positive"))
    max_basis >= 2 && assembly_chunk > 0 && projection_block > 0 ||
        throw(ArgumentError("Invalid block/basis sizes"))
    convergence_db > 0 && stable_checks > 0 && inverse_tolerance > 0 && inverse_maxiter >= 0 ||
        throw(ArgumentError("Invalid convergence controls"))
    factor_budget > 0 && blas_threads > 0 && 0 <= min_nodes <= max_nodes ||
        throw(ArgumentError("Invalid memory/thread/node controls"))
    plate_boundary == "Ux=Uz=0 on both external plate faces; Uy free" ||
        throw(ArgumentError("This assembly supports guided plates only"))
    return (;
        mesh_file = String(mesh_file),
        cache_dir = String(cache_dir),
        result_dir = String(result_dir),
        E = Float64(E),
        nu = Float64(nu),
        density = Float64(density),
        loss_factor = Float64(loss_factor),
        shift_hz = Float64(shift_hz),
        frequencies,
        min_nodes,
        max_nodes,
        max_basis,
        save_basis,
        convergence_db,
        stable_checks,
        inverse_tolerance,
        inverse_maxiter,
        factor_budget,
        assembly_chunk,
        projection_block,
        blas_threads,
        plate_boundary,
    )
end

"""Adaptateur des anciens lanceurs PowerShell ; ENV est lu seulement à l'entrée."""
function solid_config_from_env()
    d = solid_config()
    solid_config(;
        mesh_file = get(ENV, "LAB_RESPONSE_MESH", d.mesh_file),
        cache_dir = get(ENV, "LAB_RESPONSE_CACHE", d.cache_dir),
        result_dir = get(ENV, "LAB_RESPONSE_OUT", d.result_dir),
        min_nodes = parse(Int, get(ENV, "LAB_RESPONSE_MIN_NODES", string(d.min_nodes))),
        max_nodes = parse(Int, get(ENV, "LAB_RESPONSE_MAX_NODES", string(d.max_nodes))),
        max_basis = parse(Int, get(ENV, "LAB_SOLID_MAX_BASIS", string(d.max_basis))),
        save_basis = get(ENV, "LAB_SAVE_BASIS", "0") == "1",
        factor_budget = parse(Float64, get(ENV, "LAB_MAX_FACTOR_BYTES", string(d.factor_budget))),
        plate_boundary = get(ENV, "LAB_PLATE_BC", d.plate_boundary),
    )
end

"""Paramètres du couplage acoustique ; indépendants de la session et de ENV."""
function air_config(;
    solid_mesh = raw"D:\Logiciels\labyrinth_gbms_work\refinement\mesh_h2_plate2p8\quarter_tet10.msh",
    solid_result = raw"D:\Logiciels\labyrinth_gbms_work\refinement\guided_plate_refined",
    cache_root = raw"D:\Logiciels\labyrinth_gbms_work\refinement\fsi_480318_originalair",
    result_root = cache_root,
    solid_nodes = 480318,
    rho_air = 1.2043,
    c_air = 343.2,
    loss_factor = 0.1,
    frequencies = 20.0:5.0:2000.0,
    max_blocks = 12,
    convergence_db = 0.2,
    stable_checks = 2,
    projection_block = 12,
    blas_threads = 2,
)
    all(isfinite, (rho_air, c_air, loss_factor)) ||
        throw(ArgumentError("Acoustic parameters must be finite"))
    rho_air > 0 && c_air > 0 && loss_factor >= 0 ||
        throw(ArgumentError("Invalid acoustic parameters"))
    !isempty(frequencies) && all(x -> isfinite(x) && x > 0, frequencies) ||
        throw(ArgumentError("Frequencies must be positive"))
    convergence_db > 0 &&
        stable_checks > 0 &&
        max_blocks > 0 &&
        projection_block > 0 &&
        blas_threads > 0 || throw(ArgumentError("Invalid acoustic convergence/block controls"))
    return (;
        solid_mesh = String(solid_mesh),
        solid_result = String(solid_result),
        cache_root = String(cache_root),
        result_root = String(result_root),
        solid_nodes,
        rho_air = Float64(rho_air),
        c_air = Float64(c_air),
        loss_factor = Float64(loss_factor),
        frequencies,
        max_blocks,
        convergence_db,
        stable_checks,
        projection_block,
        blas_threads,
    )
end

function air_config_from_env()
    d = air_config()
    air_config(;
        solid_mesh = get(ENV, "LAB_RESPONSE_MESH", d.solid_mesh),
        solid_result = get(ENV, "LAB_RESPONSE_OUT", d.solid_result),
        cache_root = get(ENV, "LAB_AIR_CACHE_ROOT", d.cache_root),
        result_root = get(ENV, "LAB_AIR_RESULT_ROOT", d.result_root),
        solid_nodes = parse(Int, get(ENV, "LAB_SOLID_NODES", string(d.solid_nodes))),
        max_blocks = parse(Int, get(ENV, "LAB_AIR_MAX_BLOCKS", string(d.max_blocks))),
    )
end
