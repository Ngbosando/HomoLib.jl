using Serialization, Dates

# Petits utilitaires partagés. L'ancien solveur GBMS complet était chargé
# uniquement pour ces deux fonctions : il n'est plus nécessaire à cette étude.
note(s) = (println("[$(Dates.format(now(),"HH:MM:SS"))] $s"); flush(stdout))
function checkpoint(path, x)
    mkpath(dirname(path))
    serialize(path * ".tmp", x)
    mv(path * ".tmp", path; force = true)
end

"""
    with_gmsh(f, api)

Posséder une session Gmsh pendant `f()`, puis la finaliser même si f échoue.
L'unique try/finally reste hors des noyaux numériques. Une session déjà
ouverte est refusée pour ne pas fermer celle d'un utilisateur du REPL.
"""
function with_gmsh(f::F, api) where {F}
    api.isInitialized() == 0 || throw(ArgumentError("A Gmsh session is already active"))
    api.initialize()
    try
        return f()
    finally
        api.finalize()
    end
end

"""Volume signé d'un tétraèdre, sans matrice temporaire ni appel à det."""
@inline function tetrahedron_volume(x, a, b, c, d)
    ax = x[b, 1] - x[a, 1]
    ay = x[b, 2] - x[a, 2]
    az = x[b, 3] - x[a, 3]
    bx = x[c, 1] - x[a, 1]
    by = x[c, 2] - x[a, 2]
    bz = x[c, 3] - x[a, 3]
    cx = x[d, 1] - x[a, 1]
    cy = x[d, 2] - x[a, 2]
    cz = x[d, 3] - x[a, 3]
    (ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)) / 6
end

"""Projection par blocs. Arguments explicites : aucune capture de V réassigné."""
function project_operator(A, V; block = 12)
    k = size(V, 2)
    R = zeros(promote_type(eltype(A), eltype(V)), k, k)
    for first = 1:block:k
        cols = first:min(first + block - 1, k)
        R[:, cols] = V' * (A * view(V, :, cols))
    end
    return R
end
