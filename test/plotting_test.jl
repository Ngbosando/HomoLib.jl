using HomoLib, Test
using CairoMakie

# Les fonctions de tracé sont définies dans l'extension HomoLibMakieExt,
# chargée par `using CairoMakie`.
@testset "Tracés (extension HomoLibMakieExt)" begin
    @test Base.get_extension(HomoLib, :HomoLibMakieExt) !== nothing

    nodes = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0; 2.0 0.0; 2.0 1.0]
    tri   = [1 2 3; 1 3 4; 2 5 6]
    quad  = [1 2 3 4; 2 5 6 3]

    @test plot_champ_scalaire(nodes, tri,  collect(1.0:6.0), :Tri3)  isa Figure
    @test plot_champ_scalaire(nodes, quad, collect(1.0:6.0), :Quad4) isa Figure
    @test HomoLib.plot_skelleton(nodes, tri,  [1, 1, 2], :Tri3)  isa Figure
    @test HomoLib.plot_skelleton(nodes, quad, [1, 2],    :Quad4) isa Figure
    @test plot_structure_with_centroids(nodes, tri, [1, 1, 2]) isa Figure

    master, slave = HomoLib.build_periodic_node_pairs(nodes)
    @test HomoLib.visualize_periodic_pairs(nodes, master, slave) isa Figure

    ext = Base.get_extension(HomoLib, :HomoLibMakieExt)
    @test ext.most_frequent_phase([2, 1, 2, 2, 1]) == 2
end
