using Test, LinearAlgebra, SparseArrays, StaticArrays, ForwardDiff
using HomoLib
using Gmsh: gmsh

@testset "Degenerated element support" begin
    refs=Dict{Symbol,Matrix{Float64}}()
    gmsh.initialize()
    try
        gmsh.option.setNumber("General.Verbosity",0)
        gmsh.model.add("degenerate_element_tests")
        for (element,code) in ((:Quad8,16),(:Hex20,17),(:Pri15,18),(:Pyr5,7),(:Tri6,9),(:Pri6,6))
            _,dim,_,nn,raw,_=gmsh.model.mesh.getElementProperties(code)
            xyz=permutedims(reshape(raw,dim,:))
            refs[element]=xyz
            @testset "Native $element" begin
                at_nodes=[shape_functions(element,Tuple(xyz[i,:])...)[1][j] for i in 1:nn,j in 1:nn]
                @test at_nodes ≈ Matrix{Float64}(I,nn,nn) atol=2e-14
                samples=dim==2 ? [[0.2,-0.3],[-0.6,0.5]] :
                    element==:Pyr5 ? [[0.1,-0.2,0.3],[0.02,0.01,0.9]] :
                    element in (:Pri6,:Pri15) ? [[0.2,0.3,-0.4],[0.1,0.1,0.7]] : [[0.2,-0.3,0.4],[-0.6,0.5,0.1]]
                for q in samples
                    result=shape_functions(element,q...)
                    @test sum(result[1]) ≈ 1 atol=2e-14
                    @test all(abs(sum(g))<3e-14 for g in result[2:end])
                    ad=ForwardDiff.jacobian(p->shape_functions(element,p...)[1],q)
                    @test hcat(result[2:dim+1]...) ≈ ad atol=3e-14
                    localpoints=dim==2 ? [q[1],q[2],0.0] : q
                    _,values,_=gmsh.model.mesh.getBasisFunctions(code,localpoints,"Lagrange")
                    @test result[1] ≈ values atol=3e-14
                end
            end
        end
    finally
        gmsh.finalize()
    end

    @testset "Concrete native inference and quadrature" begin
        @test @inferred(shape_functions(Pri15(),0.2,0.3,0.1)) isa NTuple{4,SVector{15,Float64}}
        @test @inferred(shape_functions(Hex20(),0.2,0.3,0.1)) isa NTuple{4,SVector{20,Float64}}
        @test @inferred(shape_functions(Quad8(),0.2,0.3)) isa NTuple{4,SVector{8,Float64}}
        @test eltype(first(shape_functions(Pri15(),0.2f0,0.3f0,0.1f0)))==Float32
        @test eltype(first(shape_functions(Hex20(),big"0.2",big"0.3",big"0.1")))==BigFloat
        for degree in 1:7
            points,w=integration_rule(:Pri15,degree,Val(3))
            @test sum(w) ≈ 1 atol=2e-14
            @test all(>(0),w)
            for a in 0:degree, b in 0:degree-a, c in 0:min(2degree-1,4)
                truth=factorial(a)*factorial(b)/factorial(a+b+2)*(isodd(c) ? 0.0 : 2/(c+1))
                value=sum(w[i]*p[1]^a*p[2]^b*p[3]^c for (i,p) in enumerate(points))
                @test value ≈ truth atol=2e-14
            end
        end
        @test_throws ArgumentError integration_rule(:Pri15,0,Val(3))
    end

    @testset "Slot normalization and expansion" begin
        for (parent,target,nn) in ((:Quad4,:Tri3,3),(:Quad8,:Tri6,6),(:Hex8,:Pri6,6),
                (:Hex20,:Pri15,15),(:Hex8,:Tet4,4),(:Hex20,:Tet10,10),(:Hex8,:Pyr5,5))
            direct=collect(1:nn)
            for ordering in (:ansys,:gmsh,:native)
                expanded=expand_degenerate_connectivity(parent,target,direct;ordering)
                normalized=normalize_degenerate_connectivity(parent,expanded;ordering)
                @test normalized.element_type==target
                @test normalized.connectivity==direct
                @test expanded[normalized.source_positions]==direct
                @test length(unique(normalized.connectivity))==nn
            end
        end
        # Exact SOLID186 wedge slots in ANSYS I..B order, independent fixture.
        ansys15=[1,2,3,3,4,5,6,6,7,10,3,8,13,15,6,14,9,11,12,12]
        @test expand_degenerate_connectivity(:Hex20,:Pri15,collect(1:15))==ansys15
        @test normalize_degenerate_connectivity(:Hex20,ansys15).connectivity==collect(1:15)
        @test normalize_degenerate_connectivity(:Hex8,collect(1:8)).connectivity==[1,2,4,3,5,6,8,7]
        @test normalize_degenerate_connectivity(:Hex8,collect(1:8);ordering=:native).connectivity==collect(1:8)
        # Legacy Tet10 lattice order is not the Gmsh ordering.
        tet=normalize_degenerate_connectivity(:Hex20,expand_degenerate_connectivity(:Hex20,:Tet10,collect(1:10)))
        @test tet.connectivity==collect(1:10)
        bad=copy(ansys15);bad[11]=99
        @test_throws ArgumentError normalize_degenerate_connectivity(:Hex20,bad)
        bad=copy(ansys15);bad[9]=1
        @test_throws ArgumentError normalize_degenerate_connectivity(:Hex20,bad)
        bad=copy(ansys15);bad[20]=99
        @test_throws ArgumentError normalize_degenerate_connectivity(:Hex20,bad)
        @test_throws ArgumentError normalize_degenerate_connectivity(:Hex8,[1,2,1,3,4,5,6,7])
        @test_throws ArgumentError normalize_degenerate_connectivity(:Hex20,zeros(Int,20))
        @test_throws ArgumentError normalize_degenerate_connectivity(:Hex8,collect(1:7))
        @test_throws ArgumentError normalize_degenerate_connectivity(:Hex8,collect(1:8);ordering=:unknown)
        @test_throws ArgumentError normalize_degenerate_connectivity(:Hex20,[1,2,3,4,5,5,5,5,6,7,8,9,5,5,5,5,10,11,12,13])
        @test isempty(normalize_degenerate_mesh(:Hex20,zeros(Int,0,20)))
    end

    function reference_assembly(element,xyz;order=5)
        dim=size(xyz,2)
        conn=reshape(collect(1:size(xyz,1)),1,:)
        material=HomoLib.ElasticMaterial(dim;E=2.0,ν=0.0,ρ=3.0)
        geom=precompute_geometric_data(element,order,dim,conn,xyz,material)
        return assemble_KMF(conn,xyz,material,dim,geom;compute_mass=:consistent)
    end

    @testset "Affine patch, mass and rigid modes" begin
        for (element,volume) in ((:Quad8,4.0),(:Hex20,8.0),(:Pri15,1.0),(:Pyr5,4/3))
            xyz=refs[element];dim=size(xyz,2)
            a=reference_assembly(element,xyz)
            translation=zeros(dim*size(xyz,1));translation[1:dim:end].=1
            @test dot(translation,a.M*translation) ≈ 3volume rtol=2e-13
            @test norm(a.K*translation)/(norm(a.K)*norm(translation))<2e-14
            u=zeros(length(translation));u[1:dim:end]=xyz[:,1]
            @test dot(u,a.K*u) ≈ 2volume rtol=2e-13
            u[1:dim:end]=xyz[:,2]
            @test dot(u,a.K*u) ≈ volume rtol=2e-13
            u[1:dim:end]=-xyz[:,2];u[2:dim:end]=xyz[:,1]
            @test norm(a.K*u)/(norm(a.K)*norm(u))<2e-14
            ev=eigvals(Symmetric(Matrix(a.K)))
            @test count(abs.(ev).<maximum(abs,ev)*1e-10)==(dim==3 ? 6 : 3)
        end
    end

    @testset "Mixed blocks and sparse chunk assembly" begin
        # A regular quadratic hex and a disconnected quadratic wedge: no merging
        # of coincident coordinates or global IDs is performed by normalization.
        xyz=vcat(refs[:Hex20],refs[:Pri15].+[4.0 0.0 0.0])
        regular=normalize_degenerate_connectivity(:Hex20,collect(1:20);ordering=:gmsh)
        wedge=expand_degenerate_connectivity(:Hex20,:Pri15,collect(21:35);ordering=:gmsh)
        conn=vcat(permutedims(collect(1:20)),permutedims(wedge))
        blocks=normalize_degenerate_mesh(:Hex20,conn;ordering=:gmsh)
        @test getfield.(blocks,:element_type)==[:Hex20,:Pri15]
        @test getfield.(blocks,:source_rows)==[[1],[2]]
        mat=HomoLib.ElasticMaterial(3;E=2.,ν=0.,ρ=3.)
        mixed=assemble_degenerate_KMF(:Hex20,conn,xyz,mat,3;ordering=:gmsh,chunk_size=1)
        expected=spzeros(105,105);expected_mass=spzeros(105,105)
        for block in blocks
            g=precompute_geometric_data(block.element_type,5,3,block.connectivity,xyz,mat)
            a=assemble_KMF(block.connectivity,xyz,mat,3,g;compute_mass=:consistent)
            expected+=a.K;expected_mass+=a.M
        end
        @test mixed.K ≈ expected rtol=2e-14
        @test mixed.M ≈ expected_mass rtol=2e-14
        @test iszero(mixed.F)
        @test_throws ArgumentError precompute_geometric_data(:Hex20,5,3,conn,xyz,mat)
        @test_throws ArgumentError assemble_degenerate_KMF(:Hex20,conn,xyz,mat,3;chunk_size=0)
        missing=copy(conn);missing[1,1]=36
        @test_throws ArgumentError assemble_degenerate_KMF(:Hex20,missing,xyz,mat,3)
        repeated=vcat(permutedims(wedge),permutedims(wedge),permutedims(wedge))
        repeated_assembly=assemble_degenerate_KMF(:Hex20,repeated,xyz,mat,3;ordering=:gmsh,chunk_size=1)
        one=assemble_degenerate_KMF(:Hex20,permutedims(wedge),xyz,mat,3;ordering=:gmsh)
        @test repeated_assembly.K ≈ 3one.K rtol=2e-14
        @test repeated_assembly.M ≈ 3one.M rtol=2e-14
    end

    @testset "All proper cube rotations of a collapsed quadratic wedge" begin
        xyz=refs[:Pri15]
        base=expand_degenerate_connectivity(:Hex20,:Pri15,collect(1:15))
        cube=HomoLib._HEX20_REFERENCE_NODES[1:8]
        edges=HomoLib._HEX_CORNER_EDGES
        edge_index=Dict(minmax(a,b)=>i for (i,(a,b)) in enumerate(edges))
        truth=reference_assembly(:Pri15,xyz)
        mat=HomoLib.ElasticMaterial(3;E=2.,ν=0.,ρ=3.)
        count_rotations=0
        for perm in ((1,2,3),(1,3,2),(2,1,3),(2,3,1),(3,1,2),(3,2,1)), signs in Iterators.product((-1,1),(-1,1),(-1,1))
            R=zeros(Int,3,3)
            for i in 1:3;R[i,perm[i]]=signs[i];end
            det(R)>0 || continue
            map=[findfirst(==(Tuple(R*collect(p))),cube) for p in cube]
            rotated=vcat(base[map],[base[8+edge_index[minmax(map[a],map[b])]] for (a,b) in edges])
            out=assemble_degenerate_KMF(:Hex20,permutedims(rotated),xyz,mat,3)
            @test only(out.blocks).element_type==:Pri15
            @test out.K ≈ truth.K rtol=3e-13
            @test out.M ≈ truth.M rtol=3e-13
            count_rotations+=1
        end
        @test count_rotations==24
    end
end
