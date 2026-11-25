using HomoLib, Test, LinearAlgebra, SparseArrays, StaticArrays, Serialization

function acoustic_test_mesh(kind;J=[.7 .2 .1; .1 .9 .15; .03 -.08 .6],origin=[.13,-.21,.37])
    ref=acoustic_reference(kind)
    xyz=[(J*ref.nodes[a]+origin)[d] for a in eachindex(ref.nodes),d in 1:3]
    return reshape(collect(1:length(ref.nodes)),1,:),xyz
end

@testset "Acoustic volume physics and compact precomputation" begin
    for kind in (:Tet4,:Tet10,:Pri6,:Pri15,:Pri18)
        c,x=acoustic_test_mesh(kind)
        data=precompute_acoustic_volume(kind,c,x)
        @test all(data.affine)
        a=assemble_acoustic(data)
        @test a.H0===a.H && a.M0===a.M
        @test norm(a.H*ones(size(x,1)))<1e-12
        @test issymmetric(a.H) && issymmetric(a.M)
        @test isposdef(Symmetric(Matrix(a.M)))
        @test sum(a.M)≈a.volume rtol=1e-12
        # Independent constant-gradient energy, including a skew Jacobian.
        pressure=x*[1.,2.,-1.]
        @test dot(pressure,a.H*pressure)≈6a.volume rtol=1e-11
        general=assemble_acoustic(precompute_acoustic_volume(kind,c,x;geometry=:quadrature))
        @test a.H≈general.H rtol=1e-12
        @test a.M≈general.M rtol=1e-12
        work=AcousticVolumeWorkspace(data)
        result=@inferred acoustic_element_matrices!(work,data,1)
        @test result[1]≈a.volume
        io=IOBuffer();serialize(io,data);seekstart(io)
        @test assemble_acoustic(deserialize(io)).H≈a.H
    end
    c,x=acoustic_test_mesh(:Tet10);x[5,2]+=.014
    data=precompute_acoustic_volume(:Tet10,c,x)
    @test !any(data.affine)
    @test assemble_acoustic(data).H≈assemble_acoustic(precompute_acoustic_volume(:Tet10,c,x;geometry=:quadrature)).H
    @test_throws ArgumentError precompute_acoustic_volume(:Tet10,c,x;geometry=:unknown)
    @test_throws ArgumentError precompute_acoustic_volume(:Tet10,fill(1,1,10),x)
    c,x=acoustic_test_mesh(:Tet4;J=diagm([-1.,1.,1.]))
    @test_throws ArgumentError precompute_acoustic_volume(:Tet4,c,x)
end

@testset "Hybrid global assembly and acoustic stretching" begin
    cp,xp=acoustic_test_mesh(:Pri15)
    ct,xt=acoustic_test_mesh(:Tet10;origin=[2.,3.,4.])
    x=vcat(xp,xt);ct .+=size(xp,1)
    blocks=(precompute_acoustic_volume(:Pri15,cp,x),precompute_acoustic_volume(:Tet10,ct,x))
    a=assemble_acoustic(blocks;chunk_size=1)
    @test a.H≈assemble_acoustic(blocks;chunk_size=100).H
    @test sum(a.M)≈a.volume
    @test norm(a.H*ones(size(x,1)))<1e-12
    @test dot(x*[1.,2.,-1.],a.H*(x*[1.,2.,-1.]))≈6a.volume rtol=1e-11
    stretch=SVector(1-.2im,1-.1im,1-.3im)
    pm=assemble_acoustic(blocks;stretching=p->stretch)
    @test pm.M≈prod(stretch)*a.M rtol=1e-12
    @test pm.H≈transpose(pm.H)
    @test pm.H0≈a.H rtol=1e-12
    p=x*[1.,2.,-1.]
    expected=a.volume*sum((prod(stretch)./(stretch.*stretch)).*[1.,4.,1.])
    @test sum(p.*(pm.H*p))≈expected rtol=1e-11
    @test_throws ArgumentError assemble_acoustic(blocks;chunk_size=0)
end

@testset "Surface pressure, FSI work, Robin and node maps" begin
    for kind in (:Tri6,:Quad8)
        ref=acoustic_reference(kind)
        x=[(SMatrix{3,2}(2.,0.,0.,0.,3.,0.)*ref.nodes[i])[d] for i in eachindex(ref.nodes),d in 1:3]
        n=size(x,1);faces=reshape(collect(1:n),1,n)
        data=precompute_acoustic_surface(kind,faces,x)
        @test all(data.affine)
        expected=kind==:Tri6 ? 3. : 24.
        a=assemble_acoustic_boundary(data)
        @test sum(a.R)≈expected
        @test a.flux≈[0.,0.,expected]
        @test issymmetric(a.R)
        perm=reverse(collect(1:n));solver=x[perm,:]
        smap=match_mesh_nodes(x,solver);pmap=collect(1:n)
        fsi=assemble_fsi(data;solid_node_map=smap,pressure_node_map=pmap,solid_dof_map=collect(1:3n))
        u=vec(transpose([0. 0. 5.].+zero(solver)))
        force=fsi.B*ones(n)
        @test sum(force[3:3:end])≈expected
        @test norm(force[1:3:end])+norm(force[2:3:end])<1e-13
        @test dot(u,force)≈5expected
        @test dot(u,fsi.B*ones(n))≈dot(ones(n),transpose(fsi.B)*u)
        # Constrained transverse components are omitted, never reassigned.
        dmap=zeros(Int,3n);dmap[3:3:end]=1:n
        reduced=assemble_fsi(data;solid_node_map=smap,pressure_node_map=pmap,solid_dof_map=dmap)
        @test reduced.B≈fsi.B[3:3:end,:]
        general=precompute_acoustic_surface(kind,faces,x;geometry=:quadrature)
        @test assemble_acoustic_boundary(general).R≈a.R rtol=1e-12
        @test assemble_fsi(general;solid_node_map=smap,pressure_node_map=pmap,solid_dof_map=dmap).B≈reduced.B rtol=1e-12
        w=AcousticSurfaceWorkspace(data)
        @test (@inferred acoustic_face_integral!(w,data,1))[1]≈expected
    end
    x=[0. 0. 0.;1. 0. 0.;0. 1. 0.];p=[3,1,2]
    @test match_mesh_nodes(x,x[p,:])==invperm(p)
    @test match_mesh_nodes(x,x[p,:].+1e-11;tolerance=1e-9)==invperm(p)
    @test_throws ArgumentError match_mesh_nodes(x,zeros(3,3))
    @test_throws ArgumentError match_mesh_nodes(x,ones(3,3))
    @test_throws DimensionMismatch match_mesh_nodes(x,zeros(2,3))
end
