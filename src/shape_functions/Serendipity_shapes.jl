# Quadratic serendipity elements. Node order: Gmsh 16 / 17 / 18.
# Existing tensor-product Hex8/Hex27 orderings are intentionally preserved.

const _QUAD8_SIGNS = ((-1,-1),(1,-1),(1,1),(-1,1))
const _HEX20_REFERENCE_NODES = (
    (-1,-1,-1),(1,-1,-1),(1,1,-1),(-1,1,-1),
    (-1,-1,1),(1,-1,1),(1,1,1),(-1,1,1),
    (0,-1,-1),(-1,0,-1),(-1,-1,0),(1,0,-1),
    (1,-1,0),(0,1,-1),(1,1,0),(-1,1,0),
    (0,-1,1),(-1,0,1),(1,0,1),(0,1,1),
)

# Keep stack-friendly storage for ordinary FE scalars and support boxed scalars
# (e.g. BigFloat) without mutable StaticArrays, which require isbits elements.
@inline _serendipity_work(::Val{N}, ::Type{T}) where {N,T} =
    isbitstype(T) ? MVector{N,T}(undef) : Vector{T}(undef,N)

function shape_functions(::Quad8, x::T, y::T) where {T<:Real}
    N=_serendipity_work(Val(8),T); Nx=_serendipity_work(Val(8),T); Ny=_serendipity_work(Val(8),T)
    for (i,(sx,sy)) in enumerate(_QUAD8_SIGNS)
        a=1+sx*x; b=1+sy*y; d=sx*x+sy*y-1
        N[i]=a*b*d/4
        Nx[i]=sx*b*(d+a)/4
        Ny[i]=sy*a*(d+b)/4
    end
    N[5]=(1-x*x)*(1-y)/2; Nx[5]=-x*(1-y); Ny[5]=-(1-x*x)/2
    N[6]=(1+x)*(1-y*y)/2; Nx[6]=(1-y*y)/2; Ny[6]=-(1+x)*y
    N[7]=(1-x*x)*(1+y)/2; Nx[7]=-x*(1+y); Ny[7]=(1-x*x)/2
    N[8]=(1-x)*(1-y*y)/2; Nx[8]=-(1-y*y)/2; Ny[8]=-(1-x)*y
    return SVector{8,T}(N),SVector{8,T}(Nx),SVector{8,T}(Ny),zero(SVector{8,T})
end

function shape_functions(::Hex20, x::T, y::T, z::T) where {T<:Real}
    N=_serendipity_work(Val(20),T); Nx=_serendipity_work(Val(20),T)
    Ny=_serendipity_work(Val(20),T); Nz=_serendipity_work(Val(20),T)
    for i in 1:8
        sx,sy,sz=_HEX20_REFERENCE_NODES[i]
        a=1+sx*x; b=1+sy*y; c=1+sz*z; d=sx*x+sy*y+sz*z-2
        N[i]=a*b*c*d/8
        Nx[i]=sx*b*c*(d+a)/8
        Ny[i]=sy*a*c*(d+b)/8
        Nz[i]=sz*a*b*(d+c)/8
    end
    q=SVector(x,y,z)
    for i in 9:20
        signs=_HEX20_REFERENCE_NODES[i]
        axis=findfirst(iszero,signs)
        p=one(T)
        for k in 1:3
            k==axis || (p*=1+signs[k]*q[k])
        end
        N[i]=(1-q[axis]^2)*p/4
        for k in 1:3
            derivative = if k==axis
                -q[k]*p/2
            else
                other=6-axis-k
                signs[k]*(1-q[axis]^2)*(1+signs[other]*q[other])/4
            end
            k==1 ? (Nx[i]=derivative) : k==2 ? (Ny[i]=derivative) : (Nz[i]=derivative)
        end
    end
    return SVector{20,T}(N),SVector{20,T}(Nx),SVector{20,T}(Ny),SVector{20,T}(Nz)
end

function shape_functions(::Pri15, xi::T, eta::T, z::T) where {T<:Real}
    L=SVector(one(T)-xi-eta,xi,eta)
    dx=SVector(-one(T),one(T),zero(T)); dy=SVector(-one(T),zero(T),one(T))
    N=_serendipity_work(Val(15),T); Nx=_serendipity_work(Val(15),T)
    Ny=_serendipity_work(Val(15),T); Nz=_serendipity_work(Val(15),T)
    for i in 1:3
        a=L[i]
        N[i]=a*(1-z)*(2a-2-z)/2; N[i+3]=a*(1+z)*(2a-2+z)/2
        Nx[i]=(1-z)*(4a-2-z)*dx[i]/2; Ny[i]=(1-z)*(4a-2-z)*dy[i]/2
        Nz[i]=a*(1-2a+2z)/2
        Nx[i+3]=(1+z)*(4a-2+z)*dx[i]/2; Ny[i+3]=(1+z)*(4a-2+z)*dy[i]/2
        Nz[i+3]=a*(2a-1+2z)/2
    end
    for (a,b,bot,top) in ((1,2,7,13),(1,3,8,14),(2,3,10,15))
        p=2L[a]*L[b]; px=2(dx[a]*L[b]+L[a]*dx[b]); py=2(dy[a]*L[b]+L[a]*dy[b])
        N[bot]=p*(1-z); N[top]=p*(1+z)
        Nx[bot]=px*(1-z); Nx[top]=px*(1+z)
        Ny[bot]=py*(1-z); Ny[top]=py*(1+z)
        Nz[bot]=-p; Nz[top]=p
    end
    for (a,j) in ((1,9),(2,11),(3,12))
        N[j]=L[a]*(1-z*z); Nx[j]=dx[a]*(1-z*z)
        Ny[j]=dy[a]*(1-z*z); Nz[j]=-2z*L[a]
    end
    return SVector{15,T}(N),SVector{15,T}(Nx),SVector{15,T}(Ny),SVector{15,T}(Nz)
end
