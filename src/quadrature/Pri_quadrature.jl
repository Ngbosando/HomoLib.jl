
# =============================================
# prism integration rule
# =============================================

function int_rule(element::PrismaticElement, order::Int)
    tri_points, tri_weights = integration_rule(:Tri3, order,Val(2))
    
    z, wz = gausslegendre(order)   
    
   n = length(tri_points) * length(z)
    points  = Vector{NTuple{3,Float64}}(undef, n)
    weights = Vector{Float64}(undef, n)
    idx = 1
    for (p_idx, (xi, eta)) in enumerate(tri_points)
        w_tri = tri_weights[p_idx]
        for (zeta, w_z) in zip(z, wz)
            points[idx] = (xi, eta, zeta)
            weights[idx] = w_tri * w_z
            idx += 1
        end
    end
    
    
    return points, weights
end




# Accurate native Pri15 rule. Preserve the existing rules for Pri6/Pri18.
function int_rule(::Pri15, order::Int)
    order>0 || throw(ArgumentError("Quadrature order must be positive"))
    z,wz=gausslegendre(order)
    if order==5
        # Degree-five symmetric triangle rule, without rounded table weights.
        r=sqrt(15.0)
        a,b=(6+r)/21,(9-2r)/21
        c,d=(6-r)/21,(9+2r)/21
        tri=((1/3,1/3),(a,a),(b,a),(a,b),(c,c),(d,c),(c,d))
        wt=(9/40,(155+r)/1200,(155+r)/1200,(155+r)/1200,
            (155-r)/1200,(155-r)/1200,(155-r)/1200)
        points=NTuple{3,Float64}[]; weights=Float64[]
        for (i,(x,y)) in enumerate(tri), k in eachindex(z)
            push!(points,(x,y,z[k])); push!(weights,wt[i]*wz[k]/2)
        end
        return points,weights
    end
    # Duffy map: exact for triangle polynomials of total degree <= order.
    n=cld(order+2,2)
    u,wu=gausslegendre(n)
    points=Vector{NTuple{3,Float64}}(undef,n*n*order)
    weights=Vector{Float64}(undef,length(points))
    index=0
    for i in eachindex(u), j in eachindex(u), k in eachindex(z)
        x=(u[i]+1)/2; y=(1-x)*(u[j]+1)/2
        index+=1
        points[index]=(x,y,z[k])
        weights[index]=wu[i]*wu[j]*wz[k]*(1-x)/4
    end
    return points,weights
end
