## Vertex enumeration for 2D
function vrep_2d(p::Polyhedron;tol=1e-10)
    return vrep_2d(p.A,p.b;tol)
end

function vrep_2d(A::Matrix{<:Real},b::Vector{<:Real};tol = 1e-10)
    n,m = size(A)
    n != 2 && error("vrep currently supported for two-dimensional polyhedra") 
    vs,valid = _adjacent_intersections(A,b,tol)
    if(!all(valid)) # Can only happen if there are redundant constraints
        A,b = Matrix{Float64}(A),Vector{Float64}(b)
        normalize!(A,b)
        vs,valid = _adjacent_intersections(minrep(A,b)...,tol)
        vs = vs[valid]
    end
    if(isempty(vs)) return vs end;
    c = sum(vs)/length(vs) 
    return sort(vs, by= x->atan(x[2]-c[2],x[1]-c[1]))
end

# Without redundant constraints, all vertices are given by the intersection of constraints
# that are adjacent when the normals are sorted by their angle
function _adjacent_intersections(A,b,tol)
    m = length(b)
    vs,valid = Vector{Float64}[],Bool[]
    order = sortperm([atan(A[2,i],A[1,i]) for i in 1:m])
    for k in 1:m
        i,j = order[k],order[mod1(k+1,m)]
        det = A[1,i]*A[2,j]-A[2,i]*A[1,j]
        # Skip if parallel, or if angle ≥ π (unbounded)
        det > 1e-14*hypot(A[1,i],A[2,i])*hypot(A[1,j],A[2,j]) || continue
        v = [(b[i]*A[2,j]-b[j]*A[2,i])/det,(A[1,i]*b[j]-A[1,j]*b[i])/det]
        push!(vs,v)
        push!(valid,contains(A,b,v;tol))
    end
    return vs,valid
end
