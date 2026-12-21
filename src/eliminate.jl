using Random: MersenneTwister
"""
     q = eliminate(p, ids; method=:auto)
Eliminate variables given by `ids` for the Polyhedron `p` (i.e., project `p` onto the
remaining variables). The `method` is either
* `:walk` - traverse the facets of the projection. Scales with the size of the result.
  Falls back to `:fm` if the projection is unbounded.
* `:fm` - Fourier-Motzkin elimination with LP-based redundancy removal
* `:auto` - select between the above based on the dimensions
"""
function eliminate(p::Polyhedron,ids::Vector{<:Integer};tol_weak= 0,method=:auto)
    return Polyhedron(eliminate(p.A,p.b,ids;tol_weak,method)...)
end

function eliminate(A::Matrix{<:Real},b::Vector{<:Real},ids::Vector{<:Integer};tol_weak=0,tol_zero=1e-11,method=:auto)
    length(ids) == 0 && return A,b

    # Work on normalized copies (the inputs are not modified)
    A,b = Matrix{Float64}(A), Vector{Float64}(b)
    normalize!(A,b)
    A,b = minrep(A,b) # Start with redundancy removal

    remaining = sort(unique(ids))
    nout = size(A,1)-length(remaining)
    isempty(b) && return zeros(nout,0),zeros(0)

    if method == :walk || (method == :auto && tol_weak == 0 && nout > 0 && _prefer_walk(nout,length(remaining)))
        q = _project_bounded(A,b,remaining)
        isnothing(q) || return q
    end
    return _fourier_motzkin(A,b,remaining;tol_weak,tol_zero)
end

# Fourier-Motzkin is faster when few variables are eliminated, but scales poorly since all
# intermediate projections are formed (crossover determined from benchmarks)
_prefer_walk(nout,nelim) = nelim > 2 || (nelim == 2 && nout <= 2)

function _fourier_motzkin(A,b,remaining;tol_weak=0,tol_zero=1e-11)
    remaining = copy(remaining)
    nout = size(A,1)-length(remaining)
    # The pruning in _combine requires a full-dimensional polyhedron. If it is not, the
    # combinations are determined from a relaxed right-hand side br.
    flat = _interior_point(A,b)[2] <= 1e-9
    br = flat ? b + 1e-5*(1 .+ rand(MersenneTwister(1),length(b))) : b

    A0 = A # Normals of the original constraints
    # Column i of H is a bitset with the original constraints that generate constraint i
    H = zeros(UInt64,cld(length(b),64),length(b))
    for i in 1:length(b) H[(i-1)>>6+1,i] = one(UInt64)<<((i-1)&63) end

    level = 0
    while !isempty(remaining)
        level += 1
        # Eliminate the variable that yields the fewest combinations
        k = _select_variable(A,remaining,tol_zero)
        id = remaining[k]
        deleteat!(remaining,k)
        remaining[k:end] .-= 1 # Row id is removed from A below

        n = size(A,1)
        Anew,b,br,Hnew = _combine(A,b,br,H,A0,id,level,tol_zero)
        isempty(b) && return zeros(nout,0),zeros(0)
        A,br,nonred_ids = minrep(reshape(Anew,n-1,:),br;tol_weak,return_ids=true)
        isempty(br) && return zeros(nout,0),zeros(0)
        b = b[nonred_ids]
        H = reshape(Hnew,size(H,1),:)[:,nonred_ids]
    end
    return flat ? minrep(A,b;tol_weak) : (A,b)
end

# Select the variable for which elimination gives the fewest constraints (before pruning)
function _select_variable(A,ids,tol)
    kbest,best = 1,typemax(Int)
    for (k,id) in enumerate(ids)
        np = count(>(tol),view(A,id,:))
        nn = count(<(-tol),view(A,id,:))
        np*nn-np-nn < best && ((kbest,best) = (k,np*nn-np-nn))
    end
    return kbest
end

# Eliminate variable id by combining constraints with opposite signs (matrices are returned
# as vectors, stored columnwise).
#
# Some redundant combinations are discarded: After eliminating k variables,
# a facet of the projection is the image of a face with codimension at most k+1. All
# original constraints that generate the facet are active on that face, so their normals
# have rank ≤ k+1. (Chernikov's rule instead bounds the *number* of constraints, which is
# the same in general position, but is invalid together with LP-based redundancy removal
# for degenerate polyhedra.)
function _combine(A::Matrix{Float64},b::Vector{Float64},br::Vector{Float64},H::Matrix{UInt64},A0::Matrix{Float64},
        id::Int,level::Int,tol_zero)
    rows = deleteat!(collect(1:size(A,1)),id)
    a_id = A[id,:]
    I0 = findall(a->abs(a) <= tol_zero, a_id)
    Ip = findall(>(tol_zero), a_id)
    In = findall(<(-tol_zero), a_id)

    Ar = A[rows,:]
    Anew,bnew,brnew,Hnew = vec(Ar[:,I0]),b[I0],br[I0],vec(H[:,I0])
    a = zeros(length(rows))
    U = zeros(2,size(A0,2))
    rng = MersenneTwister(1)
    for jp in Ip
        can_prune = _project_normals!(U,A0,H,jp,level,rng)
        αp = a_id[jp]
        for jn in In
            can_prune && _not_parallel(U,H,jn) && continue
            αn = -a_id[jn]
            @inbounds @simd for i in eachindex(a)
                a[i] = αp*Ar[i,jn]+αn*Ar[i,jp]
            end
            nrm = norm(a)
            nrm > 1e-12 || continue
            a ./= nrm
            append!(Anew,a)
            push!(bnew,(αp*b[jn]+αn*b[jp])/nrm)
            push!(brnew,(αp*br[jn]+αn*br[jp])/nrm)
            for w in 1:size(H,1) push!(Hnew,H[w,jp]|H[w,jn]) end
        end
    end
    return Anew,bnew,brnew,Hnew
end

# Project the normals A0 onto two random directions that are orthogonal to the normals in
# column j of H. If two projected normals are not parallel, adding both of them
# increases the rank by at least 2. Returns false if this can't be used for pruning.
function _project_normals!(U,A0,H,j,level,rng)
    n = size(A0,1)
    Q = zeros(n,min(n,level)+2)
    rk = 0
    for c in 1:size(A0,2)
        H[(c-1)>>6+1,j] & (one(UInt64)<<((c-1)&63)) == 0 && continue
        rk == level && break # Rank can't be higher than this
        @inbounds for i in 1:n Q[i,rk+1] = A0[i,c] end
        _orthogonalize!(Q,rk+1) > 1e-7 && (rk += 1)
    end
    # Two additional ranks only exceed the bound (level+1) if the rank here is level
    (rk == level && n >= rk+2) || return false
    for k in 1:2
        @inbounds for i in 1:n Q[i,rk+k] = randn(rng) end
        _orthogonalize!(Q,rk+k) > 1e-7 || return false
    end
    @inbounds for c in 1:size(A0,2)
        u1,u2 = 0.0,0.0
        @simd for i in 1:n
            u1 += Q[i,rk+1]*A0[i,c]
            u2 += Q[i,rk+2]*A0[i,c]
        end
        U[1,c],U[2,c] = u1,u2
    end
    return true
end

# Orthogonalize column k of Q against the previous ones (twice, for numerical stability)
function _orthogonalize!(Q,k)
    n = size(Q,1)
    nrm = 0.0
    @inbounds for pass in 1:2, j in 1:k-1
        c = 0.0
        @simd for i in 1:n c += Q[i,j]*Q[i,k] end
        @simd for i in 1:n Q[i,k] -= c*Q[i,j] end
    end
    @inbounds for i in 1:n nrm += Q[i,k]^2 end
    nrm = sqrt(nrm)
    @inbounds for i in 1:n Q[i,k] /= nrm end
    return nrm
end

# True if two of the projected normals in column j of H are not parallel
function _not_parallel(U,H,j;tol=1e-8)
    u1,u2 = 0.0,0.0
    @inbounds for w in 1:size(H,1)
        h = H[w,j]
        while h != 0
            c = (w-1)*64+trailing_zeros(h)+1
            h &= h-1
            v1,v2 = U[1,c],U[2,c]
            abs(u1*v2-u2*v1) > tol && return true
            v1^2+v2^2 > u1^2+u2^2 && ((u1,u2) = (v1,v2))
        end
    end
    return false
end
