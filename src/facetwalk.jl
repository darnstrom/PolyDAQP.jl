# Projection by traversing the facets of the projection (cf. equality set projection).
#
# The facets of {y : ∃z, Ay'y + Az'z ≤ b} correspond to index sets E with λ > 0 such that
# Az[:,E]*λ = 0. In general position |E| = nz+1, and the facet is the image of the face
# {x : A[:,E]'x = b[E]} of the original polyhedron. Its ridges are hence given by the
# nonredundant constraints on that face, and the facet on the other side of the ridge with
# constraint j is given by exchanging one index in E with j (a ratio test).
#
# The work is proportional to the number of facets of the projection, in contrast to
# Fourier-Motzkin where all intermediate projections need to be formed.
#
# Degenerate problems are handled by perturbing b and the projection direction. Only the
# index sets are taken from the perturbed problem; the constraints are computed from the
# original data, and are therefore always valid.
#
# Returns nothing if the traversal fails.
function _facet_walk(A::Matrix{Float64},b::Vector{Float64},ids::Vector{Int};
        perturb=0.0,max_facets=typemax(Int))
    n,m = size(A)
    ys = setdiff(1:n,ids)
    ny,nz = length(ys),length(ids)
    Ay,Az = A[ys,:],A[ids,:]
    rng = MersenneTwister(1)
    bp,Ap = b,Az
    if perturb > 0
        bp = b + perturb*(1 .+ rand(rng,m))
        Ap = Az + perturb*randn(rng,nz,ny)*Ay
    end
    E,λ = _first_facet(A,bp,Ay,Ap,ys,rng)
    isnothing(E) && return nothing

    facets = [E]
    index = Dict(E=>1)
    multipliers = [λ]
    neighbors = Set{Tuple{Int,Int}}()

    ws = DAQP.setup_c_workspace(ny-1)
    DAQP.settings(ws,Dict(:primal_tol=>1e-11))
    M = zeros(nz+1,nz+1)
    try
        k = 0
        while k < length(facets)
            k += 1
            E,λ = facets[k],multipliers[k]
            # Refine multipliers
            M[1:nz,:] .= view(Ap,:,E)
            M[nz+1,:] .= λ
            Mf = lu!(copy(M);check=false)
            issuccess(Mf) || return nothing
            λ = Mf\[zeros(nz);1.0]
            λ ./= maximum(λ)
            minimum(λ) > (perturb > 0 ? 1e-13 : 1e-7) || return nothing
            multipliers[k] = λ

            ridges = _ridges(ws,A,bp,E,perturb)
            (isnothing(ridges) || length(ridges) < ny) && return nothing
            rhs = zeros(nz+1,length(ridges))
            rhs[1:nz,:] .= .-view(Ap,:,ridges)
            μ = ldiv!(Mf,rhs)
            for (l,j) in enumerate(ridges)
                α,α2,leave = -Inf,-Inf,0
                for i in 1:nz+1
                    r = -μ[i,l]/λ[i]
                    if r > α
                        α,α2,leave = r,α,i
                    elseif r > α2
                        α2 = r
                    end
                end
                perturb == 0 && α-α2 < 1e-7*(1+abs(α)) && return nothing # Degenerate
                Enew = copy(E); Enew[leave] = j
                λnew = α*λ+view(μ,:,l); λnew[leave] = 1.0
                p = sortperm(Enew)
                Enew = Enew[p]
                knew = get(index,Enew,0)
                if knew == 0
                    length(facets) >= max_facets && return nothing
                    push!(facets,Enew)
                    push!(multipliers,λnew[p]/maximum(λnew))
                    knew = length(facets)
                    index[Enew] = knew
                end
                push!(neighbors,(k,knew))
            end
        end
    finally
        DAQP.free_c_workspace(ws)
    end
    # Adjacency should be symmetric
    for (i,j) in neighbors
        (j,i) in neighbors || return nothing
    end
    return _facet_constraints(Ay,Az,b,facets,multipliers,perturb)
end

# Projection of a bounded, normalized, polyhedron. Returns nothing if unsuccessful
function _project_bounded(A,b,ids)
    n = size(A,1)
    ys = setdiff(1:n,ids)
    ub,lb = zeros(length(ys)),zeros(length(ys))
    blower,sense = fill(-1e30,length(b)),zeros(Cint,length(b))
    for (k,i) in enumerate(ys), (s,bound) in ((-1.0,ub),(1.0,lb))
        f = zeros(n); f[i] = s
        x,_,exitflag,_ = DAQP.linprog(f,A,b,blower,sense;A_rowmaj=true)
        exitflag == 1 || return nothing # Unbounded
        bound[k] = x[i]
    end
    length(ys) == 1 && return [1.0 -1.0],[ub[1],-lb[1]]

    # Center and scale such that the tolerances are meaningful
    xc,r = _interior_point(A,b)
    isfinite(r) || return nothing
    scale = maximum(ub-lb)/2
    scale > 1e-9 || return nothing
    bs = (b-A'*xc)/scale
    for perturb in (0.0,1e-6,1e-5)
        q = _facet_walk(A,bs,ids;perturb)
        isnothing(q) && continue
        C,d = q
        d = scale*d+C'*xc[ys]
        return perturb > 0 ? minrep(C,d) : (C,d)
    end
    return nothing
end

# Get a first facet by shooting a ray from the interior
function _first_facet(A,b,Ay,Az,ys,rng)
    nz = size(Az,1)
    x,r = _interior_point(A,b)
    r > 1e-7 || return nothing,nothing
    m = length(b)
    s = b-A'*x
    for _ in 1:20
        v = normalize!(randn(rng,length(ys)))
        d = DAQP.Model()
        DAQP.settings(d,Dict(:primal_tol=>1e-11,:eta_prox=>1e-12))
        DAQP.setup(d,zeros(0,0),[-1.0;zeros(nz)],[(Ay'*v)';Az],s,fill(-1e30,m),zeros(Cint,m);A_rowmaj=true)
        _,_,exitflag,info = DAQP.solve(d)
        exitflag == 1 || continue
        E = findall(>(1e-12*maximum(info.λ)),info.λ)
        length(E) == nz+1 && return E,info.λ[E]
    end
    return nothing,nothing
end

# Center and radius of a ball with radius at most 1 inside the polyhedron. (In contrast to
# center, this is well-defined for unbounded polyhedra.) A is assumed to be normalized
function _interior_point(A,b)
    n,m = size(A)
    d = DAQP.Model()
    DAQP.settings(d,Dict(:primal_tol=>1e-10))
    DAQP.setup(d,zeros(0,0),[-1.0;zeros(n)],[ones(1,m);A],[1.0;b],[-1e30;fill(-1e30,m)],zeros(Cint,m+1);A_rowmaj=true)
    x,_,exitflag,_ = DAQP.solve(d)
    exitflag == 1 || return zeros(n),-Inf
    xc = x[2:end]
    return xc,min(1.0,minimum(b-A'*xc)) # Recompute radius to be certain
end

# Constraints that define facets of the face given by A[:,E]'x = b[E]
function _ridges(ws,A,b,E,perturb)
    n,m = size(A)
    ne = length(E)
    F = qr(A[:,E])
    R = F.R
    minimum(i->abs(R[i,i]),1:ne) > 1e-10 || return nothing
    T = lmul!(F.Q',copy(A))         # Constraints in coordinates where the face is
    u = R'\b[E]                     # given by the ne first coordinates being u
    ids = Int[]
    As,bs = zeros(n-ne,m),zeros(m)
    for j in 1:m
        insorted(j,E) && continue
        s = b[j]
        nrm = 0.0
        @inbounds for i in 1:ne s -= T[i,j]*u[i] end
        @inbounds for i in ne+1:n nrm += T[i,j]^2 end
        nrm = sqrt(nrm)
        if nrm < 1e-10
            s < 1e-9 && return nothing
            continue
        end
        push!(ids,j)
        l = length(ids)
        @inbounds for i in ne+1:n As[i-ne,l] = T[i,j]/nrm end
        bs[l] = s/nrm
    end
    mr = length(ids)
    blower,sense = fill(-1e30,mr),zeros(Cint,mr)
    GC.@preserve As bs blower sense begin
        DAQP.init_c_workspace_ldp(ws,As,bs,blower,sense;max_radius=1e30)
        unsafe_store!(Ptr{Cint}(ws+fieldoffset(DAQP.Workspace,3)),mr)
        unsafe_store!(Ptr{Cint}(ws+fieldoffset(DAQP.Workspace,4)),0)
        _,_,nonred = minrep(ws;check_unique=perturb==0)
    end
    return ids[nonred]
end

# Compute constraints from the original (unperturbed) data
function _facet_constraints(Ay,Az,b,facets,multipliers,perturb)
    C,d = zeros(size(Ay,1),length(facets)),zeros(length(facets))
    k = 0
    for (E,λ) in zip(facets,multipliers)
        if perturb > 0
            S = λ .> 1e3*perturb
            E,λ = E[S],λ[S]
            N = nullspace(Az[:,E];atol=1e-9)
            λ = N*(N'*λ)
            (isempty(λ) || minimum(λ) < 0) && return nothing
        end
        c = Ay[:,E]*λ
        nrm = norm(c)
        nrm > 1e-10 || continue
        k += 1
        C[:,k] .= c./nrm
        d[k] = dot(view(b,E),λ)/nrm
    end
    return C[:,1:k],d[1:k]
end
