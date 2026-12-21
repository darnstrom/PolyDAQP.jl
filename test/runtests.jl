using PolyDAQP
using LinearAlgebra
using Test
using RecipesBase

δ = 1e-8

@testset "Center" begin
    n,m = 10,100
    cref,rref  = randn(n), 1e-2*rand()
    for p in [1,2,Inf]
        A = randn(n,m)
        Anorms = [norm(c,p) for c in eachcol(A)] 
        b = A'*cref+Anorms*rref
        q = Polyhedron(A,b)
        c,r = center(q;p) 
        @test abs(r-rref) < δ 
    end
end

@testset "Bounding box " begin
    n,m = 10,100
    A = randn(n,m)
    b = rand(m)
    p = Polyhedron(A,b)
    ub,lb = bounding_box(p) 
    @test all(ub.>=lb)


    # Simple 2D example to get vertices 
    A,b = randn(2,100), rand(100)
    ub,lb = bounding_box(A,b)
    Am,bm = minrep(A,b)
    pm = Polyhedron(Am,bm)
    vs = PolyDAQP.vrep_2d(pm) 
    ubref = maximum(reduce(hcat,vs),dims=2)
    lbref = minimum(reduce(hcat,vs),dims=2)
    @test all(abs.(ub-ubref) .< δ)
    @test all(abs.(lb-lbref) .< δ)
end

@testset "Minrep" begin
    n,m = 10,100
    A,b = randn(n,m), rand(m)
    p = Polyhedron(A,b)
    pm = minrep(p)
    @test length(pm.b) < m
    # Make sure the bounding box is the same 
    ub,lb= bounding_box(A,b) 
    ubm,lbm = bounding_box(pm.A,pm.b) 
    @test all(abs.(ub-ubm) .< δ)
    @test all(abs.(lb-lbm) .< δ)
end

@testset "Minrep, incremental" begin
    support(A,b,d) = -PolyDAQP.DAQP.linprog(-d,A,b,fill(-1e30,length(b)),zeros(Cint,length(b));A_rowmaj=true)[2]
    A = randn(4,80); foreach(normalize!,eachcol(A))
    b = 0.5 .+ rand(80)
    E = normalize(randn(4))
    problems = [
        (A,b),                                     # origin in interior
        (A,b+A'*(5*randn(4))),                     # origin not in interior
        ([A E -E],[b;0;0]),                        # flat
        ([I(4) -I(4) A A],[0.3*ones(8);b;b]),      # duplicates
    ]
    for (A,b) in problems, kwargs in ((;),(;keep=1:20),(;tol_weak=1e-6),(;keep=1:20,tol_weak=1e-6))
        Ai,bi = Matrix{Float64}(A),copy(b)
        Am,bm,ids = minrep(Ai,bi;return_ids=true,kwargs...)
        # Passing sense explicitly gives the version where all constraints are in each LP
        Ar,br,idsr = minrep(Ai,bi;return_ids=true,sense=zeros(Cint,length(b)),kwargs...)
        # Same constraints (indices can differ for exact duplicates)
        @test sortslices([Am;bm'],dims=2) == sortslices([Ar;br'],dims=2)
        @test Am == Ai[:,ids] && bm == bi[ids]
        @test Ai == A && bi == b
    end
    # Unbounded, and without any redundant constraints
    t = range(0.1,pi-0.1,length=50)
    A = [cos.(t)';sin.(t)']
    @test length(minrep(A,ones(50))[2]) == 50
end

@testset "Vertices in 2D" begin
    # Regular polygon, with and without redundant constraints
    m = 40; t = 2pi*(1:m)/m
    A = [cos.(t)';sin.(t)']
    for (A,b) in ((A,ones(m)),([A A],[ones(m);2*ones(m)]),(3*A,3*ones(m)))
        vs = PolyDAQP.vrep_2d(A,b)
        @test length(vs) == m
        @test all(v->norm(v) ≈ 1/cos(pi/m),vs)
    end
    # Unbounded: x ≥ 0, y ≥ 0, x+y ≥ 1
    vs = PolyDAQP.vrep_2d([-1.0 0 -1; 0 -1 -1],[0.0,0,-1])
    @test length(vs) == 2
    # Line segment
    vs = PolyDAQP.vrep_2d([1.0 -1 0 0; 0 0 1 -1],[0.0,0,1,1])
    @test sort(unique(last.(vs))) ≈ [-1,1]
end

@testset "Elimination" begin
    n,m = 6,40
    A,b = randn(n,m), rand(m)
    p = Polyhedron(A,b)
    ub,lb= bounding_box(p) 

    pn = eliminate(p,[4,5,6])
    ubn,lbn = bounding_box(pn) 
    @test all(abs.(ub[1:3]-ubn) .< δ)
    @test all(abs.(lb[1:3]-lbn) .< δ)
end

@testset "Elimination, difficult cases" begin
    # Support function of {x: A'x ≤ b}
    support(A,b,d) = -PolyDAQP.DAQP.linprog(-d,A,b,fill(-1e30,length(b)),zeros(Cint,length(b));A_rowmaj=true)[2]
    cube(n) = Polyhedron([I(n) -I(n)],ones(2n))

    # Degenerate: affine maps of cubes, where the support function is known
    for F in ([1.0 0 1 1 -1 0; 0 1 1 -1 1 1], [1.0 1 0 0 1 0; 0 1 1 0 1 0; 0 0 1 1 1 1], randn(2,6))
        q = F*cube(6)
        for _ in 1:20
            d = randn(size(F,1))
            @test support(q.A,q.b,d) ≈ norm(F'*d,1) atol=1e-6
        end
    end

    A,b = randn(7,30), 0.5 .+ rand(30)
    A0,b0 = copy(A),copy(b)
    for ids in ([7],[2,5],[1,4,6],[3,4,5,6,7],[2,3,4,5,6,7])
        keep = setdiff(1:7,ids)
        for method in (:auto,:walk,:fm)
            length(ids) > 4 && method == :fm && continue
            q = eliminate(Polyhedron(A,b),ids;method)
            for _ in 1:10
                d = zeros(7); d[keep] = randn(length(keep))
                @test support(q.A,q.b,d[keep]) ≈ support(A,b,d) atol=1e-5
            end
        end
    end
    @test A == A0 && b == b0 # Input is not modified

    # Many eliminated variables (intractable with Fourier-Motzkin)
    A,b = randn(12,36), 0.5 .+ rand(36)
    ub,lb = bounding_box(A,b)
    ubn,lbn = bounding_box(eliminate(A,b,collect(3:12))...)
    @test ubn ≈ ub[1:2] atol=1e-5
    @test lbn ≈ lb[1:2] atol=1e-5

    # Unbounded: {x1 ≥ |x2|+|x3|+|x4|}, projected onto (x1,x2)
    A = reduce(hcat,[[-1.0,i,j,k] for i in (-1,1) for j in (-1,1) for k in (-1,1)])
    q = eliminate(A,zeros(8),[3,4])
    @test contains(q...,[1.0,0.9]) && !contains(q...,[1.0,1.1])

    # Flat: cube intersected with {x1+x2+x3 = 0, x4 = x5}
    E = [1.0 1 1 0 0; 0 0 0 1 -1]'
    c = cube(5)
    q = eliminate([c.A E -E],[c.b;zeros(4)],[3,4,5])
    @test support(q...,[1.0,1.0]) ≈ 1 atol=1e-6
    @test support(q...,[1.0,-1.0]) ≈ 2 atol=1e-6
end

@testset "Affine maps" begin
    n,m = 10,100
    A,b = randn(n,m), rand(m)
    ub,lb= bounding_box(A,b) 

    v = randn(n)
    pv = Polyhedron(A,b)+v
    ubv,lbv = bounding_box(pv.A,pv.b)
    @test all(abs.(ub+v-ubv) .< δ)
    @test all(abs.(lb+v-lbv) .< δ)


    # Simple 2D example to get vertices 
    n,m = 2,100;
    A,b = randn(n,m), rand(m)
    Am,bm = minrep(A,b)
    vs = PolyDAQP.vrep_2d(Am,bm) 
    F = randn(2,2)
    Fvsr = [F*v for v in vs]
    p = Polyhedron(Am,bm) 
    Fp = F*p
    Fvs= PolyDAQP.vrep_2d(minrep(Fp.A,Fp.b)...)

    errors = Float64[] 
    for v in Fvs 
        push!(errors, minimum(norm(v-vr) for vr in Fvsr))
    end
    @test all(errors .< δ)


    n,m = 3,25
    p = Polyhedron(randn(n,m),rand(m))
    q = Polyhedron(randn(n,m),rand(m))
    ppq = minrep(p+q)
    ppq2 = minrep(p⊕q)
    @test size(ppq) == size(ppq2)

    c,r = center(p)
    F = randn(n,n)
    
    @test F\c ∈ (p*F)

end

@testset "Predicates" begin
    n,m = 10,100
    c = randn(n) 
    A = randn(n,m)
    b = A'*c+rand(m)
    p = Polyhedron(A,b)
    @test c ∈ p 
    @test !isempty(p)
    @test isfulldim(p)

    x = 100*randn(5)
end

@testset "Projection" begin
    n,m = 10,100
    x = 100*randn(n) 
    A,b = randn(n,m), rand(m)
    p = Polyhedron(A,b)
    @test proj(p,x) ∈ p 
    @test proj⊥(p,x) ∉ p 
    @test norm(x-(proj(p,x)+proj⊥(p,x))) < δ
end

@testset "Intersection" begin
    n,m = 5,5
    x = randn(n)
    p = Polyhedron(randn(n,m), rand(m))
    q = Polyhedron(randn(n,m), rand(m))
    pq = p ∩ q
    xpq = proj(pq,x)

    @test xpq ∈ p 
    @test xpq ∈ q 
end

@testset "Plotting" begin
    n,m = 10,100
    A,b = randn(n,m), rand(m)
    p = slice(Polyhedron(A,b),collect(3:n))
    A,b = randn(n,m), rand(m)
    q = slice(Polyhedron(A,b),collect(3:n))
    pl = pplot([p, q]);

    d = RecipesBase.apply_recipe(Dict{Symbol,Any}(),p)
    d = RecipesBase.apply_recipe(Dict{Symbol,Any}(),[(p,(v->ones(2)'v+1))])
    d = RecipesBase.apply_recipe(Dict{Symbol,Any}(),[p,q])
end
