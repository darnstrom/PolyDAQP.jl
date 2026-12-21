## Minimal representation 
"""
    q = minrep(p)
Remove constraints for the polyhedron `p` ``= \\{x : A' x ≤ b\\}`` 
such that `q` ``= \\{x : C x ≤ d\\}  = \\{x : A' x ≤ b\\}``, with `size(C,2)` ≤ `size(A,2)` 
"""
function minrep(p::Polyhedron;kwargs...)
    return(Polyhedron(minrep(p.A,p.b;kwargs...)...))
end
function minrep(A::Matrix{<: Real},b::Vector{<: Real};sense=Int32[],max_radius=1e30, check_unique=true, tol_weak=0, return_ids=false, keep=Int[],daqp_settings=nothing)

    nth,m = size(A)  
    isempty(A,b) && return return_ids ? (zeros(nth,0),zeros(0),Int[]) : (zeros(nth,0),zeros(0))
    ms = length(b)-m;
    if m > 30 && ms == 0 && isempty(sense) # Incremental version scales better
        return _minrep_incremental(A,b;max_radius,check_unique,tol_weak,return_ids,keep,daqp_settings)
    end
    # Setup DAQP workspace 
    p=DAQP.setup_c_workspace(nth);
    blower = fill(-1e30,m);
    sense = isempty(sense) ? zeros(Cint,m) : sense

    # The C workspace holds raw pointers to these arrays => protect from GC
    GC.@preserve A b blower sense begin
    DAQP.init_c_workspace_ldp(p,A,b,blower,sense;max_radius)
    unsafe_store!(Ptr{Cint}(p+fieldoffset(DAQP.Workspace,3)),m) # set m 
    unsafe_store!(Ptr{Cint}(p+fieldoffset(DAQP.Workspace,4)),ms) # set ms 

    # Produce minimal representation
    Am,bm,nonred_ids = minrep(p;check_unique,tol_weak,keep,daqp_settings)
    end

    # Free DAQP workspace
    DAQP.free_c_workspace(p);
    return return_ids ? (Am,bm,nonred_ids) : (Am,bm)
end

# Minrep interal DAQP 
function minrep(p::Ptr{DAQPBase.Workspace}; check_unique=true, tol_weak=0,keep=Int[],
    daqp_settings = nothing)

    daqp_ws = unsafe_load(Ptr{DAQP.Workspace}(p))
    m,n = daqp_ws.m, daqp_ws.n
    sense = unsafe_wrap(Vector{Cint}, daqp_ws.sense, m, own=false)
    A = unsafe_wrap(Matrix{Cdouble}, daqp_ws.M, (n,m), own=false)
    b= unsafe_wrap(Vector{Cdouble}, daqp_ws.dupper, m, own=false)

    !isnothing(daqp_settings) && DAQP.settings(p,daqp_settings)

    # Start finding redundant constraints
    is_redundant = -ones(Cint,m); 
    is_redundant[keep] .= 0
    for i in 1:m
        if(sense[i]== DAQP.IMMUTABLE)
            is_redundant[i] = 1 # Trivially redundant
        elseif(sense[i] == DAQP.EQUALITY)
            is_redundant[i] = 0 # Trivially nonredundant
        end
    end

    for i = 1:m
        is_redundant[i]!= -1 && continue; # Decided from previous iteration

        ccall((:reset_daqp_workspace,DAQP.libdaqp),Cvoid,(Ptr{Cvoid},),p);

        sense[i] = 5; # Force ith constraint to equality
        b[i]+=tol_weak; # displace  
        ccall((:daqp_add_constraint,DAQP.libdaqp),Cint,(Ptr{Cvoid},Cint,Float64),p,i-1,1.0)

        # Check if system is infeasible (infeasible => reudandant) 
        exitflag =ccall((:daqp_ldp,DAQP.libdaqp), Int32, (Ptr{Cvoid},),p);
        daqp_ws = unsafe_load(Ptr{DAQP.Workspace}(p))
        AS = unsafe_wrap(Vector{Cint}, daqp_ws.WS, daqp_ws.n_active, own=false)
        if(exitflag==-1)
            is_redundant[i]=1
            sense[i] &= ~1; # deactivate (remains immutable so will be ignored henceforth)
        else
            is_redundant[i]=0
            sense[i] &=~4; # Should be modifiable in later iterations 
            if(exitflag==1 && tol_weak == 0) # All activate nonredundant (might be weak)
                is_redundant[AS.+1] .=0; 
            end
        end
        b[i] -= tol_weak;# restore 
        ccall((:daqp_deactivate_constraints,DAQP.libdaqp), Cvoid, (Ptr{Cvoid},),p); # cleanup sense
    end

    check_unique && _mark_duplicates!(is_redundant,A,b)
    sense[1:m] .= 0 # reset sense
    nonred_ids = findall(is_redundant.==0)
    return A[:,nonred_ids],b[nonred_ids],nonred_ids 
end

function _mark_duplicates!(is_redundant,A,b;tol=1e-10)
    m = length(b)
    @inbounds for i = 1:m
        is_redundant[i] == 1 && continue
        for j = i+1:m
            is_redundant[j] == 1 && continue
            abs(b[i]-b[j]) > tol && continue 
            abs(A[1,i]-A[1,j]) > tol && continue 
            if(norm(view(A,:,i)-view(A,:,j)) < tol) 
                is_redundant[j] = 1
            end
        end
    end
end

# Redundancy removal where each LP only contains a working set of constraints (cf.
# Clarkson's algorithm), which is efficient when there are many redundant constraints.
#
# To test constraint i, a point on its (displaced) hyperplane is computed subject to the
# working set. If there is no such point, the constraint is redundant. If the point satisfies
# all remaining constraints, it is nonredundant. Otherwise, a violated constraint is
# added to the working set (without deciding if it is redundant) and the test is repeated.
function _minrep_incremental(A::Matrix{<:Real},b::Vector{<:Real};max_radius=1e30,
        check_unique=true,tol_weak=0,return_ids=false,keep=Int[],daqp_settings=nothing)
    n,m = size(A)
    is_redundant = -ones(Cint,m)
    is_redundant[keep] .= 0

    # Working set: W[1:nw] are constraint ids stored in the first nw columns of Aw,bw
    W,pos = zeros(Int,m),zeros(Int,m)
    Aw,bw = zeros(n,m+1),zeros(m+1)
    blower,sense = fill(-1e30,m+1),zeros(Cint,m+1)
    nw = 0
    for i in 1:m
        is_redundant[i] == 0 || continue
        nw += 1
        W[nw],pos[i] = i,nw
        Aw[:,nw] = view(A,:,i); bw[nw] = b[i]
    end

    x,Ax = zeros(n),zeros(m)
    # If the origin is in the interior, the first constraint hit when moving from the origin
    # to a violating point is nonredundant => good candidate for the working set
    origin_interior = minimum(b) > 1e-6

    p = DAQP.setup_c_workspace(n)
    GC.@preserve Aw bw blower sense begin
        DAQP.init_c_workspace_ldp(p,Aw,bw,blower,sense;max_radius)
        unsafe_store!(Ptr{Cint}(p+fieldoffset(DAQP.Workspace,4)),0) # set ms
        !isnothing(daqp_settings) && DAQP.settings(p,daqp_settings)
        ws = unsafe_load(Ptr{DAQP.Workspace}(p))
        primal_tol = unsafe_load(ws.settings).primal_tol

        for i in 1:m
            while is_redundant[i] == -1
                # Place constraint i last, as an equality constraint
                if pos[i] > 0 # In working set => move the last constraint to its position
                    k = pos[i]
                    if k != nw
                        l = W[nw]
                        W[k],pos[l] = l,k
                        Aw[:,k] = view(A,:,l); bw[k] = b[l]
                    end
                    pos[i] = 0
                    nw -= 1
                end
                Aw[:,nw+1] = view(A,:,i)
                bw[nw+1] = b[i]+tol_weak
                sense[nw+1] = 5

                unsafe_store!(Ptr{Cint}(p+fieldoffset(DAQP.Workspace,3)),nw+1) # set m
                ccall((:reset_daqp_workspace,DAQP.libdaqp),Cvoid,(Ptr{Cvoid},),p)
                ccall((:daqp_add_constraint,DAQP.libdaqp),Cint,(Ptr{Cvoid},Cint,Float64),p,nw,1.0)
                exitflag = ccall((:daqp_ldp,DAQP.libdaqp),Int32,(Ptr{Cvoid},),p)

                violated = 0
                if exitflag == -1
                    is_redundant[i] = 1
                elseif exitflag == 1
                    ws = unsafe_load(Ptr{DAQP.Workspace}(p))
                    unsafe_copyto!(pointer(x),ws.u,n)
                    violated = _find_violated!(Ax,A,b,x,is_redundant,pos,i,primal_tol,origin_interior)
                    if violated == 0 && tol_weak == 0 # All active nonredundant (might be weak)
                        for k in 1:ws.n_active
                            j = unsafe_load(ws.WS,k)+1
                            j <= nw && (is_redundant[W[j]] = 0)
                        end
                    end
                end
                ccall((:daqp_deactivate_constraints,DAQP.libdaqp),Cvoid,(Ptr{Cvoid},),p)
                sense[nw+1] = 0

                if violated > 0
                    add = violated
                elseif is_redundant[i] == -1
                    is_redundant[i] = 0
                    add = i
                else
                    continue
                end
                nw += 1
                W[nw],pos[add] = add,nw
                Aw[:,nw] = view(A,:,add); bw[nw] = b[add]
            end
        end
    end
    DAQP.free_c_workspace(p)

    check_unique && _mark_duplicates!(is_redundant,A,b)
    ids = findall(is_redundant .== 0)
    Am,bm = A[:,ids],b[ids]
    return return_ids ? (Am,bm,ids) : (Am,bm)
end

# Find constraint outside of the working set, and not known to be redundant, that is violated
# at x. Returns 0 if there is no such constraint.
function _find_violated!(Ax,A,b,x,is_redundant,pos,i,tol,origin_interior)
    mul!(Ax,A',x)
    best,id = 0.0,0
    @inbounds for j in eachindex(b)
        viol = Ax[j]-b[j]
        (viol > tol && pos[j] == 0 && j != i && is_redundant[j] != 1) || continue
        score = origin_interior ? Ax[j]/b[j] : viol
        score > best && ((best,id) = (score,j))
    end
    return id
end
