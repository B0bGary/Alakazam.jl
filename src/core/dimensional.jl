##############################################################################################
# Identities of a set's dimension (Schouten): δ^{[a_1}_{b_1}…δ^{a_{d+1}]}_{b_{d+1}} = 0 on d+1
# strands of a term, factors in place (no Grassmann sign); a metric turns slots to make strands.
# Reduced by linear algebra, the expression's own terms kept first
##############################################################################################

# a strand: the slots of its upper and lower ends (nothing: free) and its index
const _SlotAt = Tuple{Int,Int}
struct _Strand
    up::Union{Nothing,_SlotAt}
    dn::Union{Nothing,_SlotAt}
    idx::IndexTypes
end

# budgets: terms, identities, largest d ((d+1)! terms an identity), extra slots turned over
const _DIMENSIONAL_TERMS = 400
const _DIMENSIONAL_IDENTITIES = 2000
const _DIMENSIONAL_DIM = 5
const _DIMENSIONAL_POPS = 1

# strands of S in a term, nothing if a pair is at one level
function _strands(tt::TensorTerm, S::IndexSet)
    at = Dict{UInt64,Vector{Tuple{_SlotAt,Bool}}}()
    idof = Dict{UInt64,IndexTypes}()
    for (k, t) in enumerate(terms(tt)), (s, p) in enumerate(indices(t))
        i = p.first
        (i.index_set === S && !isLightcone(i)) || continue
        push!(get!(() -> Tuple{_SlotAt,Bool}[], at, i.uid), ((k, s), p.second.position))
        idof[i.uid] = i
    end
    out = _Strand[]
    for (u, occ) in at
        if length(occ) == 2
            occ[1][2] == occ[2][2] && return nothing
            up, dn = occ[1][2] ? (occ[2][1], occ[1][1]) : (occ[1][1], occ[2][1])
            push!(out, _Strand(up, dn, idof[u]))
        else
            push!(out, occ[1][2] ? _Strand(nothing, occ[1][1], idof[u]) : _Strand(occ[1][1], nothing, idof[u]))
        end
    end
    return sort!(out, by = st -> (something(st.up, (0, 0)), something(st.dn, (0, 0))))
end

# slots relabelled (copy on write), times `extra`
function _relabel(tt::TensorTerm, changes::Dict{_SlotAt,IndexPair}, extra)
    fs = TensorSuperType[]
    for (k, t) in enumerate(terms(tt))
        any(c -> c[1] == k, keys(changes)) || (push!(fs, t); continue)
        t2 = copy(t)
        if t isa OperatorSuperType
            # deep: an operator's operand holds them too
            set_indices_deep!(t2, Dict{IndexPair,IndexPair}(indices(t)[s] => p for ((kk, s), p) in changes if kk == k))
        else
            inds = copy(indices(t))
            for ((kk, s), p) in changes
                kk == k && (inds[s] = p)
            end
            set_indices!(t2, inds)
        end
        push!(fs, t2)
    end
    append!(fs, extra)
    return TensorTerm(fs)
end

# Σ_σ sgn(σ) term, upper end of strand i joined to lower end of σ(i)
function _antisym_identity(tt::TensorTerm, Q::Vector{_Strand}, S::IndexSet, claimed::Vector{IndexTypes})
    m = length(Q)
    labels = IndexTypes[q.idx for q in Q if q.up !== nothing && q.dn !== nothing]
    while length(labels) < m
        i = _fresh_index(S, claimed)
        push!(claimed, i); push!(labels, i)
    end
    out = CoeffPair[]
    for σ in permutations(1:m)
        changes = Dict{_SlotAt,IndexPair}()
        extra = TensorSuperType[]
        used = 0
        for i in 1:m
            U, D = Q[i].up, Q[σ[i]].dn
            if U !== nothing && D !== nothing
                used += 1
                changes[U] = labels[used] => upper
                changes[D] = labels[used] => lower
            elseif U !== nothing
                changes[U] = Q[σ[i]].idx => upper
            elseif D !== nothing
                changes[D] = Q[i].idx => lower
            else
                push!(extra, KroneckerDelta(Q[σ[i]].idx => upper, Q[i].idx => lower))
            end
        end
        push!(out, CoeffPair(levicivita(σ), _relabel(tt, changes, extra)))
    end
    return TensorExpression(out)
end

# slot s of factor k to the other level by the metric, as pop_metric does
function _pop_slot(tt::TensorTerm, k::Int, s::Int, claimed::Vector{IndexTypes})
    ts = terms(tt)
    inds = copy(indices(ts[k]))
    # form's second slot, at antisym_contraction's sign
    sign, metric, inds[s] = _level_bridge(inds[s], claimed)
    metric === nothing && return nothing
    t2 = copy(ts[k])
    set_indices!(t2, inds)
    fs = TensorSuperType[metric]
    for (j, f) in enumerate(ts)
        push!(fs, j == k ? t2 : f)
    end
    return (sign, TensorTerm(fs))
end

# the term's identities in S, built lazily (thousands in 4D)
function _dimensional_identities(tt::TensorTerm, S::IndexSet)
    d = S.range
    (d isa Int && d <= _DIMENSIONAL_DIM) || return TensorExpression[]      #a symbolic dimension has no such identities
    st = _strands(tt, S)
    st === nothing && return TensorExpression[]
    claimed = IndexTypes[]
    collect_indices!(claimed, tt)
    need = max(0, d + 1 - length(st))
    variants = need == 0 ? TensorTerm[tt] : TensorTerm[]
    if S.metric_type !== nothing
        # plain tensors' slots, one extra turn: a metric multiple only shows through one
        slots = _SlotAt[(k, s) for (k, t) in enumerate(terms(tt))
                        if !(t isa OperatorSuperType || t isa MatrixSuperType || _keeps_levels(t))
                        for (s, p) in enumerate(indices(t)) if p.first.index_set === S && !isLightcone(p.first)]
        for np in max(need, 1):min(need + _DIMENSIONAL_POPS, length(slots)), combo in combinations(slots, np)
            v = tt
            for (k, s) in combo
                # each metric goes first, shifting k
                r = _pop_slot(v, k + length(terms(v)) - length(terms(tt)), s, claimed)
                r === nothing && (v = nothing; break)
                v = r[2]
            end
            v === nothing || push!(variants, v)
        end
    end
    return (_antisym_identity(v, Q, S, copy(claimed)) for v in variants for Q in _strand_choices(v, S, d + 1))
end

# choices of m strands, none if fewer
_strand_choices(v::TensorTerm, S::IndexSet, m::Int) =
    (sv = _strands(v, S); sv === nothing || length(sv) < m ? () : combinations(sv, m))

# terms up to symmetry: graph match in buckets, else the canonical key (sees metric-turned pairs)
struct _IdentityTable
    ts::Vector{TensorTerm}
    gs::Vector{LabeledMultiGraph}
    pref::Vector{Tuple{Int,Vector{UInt64}}}  #lower is eliminated first: terms the expression lacks, then the signature
    own::Vector{Bool}                        #the expression's own terms
    buckets::Dict{UInt,Vector{Int}}
    bykey::Dict{Vector{UInt64},Tuple{Int,Int}}   #a column's canonical key, and the sign of its term against the key's
end
_IdentityTable() = _IdentityTable(TensorTerm[], LabeledMultiGraph[], Tuple{Int,Vector{UInt64}}[], Bool[], Dict{UInt,Vector{Int}}(),
                                  Dict{Vector{UInt64},Tuple{Int,Int}}())

# (column, sign) of a term; (0, 0) if it vanishes
function _column!(T::_IdentityTable, t::TensorTerm, own::Bool)
    _symmetry_vanishes(t, DEFAULT_ZERO_BUDGET) && return (0, 0)
    g = construct_tensorterm_graph(t)
    find_weighted_square(g, t) && return (0, 0)
    key = hash(term_fingerprint(t), graph_invariant(g))
    for k in get(T.buckets, key, Int[])
        eq, gr = hard_equals_graded(t, T.ts[k]; g1=g, g2=T.gs[k], ws1=false, ws2=false)
        eq && return (k, gr)
    end
    # the key sees metric-turned pairs the graph misses; s == 0: its own negative
    s, ckey, _ = canonical_signature(t, true)
    s == 0 && return (0, 0)
    hit = get(T.bykey, ckey, nothing)
    hit === nothing || return (hit[1], s * hit[2])
    push!(T.ts, t); push!(T.gs, g); push!(T.own, own)
    push!(T.pref, (own ? 1 : 0, ckey))
    push!(get!(() -> Int[], T.buckets, key), length(T.ts))
    T.bykey[ckey] = (length(T.ts), s)
    return (length(T.ts), 1)
end

# identity as a reduced row, kept as a pivot if nonzero (invariant_form's _sparse_add!, least
# preferred pivot first)
function _add_identity!(pivots::Dict{Int,Dict{Int,Rational{BigInt}}}, T::_IdentityTable, idn)
    r = hard_simplify(idn)
    isZeroTens(r) && return pivots
    row = Dict{Int,Rational{BigInt}}()
    for (c, u) in summands(TensorExpression(r))
        k, g = _column!(T, u, false)
        k == 0 && continue
        row[k] = get(row, k, zero(Rational{BigInt})) + Rational{BigInt}(g * c)
    end
    _sparse_add!(pivots, nothing, row, 0, k -> T.pref[k])
    return pivots
end

# reduce a merged expression by its terms' identities
function _dimensional_reduce(R)
    isZeroTens(R) && return R
    R = TensorExpression(R)
    # matrices and functions: not in the graph, kept as is
    keep(tt) = !_graph_models(tt) || any(t -> t isa MatrixSuperType || _holds_function(t), terms(tt))
    T = _IdentityTable()
    coef = Dict{Int,Any}()
    out = CoeffPair[]
    for (c, tt) in summands(R)
        keep(tt) && (push!(out, CoeffPair(c, tt)); continue)
        k, g = _column!(T, tt, true)
        k == 0 && continue
        coef[k] = get(coef, k, 0) + g * c
    end
    pivots = Dict{Int,Dict{Int,Rational{BigInt}}}()
    # terms take identities in turn, sharing the budgets
    nown, used = length(T.ts), 0
    sets(tt) = unique(p.first.index_set for t in terms(tt) for p in indices(t) if !isLightcone(p.first))
    ids = [Iterators.flatten(_dimensional_identities(tt, S) for S in sets(tt)) for tt in T.ts[1:nown]]
    state = Any[nothing for _ in 1:nown]    #how far each term's identities have been taken, nothing before the first
    live = trues(nown)
    while any(live) && used < _DIMENSIONAL_IDENTITIES && length(T.ts) <= _DIMENSIONAL_TERMS
        for j in 1:nown
            live[j] || continue
            nx = state[j] === nothing ? iterate(ids[j]) : iterate(ids[j], state[j])
            nx === nothing && (live[j] = false; continue)
            idn, state[j] = nx
            used += 1
            _add_identity!(pivots, T, idn)
            (used >= _DIMENSIONAL_IDENTITIES || length(T.ts) > _DIMENSIONAL_TERMS) && break
        end
    end
    # coefficients reduced, least preferred pivots first
    v = Dict{Int,Any}(coef)
    for c in sort(collect(keys(pivots)), by = k -> T.pref[k])
        f = get(v, c, 0)
        isZero(f) && continue
        for (k, x) in pivots[c]
            v[k] = get(v, k, 0) - f * _coefficient(x)
        end
    end
    for (k, c) in v
        isZero(c) || push!(out, CoeffPair(c, T.ts[k]))
    end
    isempty(out) && return zero()
    return TensorExpression(out)
end
