##############################################################################################
# Terms that vanish identically: a symmetry maps them to minus themselves. Only the generators'
# signs are needed, found along a base by isomorphism search on the factor-slot-contraction graph
##############################################################################################

# isomorphism-search steps before a zero test gives up (keeps the term)
const DEFAULT_ZERO_BUDGET = 200_000

# a factor for the zero test: class and kind per slot (1 sym, -1 antisym, 0 none), identity, rigid,
# odd. A chain of partials on a tensor is one factor, partials first; swapping partials one class
struct _ZeroFactor
    slots::Vector{IndexPair}
    cls::Vector{Int}
    kind::Vector{Int}
    ident::UInt
    rigid::Bool
    odd::Bool
end

function _zero_factor(t::TensorSuperType, i::Int)
    odd = isodd(grading(t))
    if t isa PartialDerivative
        chn = get_operator_chain(t, PartialDerivative)
        root = isTensor(operand(chn[end]))
        if root !== nothing && !(root isa OperatorSuperType) && !(root isa MatrixSuperType) &&
           all(op -> length(op_indices(op)) == 1, chn)
            m = length(chn)
            slots = IndexPair[op_indices(op)[1] for op in chn]
            append!(slots, indices(root))
            n = length(slots)
            cls, kind = collect(1:n), zeros(Int, n)
            if m > 1 && all(_partials_swap(chn[p], chn[q]) for p in 1:m for q in (p + 1):m)
                g = op_grading(chn[1])
                if all(op -> op_grading(op) == g, chn)
                    cls[1:m] .= 1; kind[1:m] .= iszero(g) ? 1 : -1
                end
            end
            _shift_classes!(cls, kind, _slot_classes(root), m)
            h = hash(_factor_identity(root), hash(grading(t)))
            for op in chn
                h = hash(_factor_identity(op), h)
            end
            return _ZeroFactor(slots, cls, kind, h, false, odd)
        end
    end
    # other derivative chains on a tensor: each operator's tableau on its slots, then the tensor's;
    # a variation stays whole (its slots are the field's)
    if t isa DerivativeSuperType && !(t isa VariationalSuperType)
        chn = get_operator_chain(t, DerivativeSuperType)
        root = isTensor(operand(chn[end]))
        if root !== nothing && !(root isa OperatorSuperType) && !(root isa MatrixSuperType)
            slots = collect(IndexPair, indices(t))
            n = length(slots)
            cls, kind = collect(1:n), zeros(Int, n)
            h = hash(_factor_identity(root), hash(grading(t)))
            off = 0
            for op in chn
                m = length(op_indices(op))
                _shift_classes!(cls, kind, _tableau_classes(tableaux(op), m), off)
                h = hash(_factor_identity(op), h)
                off += m
            end
            _shift_classes!(cls, kind, _slot_classes(root), off)
            return _ZeroFactor(slots, cls, kind, h, false, odd)
        end
    end
    inds = collect(IndexPair, indices(t))
    n = length(inds)
    (t isa OperatorSuperType || t isa MatrixSuperType) &&
        return _ZeroFactor(inds, collect(1:n), zeros(Int, n), hash(i, UInt(0x5249474944)), true, odd)
    rc = _slot_classes(t)
    cls, kind = collect(1:n), zeros(Int, n)
    if rc !== nothing
        cls .= rc[1]; kind .= rc[2]
    elseif t isa AntisymMetricSuperType && n == 2 && inds[1][2] == inds[2][2]
        cls .= 1; kind .= -1            #a user's form is antisymmetric at one level, though it carries no tableau
    end
    return _ZeroFactor(inds, cls, kind, hash(_factor_identity(t), hash(grading(t))), false, odd)
end

# a block's classes `rc` written into the factor's from slot off + 1
function _shift_classes!(cls, kind, rc, off)
    rc === nothing && return
    for a in eachindex(rc[1])
        rc[2][a] == 0 && continue
        cls[off + a] = off + rc[1][a]
        kind[off + a] = rc[2][a]
    end
end

struct _ZeroGraph
    n::Int
    nfac::Int
    adj::Vector{Vector{Int}}
    col0::Vector{UInt}
    pos::Vector{Int}                    #a slot vertex's position in its factor
    level::BitVector
    slotv::Vector{UnitRange{Int}}
    zf::Vector{_ZeroFactor}
    flips::Vector{Tuple{Int,IndexSet}}  #pairs the metric may turn over: their raised end and set
end

# the graph; a pair the metric may turn is coloured without levels (turning costs its sign)
function _zero_graph(zf::Vector{_ZeroFactor}, orient)
    nfac = length(zf)
    slotv = Vector{UnitRange{Int}}(undef, nfac)
    nv = nfac
    for i in 1:nfac
        r = length(zf[i].slots)
        slotv[i] = (nv + 1):(nv + r)
        nv += r
    end
    pos = zeros(Int, nv)
    level = falses(nv)
    adj = [Int[] for _ in 1:nv]
    first_end = Dict{UInt64,Int}()      #a dummy's first slot, -1 once its pair is made
    pairs = Tuple{Int,Int}[]
    for i in 1:nfac, (a, (idx, p)) in enumerate(zf[i].slots)
        v = slotv[i][a]
        pos[v] = a
        level[v] = p.position
        push!(adj[i], v); push!(adj[v], i)
        isLightcone(idx) && continue
        f = get(first_end, idx.uid, 0)
        if f == 0
            first_end[idx.uid] = v
        elseif f > 0
            push!(pairs, (f, v)); first_end[idx.uid] = -1
        end
    end
    paired = falses(nv)
    for (u, w) in pairs
        push!(adj[u], w); push!(adj[w], u)
        paired[u] = paired[w] = true
    end
    col = zeros(UInt, nv)
    setid = IdDict{IndexSet,UInt}()
    flips = Tuple{Int,IndexSet}[]
    for i in 1:nfac
        f = zf[i]
        col[i] = hash(f.ident, UInt(0x46))
        for (a, (idx, p)) in enumerate(f.slots)
            v = slotv[i][a]
            S = idx.index_set
            ck = f.kind[a] == 0 ? hash(a, UInt(0x50)) : hash(f.cls[a], hash(f.kind[a], UInt(0x43)))
            if paired[v]
                sid = get!(() -> hash(S.name), setid, S)
                turn = idx.uid in orient
                turn && p.position && push!(flips, (v, S))
                col[v] = hash(sid, hash(ck, hash(turn ? UInt(2) : UInt(p.position), f.ident)))
            else
                col[v] = hash(idx.uid, hash(ck, hash(UInt(p.position), f.ident)))
            end
        end
    end
    return _ZeroGraph(nv, nfac, adj, col, pos, level, slotv, zf, flips)
end

# distinct colours in col[r] and the first repeat (nothing if none); `tab` a power-of-two
# open-addressing table, 0 marking empty, so colour 0 is counted apart
function _zero_classes!(tab::Vector{UInt}, col::Vector{UInt}, r)
    mask = length(tab) - 1
    k, rep, zseen = 0, nothing, false
    @inbounds for v in r
        c = col[v]
        if c == 0
            zseen ? (rep === nothing && (rep = c)) : (zseen = true; k += 1)
            continue
        end
        i = Int(c & mask)
        while true
            t = tab[i + 1]
            if t == 0
                tab[i + 1] = c; k += 1
                break
            elseif t == c
                rep === nothing && (rep = c)
                break
            end
            i = (i + 1) & mask
        end
    end
    fill!(tab, 0)
    return k, rep
end

# colour refinement until stable or discrete; deterministic, so two views refined together agree.
# Neighbours as a multiset by a wrapping sum and an xor, unsorted
function _zero_refine!(col::Vector{UInt}, adj, buf, tab)
    ncls = _zero_classes!(tab, col, eachindex(col))[1]
    while true
        @inbounds for v in eachindex(col)
            s, x = UInt(0), UInt(0)
            for w in adj[v]
                m = hash(col[w])
                s += m
                x ⊻= m * 0x9e3779b97f4a7c15
            end
            buf[v] = hash(s, hash(x, col[v]))
        end
        copyto!(col, buf)
        k = _zero_classes!(tab, col, eachindex(col))[1]
        (k == ncls || k == length(col)) && return col
        ncls = k
    end
end

# an automorphism taking view A to view B (vertex images); nothing if none, :budget if out
function _zero_iso(colA, colB, G::_ZeroGraph, adj2, budget::Ref{Int}, tab)
    col = vcat(colA, colB)
    buf = similar(col)
    _zero_refine!(col, adj2, buf, tab)
    return _zero_iso_rec(col, G, adj2, budget, 0, buf, tab)
end
function _zero_iso_rec(col, G, adj2, budget, depth, buf, tab)
    (budget[] -= 1) < 0 && return :budget
    n = G.n
    # quick reject on sums and xors; a coincidence is caught on the graph below
    sa, xa, sb, xb = UInt(0), UInt(0), UInt(0), UInt(0)
    @inbounds for v in 1:n
        sa += col[v]; xa ⊻= col[v]
        sb += col[v + n]; xb ⊻= col[v + n]
    end
    (sa == sb && xa == xb) || return nothing
    c = _zero_classes!(tab, col, 1:n)[2]
    if c === nothing
        img = Dict{UInt,Int}(col[w] => w - n for w in (n + 1):(2n))
        π = [get(img, col[v], 0) for v in 1:n]
        # confirmed on the graph: colours can coincide
        for v in 1:n
            (π[v] != 0 && G.col0[π[v]] == G.col0[v]) || return nothing
        end
        allunique(π) || return nothing
        for v in 1:n, w in G.adj[v]
            π[w] in G.adj[π[v]] || return nothing
        end
        return π
    end
    x = findfirst(v -> col[v] == c, 1:n)
    tag = hash(c, hash(depth, UInt(0x494e44)))
    for y in (n + 1):(2n)
        col[y] == c || continue
        nc = copy(col)
        nc[x] = tag; nc[y] = tag
        _zero_refine!(nc, adj2, buf, tab)
        r = _zero_iso_rec(nc, G, adj2, budget, depth + 1, buf, tab)
        r === :budget && return :budget
        r === nothing || return r
    end
    return nothing
end

# a symmetry's sign: antisymmetric classes' parities, the metric's per turned pair, Grassmann order
function _zero_sign(π, G::_ZeroGraph, tt::TensorTerm)
    s = 1
    for i in 1:G.nfac
        f = G.zf[i]
        f.rigid && continue
        for k in eachindex(f.cls)
            (f.cls[k] == k && f.kind[k] == -1) || continue
            img = [G.pos[π[G.slotv[i][a]]] for a in eachindex(f.cls) if f.cls[a] == k]
            s *= permutation_sign(img)
        end
    end
    for (up, S) in G.flips
        G.level[π[up]] || (s *= _pair_flip_sign(S))
    end
    perm_grading(Dict(i => π[i] for i in 1:G.nfac), tt) == 1 && (s = -s)
    return s
end

# can a sign -1 symmetry exist (something moves; an antisymmetric class, odd copies or an
# antisymmetric metric gives the sign)? The pairs that may be turned over, or nothing
function _zero_possible(zf::Vector{_ZeroFactor}, ts, dums)
    seen = Dict{UInt,Int}()
    moves = false
    for f in zf
        f.rigid && continue
        seen[f.ident] = get(seen, f.ident, 0) + 1
        seen[f.ident] > 1 && (moves = true)
        for k in eachindex(f.cls)
            (f.kind[k] != 0 && f.cls[k] == k) || continue
            count(a -> f.cls[a] == k && f.slots[a][1].uid in dums, eachindex(f.cls)) >= 2 && (moves = true)
        end
    end
    moves || return nothing
    # derivatives' own indices too; _zero_sign counts each turn's sign
    orient = Set{UInt64}(something(_orientable_dummies(collect(TensorSuperType, ts), dums, true), UInt64[]))
    for f in zf
        f.rigid && continue
        f.odd && seen[f.ident] > 1 && return orient
        for k in eachindex(f.cls)
            (f.kind[k] == -1 && f.cls[k] == k) || continue
            count(a -> f.cls[a] == k && f.slots[a][1].uid in dums, eachindex(f.cls)) >= 2 && return orient
        end
    end
    for f in zf, (idx, _) in f.slots
        idx.uid in orient || continue
        mt = idx.index_set.metric_type
        mt !== nothing && mt <: AntisymMetricSuperType && return orient
    end
    return nothing
end

# could a sign -1 exist? Cheap, before any factor is built: an odd factor, an antisymmetric class,
# odd partials, a form, or an index over an antisymmetric metric
function _sign_possible(ts)
    last = nothing                          #the set last read, as neighbouring indices mostly share one
    function antisym(p)
        S = p.first.index_set
        S === last && return false
        last = S
        mt = S.metric_type
        return mt !== nothing && mt <: AntisymMetricSuperType
    end
    column(tab) = length(tab.row_lengths) > 1 && all(==(1), tab.row_lengths)
    for t in ts
        t isa AntisymMetricSuperType && return true
        root, inds = t, indices(t)
        # derivative chains read as _zero_factor reads them
        if t isa DerivativeSuperType && !(t isa VariationalSuperType)
            chn = get_operator_chain(t, DerivativeSuperType)
            any(op -> isodd(op_grading(op)), chn) && return true
            r = isTensor(operand(chn[end]))
            r === nothing || (root = r)
            any(op -> any(antisym, op_indices(op)) || any(column, tableaux(op)), chn) && return true
            inds = indices(root)
        end
        any(column, tableaux(root)) && return true
        (isodd(grading(t)) || any(antisym, inds)) && return true
    end
    return false
end

function _symmetry_vanishes(tt::TensorTerm, budget::Int)
    ts = terms(tt)
    (isempty(ts) || !_sign_possible(ts)) && return false
    dums = dummy_uids(tt)
    zf = _ZeroFactor[_zero_factor(ts[i], i) for i in eachindex(ts)]
    orient = _zero_possible(zf, ts, dums)
    orient === nothing && return false
    G = _zero_graph(zf, orient)
    n = G.n
    adj2 = vcat(G.adj, [[w + n for w in G.adj[v]] for v in 1:n])
    bud = Ref(budget)
    colbase = copy(G.col0)
    buf = similar(colbase)
    tab = zeros(UInt, nextpow(2, 4n))       #room for both views at half load
    depth = 0
    while true
        cur = _zero_refine!(copy(colbase), G.adj, buf, tab)
        c = _zero_classes!(tab, cur, 1:n)[2]
        c === nothing && return false
        v = findfirst(u -> cur[u] == c, 1:n)
        tag = hash(depth, UInt(0x42415345))
        gens = Vector{Int}[]
        orbit = Set{Int}(v)
        for w in 1:n
            (w != v && cur[w] == c && !(w in orbit)) || continue
            colA, colB = copy(colbase), copy(colbase)
            colA[v] = tag; colB[w] = tag
            π = _zero_iso(colA, colB, G, adj2, bud, tab)
            π === :budget && return false
            π === nothing && continue
            _zero_sign(π, G, tt) == -1 && return true
            push!(gens, π)
            # v's orbit so far needs no search
            todo = collect(orbit)
            while !isempty(todo)
                u = pop!(todo)
                for g in gens
                    x = g[u]
                    x in orbit || (push!(orbit, x); push!(todo, x))
                end
            end
        end
        colbase[v] = tag
        depth += 1
    end
end

# independent components from symmetric and antisymmetric classes (mixed counts as none: only
# over-counts); nothing in a symbolic dimension
function _independent_components(t::TensorSuperType)
    inds = indices(t)
    all(p -> p[1].index_set.range isa Int, inds) || return nothing
    N = big(1)
    cls = _slot_classes(t)
    seen = Set{Int}()
    for a in eachindex(inds)
        n = inds[a][1].index_set.range
        if cls === nothing || cls[2][a] == 0
            N *= n
        elseif !(cls[1][a] in seen)
            push!(seen, cls[1][a])
            m = count(==(cls[1][a]), cls[1])
            N *= cls[2][a] == 1 ? binomial(big(n + m - 1), m) : binomial(big(n), m)
        end
    end
    return N
end

# more copies of an odd tensor than its independent components: the product vanishes
function _grassmann_count_vanishes(ts)
    groups = Dict{UInt,Tuple{Int,TensorSuperType}}()
    for t in ts
        (t isa OperatorSuperType || t isa MatrixSuperType) && continue
        isodd(grading(t)) || continue
        any(p -> isLightcone(p[1]), indices(t)) && continue
        k = _factor_identity(t)
        c, f = get(groups, k, (0, t))
        groups[k] = (c + 1, f)
    end
    return any(((c, f),) -> (N = _independent_components(f); N !== nothing && c > N), values(groups))
end

# zero test; metrics, forms and deltas contracted first so none hides a symmetry
function _term_vanishes(tt::TensorTerm, budget::Int)
    isempty(terms(tt)) && return false
    _grassmann_count_vanishes(terms(tt)) && return true
    any(_keeps_levels, terms(tt)) || return _symmetry_vanishes(tt, budget)
    C = eliminate_kronecker(contract_metrics(eliminate_epsilon(TensorExpression(tt)), Metric))
    isZeroTens(C) && return true
    return all(p -> _symmetry_vanishes(p[2], budget), summands(TensorExpression(C)))
end

"""
    drop_zeros(T; budget=200_000)

Drop the terms of `T` that vanish identically: a symmetry (copies exchanged, tableaux, commuting
partials, dummies, metric turns) maps them to minus themselves, or a Grassmann-odd tensor has more
copies than components. A term whose search exceeds `budget` steps is kept.
"""
function drop_zeros(T::TensorExpression; budget::Int=DEFAULT_ZERO_BUDGET)
    s = summands(T)
    # per term, threaded
    vanishes = _tmap(p -> _term_vanishes(p[2], budget), s)
    out = CoeffPair[s[k] for k in eachindex(s) if !vanishes[k]]
    return isempty(out) ? zero() : TensorExpression(out)
end
drop_zeros(T::Tensorial; kw...) = drop_zeros(TensorExpression(T); kw...)
