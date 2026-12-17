###########################################################################

# Native Julia replacement for the PyCall + networkx graph isomorphisms we used to use.
#replacements:
#   ISO.is_isomorphic()        ->  is_isomorphic(ISO)
#   ISO.isomorphisms_iter()    ->  isomorphisms_iter(ISO)   (yields Dict{Int,Int})
###########################################################################

import Graphs
import Graphs: add_edge!            # method for _GraphBuilder
const _GE = Graphs.Experimental

# ------------------------------------------------------------------
# new graph struct

"""
A multigraph in flat arrays: `v`'s neighbours `nbr[off[v]+1:off[v+1]]` (0 unused), codes `wts`.
"""
mutable struct LabeledMultiGraph
    ids::Vector{Int}
    col::Vector{UInt}
    off::Vector{Int}
    nbr::Vector{Int}
    wts::Vector{UInt64}
    skel::Union{Nothing,Graphs.SimpleGraph{Int}} # unweighted skeleton handed to vf2, built on demand
end

Base.copy(g::LabeledMultiGraph) = LabeledMultiGraph(copy(g.ids), copy(g.col), copy(g.off), copy(g.nbr), copy(g.wts), nothing)

"""
A weight's code: 8 bits per weight in -2:5, so a multiset's code is the sum.
"""
function _wcode(w::Real)
    (isinteger(w) && -2 <= w <= 5) || throw(ArgumentError("graph edge weight $w is not one of -2:5"))
    return UInt64(1) << (8 * (Int(w) + 2))
end
@inline _has_wcode(c::UInt64, w::Real) = (c >> (8 * (Int(w) + 2))) & 0xff != 0

"""
A graph being built (nodes, edges and their codes); `LabeledMultiGraph(b)` makes it.
"""
struct _GraphBuilder
    ids::Vector{Int}
    names::Vector{UInt}
    loops::Vector{UInt64}
    eu::Vector{Int}
    ev::Vector{Int}
    ec::Vector{UInt64}
end
_GraphBuilder(nnodes::Int, nedges::Int) = _GraphBuilder(sizehint!(Int[], nnodes), sizehint!(UInt[], nnodes),
    sizehint!(UInt64[], nnodes), sizehint!(Int[], nedges), sizehint!(Int[], nedges), sizehint!(UInt64[], nedges))

"""
A new node named by the hash `name`, numbered after the last; returns its number.
"""
function add_node!(b::_GraphBuilder, id::Integer, name::UInt)
    push!(b.ids, Int(id))
    push!(b.names, name)
    push!(b.loops, UInt64(0))
    return length(b.ids)
end

"""
    add_edge!(b, u, v, weight, times=1)

An edge `u`-`v`, `times` over, beside any already there; a self-loop goes into the node colour.
"""
function add_edge!(b::_GraphBuilder, u::Int, v::Int, weight::Real, times::Int=1)
    c = times * _wcode(weight)
    if u == v
        b.loops[u] += c
    else
        push!(b.eu, u)
        push!(b.ev, v)
        push!(b.ec, c)
    end
    return b
end

function LabeledMultiGraph(b::_GraphBuilder)
    n = length(b.ids)
    col = b.names                  #hashed in place with the self-loops: the builder is spent once its graph is made
    @inbounds for v in 1:n
        col[v] = hash(col[v], b.loops[v])
    end
    off = zeros(Int, n + 1)
    @inbounds for e in eachindex(b.eu)
        off[b.eu[e]+1] += 1
        off[b.ev[e]+1] += 1
    end
    @inbounds for v in 1:n
        off[v+1] += off[v]
    end
    nbr = zeros(Int, off[n+1])
    wts = zeros(UInt64, off[n+1])
    len = zeros(Int, n)
    @inbounds for e in eachindex(b.eu)
        _join!(nbr, wts, off, len, b.eu[e], b.ev[e], b.ec[e])
        _join!(nbr, wts, off, len, b.ev[e], b.eu[e], b.ec[e])
    end
    return LabeledMultiGraph(b.ids, col, off, nbr, wts, nothing)
end

# join v to u by code c, adding to an existing edge
@inline function _join!(nbr, wts, off, len, u, v, c)
    s = off[u]
    @inbounds for k in (s+1):(s+len[u])
        nbr[k] == v && (wts[k] += c; return)
    end
    @inbounds len[u] += 1
    @inbounds nbr[s+len[u]] = v
    @inbounds wts[s+len[u]] = c
    return
end

# the code of the edge between nodes u and v, 0 for none
@inline function _edge_code(g::LabeledMultiGraph, u::Int, v::Int)
    @inbounds for k in (g.off[u]+1):g.off[u+1]
        g.nbr[k] == v && return g.wts[k]
    end
    return UInt64(0)
end

# the weights an edge code holds, in order
_weights(c::UInt64) = [w for w in -2:5 for _ in 1:Int((c >> (8 * (w + 2))) & 0xff)]

"Text dump replacement for the old matplotlib `draw_ind_graph` (debug only)."
function draw_ind_graph(g::LabeledMultiGraph)
    println("nodes:")
    for (v, id) in enumerate(g.ids)
        println("  ", id, "  colour=", repr(g.col[v]))
    end
    println("edges:")
    for u in eachindex(g.ids), k in (g.off[u]+1):g.off[u+1]
        v = g.nbr[k]
        v > u || continue
        println("  ", g.ids[u], " -- ", g.ids[v], "  weights=", _weights(g.wts[k]))
    end
end

# -------------------------------------------------------
# isomorphism check

function _skeleton(g::LabeledMultiGraph)
    g.skel === nothing || return g.skel
    sg = Graphs.SimpleGraph(length(g.ids))
    for u in eachindex(g.ids), k in (g.off[u]+1):g.off[u+1]
        v = g.nbr[k]
        v > u && Graphs.add_edge!(sg, u, v)
    end
    g.skel = sg
    return sg
end

"""
Holds the two graphs of an isomorphism problem.  Mappings run
`gsource -> gtarget`, matching the old `nx.GraphMatcher(g2, g1)` direction.
"""
struct TensorGraphIso
    gsource::LabeledMultiGraph
    gtarget::LabeledMultiGraph
    ssource::Graphs.SimpleGraph{Int}
    starget::Graphs.SimpleGraph{Int}
end

"Same call signature as before: mappings go from `g2`'s ids to `g1`'s ids."
find_tensor_graph_iso(g1::LabeledMultiGraph, g2::LabeledMultiGraph) =
    TensorGraphIso(g2, g1, _skeleton(g2), _skeleton(g1))

# vertex colour = (name, self-loop weight multiset); edge colour = weight multiset
_vrel(I::TensorGraphIso) = (u, v) -> I.gsource.col[u] == I.gtarget.col[v]

_erel(I::TensorGraphIso) = (e1, e2) ->
    _edge_code(I.gsource, Graphs.src(e1), Graphs.dst(e1)) == _edge_code(I.gtarget, Graphs.src(e2), Graphs.dst(e2))

# the number of distinct neighbours of each node
_degrees(g::LabeledMultiGraph) = [count(k -> g.nbr[k] != 0, (g.off[v]+1):g.off[v+1]) for v in eachindex(g.ids)]

# pre-filter before VF2 algo - automatically reject things that cant be iso
function _quick_reject(gs::LabeledMultiGraph, gt::LabeledMultiGraph)
    length(gs.ids) == length(gt.ids) || return true
    length(gs.nbr) == length(gt.nbr) || return true               # every weight of every edge, twice
    count(!iszero, gs.nbr) == count(!iszero, gt.nbr) || return true   # every edge, twice
    sort(gs.col) == sort(gt.col) || return true
    sort!(_degrees(gs)) == sort!(_degrees(gt)) || return true
    return false
end

function is_isomorphic(I::TensorGraphIso)
    _quick_reject(I.gsource, I.gtarget) && return false
    return _GE.has_isomorph(I.ssource, I.starget;
        vertex_relation=_vrel(I), edge_relation=_erel(I))
end

"""
    isomorphisms_iter(I) -> iterator of Dict{Int,Int}

Apply iso. Each dict maps original node ids of g2 to original node
ids of g1, exactly like networkx's `isomorphisms_iter`.
"""
function isomorphisms_iter(I::TensorGraphIso)
    _quick_reject(I.gsource, I.gtarget) && return (Dict{Int,Int}() for _ in 1:0)
    ch = _GE.all_isomorph(I.ssource, I.starget;
        vertex_relation=_vrel(I), edge_relation=_erel(I))
    return (Dict{Int,Int}(I.gsource.ids[a] => I.gtarget.ids[b] for (a, b) in m)
            for m in ch)
end

# -------------------------------------------------------------
# util

"""
Extracts the powers (p2,p3) from a number 2^{p2}3^{p3}
"""
function factor_2_3(n::Int)
    n < 1 && error("n must be positive")
    n2 = 0
    n3 = 0
    while iseven(n)
        n >>>= 1
        n2 += 1
    end
    while n % 3 == 0
        n ÷= 3
        n3 += 1
    end
    n == 1 || error("has primes other than 2 and 3")
    return n2, n3
end

"""
    edges_with_weight(g, vertex_id, target_weight)

Original ids of neighbours connected to `vertex_id` by at least one edge
carrying `target_weight` (self-loops excluded).
"""
function edges_with_weight(g::LabeledMultiGraph, vertex_id::Integer, target_weight::Real)
    out = Int[]
    v = something(findfirst(==(Int(vertex_id)), g.ids), 0)
    v == 0 && return out
    for k in (g.off[v]+1):g.off[v+1]
        u = g.nbr[k]
        u != 0 && _has_wcode(g.wts[k], target_weight) && push!(out, g.ids[u])
    end
    return out
end

@inline _has_weight(g::LabeledMultiGraph, a::Int, b::Int, w::Real) = _has_wcode(_edge_code(g, a, b), w)

"""
    wl_colours(g) -> Vector{UInt}

Weisfeiler-Leman colour refinement. vf2 can only exclude a candidate pairing that
its vertex relation rejects, and the raw labelling is coarse. Iterates. Cells that survive
refinement
are genuinely interchangeable slots of a symmetric tensor.

Computed once per graph and reused across every comparison that graph takes part in.
"""
function wl_colours(g::LabeledMultiGraph)
    col = copy(g.col)
    return _refine_colours!(col, similar(col), similar(col), g.off, g.nbr, g.wts)
end

"""
Invariant hash from an already-computed refinement, unequal ones prove non-isomorphism.
"""
invariant_from(col::Vector{UInt}) = hash(sort(col))

"""
    graph_invariant(g) -> UInt

A hash that isomorphic graphs always agree on, used to reject pairs before paying for the full
isomorphism search.
"""
function graph_invariant(g::LabeledMultiGraph)
    return invariant_from(wl_colours(g))
end

"""
    find_weighted_square(g) -> Bool

True iff the graph contains a 4-cycle whose consecutive edges carry
weights `-1, 2, 1, 2` (up to rotation/reflection). This corresponds to terms that are equal to  zero(), since symmetric contracted against antisymmetric.
 Direct search this time instead of the old DFS.
With `T`, a square in a term holding an operator counts only where levels allow (`_square_holds`).
"""
function find_weighted_square(g::LabeledMultiGraph, T::Union{Nothing,TensorTerm}=nothing)
    n = length(g.ids)
    @inbounds for a in 1:n, k1 in (g.off[a]+1):g.off[a+1]
        b = g.nbr[k1]
        (b != 0 && _has_wcode(g.wts[k1], -1)) || continue
        for k2 in (g.off[b]+1):g.off[b+1]
            c = g.nbr[k2]
            (c != 0 && c != a && _has_wcode(g.wts[k2], 2)) || continue
            for k3 in (g.off[c]+1):g.off[c+1]
                d = g.nbr[k3]
                (d != 0 && d != a && d != b && _has_wcode(g.wts[k3], 1)) || continue
                _has_weight(g, d, a, 2) && (T === nothing || _square_holds(g, T, a, b, c, d)) && return true
            end
        end
    end
    return false
end

"""
Whether the square `a b c d` holds at `T`'s levels (always, in a term without an operator).
"""
function _square_holds(g::LabeledMultiGraph, T::TensorTerm, a, b, c, d)
    any(t -> t isa OperatorSuperType, terms(T)) || return true
    inds = indices(T)
    slot(v) = inds[(g.ids[v] - 1) ÷ 2]                   #a slot's node is numbered 2k + 1, k its place in T
    la, lb, lc, ld = slot(a)[2], slot(b)[2], slot(c)[2], slot(d)[2]
    la == lb && lc == ld && return true
    (la != lb && lc != ld) || return false
    orient = _orientable_dummies(terms(T), dummy_uids(T), true)
    return orient !== nothing && (slot(b)[1].uid in orient || slot(d)[1].uid in orient)
end

"""
True when a permutation of a term's factors only exchanges factors that are free to commute.
Only matrices can fail `can_swap`, so this costs nothing for ordinary tensor expressions.
"""
function perm_respects_commutation(perm_dict::Dict{Int,Int}, tt::TensorTerm)
    ts = terms(tt)
    n = length(ts)
    @inbounds for i in 1:(n-1)
        _matrix_valued(ts[i]) || continue
        for j in (i+1):n
            _matrix_valued(ts[j]) || continue
            # the pair is exchanged exactly when the permutation inverts their relative order
            if perm_dict[i] > perm_dict[j] && !can_swap(ts[i], ts[j])
                return false
            end
        end
    end
    return true
end

"""
Finds the overall sign change when permuting graded tensors with a particular perm.
Returns 0 if even number fermionic exchanges, 1 if odd number
"""
function perm_grading(perm_dict::Dict{Int,Int}, tt::TensorTerm)
    n = length(tt.terms)
    # Initialize inversion count
    inv_count = 0
    # Loop over each pair of indices in the original permutation
    for i in 1:(n-1)
        for j in (i+1):n
            # Check if the elements are in reverse order in the permutation (i.e., an inversion)
            # println(perm_dict)
            if perm_dict[i] > perm_dict[j]
                # Check if the grading of elements at i and j are different
                if _exchange_grade(tt.terms[i], tt.terms[j]) == 1
                    inv_count += 1
                end
            end
        end
    end
    # If the number of inversions is even, return true (even permutation), else false (odd permutation)
    return inv_count % 2 # to then do (-1)^perm_grading

end
# =====================================================================
#  Equality checkers
# =====================================================================

"""
Potentially faster do_swaps that doesn't require explicitly computing all symmetries of the tableau.
"""
function do_swaps(T1::TensorSuperType, patt::OrderedSet, movers::Dict)
    if length(patt) <= 1
        return 1 - length(patt)
    end

    orig_inds = [first(p) for p in indices(T1)]
    target_inds = copy(orig_inds)
    for (pos, idx) in movers
        try
            target_inds[pos] = idx
        catch e
            @show T1
            @show patt
            @show movers
            rethrow(e)
        end
    end
    rho = derive_rho(orig_inds, target_inds)
    rho === nothing && return 0
    for tab in tableaux(T1)
        kind = permutation_kind(tab, rho)
        kind === :row && return 1
        kind === :col && return -1
        kind === :identity && return 1
    end
    return 0
end

# the "simple algo" in question
function dumless_same_tensor_mod_syms(T1::TensorSuperType, T2::TensorSuperType)
    #new version to use the tableau swapping algo, which should be more general and work for any symmetries
    # (sign, new_inds) = find_canonical_rep(T)(T1) #just to make sure the tableaux are in the correct order, since the swapping algo relies on this. also should be a no-op
    (sign1, new_inds1) = find_canonical_rep(T1)
    (sign2, new_inds2) = find_canonical_rep(T2)
    return new_inds1 == new_inds2 ? sign1 * sign2 : 0
end

# the "simple algo" in question (again)
function to_dumless_same_tensor_mod_syms(T1::TensorSuperType, T2::TensorSuperType)
    #name,indpos
    inds1 = get_index_index(T1)
    dums1 = dummies(T1)
    dums2 = dummies(T2)
    inds2 = get_index_index(T2)
    inds1 = OrderedSet([pair for pair in (inds1) if !(pair[1] in dums1)])
    inds2 = OrderedSet([pair for pair in (inds2) if !(pair[1] in dums2)])
    needperm1 = setdiff(inds1, inds2) #indices of T1 that don't match T2
    needperm2 = setdiff(inds2, inds1) #indices of T2 that don't match T1
    inds_to_move = index_index_to_dict(needperm2)
    out = do_swaps(T1, needperm1, inds_to_move)
    return out
end

"""Special op version."""
function same_tensor_mod_syms(O1::OperatorSuperType, O2::OperatorSuperType)
    #names don't match
    if name(O1) != name(O2) || function_of(O1) != function_of(O2)
        return (false, 0)
    end
    return signed_equals(O1, O2)
end

function same_tensor_mod_syms(T1::TensorSuperType, T2::TensorSuperType)
    if !(typeof(T1) <: OperatorSuperType && typeof(T2) <: OperatorSuperType) && (typeof(T1) != typeof(T2) || name(T1) != name(T2) || function_of(T1) != function_of(T2) || tableaux(T1) != tableaux(T2) || labels(T1) != labels(T2) || _extra_identity(T1) != _extra_identity(T2))
        return (false, 0)
    end
    dums1 = dummies(T1)
    dums2 = dummies(T2)
    #if we dont need to worry about dummies, do simple algo
    if isempty(dums1) && isempty(dums2)
        # println("no dummies")
        out = dumless_same_tensor_mod_syms(T1, T2)
        if out != 0
            return (true, out)
        end
    else
        out = same_tensor_mod_dummies(T1, T2)
        if out != 0
            return (true, out)
        end
    end
    return (false, 0)
end

"""
Vertex colour for a tensor node in the isomorphism graph (encodes distinguishing properties)
"""
function _graph_vertex_name(t)
    ex = _extra_identity(t)
    ls = labels(t)
    # coordinates after a NUL (sorts first), so names keep their order
    fo = function_of(t)
    if ex === nothing && isempty(ls) && length(fo) <= 1          # the common case, built as one string
        return isempty(fo) ? string(nameof(typeof(t)), ":", name(t)) : string(nameof(typeof(t)), ":", name(t), "\0", fo[1].name)
    end
    base = string(nameof(typeof(t)), ":", name(t))
    ex === nothing || (base = string(base, "|", _identity_string(ex)))
    isempty(ls) || (base = string(base, "|", _labels_string(ls)))
    isempty(fo) && return base
    return string(base, "\0", _identity_string(fo))
end

"""
An operator's name with labels and `_extra_identity`: its graph colour and relation key.
"""
function _identified_name(o)
    ex, ls = _extra_identity(o), labels(o)
    nm = isempty(ls) ? name(o) : string(name(o), "|", _labels_string(ls))
    return ex === nothing ? nm : string(nm, "\0", _identity_string(ex))
end

_labels_string(ls) = join((string(l[1], l[2] === upper ? "^" : "_") for l in ls), ",")

# writes an extra identity as a string, coordinates by name
_identity_string(ex) = ex isa AbstractVector{<:CoordinateSuperType} ? join((c.name for c in ex), ",") : string(ex)

"""
Whether the graph models every factor: each operator chain ends on a single tensor.
"""
function _graph_models(tt::TensorTerm)
    for t in terms(tt)
        t isa OperatorSuperType || continue
        isTensor(operand(get_operator_chain(t)[end])) === nothing && return false
    end
    return true
end

"""
Explicitly construct a labeled graph from a tensor term.
"""
function construct_tensorterm_graph(T1::TensorTerm, debug=false)
    # sized up front: a node per factor and slot, ~2 edges a slot (grows if needed)
    _nt = length(terms(T1))
    inds = indices(T1)
    _ni = length(inds)
    g1 = _GraphBuilder(_nt + _ni, 2 * _ni)
    node_counter = 0
    # a dummy named by its set only; slots scanned one by one (cheaper than `dummies` here)
    dk = Int[k for k in eachindex(inds) if _is_dummy_at(inds, k)]
    dums = IndexTypes[inds[k][1] for k in dk]
    isdum = _dummy_test(dums)
    slot = zeros(Int, _ni)          # the node of each slot, numbered as the term's indices are
    # slot k's node: by its set for a dummy, else its name, plus place p if no symmetry
    function slot!(k, idx, p=0)
        k > length(slot) && append!(slot, zeros(Int, k - length(slot)))
        c = isdum(idx) ? hash(idx.index_set.name, _DUMMY_NODE) : hash(idx.name)
        slot[k] = add_node!(g1, 2k + 1, p == 0 ? c : hash(p, c))
    end
    # tableau edges between a factor's slots, from k0 + 1
    function tableau_edges!(tabs, k0)
        for tab in tabs
            adm = tab.adj_matrix::Base.Matrix{Int}
            dims = size(adm, 1)
            for i in 1:dims, j in (i+1):dims
                add_edge!(g1, slot[k0+i], slot[k0+j], adm[i, j])
            end
        end
    end

    for t1pl in 1:length(terms(T1))
        tens1 = T1.terms[t1pl]

        if typeof(tens1) <: OperatorSuperType
            chn = get_operator_chain(tens1)
            opv = Vector{Int}(undef, length(chn))     # the node of each operator of the chain
            for ch in 1:length(chn)
                opp = chn[ch]
                # prime-power decomposition to assign unique ids to op nodes
                opv[ch] = add_node!(g1, -2^t1pl * 3^ch, hash(_identified_name(opp)))
                oi = op_indices(opp)
                for indexx in 1:length(oi)
                    add_edge!(g1, opv[ch], slot!(node_counter + indexx, oi[indexx][1]), 0)
                end
                tableau_edges!(tableaux(opp), node_counter)      #its own symmetry, over its own slots
                if ch > 1
                    for bk in 1:(ch-1)
                        add_edge!(g1, opv[bk], opv[ch], 3)
                    end
                end
                node_counter += length(oi)

                oprnd = operand(chn[ch])
                singl = isTensor(oprnd)
                if !(singl === nothing)
                    if ch == length(chn)   # last operator in chain: add operand node
                        ov = add_node!(g1, 2 * t1pl, hash(_graph_vertex_name(singl)))
                        for bk in 1:ch
                            add_edge!(g1, opv[bk], ov, 3)
                        end
                        si = indices(singl)
                        for indexx in 1:length(si)
                            add_edge!(g1, ov, slot!(node_counter + indexx, si[indexx][1]), 0)
                        end
                        tableau_edges!(tableaux(singl), node_counter)
                        node_counter += length(si)
                    end
                end
            end
        else
            fv = add_node!(g1, 2 * t1pl, hash(_graph_vertex_name(tens1)))
            ti = indices(tens1)
            # no symmetry: slots tagged by place, sparing the search; not δ, metric, ϵ (own signs)
            pos = length(ti) > 1 && isempty(tableaux(tens1)) && !_keeps_levels(tens1)
            for indexx in 1:length(ti)
                add_edge!(g1, fv, slot!(node_counter + indexx, ti[indexx][1], pos ? indexx : 0), 0)
            end
            # δ symmetric only over a symmetric metric: the level swap's sign is not in the tableau
            tens1 isa KroneckerSuperType && _pair_flip_sign(ti[1][1].index_set) != 1 &&
                (node_counter += length(ti); continue)
            tableau_edges!(tableaux(tens1), node_counter)
            node_counter += length(ti)
        end
    end
    # dummy contractions, from each end: an edge of weight 2 and a -2 self-loop on the raised end
    if debug
        println("dummies")
        println(T1)
        println(inds)
        println(dums)
    end
    # match dummy ends by uid, unless a nameless set or a pattern makes `==` read names
    byuid = all(k -> inds[k][1] isa Index && !isempty(inds[k][1].index_set.name), dk)
    du = UInt64[inds[k][1].uid for k in dk]
    # with an operator, turnable pairs are held without levels; the comparison counts their signs
    orient = byuid && !isempty(du) && any(t -> t isa OperatorSuperType, terms(T1)) ?
             _orientable_dummies(terms(T1), Set{UInt64}(du), true) : nothing
    for i in eachindex(dk), j in (i+1):length(dk)
        x, y = dk[i], dk[j]
        (byuid ? du[i] == du[j] : inds[x][1] == inds[y][1]) || continue
        # a node for a slot no factor made
        slot[x] == 0 && (slot[x] = add_node!(g1, 2x + 1, hash("")))
        slot[y] == 0 && (slot[y] = add_node!(g1, 2y + 1, hash("")))
        add_edge!(g1, slot[x], slot[y], 2, 2)
        orient !== nothing && du[i] in orient && continue
        k = inds[x][2] == upper ? x : y          #read from x
        add_edge!(g1, slot[k], slot[k], -2)
        k = inds[y][2] == upper ? y : x          #read from y
        add_edge!(g1, slot[k], slot[k], -2)
    end

    return LabeledMultiGraph(g1)
end

const _DUMMY_NODE = UInt(0x2218)          #tags a dummy's node name, its set's name, apart from any index's name

# idx in `dums`? By uid, unless a nameless set or a pattern makes `==` read names
function _dummy_test(dums)
    mask, uids, wild = UInt64(0), UInt64[], false
    for d in dums
        mask |= _bit(d)
        push!(uids, d.uid)
        (d isa Index && !isempty(d.index_set.name)) || (wild = true)
    end
    return let mask = mask, uids = uids, wild = wild, dums = dums
        idx -> (wild || !(idx isa Index) || isempty(idx.index_set.name)) ? idx in dums :
               (mask & _bit(idx) != 0 && idx.uid in uids)
    end
end

function same_tensorterm_mod_syms(T1::TensorTerm, T2::TensorTerm, debug=false)
    eq, gr = same_tensorterm_mod_syms_grade(T1, T2, debug)
    return eq && gr == 1
end

"""
Grading is the sign flip to turn T2 into T1.
"""
function same_tensorterm_mod_syms_grade(T1::TensorTerm, T2::TensorTerm, debug=false;
                                        g1=nothing, g2=nothing, ws1=nothing, ws2=nothing)
    length(terms(T1)) == length(terms(T2)) || return (false, 0)
    if free_indices(T1) != free_indices(T2)
        return (false, 0)
    end
    # operands the graph cannot hold: compare canonical keys (hard_merge checked already)
    if g1 === nothing && g2 === nothing && !(_graph_models(T1) && _graph_models(T2))
        s1, k1, _ = canonical_signature(T1, true)
        s2, k2, _ = canonical_signature(T2, true)
        return (k1 == k2 && s1 != 0 && s2 != 0) ? (true, s1 * s2) : (false, 0)
    end
    # A caller comparing one term against many can build each graph once and pass it in.
    g1 === nothing && (g1 = construct_tensorterm_graph(T1))
    g2 === nothing && (g2 = construct_tensorterm_graph(T2))
    if debug
        draw_ind_graph(g1)
        draw_ind_graph(g2)
    end
    ISO = find_tensor_graph_iso(g1, g2)
    # Only the weighted-square shortcut needs isomorphism established up front
    if (ws2 === nothing ? find_weighted_square(g2, T2) : ws2) &&
       (ws1 === nothing ? find_weighted_square(g1, T1) : ws1)
        return is_isomorphic(ISO) ? (true, 1) : (false, 0)
    end
    i1, i2 = indices(T1), indices(T2)
    # only terms with an operator hold pairs without levels
    turns = any(t -> t isa OperatorSuperType, terms(T2))
    #usually just 1, sometimes 2. biggest ive seen is 12.
    for isom_map in isomorphisms_iter(ISO)
        # decode the graph id scheme back into term/index/operator positions
        filtered_even = Dict(k ÷ 2 => v ÷ 2 for (k, v) in isom_map
                                                if k > 0 && v > 0 && iseven(k) && iseven(v))
        # filtered_odd = Dict((k - 1) ÷ 2 => (v - 1) ÷ 2 for (k, v) in isom_map
        #                                                    if k > 0 && v > 0 && isodd(k) && isodd(v))
        # filtered_odd_undiv = Dict(k => v for (k, v) in isom_map
        #                                      if k > 0 && v > 0 && isodd(k) && isodd(v))
        
        #faster deriving 
        filtered_odd_undiv = Dict(k => v for (k, v) in isom_map if k > 0 && v > 0 && isodd(k) && isodd(v))
        filtered_odd = Dict((k-1)÷2 => (v-1)÷2 for (k, v) in filtered_odd_undiv)

        filtered_nega = Dict(-k => -v for (k, v) in isom_map if k < 0 && v < 0)
        filtered_ops = Dict(factor_2_3(k) => factor_2_3(v) for (k, v) in filtered_nega)

        TT2 = copy_owned(T2) ## safe to hard-reassign on indices
        sign = 1
        flag = false
        treeswaps = Dict{Int,Int}()

        for ((t2, c2), (t1, c1)) in filtered_ops
            if get!(treeswaps, t2, t1) != t1
                println("Nested operators are switching trees!")
                flag = true
                break
            end
            # only partials may move, within their chain; swap and sign are checked below
            c2 == c1 && continue
            chain = get_operator_chain(TT2.terms[t2], PartialDerivative)
            if !(chain[1] isa PartialDerivative) || max(c1, c2) > length(chain)
                flag = true
                break
            end
        end
        flag && continue
        # a levelless pair may land turned over: take T1's levels, at the metric's sign
        if turns
            for k in eachindex(i2)
                i2[k][2] == upper || continue
                m = get(filtered_odd_undiv, 2k + 1, 0)
                (m != 0 && i1[(m - 1) ÷ 2][2] == lower) || continue
                s = _pair_flip_sign(i2[k][1].index_set)
                s == 0 && (flag = true; break)
                sign *= s
            end
            flag && continue
        end
        # reassign dummies so they match T1
        counter = 0
        for termid in 1:length(TT2.terms)
            ttensor = TT2.terms[termid]
            for indid in 1:length(indices(ttensor))
                wgtd = edges_with_weight(g2, 2 * (indid + counter) + 1, 2)
                if !isempty(wgtd)
                    if typeof(TT2.terms[termid]) <: OperatorSuperType
                        ind_id_counter = indid
                        nested = isTensor(TT2.terms[termid])
                        while (isTensor(nested) isa OperatorSuperType) &&
                            length(op_indices(isTensor(nested))) < ind_id_counter
                            ind_id_counter -= length(op_indices(isTensor(nested)))
                            nested = operand(isTensor(nested))
                        end
                        if (isTensor(nested) isa OperatorSuperType)
                            op_indices(isTensor(nested))[ind_id_counter] =
                                indices(T1)[Integer((filtered_odd_undiv[2*(indid+counter)+1] - 1) // 2)]
                        else
                            indices(isTensor(nested))[ind_id_counter] =
                                indices(T1)[Integer((filtered_odd_undiv[2*(indid+counter)+1] - 1) // 2)]
                        end
                    else
                        indices(TT2.terms[termid])[indid] =
                            indices(T1)[Integer((filtered_odd_undiv[2*(indid+counter)+1] - 1) // 2)]
                    end
                else
                    continue
                end
            end
            counter += length(indices(ttensor))
        end
        update_indices!(TT2)
        filtered_even = merge!(filtered_even, treeswaps)
        # the graph does not record commutation relations, reject invalid swaps
        perm_respects_commutation(filtered_even, TT2) || continue
        tens_grad = perm_grading(filtered_even, TT2)
        newts = Vector{TensorSuperType}(undef, length(TT2.terms))
        for perm_pair in filtered_even
            newts[perm_pair[2]] = TT2.terms[perm_pair[1]]
        end
        newtenter = TensorTerm(newts)
        newinds = Vector{Pair{IndexTypes,IndexPosition}}(undef, length(indices(T2)))
        for perm_pair in filtered_odd
            #removing try catch to allow for compiler optimising
            # try
                newinds[perm_pair[2]] = indices(TT2)[perm_pair[1]]
            # catch e
            #     println("Error occurred while checking isomorphisms: ", e)
            #     g1 = construct_tensorterm_graph(T1, true)
            #     draw_ind_graph(g1)
            # end
        end
        counter = 1
        totgrweight = 1
        flag = false
        for tensid in 1:length(newtenter.terms)
            ntensinds = indices(newtenter.terms[tensid])
            rearrinds = newinds[counter:(counter+length(ntensinds)-1)]
            curtens = terms(newtenter)[tensid]
            comptens = copy(curtens)
            replace_guide = Dict(r => n for (r, n) in zip(ntensinds, rearrinds))
            set_indices_deep!(comptens, replace_guide)

            (same, grweight) = same_tensor_mod_syms(comptens, curtens)
            if !same
                # this isomorphism relies on a symmetry the tensor doesn't have
                flag = true
                break
            end
            totgrweight *= grweight
            counter += length(ntensinds)
        end
        if flag
            continue   # try a different isomorphism
        end
        oversign = totgrweight * ((-1)^tens_grad) * sign
        return (true, oversign)
    end
    return (false, 0)
end


"""
    same_tensor_mod_dummies(T1, T2) -> sign

The sign `s` with `T1 = s T2` up to renaming the dummies of `T2`, or 0 when there is none.

Only dummies are renamed, which is always valid, along with which slot of a contracted pair is raised,
which costs the metric's sign (-1 over an ε). Slots are never moved here: the symmetries the tensor
actually has are left to `dumless_same_tensor_mod_syms`. The term graph only proposes which dummy of
`T2` is which dummy of `T1`; it names the free index a slot holds, so a free index never trades places
with a dummy.
"""
function same_tensor_mod_dummies(T1::TensorSuperType, T2::TensorSuperType)
    typeof(T1) != typeof(T2) && return 0
    name(T1) != name(T2) && return 0   # early exit
    # operators: compare operands too
    T1 isa OperatorSuperType && return ((eq, s) = signed_equals(T1, T2); eq ? s : 0)
    i1, i2 = indices(T1), indices(T2)
    length(i1) != length(i2) && return 0
    labels(T1) != labels(T2) && return 0
    #the slot pairs of each tensor's dummies, as (first slot, second slot)
    slot_pairs = T -> (d = dummies_with_pos_index_pos_ul(T);
                       [(x[1], y[1]) for x in d for y in d if x[2][1] == y[2][1] && x[1] < y[1]])
    pairs1, pairs2 = slot_pairs(T1), slot_pairs(T2)
    length(pairs1) == length(pairs2) || return 0
    #with no tableau no slot may move, so slot p of T2 can only be slot p of T1: no search needed
    if isempty(tableaux(T1)) && isempty(tableaux(T2))
        sgn = 1
        for (p, q) in pairs2
            (p, q) in pairs1 && i1[p][1].index_set === i2[p][1].index_set || return 0
            sgn *= _antisym_contraction_sign(i2[p], i2[q], i1[p][2], i1[q][2])
            sgn == 0 && return 0
        end
        #the pairs agree, so a slot bound in one is bound in the other
        for s in eachindex(i1)
            i1[s] == i2[s] || any(pq -> s == pq[1] || s == pq[2], pairs2) || return 0
        end
        return sgn
    end
    #slot s of a lone tensor is node 2s+1 of its term graph, whose self-loop on each pair's raised slot
    #keeps a raised slot raised: nothing see-saws here, so a renaming costs no sign
    g1, g2 = construct_tensorterm_graph(TensorTerm(T1)), construct_tensorterm_graph(TensorTerm(T2))
    for (k, m) in enumerate(isomorphisms_iter(find_tensor_graph_iso(g1, g2)))   # T2 node => T1 node
        k > 64 && break
        newinds = copy(i2)
        renames = true
        for (p, q) in pairs2
            a, b = (m[2p+1] - 1) ÷ 2, (m[2q+1] - 1) ÷ 2
            #a pair must land on a pair, or T3 below is not a renaming of T2
            i1[a][1] == i1[b][1] || (renames = false; break)
            newinds[p], newinds[q] = i1[a], i1[b]
        end
        renames || continue
        T3 = copy(T2)
        set_indices!(T3, newinds)
        s = dumless_same_tensor_mod_syms(T1, T3)
        s == 0 || return s
    end
    return 0
end

"""
The sign that moving a self-contracted pair `x`, `y` to the levels `px`, `py` costs: 1 when nothing
moves, the metric's exchange sign when an up-down pair see-saws, and 0 otherwise, including over a
metric with no such sign.
"""
function _antisym_contraction_sign(x::Pair, y::Pair, px::IndexPosition, py::IndexPosition)
    x[2] == px && y[2] == py && return 1
    (x[2] != px && y[2] != py && x[2] != y[2]) || return 0
    return _pair_flip_sign(x[1].index_set)
end

