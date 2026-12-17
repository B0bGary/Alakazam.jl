##############################################################################################
# The invariant form: a term is its fields times an invariant tensor; per class (same fields) that
# tensor goes to the first candidate structures independent under the fields' symmetries (tableaux,
# identical fields, traceless traces). Projectors are chains of transpositions, not m! terms
##############################################################################################

const _INVARIANT_GROUPS = Dict{Any,Any}()      #a group's candidates and their contractions, by the group's slots
const _INVARIANT_DUALS = Dict{Any,Any}()       #the contractions with the candidates of a structure that is none of them
const _INVARIANT_FORMS = Dict{Any,Any}()       #a class's projection and the candidates it is written in, by its slots

# invariant factor: a gamma of the algebra, a metric (or form) or a delta
_invariant_factor(t, rep) = t isa GammaTensorSuperType ? (rep !== nothing && _clifford_member(t, rep)) :
                            (t isa MetricSuperType || t isa KroneckerSuperType)

# readable: a Clifford factor, a two-slot metric, form or delta of one set, or a set's ϵ
_readable_invariant(t, rep) = (rep !== nothing && _clifford_member(t, rep)) || _is_set_levi(t, rep) ||
                              (length(indices(t)) == 2 && indices(t)[1][1].index_set === indices(t)[2][1].index_set)

# a set's ϵ (symmetric metric), not the Clifford vectors' (their candidates hold it)
function _is_set_levi(t, rep)
    t isa EpsilonTensorSuperType || return false
    inds = indices(t)
    S = inds[1][1].index_set
    return isequal(length(inds), S.range) && all(p -> p[1].index_set === S, inds) && !S.islightcone && _pair_flip_sign(S) == 1 &&
           (rep === nothing || S !== rep.V)
end

# the tensor at the end of a chain of one-factor operators; nothing otherwise (matrix, sum, product)
function _field_core(t)
    _matrix_valued(t) && return nothing
    t isa OperatorSuperType || return t
    S = summands(operand(t))
    length(S) == 1 || return nothing
    fs = terms(S[1][2])
    length(fs) == 1 || return nothing
    length(indices(fs[1])) == length(indices(t)) - length(op_indices(t)) || return nothing
    return _field_core(fs[1])
end

# a field's slots and the levels the form puts them at: the set's default, a derivative's own the
# other (not under a Bianchi tableau); moved only past derivatives the metric passes
function _field_slots(f)
    inds = indices(f)
    lvls = IndexPosition[p[2] for p in inds]
    isempty(inds) && return inds, lvls
    t, off, outer = f, 0, Any[]
    alike = _bianchi_tableau(f) !== nothing
    while true
        n = t isa OperatorSuperType ? length(op_indices(t)) : length(indices(t))
        if !(t isa OperatorSuperType) || t isa DerivativeSuperType
            for k in 1:n
                S = inds[off + k][1].index_set
                (!S.islightcone && _can_raise_lower(S) && all(O -> _passes_metric(O, S), outer)) || continue
                lvls[off + k] = t isa OperatorSuperType && !alike ? op_pos(S.default_position) : S.default_position
            end
        end
        t isa OperatorSuperType || break
        push!(outer, t)
        off += n
        t = terms(summands(operand(t))[1][2])[1]
    end
    return inds, lvls
end
# does S's metric pass O? (as commutes_with_metric)
_passes_metric(O, S) = O isa DerivativeSuperType &&
                       (metric_compatible(typeof(O), S.metric_type) || isdisjoint(metric_function(S), coord(O)))

# a field on names fixed by sets alone, at the form's levels: equal keys, alike fields
function _field_key(f)
    slots, lvls = _field_slots(f)
    claimed = IndexTypes[]
    ren = Dict{IndexPair,IndexPair}()
    for (p, l) in zip(slots, lvls)
        q = _fresh_index(p[1].index_set, claimed)
        push!(claimed, q)
        ren[p] = q => l
    end
    g = copy(f)
    isempty(ren) || set_indices_deep!(g, ren)
    return g
end

# a term by fields: (class = field keys in order, labels, coefficient × invariant factors over the
# labels, fields over the labels); nothing if the form cannot read it
function _by_fields(@nospecialize(c), tt, rep, free)   #compiled once, whatever the coefficient's type
    ts = terms(tt)
    fi = Int[]
    for (k, t) in enumerate(ts)
        if _invariant_factor(t, rep)
            (_readable_invariant(t, rep) && grading(t) == 0) || return nothing
        else
            (isempty(indices(t)) || _field_core(t) !== nothing) || return nothing
            push!(fi, k)
        end
    end
    keys = TensorSuperType[_field_key(ts[k]) for k in fi]
    strs = string.(keys)
    n = length(fi)
    perm = sortperm(collect(zip(strs, 1:n)))
    # printed alike must be alike, or the order would depend on how the term was written
    for a in 1:(n - 1)
        strs[perm[a]] == strs[perm[a + 1]] && !(keys[perm[a]] == keys[perm[a + 1]]) && return nothing
    end
    # fermion sign of sorting the fields (invariant factors are even)
    pos = invperm(perm)
    s = 1
    for a in 1:n, b in (a + 1):n
        pos[a] > pos[b] && _exchange_grade(ts[fi[a]], ts[fi[b]]) == 1 && (s = -s)
    end
    # labels: each field slot on a fresh name of its set, apart from the free indices
    claimed = IndexTypes[p[1] for p in free]
    labels = IndexPair[]
    for j in 1:n
        for (p, l) in zip(_field_slots(ts[fi[perm[j]]])...)
            q = _fresh_index(p[1].index_set, claimed)
            push!(claimed, q)
            push!(labels, q => l)
        end
    end
    # pairs off the labels, then each field slot to its label by a delta, or by the metric where the
    # level changes (with a form's sign)
    tt2 = rename_dummies_excluded(tt, claimed)
    ts2 = terms(tt2)
    inv = TensorSuperType[ts2[k] for k in eachindex(ts2) if !(k in fi)]
    coef = c * s
    fields = TensorSuperType[]
    li = 0
    for j in 1:n
        f = ts2[fi[perm[j]]]
        ren = Dict{IndexPair,IndexPair}()
        for p in first(_field_slots(f))
            li += 1
            q = labels[li]
            ren[p] = q
            if q[2] == p[2]
                push!(inv, KroneckerDelta([p, q[1] => op_pos(q[2])]))
            else
                g = generate_metric(p, q[1] => p[2])
                g isa AntisymMetricSuperType && (coef *= antisym_contraction(g, 2))
                push!(inv, g)
            end
        end
        if !isempty(ren)
            f = copy(f)
            set_indices_deep!(f, ren)
        end
        push!(fields, f)
    end
    # deltas eliminated; labels and free indices stay
    I = eliminate_kronecker(TensorExpression(TensorTerm(inv)))
    items = isZeroTens(I) ? CoeffPair[] : CoeffPair[CoeffPair(coef * a, t) for (a, t) in summands(I)]
    # class as a Vector: a Tuple's type would recompile all per field mix (~4 s on a first run)
    return (keys[perm], labels, items, fields)
end

# a class's slots (labels at their fields' opposite level, then the free) and groups: Clifford
# (spinor, vector) slots, then each other set by name
function _class_groups(labels, free, rep)
    slots = vcat(IndexPair[q[1] => op_pos(q[2]) for q in labels], free)
    inalg(p) = rep !== nothing && (_is_spinor_index(p, rep) || _is_vector_index(p, rep))
    groups = Any[]
    any(inalg, slots) && push!(groups, (IndexPair[p for p in slots if _is_spinor_index(p, rep)],
                                        IndexPair[p for p in slots if _is_vector_index(p, rep)]))
    for S in sort!(unique([p[1].index_set for p in slots if !inalg(p)]), by=S -> S.name)
        push!(groups, IndexPair[p for p in slots if p[1].index_set === S])
    end
    return slots, groups
end
_group_slots(g) = g isa Tuple ? vcat(g[1], g[2]) : g

# a set's candidates and recipes: each pairing (metric or form at one level, delta across; only
# across if it cannot raise and lower); with `levi`, then ϵ on d slots, the rest paired
function _set_candidates(slots, levi::Bool=false)
    S = slots[1][1].index_set
    pair(x, y) = slots[x][2] == slots[y][2] ? generate_metric(slots[x], slots[y]) : KroneckerDelta([slots[x], slots[y]])
    out, recs = Vector{TensorSuperType}[], Any[]
    for M in _matchings(collect(eachindex(slots)))
        _can_raise_lower(S) || all(((x, y),) -> slots[x][2] != slots[y][2], M) || continue
        push!(out, TensorSuperType[pair(x, y) for (x, y) in M])
        push!(recs, M)
    end
    n, d = length(slots), S.range
    (levi && d isa Int && n >= d && iseven(n - d)) || return out, recs
    for L in combinations(1:n, d), M in _matchings(setdiff(1:n, L))
        fs = _raised_levi(slots[L], IndexTypes[], S, IndexTypes[p[1] for p in slots])
        append!(fs, [pair(x, y) for (x, y) in M])
        push!(out, fs)
        push!(recs, (L, M))
    end
    return out, recs
end

# a pairing permuted by σ: the new pairs, and a form's sign for each pair reversed
function _permuted_pairs(M, σ, slots)
    sgn = 1
    out = Tuple{Int,Int}[]
    for (x, y) in M
        a, b = σ[x], σ[y]
        if a > b
            a, b = b, a
            slots[a][2] == slots[b][2] && (sgn *= _pair_flip_sign(slots[a][1].index_set))
        end
        push!(out, (a, b))
    end
    return sort!(out), sgn
end
# an ϵ candidate permuted: slots sorted with their sign, and its pairs
function _permuted_pairs(rec::Tuple, σ, slots)
    L, M = rec
    img = [σ[x] for x in L]
    o = sortperm(img)
    Mi, s = _permuted_pairs(M, σ, slots)
    return (img[o], Mi), s * permutation_sign(o)
end

# places for a group's slots in `seq` order: the first free place of each level
function _filled_places(seq, slots)
    free = Dict(l => [k for k in eachindex(slots) if slots[k][2] == l] for l in (upper, lower))
    taken = Dict(upper => 0, lower => 0)
    σ = zeros(Int, length(slots))
    for x in seq
        l = slots[x][2]
        taken[l] += 1
        σ[x] = free[l][taken[l]]
    end
    return σ
end
_level_order(slots, x, y) = slots[x][2] == slots[y][2] || slots[x][2] == lower ? (x, y) : (y, x)

# a permutation to the candidate's orbit representative, visiting slots in an order set only by
# what the pairs carry and the levels (pairs by vector subsets, then ϵ, then metrics)
function _canon_clifford(rec, sp, vp)
    pairing, Ws, lev, ms = rec
    key(k) = (length(Ws[k]), sort([sp[x][2] == upper for x in pairing[k]]), sort([vp[w][2] == upper for w in Ws[k]]))
    order = sortperm(collect(eachindex(pairing)), by=k -> (key(k), k))
    sseq = reduce(vcat, (collect(_level_order(sp, pairing[k]...)) for k in order); init=Int[])
    vseq = reduce(vcat, (Ws[k] for k in order); init=Int[])
    lev === nothing || append!(vseq, lev)
    return _filled_places(sseq, sp), _canon_pairs(ms, vp, vseq)
end
# ϵ slots first, then the pairs'
_canon_pairs(rec::Tuple, slots) = _canon_pairs(rec[2], slots, rec[1])
function _canon_pairs(M, slots, seq=Int[])
    seq = copy(seq)
    for (x, y) in sort(M, by=m -> (sort([slots[x][2] == upper for x in m]), m))
        append!(seq, collect(_level_order(slots, x, y)))
    end
    return _filled_places(seq, slots)
end

# a candidate permuted by σ (Clifford: spinor slots first): recipe and sign
_permuted(rec, σ, g, rep) = g isa Tuple ? _permuted_recipe(rec, σ[1:length(g[1])], σ[(length(g[1]) + 1):end] .- length(g[1]), g[1], rep) :
                            _permuted_pairs(rec, σ, g)

# a group's data, cached by slots: candidates' recipes, places, and Gram matrix M[i, k] = ⟨C_i, C_k⟩
# (a row per orbit); nothing if they do not span, past 1000, or a contraction is no number
function _group_data(g, rep, nm; levi::Bool=false)
    slots = _group_slots(g)
    if g isa Tuple
        sp, vp = g
        d = rep.V.range
        (isodd(d) ? (length(sp) <= 2 || d in (3, 5)) : isempty(sp)) || return nothing
        sig = (_rep_key(rep), nm, [p[2] for p in sp], [p[2] for p in vp])
        build = () -> _candidates(sp, vp, rep, nm)
        canon = rec -> (σ = _canon_clifford(rec, sp, vp); vcat(σ[1], σ[2] .+ length(sp)))
        pr, levifree = rep, iseven(d)
    else
        S = g[1][1].index_set
        sig = levi ? (S.name, [p[2] for p in g], :levi) : (S.name, [p[2] for p in g])
        build = () -> _set_candidates(g, levi)
        canon = rec -> _canon_pairs(rec, g)
        pr, levifree = nothing, false
    end
    # rebound: a variable assigned in two branches is boxed once a closure captures it
    stored = let build = build, canon = canon, pr = pr, sig = sig
        _memo(_INVARIANT_GROUPS, sig) do
            C, recs = build()
            n = length(recs)
            (n == 0 || n > 1000) && return nothing
            index = Dict{Any,Int}(r => k for (k, r) in enumerate(recs))
            to = Vector{Tuple{Vector{Int},Int,Int}}(undef, n)       #(σ, the representative, the sign)
            for (i, r) in enumerate(recs)
                σ = canon(r)
                img, s = _permuted(r, σ, g, rep)
                to[i] = (σ, index[img], s)
            end
            reps = sort!(unique(t[2] for t in to))
            rows = Dict{Int,Vector{Any}}()
            for r in reps
                rows[r] = _tmap(k -> _pair_value(C[r], C[k], slots, pr, nm), 1:n)
                # no Gram matrix with a missing pairing or a symbolic dimension
                any(v -> v === nothing || v isa Num, rows[r]) && return nothing
            end
            # symmetric (each form turned twice); Int if all integer
            ints = all(v -> isreal(v) && isinteger(real(v)), (v for r in reps for v in rows[r]))
            M = Base.Matrix{ints ? Int : _CX}(undef, n, n)
            for i in 1:n
                σ, r, s = to[i]
                for k in i:n
                    img, t = _permuted(recs[k], σ, g, rep)
                    v = rows[r][index[img]]
                    M[i, k] = M[k, i] = s * t * (ints ? Int(real(v)) : _CX(v))
                end
            end
            (recs=recs, index=index, M=M, real=ints || all(x -> iszero(imag(x)), M), sig=sig, slots=slots, C=C,
             named=Dict{Any,Any}())
        end
    end
    stored === nothing && return nothing
    return (; stored..., C=_named_candidates(stored, slots, build), rep=pr, levifree=levifree)
end

# slots of the structure's ϵ fs[k], followed through the metrics and deltas it meets (marked used);
# nothing if an index leads elsewhere
function _levi_slots!(used, fs, k, place, S)
    used[k] = true
    link(t) = t isa KroneckerSuperType || (S.metric_type !== nothing && t isa S.metric_type)
    ks = Int[]
    for p in indices(fs[k])
        q = p
        while (s = place(q)) == 0
            j = findfirst(j -> !used[j] && link(fs[j]) && any(r -> r[1].uid == q[1].uid && r[2] != q[2], indices(fs[j])),
                          eachindex(fs))
            j === nothing && return nothing
            used[j] = true
            a, b = indices(fs[j])
            q = a[1].uid == q[1].uid ? b : a
        end
        push!(ks, s)
    end
    return ks
end

# candidates as a class names its slots: cached per naming (few recur; rebuilding them per class
# took most of the time)
function _named_candidates(stored, slots, build)
    stored.slots == slots && return stored.C
    return _memo(() -> first(build()), stored.named, [(p[1].uid, p[2] == upper) for p in slots])
end

# a structure that is a candidate up to sign: (place, sign), or nothing
function _recognised(fs, g, gd, rep)
    slots = _group_slots(g)
    at = Dict(p[1].uid => k for (k, p) in enumerate(slots))
    place(p) = (k = get(at, p[1].uid, 0); k != 0 && slots[k][2] == p[2] ? k : 0)
    seen = falses(length(slots))
    mark!(ks) = all(k -> k != 0 && !seen[k] && (seen[k] = true), ks)
    sgn = 1
    used = falses(length(fs))
    if g isa Tuple
        sp, vp = g
        ns, d = length(sp), rep.V.range
        kmax = isodd(d) ? (d - 1) ÷ 2 : d
        pairs, Ws, lev, ms = Tuple{Int,Int}[], Vector{Int}[], nothing, Tuple{Int,Int}[]
        kl = findfirst(t -> _is_levi(t, rep), fs)
        if kl !== nothing
            L = _levi_slots!(used, fs, kl, place, rep.V)
            (L !== nothing && mark!(L) && all(>(ns), L)) || return nothing
            L = L .- ns
            o = sortperm(L)
            sgn *= permutation_sign(o)
            lev = L[o]
        end
        for (jf, t) in enumerate(fs)
            used[jf] && continue
            inds = indices(t)
            ks = place.(inds)
            mark!(ks) || return nothing
            if t isa GammaTensorSuperType
                vs = ks[1:(end - 2)] .- ns
                (all(>(0), vs) && all(<=(ns), ks[(end - 1):end]) && 1 <= length(vs) <= kmax) || return nothing
                o = sortperm(vs)
                sgn *= permutation_sign(o)
                i, j = ks[end - 1], ks[end]
                i > j && ((i, j) = (j, i); sgn *= rep.spinsym[length(vs) + 1])
                push!(pairs, (i, j))
                push!(Ws, vs[o])
            elseif length(ks) == 2 && all(<=(ns), ks)
                i, j = ks
                same = sp[i][2] == sp[j][2]
                (same ? t isa rep.S.metric_type : t isa KroneckerSuperType) || return nothing
                i > j && ((i, j) = (j, i); same && (sgn *= _pair_flip_sign(rep.S)))
                push!(pairs, (i, j))
                push!(Ws, Int[])
            elseif length(ks) == 2 && all(>(ns), ks)
                (vp[ks[1] - ns][2] == vp[ks[2] - ns][2] ? t isa rep.V.metric_type : t isa KroneckerSuperType) || return nothing
                push!(ms, minmax((ks .- ns)...))
            else
                return nothing
            end
        end
        all(seen) || return nothing
        o = sortperm(pairs)
        rec = (pairs[o], Ws[o], lev, sort!(ms))
    else
        S = g[1][1].index_set
        M, L = Tuple{Int,Int}[], nothing
        # the set's ϵ on d slots, in order, as candidate (L, M) has it
        kl = findfirst(t -> _is_set_levi(t, nothing), fs)
        if kl !== nothing
            L = _levi_slots!(used, fs, kl, place, S)
            (L !== nothing && mark!(L)) || return nothing
            o = sortperm(L)
            sgn *= permutation_sign(o)
            L = L[o]
        end
        for (j, t) in enumerate(fs)
            used[j] && continue
            ks = place.(indices(t))
            (length(ks) == 2 && mark!(ks)) || return nothing
            x, y = ks
            same = g[x][2] == g[y][2]
            (same ? t isa S.metric_type : t isa KroneckerSuperType) || return nothing
            x > y && ((x, y) = (y, x); same && (sgn *= _pair_flip_sign(S)))
            push!(M, (x, y))
        end
        all(seen) || return nothing
        rec = L === nothing ? sort!(M) : (L, sort!(M))
    end
    k = get(gd.index, rec, 0)
    return k == 0 ? nothing : (k, sgn)
end

# a structure's contractions with the candidates (a column if it is one, also after simplify),
# cached; nothing where they may not span it
function _dual_vector(fs, g, gd, nm)
    r = _recognised(fs, g, gd, gd.rep)
    r === nothing || return r[2] .* gd.M[:, r[1]]
    slots = _group_slots(g)
    return _memo(_INVARIANT_DUALS, (gd.sig, _piece_key(fs, slots))) do
        s = simplify(TensorExpression(TensorTerm(fs)))
        parts = isZeroTens(s) ? Tuple{Any,Any}[] : [(c, _recognised(terms(t), g, gd, gd.rep)) for (c, t) in summands(s)]
        all(p -> p[2] !== nothing, parts) &&
            return reduce(+, (_CX(c * p[2]) .* _CX.(gd.M[:, p[1]]) for (c, p) in parts); init=zeros(_CX, length(gd.recs)))
        gd.levifree && any(t -> _is_levi(t, gd.rep), fs) && return nothing
        v = _tmap(c -> _pair_value(c, fs, slots, gd.rep, nm), gd.C)
        any(isnothing, v) ? nothing : _CX.(v)
    end
end

# projectors: factors F_1 ⋯ F_m, each Σ (y, p), p giving slot k slot p[k]'s name. Orders of m blocks
# alike: F_2 ⋯ F_m, F_k = (1 + χ Σ_{i<k} (i k))/k, χ the exchange sign; m(m+1)/2 - 1 terms, not m!
function _chain(blocks, χ, N)
    out = Vector{Tuple{Rational{Int},Vector{Int}}}[]
    for k in 2:length(blocks)
        F = [(1 // k, collect(1:N))]
        for i in 1:(k - 1)
            p = collect(1:N)
            p[blocks[i]], p[blocks[k]] = blocks[k], blocks[i]
            push!(F, (χ // k, p))
        end
        push!(out, F)
    end
    return out
end

# a tableau's projector factors: a row's symmetrizer, a column's antisymmetrizer, or the Young
# symmetrizer (columns after rows, × factorials over the hook product)
function _tableau_factors(rows, n)
    cols = [[r[c] for r in rows if c <= length(r)] for c in 1:maximum(length.(rows))]
    lines(ls, χ) = reduce(vcat, (_chain([[s] for s in l], χ, n) for l in ls); init=Vector{Tuple{Rational{Int},Vector{Int}}}[])
    length(rows) == 1 && return lines(rows, 1)
    all(r -> length(r) == 1, rows) && return lines(cols, -1)
    h = prod(length(r) - j + count(k -> length(rows[k]) >= j, (i + 1):length(rows)) + 1
             for (i, r) in enumerate(rows) for j in 1:length(r); init=1)
    w = prod(factorial(length(l)) for l in vcat(rows, cols); init=1) // h
    return vcat([[(w, collect(1:n))]], lines(cols, -1), lines(rows, 1))
end

# a field's symmetry factors (its operators' and tensor's tableaux, the Bianchi one for ∇K) and
# whether group sums; tableaux sharing a slot or over two levels skipped: merges less, never wrongly
function _field_factors(f)
    inds = indices(f)
    n = length(inds)
    F, group, seen, off, t = Vector{Tuple{Rational{Int},Vector{Int}}}[], true, Int[], 0, f
    n == 0 && return F, group
    tab = _bianchi_tableau(f)
    if tab !== nothing && allequal(p[2] for p in inds) && allequal(p[1].index_set for p in inds)
        return _tableau_factors(build_rows(tab.index_assignment, tab.row_lengths), n), false
    end
    while true
        for tab in tableaux(t)
            rows = [r .+ off for r in build_rows(tab.index_assignment, tab.row_lengths)]
            slots = reduce(vcat, rows)
            any(in(seen), slots) && return Vector{Tuple{Rational{Int},Vector{Int}}}[], true
            append!(seen, slots)
            allequal(inds[s][2] for s in slots) && allequal(inds[s][1].index_set for s in slots) || continue
            append!(F, _tableau_factors(rows, n))
            group &= length(rows) == 1 || all(r -> length(r) == 1, rows)
        end
        t isa OperatorSuperType || break
        off += length(op_indices(t))
        t = terms(summands(operand(t))[1][2])[1]
    end
    return F, group
end

# a class's projector: each field's factors, a chain per run of identical fields (fermion sign);
# whether all are group sums; nothing past `budget` permutations
function _class_projector(fields, keys, budget)
    sizes = [length(indices(f)) for f in fields]
    offs = cumsum(vcat(0, sizes))
    N = offs[end]
    out, group = Vector{Tuple{Rational{Int},Vector{Int}}}[], true
    for (j, f) in enumerate(fields)
        F, gf = _field_factors(f)
        group &= gf
        for Fk in F
            push!(out, [(v, (p = collect(1:N); p[(offs[j] + 1):offs[j + 1]] = offs[j] .+ q; p)) for (v, q) in Fk])
        end
    end
    j = 1
    while j <= length(fields)
        k = j
        while k < length(fields) && keys[k + 1] == keys[j]
            k += 1
        end
        k > j && append!(out, _chain([collect((offs[i] + 1):offs[i + 1]) for i in j:k], grading(fields[j]) == 1 ? -1 : 1, N))
        j = k + 1
    end
    sum(length, out; init=0) > budget && return nothing
    return out, group
end

# product index J (first group slowest) to the groups' places, and back
function _split_index(J, dims)
    js = Vector{Int}(undef, length(dims))
    r = J - 1
    for g in length(dims):-1:1
        r, b = divrem(r, dims[g])
        js[g] = b + 1
    end
    return js
end
function _join_index(js, dims)
    J = 0
    for g in eachindex(dims)
        J = J * dims[g] + (js[g] - 1)
    end
    return J + 1
end

# x in the class's number type: Rational{Int} (overflow throws, retried in _CX) or _CX
_as(::Type{_CX}, x) = _CX(x)
function _as(::Type{Rational{Int}}, x)
    iszero(imag(x)) || throw(InexactError(:_as, Rational{Int}, x))
    return Rational{Int}(real(x))
end

# per projector permutation σ, each group's map C_c^σ = s C_{c'}; nothing if a slot changes set or
# level, or an image is no candidate
function _candidate_tables(P, slots, groups, gds, rep)
    N = length(slots)
    pos = Dict(p => k for (k, p) in enumerate(slots))
    seen = Dict{Vector{Int},Any}()
    function table(σ)
        full = vcat(σ, (length(σ) + 1):N)
        tabs = []
        for (g, gd) in zip(groups, gds)
            gs = _group_slots(g)
            loc = Dict(s => k for (k, s) in enumerate(gs))
            τ = Int[]
            for s in gs
                t = get(loc, slots[full[pos[s]]], 0)
                (t == 0 || gs[t][2] != s[2]) && return nothing
                push!(τ, t)
            end
            if g isa Tuple && any(k -> (k <= length(g[1])) != (τ[k] <= length(g[1])), eachindex(τ))
                return nothing
            end
            n = length(gd.recs)
            dest, sgn = zeros(Int, n), zeros(Int, n)
            for (c, rec) in enumerate(gd.recs)
                img, s = _permuted(rec, τ, g, rep)
                k = get(gd.index, img, 0)
                k == 0 && return nothing
                dest[c], sgn[c] = k, s
            end
            push!(tabs, (dest, sgn, invperm(dest)))
        end
        return tabs
    end
    out = []
    for F in P
        tf = []
        for (y, σ) in F
            tabs = get!(() -> table(σ), seen, σ)
            tabs === nothing && return nothing
            push!(tf, (y, tabs, σ == 1:length(σ)))
        end
        push!(out, tf)
    end
    return out
end

# walk J's orbit under a group projector, marking it visited: does J project to zero (a permutation
# fixing J with sign -1)?
function _orbit_vanishes!(visited, gens, J, dims)
    w = Dict{Int,Int}(J => 1)
    queue = [J]
    visited[J] = true
    zero = false
    while !isempty(queue)
        K = pop!(queue)
        ks = _split_index(K, dims)
        for (χ, tabs) in gens
            s = χ * w[K] * prod((tabs[g][2][ks[g]] for g in eachindex(ks)); init=1)
            K2 = _join_index([tabs[g][1][ks[g]] for g in eachindex(ks)], dims)
            v = get(w, K2, 0)
            if v == 0
                w[K2] = s
                visited[K2] = true
                push!(queue, K2)
            elseif v != s
                zero = true
            end
        end
    end
    return zero
end

# project contractions t (product vector): ⟨C, F^T X⟩ = Σ_σ y_σ ⟨C^σ, X⟩ per factor, F_1's first
function _project_dual(tables, t::Vector{T}, dims) where {T}
    G = length(dims)
    dest, sgn, at = Vector{Vector{Int}}(undef, G), Vector{Vector{Int}}(undef, G), zeros(Int, G)
    for tf in tables
        out = zeros(T, length(t))
        for (y, tabs, _) in tf
            for g in 1:G
                dest[g], sgn[g] = tabs[g][1], tabs[g][2]
            end
            _add_moved!(out, T(y), t, dest, sgn, dims, at)
        end
        t = out
    end
    return t
end

# out[k] += y × signs × t[k moved]: an odometer over the groups (an array typed by their number
# compiles per number), allocation-free
function _add_moved!(out::Vector{T}, y::T, t::Vector{T}, dest::Vector{Vector{Int}}, sgn::Vector{Vector{Int}},
                     dims::Vector{Int}, at::Vector{Int}) where {T}
    G = length(dims)
    fill!(at, 1)
    for k in eachindex(out)
        p, s = 0, 1
        for g in 1:G
            p = p * dims[g] + dest[g][at[g]] - 1
            s *= sgn[g][at[g]]
        end
        out[k] += y * s * t[p + 1]
        g = G
        while g >= 1
            at[g] += 1
            at[g] <= dims[g] && break
            at[g] = 1
            g -= 1
        end
    end
    return out
end
# J projected formally: sorted (product, coefficient) pairs
function _project_formal(tables, J, dims)
    acc = Dict{Int,Rational{Int}}(J => 1 // 1)
    for tf in tables
        nxt = Dict{Int,Rational{Int}}()
        for (K, v) in acc
            ks = _split_index(K, dims)
            for (y, tabs, _) in tf
                kk = [tabs[g][3][ks[g]] for g in eachindex(ks)]
                s = prod((tabs[g][2][kk[g]] for g in eachindex(ks)); init=1)
                K2 = _join_index(kk, dims)
                nxt[K2] = get(nxt, K2, 0 // 1) + v * y * s
            end
        end
        acc = filter(p -> !iszero(p[2]), nxt)
    end
    return sort!([(K, v) for (K, v) in acc])
end

# traceless pairs of a class's slots: two of one set on an object declared traceless, by name
function _traceless_pairs(fields, traceless)
    out = Tuple{Int,Int}[]
    isempty(traceless) && return out
    off = 0
    for f in fields
        t, o = f, off
        while !isempty(indices(f))
            n = t isa OperatorSuperType ? length(op_indices(t)) : length(indices(t))
            if name(t) in traceless
                own = indices(t)[1:n]
                for a in 1:n, b in (a + 1):n
                    own[a][1].index_set === own[b][1].index_set && push!(out, (o + a, o + b))
                end
            end
            t isa OperatorSuperType || break
            o += n
            t = terms(summands(operand(t))[1][2])[1]
        end
        off += length(indices(f))
    end
    return out
end

# trace candidates: a traceless pair on their own form, metric or delta
function _trace_candidates(fields, slots, groups, gds, traceless)
    out = [Set{Int}() for _ in groups]
    for (a, b) in _traceless_pairs(fields, traceless)
        x, y = slots[a], slots[b]
        for (gi, g) in enumerate(groups)
            gs = _group_slots(g)
            i, j = findfirst(==(x), gs), findfirst(==(y), gs)
            (i === nothing || j === nothing) && continue
            i, j = minmax(i, j)
            for (k, rec) in enumerate(gds[gi].recs)
                if g isa Tuple
                    ns = length(g[1])
                    pairing, Ws, _, ms = rec
                    hit = j <= ns ? any(q -> pairing[q] == (i, j) && isempty(Ws[q]), eachindex(pairing)) :
                          i > ns && (i - ns, j - ns) in ms
                else
                    hit = (i, j) in (rec isa Tuple ? rec[2] : rec)
                end
                hit && push!(out[gi], k)
            end
        end
    end
    return out
end

# x reduced in place by echelon rows (1 at each pivot); zeros skipped (exact products allocate)
function _echelon_reduce!(x, rows, pivots)
    for (r, p) in zip(rows, pivots)
        a = x[p]
        iszero(a) && continue
        for j in eachindex(x, r)
            iszero(r[j]) || (x[j] -= a * r[j])
        end
    end
    return x
end
# add x if independent; whether it was
function _echelon_add!(rows, pivots, x)
    x = _echelon_reduce!(copy(x), rows, pivots)
    p = findfirst(!iszero, x)
    p === nothing && return false
    f = x[p]
    for j in eachindex(x)
        iszero(x[j]) || (x[j] /= f)
    end
    for r in rows
        a = r[p]
        iszero(a) && continue
        for j in eachindex(r, x)
            iszero(x[j]) || (r[j] -= a * x[j])
        end
    end
    push!(rows, x)
    push!(pivots, p)
    return true
end
# A's inverse, exact: [A I]'s rows reduce to [I A⁻¹]
function _exact_inv(A::AbstractMatrix{T}) where {T}
    n = size(A, 1)
    n == 0 && return zeros(T, 0, 0)
    rows, piv = Vector{T}[], Int[]
    for i in 1:n
        e = zeros(T, n)
        e[i] = one(T)
        _echelon_add!(rows, piv, vcat(A[i, :], e))
    end
    maximum(piv) <= n || throw(ArgumentError("_exact_inv: singular matrix"))
    return permutedims(reduce(hcat, rows[sortperm(piv)]))[:, (n + 1):end]
end
# A X, exact (X a vector or matrix), zeros skipped
function _exact_mul(A::AbstractMatrix, X::AbstractVecOrMat)
    Y = zeros(promote_type(eltype(A), eltype(X)), size(A, 1), size(X, 2))
    for k in axes(X, 2), j in axes(X, 1)
        v = X[j, k]
        iszero(v) && continue
        for i in axes(A, 1)
            a = A[i, j]
            iszero(a) || (Y[i, k] += a * v)
        end
    end
    return X isa AbstractVector ? vec(Y) : Y
end

# M's first independent columns `cols` in T: B = M[:, cols], invertible at rows piv
function _column_basis(M, ::Type{T}) where {T}
    M = T[_as(T, x) for x in M]
    rows, piv, cols = Vector{T}[], Int[], Int[]
    for j in axes(M, 2)
        _echelon_add!(rows, piv, M[:, j]) && push!(cols, j)
    end
    B = M[:, cols]
    return (cols=cols, B=B, piv=piv, Binv=_exact_inv(B[piv, :]))
end
# x with B x = g exactly (g a vector or matrix in T), nothing if g is not in B's span
_in_basis(b, g) = (x = _exact_mul(b.Binv, selectdim(g, 1, b.piv)); _exact_mul(b.B, x) == g ? x : nothing)

# M = B C (_column_basis, C each column's coordinates), cached by M and T: groups with equal M share
# it, and a reused set name cannot clash
const _INVARIANT_GRAMS = Dict{Any,Any}()
_gram_basis(gd, ::Type{T}) where {T} = _memo(_INVARIANT_GRAMS, (gd.M, T)) do
    M = T[_as(T, x) for x in gd.M]
    b = _column_basis(M, T)
    (; b..., C=_exact_mul(b.Binv, M[b.piv, :]))
end

# (m_1 ⊗ ⋯ ⊗ m_G) x, x a product vector, rd the sizes
function _kron_apply(ms, x::Vector{T}, rd) where {T}
    for g in eachindex(rd)
        after, before, n, m = prod(rd[(g + 1):end]; init=1), prod(rd[1:(g - 1)]; init=1), rd[g], ms[g]
        X = reshape(x, after, n, before)
        y = zeros(T, length(x))
        Y = reshape(y, after, n, before)
        for b in 1:before, j in 1:n, i in 1:n
            c = m[i, j]
            iszero(c) && continue
            for a in 1:after
                Y[a, i, b] += c * X[a, j, b]
            end
        end
        x = y
    end
    return x
end

# reduced projection: J projects to K Π y_J (K = ⊗ B_g, y_J J's coordinates), so independence is
# tested on r entries of Π y_J; for long duals and few coordinates. _reduced_setup: bases, factors
# on coordinates, Π's cost (nothing if not taken); _reduced_dual: Π, r and J -> those entries
function _reduced_setup(tables, gds, dims, ::Type{T}) where {T}
    G = length(dims)
    D = prod(dims; init=1)
    (D >= 1024 && all(n -> n <= 256, dims)) || return nothing
    bs = [_gram_basis(gd, T) for gd in gds]
    rd = [size(b.B, 2) for b in bs]
    R = prod(rd; init=1)
    4R <= D || return nothing
    ρof = Dict{Tuple{UInt,Int},Any}()
    ρ(tabs, g) = get!(ρof, (objectid(tabs), g)) do
        dest, sgn, _ = tabs[g]
        _in_basis(bs[g], sgn .* bs[g].B[dest, :])
    end
    chain = [[(T(y), isid ? nothing : [ρ(tabs, g) for g in 1:G]) for (y, tabs, isid) in tf] for tf in tables]
    any(f -> any(t -> t[2] !== nothing && any(isnothing, t[2]), f), chain) && return nothing
    # Π's cost in multiply-adds: per column R for an identity, R Σ r_g for a permutation
    cost = Float64(R) * sum(f -> sum(t -> t[2] === nothing ? Float64(R) : Float64(R) * sum(rd), f; init=0.0), chain; init=0.0)
    return (bases=bs, rd=rd, R=R, chain=chain, cost=cost)
end

function _reduced_dual(s, dims, ::Type{T}) where {T}
    G = length(dims)
    bs, rd, R, chain = s.bases, s.rd, s.R, s.chain
    # Π by columns
    Π = zeros(T, R, R)
    for k in 1:R
        x = zeros(T, R)
        x[k] = one(T)
        for f in chain
            y = zeros(T, R)
            for (c, ms) in f
                y .+= c .* (ms === nothing ? x : _kron_apply(ms, x, rd))
            end
            x = y
        end
        Π[:, k] = x
    end
    rows, piv = Vector{T}[], Int[]
    for k in 1:R
        _echelon_add!(rows, piv, Π[:, k])
    end
    r = length(piv)
    r == 0 && return (bases=bs, r=0, z=J -> T[])
    Z = Π[piv, :]
    G == 0 && return (bases=bs, r=r, z=J -> Z[:, 1])
    G == 1 && return (bases=bs, r=r, z=J -> Z * bs[1].C[:, J])
    # the first group contracted once per candidate (cached)
    rest = R ÷ rd[1]
    Z3 = reshape(Z, r, rest, rd[1])
    W = Dict{Int,Base.Matrix{T}}()
    function z(J)
        js = _split_index(J, dims)
        Wj = get!(W, js[1]) do
            c = bs[1].C[:, js[1]]
            A = zeros(T, r, rest)
            for k in 1:rd[1]
                iszero(c[k]) || (A .+= c[k] .* Z3[:, :, k])
            end
            A
        end
        return Wj * reduce(kron, (bs[g].C[:, js[g]] for g in 2:G); init=ones(T, 1))
    end
    return (bases=bs, r=r, z=z)
end

# r rows at which Q inverts, among products of the groups' pivot rows
function _product_pivots(Q, bs, dims)
    rows, piv, out = Vector{eltype(Q)}[], Int[], Int[]
    for ks in Iterators.product((b.piv for b in bs)...)
        J = _join_index(ks, dims)
        _echelon_add!(rows, piv, Q[J, :]) && push!(out, J)
        length(out) == size(Q, 2) && break
    end
    return out
end

# the products J to try, as (pass, J), pass true for traces, which come first; group projectors walk
# each orbit once, others skip multiples. Lazy, so a walk may stop early
function _products_to_try(tables, dims, trace, group)
    D = prod(dims; init=1)
    istrace(J) = (js = _split_index(J, dims); any(g -> js[g] in trace[g], eachindex(js)))
    gens = [(Int(sign(y)), tabs) for tf in tables for (y, tabs, isid) in tf if !isid]
    seen, visited = Set{Any}(), falses(D)
    function fresh((pass, J))
        (istrace(J) == pass && !visited[J]) || return false
        group && return !_orbit_vanishes!(visited, gens, J, dims)
        f = _project_formal(tables, J, dims)
        visited[J] = true
        isempty(f) && return false
        id = Tuple((K, v // f[1][2]) for (K, v) in f)
        id in seen && return false
        push!(seen, id)
        return true
    end
    return Iterators.filter(fresh, ((pass, J) for pass in (true, false) for J in 1:D))
end

# a class's selection, cached: tables, products kept after the traces, Q (traces first) and its
# inverse at the pivots; nothing if candidates do not map. Numbers alone, so mirrored classes
# (conjugate spinors, another set of one dimension) share it via _INVARIANT_MIRRORS
const _INVARIANT_MIRRORS = Dict{Any,Any}()
function _class_selection(P, group, slots, groups, gds, dims, trace, rep, ::Type{T}) where {T}
    key = ([gd.sig for gd in gds], [(p[1].index_set.name, p[2]) for p in slots], P, [sort!(collect(t)) for t in trace], T)
    return _memo(_INVARIANT_FORMS, key) do
        tables = _candidate_tables(P, slots, groups, gds, rep)
        tables === nothing && return nothing
        _memo(_INVARIANT_MIRRORS, (tables, [gd.M for gd in gds], key[4], group, T)) do
            D = prod(dims; init=1)
            dual(J) = (js = _split_index(J, dims);
                       _project_dual(tables, reduce(kron, (_as.(T, gds[g].M[:, js[g]]) for g in eachindex(js)); init=ones(T, 1)), dims))
            # products kept if independent (on red's r entries, else the dual); nothing past
            # `budget` without red
            nterms = sum(length, tables; init=0)
            function walk(red, budget)
                local rows, pivots, cols, kept, nt
                rows, pivots, cols, kept = Vector{T}[], Int[], Vector{T}[], Int[]
                nt = 0
                work = 0.0
                for (pass, J) in _products_to_try(tables, dims, trace, group)
                    red === nothing || length(rows) < red.r || break        #the rest are in the span of those kept
                    if red === nothing
                        work += Float64(D) * (nterms + 1 + 2 * length(rows))
                        work > budget && return nothing
                        w = dual(J)
                        _echelon_add!(rows, pivots, w) || continue
                    else
                        _echelon_add!(rows, pivots, red.z(J)) || continue
                        w = dual(J)
                    end
                    push!(cols, w)
                    pass ? (nt += 1) : push!(kept, J)
                end
                return cols, kept, nt, pivots
            end
            # plain walk while cheaper than building red, then red; same result. Red pays for many
            # independent products, plain for few with many coordinates (5D bilinears, R = 1176)
            setup = _reduced_setup(tables, gds, dims, T)
            walked = walk(nothing, setup === nothing ? Inf : setup.cost)
            red = nothing
            if walked === nothing
                red = _reduced_dual(setup, dims, T)
                walked = walk(red, Inf)
            end
            cols, kept, nt, pivots = walked
            Q = isempty(cols) ? zeros(T, D, 0) : reduce(hcat, cols)
            red === nothing || (pivots = _product_pivots(Q, red.bases, dims))
            (tables=tables, kept=kept, nt=nt, Q=Q, pivots=pivots, Qinv=_exact_inv(Q[pivots, :]))
        end
    end
end

##############################################################################################
# Pairings without contractions: if every group is pairings by a symmetric metric, the d + 1
# antisymmetrised slots (all relations, O(d)) give normal forms, avoiding the n² Gram matrix and
# its n³ elimination (minutes past a few hundred candidates)
##############################################################################################

# dimension of a group of pairings by a symmetric metric, else nothing
function _pairing_dimension(g, rep)
    if g isa Tuple
        (isempty(g[1]) && iseven(length(g[2])) && _pair_flip_sign(rep.V) == 1) || return nothing
        return rep.V.range
    end
    S = g[1][1].index_set
    (!S.islightcone && _pair_flip_sign(S) == 1 && S.range isa Int) || return nothing    #none in a symbolic dimension
    return S.range
end

# relations of n slots' pairings, m = d + 1: Σ_σ sgn(σ) (L_1 R_σ(1)) ⋯ (L_m R_σ(m)) μ, sparse;
# none below 2m slots, nothing past `budget` terms
function _pairing_relations(n, d, index, recof, budget)
    m = d + 1
    rels = Dict{Int,Int}[]
    2m > n && return rels
    perms = [(σ, levicivita(σ)) for σ in permutations(1:m)]
    count = 0
    # each {L, R} once: L holds the first slot
    for U in combinations(1:n, 2m), Lr in combinations(U[2:end], m - 1)
        L = vcat(U[1], Lr)
        R = setdiff(U, L)
        for μ in _matchings(setdiff(1:n, U))
            x = Dict{Int,Int}()
            for (σ, s) in perms
                k = index[recof(sort!(vcat([minmax(L[i], R[σ[i]]) for i in 1:m], μ)))]
                x[k] = get(x, k, 0) + s
            end
            filter!(p -> p[2] != 0, x)
            isempty(x) || push!(rels, x)
            (count += length(perms)) > budget && return nothing
        end
    end
    return rels
end

# x reduced in place by sparse echelon rows (1 at each pivot), the pivot least by `by` first; with
# `prov`, the combination of added vectors taken out goes to `a`
function _sparse_reduce!(x::Dict{Int,T}, rows, prov=nothing, a=nothing, by::F=identity) where {T,F}
    while true
        k = 0
        for j in keys(x)
            (haskey(rows, j) && (k == 0 || by(j) < by(k))) && (k = j)
        end
        k == 0 && return x
        f = x[k]
        for (j, v) in rows[k]
            y = get(x, j, zero(T)) - f * v
            iszero(y) ? delete!(x, j) : (x[j] = y)
        end
        if prov !== nothing
            for (j, v) in prov[k]
                y = get(a, j, zero(T)) + f * v
                iszero(y) ? delete!(a, j) : (a[j] = y)
            end
        end
    end
end
# add v (the `id`-th; taken over, not copied) as a row if independent, its pivot least by `by`;
# whether it was. prov: the added vectors each row combines, or nothing
function _sparse_add!(rows, prov, v::Dict{Int,T}, id, by::F=identity) where {T,F}
    a = prov === nothing ? nothing : Dict{Int,T}()
    x = filter!(q -> !iszero(q[2]), _sparse_reduce!(v, rows, prov, a, by))
    isempty(x) && return false
    p = argmin(by, keys(x))
    f = x[p]
    if prov !== nothing
        c = Dict{Int,T}(j => -w / f for (j, w) in a)
        c[id] = get(c, id, zero(T)) + inv(f)
        prov[p] = filter!(q -> !iszero(q[2]), c)
    end
    map!(w -> w / f, values(x))
    rows[p] = x
    return true
end

# candidates' normal forms modulo the relations (sparse)
function _pairing_normal_forms(rels, n, ::Type{T}) where {T}
    rows = Dict{Int,Dict{Int,T}}()
    for r in rels
        _sparse_add!(rows, nothing, Dict{Int,T}(k => T(v) for (k, v) in r), 0)
    end
    return [haskey(rows, k) ? _sparse_reduce!(Dict{Int,T}(k => one(T)), rows) : Dict{Int,T}(k => one(T)) for k in 1:n]
end

# a pairing group's data, cached; nothing past 20 000 candidates or 5 000 000 relation terms
function _pairing_data(g, rep, nm)
    d = _pairing_dimension(g, rep)
    slots = _group_slots(g)
    levels = IndexPosition[p[2] for p in slots]
    if g isa Tuple
        sig = (:pairings, _rep_key(rep), nm, levels)
        build = () -> _candidates(g[1], g[2], rep, nm)
        recof = pairs -> (Tuple{Int,Int}[], Vector{Int}[], nothing, pairs)
    else
        S = g[1][1].index_set
        sig = (:pairings, S.name, levels)
        build = () -> _set_candidates(g)
        recof = identity
    end
    n = length(levels)
    (isodd(n) || prod(1:2:(n - 1); init=1) > 20_000) && return nothing
    # rebound: a variable assigned in two branches is boxed once a closure captures it
    stored = let build = build, recof = recof, sig = sig
        _memo(_INVARIANT_GROUPS, sig) do
            C, recs = build()
            index = Dict{Any,Int}(r => k for (k, r) in enumerate(recs))
            rels = _pairing_relations(n, d, index, recof, 5_000_000)
            rels === nothing && return nothing
            nf = try
                _pairing_normal_forms(rels, length(recs), Rational{Int})
            catch e
                e isa OverflowError || rethrow()
                _pairing_normal_forms(rels, length(recs), Rational{BigInt})
            end
            (recs=recs, index=index, nf=nf, sig=sig, slots=slots, C=C, named=Dict{Any,Any}())
        end
    end
    stored === nothing && return nothing
    return (; stored..., C=_named_candidates(stored, slots, build))
end

# normal form of P x, x sparse over candidate products
function _pairing_image(tables, x, dims, pds, ::Type{T}) where {T}
    out = Dict{Int,T}()
    for (J, a) in x, (K, v) in _project_formal(tables, J, dims)
        ks = _split_index(K, dims)
        acc = [(0, T(a) * T(v))]
        for g in eachindex(ks)
            acc = [(j * dims[g] + (k - 1), c * w) for (j, c) in acc for (k, w) in pds[g].nf[ks[g]]]
        end
        for (j, c) in acc
            y = get(out, j + 1, zero(T)) + c
            iszero(y) ? delete!(out, j + 1) : (out[j + 1] = y)
        end
    end
    return out
end

# _class_selection on normal forms: tables, kept products, trace count, echelon rows with sources
function _pairing_selection(P, group, slots, groups, pds, dims, trace, rep, ::Type{T}) where {T}
    key = (:pairings, [pd.sig for pd in pds], [(p[1].index_set.name, p[2]) for p in slots], P, [sort!(collect(t)) for t in trace], T)
    return _memo(_INVARIANT_FORMS, key) do
        tables = _candidate_tables(P, slots, groups, pds, rep)
        tables === nothing && return nothing
        rows, prov, added, kept = Dict{Int,Dict{Int,T}}(), Dict{Int,Dict{Int,T}}(), Int[], Int[]
        nt = 0
        for (pass, J) in _products_to_try(tables, dims, trace, group)
            if _sparse_add!(rows, prov, _pairing_image(tables, ((J, 1),), dims, pds, T), length(added) + 1)
                push!(added, J)
                pass ? (nt += 1) : push!(kept, J)
            end
        end
        (tables=tables, kept=kept, nt=nt, added=added, rows=rows, prov=prov)
    end
end

# a group's factors as (candidate, coefficient), via simplify if needed; nothing if not candidates
function _pairing_expansion(fs, g, pd, rep, ::Type{T}) where {T}
    r = _recognised(fs, g, pd, rep)
    r === nothing || return [(r[1], T(r[2]))]
    s = simplify(TensorExpression(TensorTerm(fs)))
    isZeroTens(s) && return Tuple{Int,T}[]
    out = Tuple{Int,T}[]
    for (c, t) in summands(s)
        q = _recognised(terms(t), g, pd, rep)
        q === nothing && return nothing
        push!(out, (q[1], T(_coefficient(c * q[2]))))
    end
    return out
end


# a class of pairings in its candidates; missing to fall back to the contractions
function _class_form_pairings(@nospecialize(class), items, fields, rep, nm, traceless, slots, groups)
    pds = Any[]
    for g in groups
        pd = _pairing_data(g, rep, nm)
        pd === nothing && return missing
        push!(pds, pd)
    end
    return _class_written(class, items, fields, rep, nm, traceless, slots, groups, pds, Rational{Int}, Val(true))
end

##############################################################################################
# Classes the Clifford candidates do not span (4+ spinor slots outside 3D and 5D, any in even d):
# chains to one pairing (traceless pairs first), ϵ by Schouten onto one element, unique to 2d
# vector slots (d + 2k); projected on the terms as written, traces dropped, other sets in bases
##############################################################################################

const _INVARIANT_PAIRED = Dict{Any,Any}()     #a paired class's form, by its terms as written and as the form reads back

# E as sorted (canonical key, coefficient); nothing if a key leaves the sign open
function _expression_key(E)
    isZeroTens(E) && return ()
    out = Tuple{Vector{UInt64},Any}[]
    for (c, tt) in summands(E)
        s, k, _ = canonical_signature(tt, true)
        s == 0 && return nothing
        push!(out, (k, s * c))
    end
    return Tuple(sort!(out, by=first))
end
# key of a form I as invariant_form reads it back (times the fields, re-read)
function _readback_key(I, fields, rep, free)
    isZeroTens(I) && return ()
    out = simplify(TensorExpression(CoeffPair[CoeffPair(c, TensorTerm(vcat(terms(t), fields))) for (c, t) in summands(I)]))
    isZeroTens(out) && return ()
    items = CoeffPair[]
    for (c, tt) in summands(out)
        r = _by_fields(c, tt, rep, free)
        r === nothing && return nothing
        append!(items, r[3])
    end
    return isempty(items) ? () : _expression_key(simplify(TensorExpression(items)))
end

# do the Clifford candidates span? ≤ 2 spinor slots in odd d, any in 3D and 5D, none in even d
_clifford_spans(sp, rep) = isodd(rep.V.range) ? (length(sp) <= 2 || rep.V.range in (3, 5)) : isempty(sp)

# E's chains in the pairing `rank`, an element per pair, ϵ on one element's vector slots; nothing
# past 50 000 live terms or with two ϵ (simplify would make (d-k)! terms)
function _pairing_form(E, rank, rep, nm)
    out = CoeffPair[]
    for (c, tt) in summands(TensorExpression(E))
        ts = TensorSuperType[t isa GammaTensorSuperType && _clifford_member(t, rep) ? _with_symmetries(t, rep) : t for t in terms(tt)]
        r = first(_reduce_steps(c, TensorTerm(ts), rep, nm, true, false; rank=rank, budget=50_000))
        (r === nothing || any(q -> count(t -> _is_levi(t, rep), terms(q[2])) > 1, r)) && return nothing
        append!(out, r)
    end
    out = filter(q -> !isZero(q[1]), out)
    return isempty(out) ? zero() : _schouten_form(simplify(TensorExpression(out)), rank, rep)
end

# the element ϵ is to hold: highest rank, first by `rank`; nothing below rank 1
function _schouten_element(ts, rank, rep)
    best, key = 0, (0, 0)
    for (k, t) in enumerate(ts)
        (t isa GammaTensorSuperType && _clifford_member(t, rep)) || continue
        r = count(p -> _is_vector_index(p, rep), indices(t))
        pos = minimum((get(rank, p[1].uid, typemax(Int)) for p in indices(t) if _is_spinor_index(p, rep)); init=typemax(Int))
        r >= 1 && (r, -pos) > key && ((best, key) = (k, (r, -pos)))
    end
    return best == 0 ? nothing : best
end

# Schouten: ε^{a1…ad} δ^y_x = Σ_i ε^{a1…y…ad} δ^{ai}_x puts a vector slot of g on ε; slots on g
# give -T, so T = Σ_{i off g} T_i/(l + 1). Nothing if ε holds them all, or not one ε
function _schouten_step(tt, rank, rep)
    ts = terms(tt)
    ls = findall(t -> _is_levi(t, rep), ts)
    length(ls) == 1 || return nothing
    e = ls[1]
    k = _schouten_element(ts, rank, rep)
    k === nothing && return nothing
    E, G = indices(ts[e]), indices(ts[k])
    on = Set(p[1].uid for p in E)
    s = findfirst(p -> _is_vector_index(p, rep) && !(p[1].uid in on), G)
    s === nothing && return nothing
    held = Set(p[1].uid for p in G if _is_vector_index(p, rep))
    l = count(p -> p[1].uid in held, E)
    claimed = IndexTypes[]
    collect_indices!(claimed, tt)
    y = _fresh_index(rep.V, claimed)
    out = Tuple{Rational{Int},TensorTerm}[]
    for i in eachindex(E)
        E[i][1].uid in held && continue
        Ei, Gi = copy(E), copy(G)
        Ei[i] = y => E[i][2]
        Gi[s] = y => op_pos(E[i][2])
        ε, g = copy(ts[e]), copy(ts[k])
        set_indices!(ε, Ei)
        set_indices!(g, Gi)
        fs = TensorSuperType[j == e ? ε : j == k ? g : ts[j] for j in eachindex(ts)]
        push!(fs, _vector_pair(E[i], G[s]))
        push!(out, (1 // (l + 1), TensorTerm(fs)))
    end
    return out
end

# each term's ϵ onto its element's vector slots, a slot at a time, merged between steps
function _schouten_form(E, rank, rep)
    out = CoeffPair[]
    live = isZeroTens(E) ? CoeffPair[] : collect(summands(E))
    for _ in 1:(rep.V.range + 1)
        stepped = CoeffPair[]
        for (c, tt) in live
            r = _schouten_step(tt, rank, rep)
            r === nothing ? push!(out, CoeffPair(c, tt)) : append!(stepped, (CoeffPair(c * a, t) for (a, t) in r))
        end
        live = isempty(stepped) ? CoeffPair[] : (m = simplify(TensorExpression(stepped)); isZeroTens(m) ? CoeffPair[] : collect(summands(m)))
        isempty(live) && break
    end
    append!(out, live)
    return isempty(out) ? zero() : simplify(TensorExpression(out))
end

# the projector multiplied out: relabelling π => coefficient; nothing past `budget`
function _expanded_projector(P, N, budget)
    acc = Dict{Vector{Int},Rational{Int}}(collect(1:N) => 1 // 1)
    for F in P
        nxt = Dict{Vector{Int},Rational{Int}}()
        for (π, c) in acc, (y, σ) in F
            τ = invperm(σ)[π]
            nxt[τ] = get(nxt, τ, 0 // 1) + c * y
        end
        acc = filter!(p -> !iszero(p[2]), nxt)
        length(acc) > budget && return nothing
    end
    return acc
end

# E^σ: slot k's name to slot σ[k]
function _relabelled(E, slots, σ)
    ren = Dict{IndexPair,IndexPair}()
    for (k, s) in enumerate(σ)
        k == s && continue
        for pos in (upper, lower)
            ren[slots[k][1] => pos] = slots[s][1] => pos
        end
    end
    isempty(ren) && return E
    F = copy(TensorExpression(E))
    set_indices_deep!(F, ren)
    return F
end

# E without terms with a form, metric or delta on one of `pairs` (uid sets)
function _drop_pair_traces(E, pairs)
    (isempty(pairs) || isZeroTens(E)) && return E
    keep = CoeffPair[]
    for (c, tt) in summands(E)
        any(t -> (t isa MetricSuperType || t isa KroneckerSuperType) && length(indices(t)) == 2 &&
                 Set(p[1].uid for p in indices(t)) in pairs, terms(tt)) || push!(keep, CoeffPair(c, tt))
    end
    return isempty(keep) ? zero() : TensorExpression(keep)
end

# E's other-set factors in their sets' bases (_gram_basis: first independent candidates); nothing if
# not candidates
function _set_basis_form(E, groups, gds)
    sets = [gi for gi in eachindex(groups) if !(groups[gi] isa Tuple)]
    (isempty(sets) || isZeroTens(E)) && return E
    ingroup(t, gi) = indices(t)[1][1].index_set === groups[gi][1][1].index_set
    bases = [_gram_basis(gds[gi], _CX) for gi in sets]
    out = CoeffPair[]
    for (c, tt) in summands(E)
        acc = [(c, TensorSuperType[t for t in terms(tt) if !any(gi -> ingroup(t, gi), sets)])]
        for (gi, b) in zip(sets, bases)
            r = _recognised(TensorSuperType[t for t in terms(tt) if ingroup(t, gi)], groups[gi], gds[gi], nothing)
            r === nothing && return nothing
            x = view(b.C, :, r[1])
            acc = [(a * r[2] * _coefficient(x[j]), vcat(f, gds[gi].C[b.cols[j]])) for (a, f) in acc for j in eachindex(b.cols) if !iszero(x[j])]
        end
        append!(out, [CoeffPair(a, TensorTerm(f)) for (a, f) in acc])
    end
    return isempty(out) ? zero() : simplify(TensorExpression(out))
end

# a non-spanning class in its pairing form, projected: terms × fields; nothing past a budget
function _class_form_paired(@nospecialize(class), labels, items, fields, rep, nm, free, traceless)
    slots, groups = _class_groups(labels, free, rep)
    gds = Any[nothing]
    for g in groups[2:end]
        gd = _group_data(g, rep, nm)
        gd === nothing && return nothing
        push!(gds, gd)
    end
    pr = _class_projector(fields, collect(class), 50_000)
    pr === nothing && return nothing
    P, _ = pr
    # the pairing: traceless spinor pairs first, then the other spinor slots in order
    tl = _traceless_pairs(fields, traceless)
    spin = Set(k for k in eachindex(slots) if _is_spinor_index(slots[k], rep))
    order = Int[]
    for (a, b) in tl
        (a in spin && b in spin && !(a in order) && !(b in order)) && append!(order, (a, b))
    end
    append!(order, [k for k in eachindex(slots) if k in spin && !(k in order)])
    rank = Dict(slots[k][1].uid => i for (i, k) in enumerate(order))
    paired = Set(Set([slots[order[2i - 1]][1].uid, slots[order[2i]][1].uid]) for i in 1:(length(order) ÷ 2))
    drop = Set{Set{UInt64}}()
    for (a, b) in tl
        s = Set([slots[a][1].uid, slots[b][1].uid])
        (a in spin ? s in paired : _is_vector_index(slots[a], rep)) && push!(drop, s)
    end
    # cached by the terms as written and as read back
    I0 = _drop_pair_traces(simplify(TensorExpression(items)), drop)
    sig = (_rep_key(rep), nm, string.(class), P, [(p[1].index_set.name, p[1].name, p[2]) for p in slots], traceless)
    k0 = _expression_key(I0)
    I = k0 === nothing ? missing : lock(() -> get(_INVARIANT_PAIRED, (sig, k0), missing), _CLIFFORD_LOCK)
    if I === missing
        I = _paired_form(I0, P, slots, order, rank, drop, groups, gds, rep, nm)
        I === nothing && return nothing
        k1 = _readback_key(I, fields, rep, free)
        lock(_CLIFFORD_LOCK) do
            k0 === nothing || (_INVARIANT_PAIRED[(sig, k0)] = I)
            k1 === nothing || (_INVARIANT_PAIRED[(sig, k1)] = I)
        end
    end
    isZeroTens(I) && return CoeffPair[]
    return CoeffPair[CoeffPair(c, TensorTerm(vcat(terms(t), fields))) for (c, t) in summands(I)]
end
# I0 projected by P and paired (`order`, `rank`), traces dropped, sets in bases; nothing over budget
function _paired_form(I0, P, slots, order, rank, drop, groups, gds, rep, nm)
    # each factor, F_1's first: Σ_σ y_σ E^{σ^{-1}}, merged; a vanishing projection is done
    I = I0
    for F in P
        isZeroTens(I) && return zero()
        parts = CoeffPair[]
        for (y, σ) in F
            append!(parts, summands(y * (σ == 1:length(σ) ? I : _relabelled(I, slots, invperm(σ)))))
        end
        I = isempty(parts) ? zero() : simplify(TensorExpression(parts))
        isZeroTens(I) || length(summands(I)) <= 5_000 || return nothing
    end
    isZeroTens(I) && return zero()
    # to the pairing: the projected terms, or where cheaper the terms once per pairing the
    # relabellings reach (E^π paired = E paired by π^{-1}, relabelled)
    nl = isempty(P) ? 0 : length(P[1][1][2])
    X = _expanded_projector(P, nl, 1_000)
    full(π) = vcat(π, (length(π) + 1):length(slots))
    keyof(πi) = Tuple(sort!([minmax(πi[order[2i - 1]], πi[order[2i]]) for i in 1:(length(order) ÷ 2)]))
    if X === nothing || length(summands(I0)) * length(unique(keyof(invperm(full(π))) for π in keys(X))) > length(summands(I))
        I = _pairing_form(I, rank, rep, nm)
        I === nothing && return nothing
    else
        # merged every 20 000 terms
        forms = Dict{Any,Any}()
        acc, parts = zero(), CoeffPair[]
        for (π, c) in X
            πi = invperm(full(π))
            R = get!(forms, keyof(πi)) do
                _pairing_form(I0, Dict(slots[πi[k]][1].uid => i for (i, k) in enumerate(order)), rep, nm)
            end
            R === nothing && return nothing
            isZeroTens(R) || append!(parts, summands(c * _relabelled(R, slots, π)))
            length(parts) > 20_000 && ((acc, parts) = (simplify(acc + TensorExpression(parts)), CoeffPair[]))
        end
        isempty(parts) || (acc = simplify(acc + TensorExpression(parts)))
        I = _schouten_form(acc, rank, rep)
    end
    I = _drop_pair_traces(I, drop)
    return _set_basis_form(I, groups, gds)
end

# a class in its candidates: terms × fields; nothing if it cannot be (no span, budget)
function _class_form(@nospecialize(class), labels, items, fields, rep, nm, free, traceless)
    slots, groups = _class_groups(labels, free, rep)
    if !isempty(groups) && groups[1] isa Tuple && !_clifford_spans(groups[1][1], rep)
        return _class_form_paired(class, labels, items, fields, rep, nm, free, traceless)
    end
    # sets with an ϵ in some term: their candidates hold it too
    levi = [!(g isa Tuple) && any(((_, t),) -> any(f -> _is_set_levi(f, rep) && indices(f)[1][1].index_set === g[1][1].index_set,
                                                   terms(t)), items) for g in groups]
    if !isempty(groups) && !any(levi) && all(g -> _pairing_dimension(g, rep) !== nothing, groups)
        r = _class_form_pairings(class, items, fields, rep, nm, traceless, slots, groups)
        r === missing || return r
    end
    gds = Any[]
    for (gi, g) in enumerate(groups)
        gd = _group_data(g, rep, nm; levi=levi[gi])
        gd === nothing && return nothing
        push!(gds, gd)
    end
    # small exact rationals if all real (complex on overflow)
    return _class_written(class, items, fields, rep, nm, traceless, slots, groups, gds,
                          all(gd -> gd.real, gds) ? Rational{Int} : _CX, Val(false))
end
# a class from data `ds` (contractions, or pairings if `paired`) in T, in _CX on overflow
function _class_written(@nospecialize(class), items, fields, rep, nm, traceless, slots, groups, ds, ::Type{T},
                        paired::Val) where {T}
    dims = Int[length(d.recs) for d in ds]   #typed: an empty one would be Any[], and what follows compiled twice
    prod(dims; init=1) > 50_000 && return nothing
    pr = _class_projector(fields, collect(class), 50_000)
    pr === nothing && return nothing
    P, group = pr
    trace = _trace_candidates(fields, slots, groups, ds, traceless)
    try
        return _class_terms(items, fields, slots, groups, ds, dims, P, group, trace, rep, nm, T, paired)
    catch e
        (T === Rational{Int} && (e isa OverflowError || e isa InexactError)) || rethrow()
        return _class_terms(items, fields, slots, groups, ds, dims, P, group, trace, rep, nm, _CX, paired)
    end
end
# terms over the kept products × fields; nothing if one cannot be written, missing (`paired`) to
# let the contractions try
function _class_terms(items, fields, slots, groups, ds, dims, P, group, trace, rep, nm, ::Type{T},
                      ::Val{paired}) where {T,paired}
    sel = paired ? _pairing_selection(P, group, slots, groups, ds, dims, trace, rep, T) :
                   _class_selection(P, group, slots, groups, ds, dims, trace, rep, T)
    sel === nothing && return nothing
    gsets = [g isa Tuple ? Set([rep.S, rep.V]) : Set([g[1][1].index_set]) for g in groups]
    total = Dict{Int,Any}()
    solved = Dict{Any,Any}()
    for (c, tt) in items
        # invariant factors by group; a closed network of another set is a number
        parts = [TensorSuperType[] for _ in groups]
        closed = TensorSuperType[]
        for t in terms(tt)
            gi = findfirst(gs -> indices(t)[1][1].index_set in gs, gsets)
            gi === nothing ? push!(closed, t) : push!(parts[gi], t)
        end
        if !isempty(closed)
            x = _pair_value(TensorSuperType[], closed, IndexPair[], any(t -> t isa GammaTensorSuperType, closed) ? rep : nothing, nm)
            x === nothing && return nothing
            c *= _coefficient(x)
        end
        key = [_piece_key(parts[gi], _group_slots(groups[gi])) for gi in eachindex(groups)]   #one type, whatever the groups
        a = get(solved, key, missing)
        if a === missing
            a = paired ? _paired_solution(parts, groups, ds, dims, sel, rep, T) :
                         _contracted_solution(parts, groups, ds, dims, sel, nm, T)
            a === nothing && return paired ? missing : nothing
            solved[key] = a
        end
        for (J, v) in a
            iszero(v) || (total[J] = get(total, J, 0) + c * _coefficient(v))
        end
    end
    out = CoeffPair[]
    for J in sel.kept
        (haskey(total, J) && !isZero(total[J])) || continue
        js = _split_index(J, dims)
        fs = reduce(vcat, (ds[g].C[js[g]] for g in eachindex(js)); init=TensorSuperType[])
        push!(out, CoeffPair(total[J], TensorTerm(vcat(fs, fields))))
    end
    return out
end
# a structure in kept products via contractions (duals projected and solved), or nothing
function _contracted_solution(parts, groups, gds, dims, sel, nm, ::Type{T}) where {T}
    v = ones(T, 1)
    for (gi, g) in enumerate(groups)
        x = _dual_vector(parts[gi], g, gds[gi], nm)
        x === nothing && return nothing
        v = kron(v, _as.(T, x))
    end
    t = _project_dual(sel.tables, v, dims)
    x = _in_basis((B=sel.Q, piv=sel.pivots, Binv=sel.Qinv), t)
    x === nothing && return nothing
    return collect(zip(sel.kept, x[(sel.nt + 1):end]))
end
# the same via pairings: expanded, reduced by the selection
function _paired_solution(parts, groups, pds, dims, sel, rep, ::Type{T}) where {T}
    x = [(0, one(T))]
    for gi in eachindex(groups)
        e = _pairing_expansion(parts[gi], groups[gi], pds[gi], rep, T)
        e === nothing && return nothing
        x = [(J * dims[gi] + (k - 1), u * w) for (J, u) in x for (k, w) in e]
    end
    y = _pairing_image(sel.tables, [(J + 1, u) for (J, u) in x], dims, pds, T)
    b = Dict{Int,T}()
    isempty(_sparse_reduce!(y, sel.rows, sel.prov, b)) || return nothing
    return Dict{Int,T}(sel.added[i] => v for (i, v) in b if i > sel.nt)
end

##############################################################################################
# Chains of derivatives: a run of alike operators with a relation goes to its graded
# symmetrisation plus lower terms, f - S(f) = -Σ_σ s_σ R_σ/n!; commuting names are sorted. The
# curvature: one ∇ on it by the second Bianchi tableau, or with torsion by the first identity
##############################################################################################

# runs i:j of alike operators with a relation
function _chain_runs(g)
    g isa DerivativeSuperType || return UnitRange{Int}[]
    ops = get_operator_chain(g, DerivativeSuperType)
    runs = UnitRange{Int}[]
    i = 1
    while i < length(ops)
        j = i
        while j < length(ops) && name(ops[j]) == name(ops[j + 1]) &&
                  (k = _ckey(ops[j]); k == _ckey(ops[j + 1]) && haskey(derivative_algebra, (k, k)))
            j += 1
        end
        j > i && push!(runs, i:j)
        i = j + 1
    end
    return runs
end

# a derivative chain with commuting names sorted, outside in: (sign, chain); nothing if sorted
function _commuting_sorted(g)
    g isa DerivativeSuperType || return nothing
    ops = get_operator_chain(g, DerivativeSuperType)
    perm, sign, moved = collect(eachindex(ops)), 1, false
    for _ in eachindex(ops), j in 1:(length(perm) - 1)
        A, B = ops[perm[j]], ops[perm[j + 1]]
        name(A) > name(B) || continue
        rel = get(derivative_algebra, minmax(_ckey(A), _ckey(B)), nothing)
        (rel !== nothing && isZeroTens(rel.C)) || continue
        perm[j], perm[j + 1] = perm[j + 1], perm[j]
        sign *= rel.grading
        moved = true
    end
    return moved ? (sign, rebuild_nested(ops[perm], operand(ops[end]))) : nothing
end

# curvatures of D's self-relation: (torsion?, (name, out, in, 2-form slots, set) each, every action
# one curvature alone?); nothing if no such relation
function _relation_curvatures(D)
    key = _ckey(D)
    rel = get(derivative_algebra, (key, key), nothing)
    (rel === nothing || rel.grading != 1) && return nothing
    brackets = [t for (_, tt) in summands(rel.C) for t in terms(tt) if t isa DerivativeSuperType && haskey(index_actions, _ckey(t))]
    length(brackets) == 1 || return nothing
    out = Tuple{String,Int,Int,Vector{Int},Any}[]
    for (O, V, rhs) in index_actions[_ckey(brackets[1])], (_, tt) in summands(rhs)
        vin = [f for f in terms(tt) if !(f isa OperatorSuperType) && name(f) == name(V)]
        length(vin) == 1 || continue
        own = Set(p[1].uid for p in op_indices(O))
        for K in terms(tt)
            (K isa OperatorSuperType || name(K) == name(V)) && continue
            ks = indices(K)
            o = findfirst(p -> p[1].uid == indices(V)[1][1].uid, ks)
            i = findfirst(p -> p[1].uid == indices(vin[1])[1][1].uid, ks)
            form = [k for (k, p) in enumerate(ks) if p[1].uid in own]
            (o === nothing || i === nothing || length(form) != 2) || push!(out, (name(K), o, i, form, indices(V)[1][1].index_set))
        end
    end
    isempty(out) && return nothing
    found = Set(first.(out))
    pure = all(index_actions[_ckey(brackets[1])]) do (_, V, rhs)
        S = summands(rhs)
        length(S) == 1 || return false
        acted(f) = !(f isa OperatorSuperType) && name(f) == name(V)
        others = [f for f in terms(S[1][2]) if !(acted(f) || f isa GammaTensorSuperType || f isa MetricSuperType || f isa KroneckerSuperType)]
        count(acted, terms(S[1][2])) == 1 && length(others) == 1 && !(others[1] isa OperatorSuperType) && name(others[1]) in found
    end
    return (length(summands(rel.C)) > 1, out, pure)
end

# second-Bianchi tableau of one ∇ on its torsion-free curvature (row 1 plus ∇'s slot: (3, 2)
# Riemann, (2, 1) a 2-form), exact; two ∇ or more only up to R², so not; nothing if levels move
function _bianchi_tableau(f)
    f isa DerivativeSuperType || return nothing
    ops = get_operator_chain(f, DerivativeSuperType)
    length(ops) == 1 || return nothing
    root = isTensor(operand(ops[end]))
    (root isa TensorSuperType && !(root isa OperatorSuperType)) || return nothing
    D, n = ops[1], length(ops)
    length(op_indices(D)) == 1 || return nothing
    all(p -> !_can_raise_lower(p[1].index_set) || _passes_metric(D, p[1].index_set),
        vcat(op_indices(D), indices(root))) || return nothing
    curv = _relation_curvatures(D)
    (curv === nothing || curv[1] || !curv[3]) && return nothing
    length(tableaux(root)) == 1 || return nothing
    tab = only(tableaux(root))
    rows = build_rows(tab.index_assignment, tab.row_lengths)
    for (nm, _, _, slots, _) in curv[2]
        nm == name(root) || continue
        if tab.row_lengths == [2, 2] && length(indices(root)) == 4 && sort(slots) in ([1, 2], [3, 4]) &&
           rows == [[1, 3], [2, 4]]
            return YoungTableau([n + 2, 2], vcat([1, 3] .+ n, collect(1:n), [2, 4] .+ n))
        elseif tab.row_lengths == [1, 1] && sort(reduce(vcat, rows)) == sort(slots)
            return YoungTableau([n + 1, 1], vcat([rows[1][1] + n], collect(1:n), [rows[2][1] + n]))
        end
    end
    return nothing
end

const _BIANCHI_RULES = Dict{Any,Any}()   #the first Bianchi identity of a relation with a torsion, by its derivative's key

# first Bianchi identity of D's torsion relation, from Σ_cyc [D_a, [D_b, D_c]]φ = 0 as
# K = β(R1 + R1' + R1'') + Λ: (name, i, form, R1's slots, β, Λ), or nothing
function _first_bianchi(D)
    # cached with its relation: one registered again replaces it
    rel = derivative_algebra[(_ckey(D), _ckey(D))]
    stored = lock(() -> get(_BIANCHI_RULES, _ckey(D), nothing), _CLIFFORD_LOCK)
    stored !== nothing && stored[1] === rel && return stored[2]
    rule = _jacobi_first_bianchi(D)
    lock(() -> (_BIANCHI_RULES[_ckey(D)] = (rel, rule)), _CLIFFORD_LOCK)
    return rule
end
function _jacobi_first_bianchi(D)
    r = _relation_curvatures(D)
    (r === nothing || !r[1] || length(op_indices(D)) != 1) && return nothing
    op = only(op_indices(D))
    S, lvl = op[1].index_set, op[2]
    k = findfirst(cv -> cv[5] === S && length(cv[4]) == 2, r[2])
    k === nothing && return nothing
    nm, _, i, form, _ = r[2][k]
    claimed = IndexTypes[]
    fresh() = (x = _fresh_index(S, claimed); push!(claimed, x); x)
    a, b, c, d0 = fresh(), fresh(), fresh(), fresh()
    φ = Tensor("_jacobi_φ", coord(D))
    Dop(x, X) = typeof(D)(OperatorData(op_data(D), IndexPair[x => lvl], TensorExpression(X)), coord(D))
    J = CoeffPair[]
    for (p, q, s) in ((a, b, c), (b, c, a), (c, a, b))
        r1 = _swap_outer(Dop(q, Dop(s, φ)))
        r2 = _swap_outer(Dop(q, Dop(s, Dop(p, φ))))
        (r1 === nothing || r2 === nothing) && return nothing
        isZeroTens(r1[3]) || append!(J, summands(product_rule(TensorExpression(rebuild_nested([Dop(p, zero())], r1[3])))))
        isZeroTens(r2[3]) || append!(J, summands(-1 * r2[3]))
    end
    isempty(J) && return nothing
    K = simplify(_chain_normal_form(simplify(TensorExpression(J)); rules=false))
    isZeroTens(K) && return nothing
    # K^d_{abc}: D_dφ taken off each term, its pair named d0
    onφ(t) = t isa DerivativeSuperType && isTensor(operand(t)) isa TensorSuperType && name(isTensor(operand(t))) == "_jacobi_φ"
    Kd = CoeffPair[]
    for (cf, tt) in summands(K)
        ts = terms(tt)
        js = findall(onφ, ts)
        (length(js) == 1 && length(op_indices(ts[js[1]])) == 1) || return nothing
        rest = TensorSuperType[ts[j] for j in eachindex(ts) if j != js[1]]
        any(t -> occursin("_jacobi_φ", string(t)), rest) && return nothing
        x = only(op_indices(ts[js[1]]))[1]
        u = copy(TensorExpression(TensorTerm(rest)))
        set_indices_deep!(u, Dict{IndexPair,IndexPair}((x => upper) => (d0 => upper), (x => lower) => (d0 => lower)))
        append!(Kd, summands(cf * u))
    end
    hasR(q) = any(t -> !(t isa OperatorSuperType) && name(t) == nm, terms(q[2]))
    KR, Λ = filter(hasR, Kd), filter(!hasR, Kd)
    isempty(KR) && return nothing
    R1 = first(t for t in terms(KR[1][2]) if !(t isa OperatorSuperType) && name(t) == nm)
    C3 = TensorExpression(R1) + TensorExpression(_turned(R1, i, form, 1)) + TensorExpression(_turned(R1, i, form, 2))
    for β in (1, -1, 2, -2, 3, -3, 1 // 2, -1 // 2)
        isZeroTens(simplify(TensorExpression(KR) - β * C3)) || continue
        return (name=nm, i=i, form=form, R1=indices(R1), β=β, Λ=isempty(Λ) ? zero() : simplify(TensorExpression(Λ)))
    end
    return nothing
end
# R with the contents of its in and 2-form slots turned k places
function _turned(R, i, form, k)
    G, inds = copy(R), copy(indices(R))
    s3 = vcat(i, form)
    inds[s3] = circshift(inds[s3], -k)
    set_indices!(G, inds)
    return G
end

# F in first-Bianchi form: F = (F - (F + F' + F'')/3) - Λ_F/(3β), Λ_F the rule's Λ on F's slots
function _bianchi_replacement(F, rule, claimed)
    q, y = indices(F), rule.R1
    Λ = rename_dummies_excluded(copy(rule.Λ), vcat(claimed, IndexTypes[p[1] for p in q]))
    ren = Dict{IndexPair,IndexPair}()
    metrics = TensorSuperType[]
    for s in eachindex(q)
        if y[s][2] == q[s][2]
            ren[y[s]] = q[s]
        else
            # no sign: `fits` lets a slot change level only over a symmetric metric
            _, g, ren[y[s]] = _level_bridge(q[s], claimed)
            push!(metrics, g)
        end
    end
    isZeroTens(Λ) || set_indices_deep!(Λ, ren)
    cyc = TensorExpression(F) + TensorExpression(_turned(F, rule.i, rule.form, 1)) + TensorExpression(_turned(F, rule.i, rule.form, 2))
    out = TensorExpression(F) - (1 // 3) * cyc
    isZeroTens(Λ) || (out = out - (1 // (3 * rule.β)) * (TensorExpression(TensorTerm(metrics)) * Λ))
    return out
end

# torsion curvatures in first-Bianchi form
function _torsion_bianchi_form(E)
    rules = Dict{String,Any}()
    for (k, rel) in derivative_algebra
        k[1] == k[2] || continue
        rule = _relation_curvatures(rel.A) === nothing ? nothing : _first_bianchi(rel.A)
        rule === nothing || (rules[rule.name] = rule)
    end
    isempty(rules) && return E
    # fits: the rule's sets and levels, or turned by a symmetric metric (a form's sign: the user's)
    fits(q, y) = all(k -> q[k][1].index_set === y[k][1].index_set && (q[k][2] == y[k][2] || _pair_flip_sign(q[k][1].index_set) == 1), 1:4)
    isR(t) = !(t isa OperatorSuperType) && haskey(rules, name(t)) && length(indices(t)) == 4 && fits(indices(t), rules[name(t)].R1)
    any(s -> any(isR, terms(s[2])), summands(E)) || return E
    out = CoeffPair[]
    for (c, tt) in summands(E)
        ts = terms(tt)
        any(isR, ts) || (push!(out, CoeffPair(c, tt)); continue)
        claimed = IndexTypes[]
        collect_indices!(claimed, tt)
        acc = c
        for f in ts
            acc *= isR(f) ? _action_apart(_bianchi_replacement(f, rules[name(f)], claimed), ts, f, acc) : f
        end
        isZeroTens(TensorExpression(acc)) || append!(out, summands(TensorExpression(acc)))
    end
    return isempty(out) ? zero() : simplify(TensorExpression(out))
end

# orders of n operators within runs only (each place's source)
function _run_orders(runs, n)
    out = [collect(1:n)]
    for r in runs
        out = [(q = copy(p); q[r] = p[r][s]; q) for p in out for s in permutations(1:length(r))]
    end
    return out
end

# a term (commuting names sorted) as its runs' graded symmetrisation and the rest to take in turn;
# nothing if nothing to do, over 120 orders, or a swap with no relation
function _runs_split(c, tt)
    ts = copy(terms(tt))
    sorted = false
    for k in eachindex(ts)
        r = _commuting_sorted(ts[k])
        r === nothing && continue
        c, ts[k], sorted = c * r[1], r[2], true
    end
    ks = [k for k in eachindex(ts) if !isempty(_chain_runs(ts[k]))]
    isempty(ks) && return sorted ? (CoeffPair[CoeffPair(c, TensorTerm(ts))], CoeffPair[]) : nothing
    sym = [(c, copy(ts))]
    rest = Dict{Int,Vector{CoeffPair}}()
    for k in ks
        ops = get_operator_chain(ts[k], DerivativeSuperType)
        root = operand(ops[end])
        orders = _run_orders(_chain_runs(ts[k]), length(ops))
        n = length(orders)
        n > 120 && return nothing
        alike, r = Tuple{Any,TensorSuperType}[], CoeffPair[]
        for p in orders
            if issorted(p)
                push!(alike, (1 // n, ts[k]))
                continue
            end
            g = rebuild_nested(ops[p], root)
            b = _back_in_order(g, p)
            b === nothing && return nothing
            push!(alike, (b[1] // n, g))
            append!(r, (CoeffPair(a * (-b[1] // n), u) for (a, u) in b[2]))
        end
        sym = [(a * w, (q = copy(f); q[k] = h; q)) for (a, f) in sym for (w, h) in alike]
        rest[k] = r
    end
    # t - S(t) = X(Π f - Π (f - r)): over nonempty A, (-1)^{|A|+1}, r in A's places
    out = CoeffPair[]
    for m in 1:(2^length(ks) - 1)
        A = [ks[i] for i in eachindex(ks) if (m >> (i - 1)) & 1 == 1]
        any(k -> isempty(rest[k]), A) && continue
        acc = (-1)^(length(A) + 1) * c
        for (j, f) in enumerate(ts)
            acc *= j in A ? _action_apart(TensorExpression(rest[j]), ts, f, acc) : f
        end
        isZeroTens(TensorExpression(acc)) || append!(out, summands(TensorExpression(acc)))
    end
    return CoeffPair[CoeffPair(a, TensorTerm(f)) for (a, f) in sym], out
end

# runs symmetrised until nothing is left (E itself past 32 rounds or 20 000 terms); with `rules`,
# torsion curvatures in first-Bianchi form
function _chain_normal_form(E; rules::Bool=true)
    isempty(derivative_algebra) && return E
    F = _runs_form(E)
    return rules ? _torsion_bianchi_form(F) : F
end
function _runs_form(E)
    any(s -> any(t -> !isempty(_chain_runs(t)) || _commuting_sorted(t) !== nothing, terms(s[2])), summands(E)) || return E
    done, live = CoeffPair[], collect(summands(E))
    for _ in 1:32
        next = CoeffPair[]
        for (c, tt) in live
            r = _runs_split(c, tt)
            r === nothing ? push!(done, CoeffPair(c, tt)) : (append!(done, r[1]); append!(next, r[2]))
        end
        m = isempty(next) ? zero() : simplify(TensorExpression(next))
        isZeroTens(m) && return isempty(done) ? zero() : TensorExpression(done)
        live = collect(summands(m))
        length(done) + length(live) > 20_000 && return E
    end
    return E
end

"""
    invariant_form(E; symmetric=nothing, orientation=1, sign=1, traceless=())

`E` with each class of fields' invariant tensor in a basis, so expressions equal for every field
value agree (Fierz, Schouten, symmetries, derivative relations, Bianchi). `traceless` (with
[`traceless!`](@ref)) names traceless objects; gamma conventions as `reduce_clifford`'s.
"""
function invariant_form(E::Tensorial; symmetric=nothing, orientation::Int=1, sign::Int=1, traceless=())
    # names in a Vector (compiled once for any collection), with traceless!'s, sorted for class keys
    tl = String[string(t) for t in traceless]
    isempty(TRACELESS) || (tl = sort!(unique!(append!(tl, keys(TRACELESS)))))
    E = _chain_normal_form(TensorExpression(E))
    isZeroTens(E) && return E
    S0 = summands(E)
    rep, nm = _rep_of(E, symmetric, orientation, sign)
    free = sort!(unique(free_indices_ordered(E)), by=p -> (p[1].index_set.name, p[1].name))
    classes = Dict{Any,Any}()
    order = Any[]
    out = CoeffPair[]
    for (c, tt) in S0
        r = _by_fields(c, tt, rep, free)
        if r === nothing
            push!(out, CoeffPair(c, tt))
            continue
        end
        class, labels, items, fields = r
        if !haskey(classes, class)
            push!(order, class)
            classes[class] = (labels, fields, CoeffPair[], CoeffPair[])
        end
        append!(classes[class][3], items)
        push!(classes[class][4], CoeffPair(c, tt))
    end
    # groups' contractions first, in turn (they thread internally), then the classes on threads
    for class in order
        labels = classes[class][1]
        foreach(g -> _group_data(g, rep, nm), last(_class_groups(labels, free, rep)))
    end
    forms = _tmap(order) do class
        labels, fields, items, originals = classes[class]
        r = isempty(items) ? CoeffPair[] : _class_form(class, labels, items, fields, rep, nm, free, tl)
        r === nothing ? originals : r
    end
    foreach(r -> append!(out, r), forms)
    isempty(out) && return zero()
    return simplify(TensorExpression(out))
end
