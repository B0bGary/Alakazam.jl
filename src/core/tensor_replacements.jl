####################################################################################################
# replace_pattern: the single entry point.

"""Normalise anything the user may pass as an expression or a replacement."""
_as_expression(v::TensorExpression) = v
_as_expression(v::Tensorial) = TensorExpression(v)
_as_expression(v::String) = TensorExpression(parse_pattern2tensor(v; objects=true))
# a contraction standing for a scalar invariant is the commonest rule of all, so numbers and
# symbolic scalars are accepted as replacements directly
_as_expression(v::SymorNum) = TensorExpression(v)

"""Normalise anything the user may pass as a pattern into the `TensorTerm` the matcher wants."""
_as_pattern(p::TensorTerm) = p
_as_pattern(p::TensorSuperType) = TensorTerm(p)
_as_pattern(p::String) = parse_pattern2tensor(p)

"""
    replace_pattern(exp, pattern, replace, repeat=true, excluded=Base.IdSet{TensorSuperType}())

Find `pattern` in `exp` and substitute `replace` for it, repeating until no match remains unless
`repeat` is false.

Each of the three may be given in whatever form is convenient: a bare tensor, a `TensorTerm`, or a
`TensorExpression`, and the pattern and the replacement may also be pattern strings such as
`"?A_{?x}B^{?x}"`. They are normalised here, so every combination is accepted rather than only the
pairings that happen to have a method.

A wildcard is `?` followed by a single character: `?A` as a name matches any tensor, `?x` in a slot
matches any index, and repeated wildcards must bind consistently. In the replacement, `?A` supplies
the matched tensor's name while `??A` supplies the matched object itself.

`??x` is any index of x's set; `∂_{?x}(??A)` matches ∂ over any operand; (anti)symmetric factors
match in any slot order, with the sign; a free index `a` of `replace` stands for `??a` or `?a`; a
replacement string's names are [`registered`](@ref) objects. `c X` replaces X by `replace / c`,
and a sum `Σ cᵢ Lᵢ` turns terms `λ cᵢ Lᵢ Q` (one λ, one Q) into `λ replace Q`.
"""
function replace_pattern(exp::Tensorial, pattern::Union{Tensorial,String},
                         replace::Union{Tensorial,String,SymorNum}, repeat::Bool=true,
                         excluded::AbstractSet{<:TensorSuperType}=Base.IdSet{TensorSuperType}(),
                         descend::Bool=true)
    if pattern isa TensorExpression
        # merge equal terms first: one left is a product rule, none a zero pattern
        length(summands(pattern)) > 1 && (pattern = _merged_sum(pattern))
        S = summands(pattern)
        isempty(S) && throw(ArgumentError("replace_pattern: the pattern is zero (its terms cancel)"))
        length(S) > 1 && return _sum_rule(_as_expression(exp), pattern,
                                          _free_as_wildcards(S[1][2], _as_expression(replace)))
        # c X -> R is X -> R/c
        c, pattern = S[1]
        isone(c) || (replace = _over(_as_expression(replace), c))
    end
    pat = _as_pattern(pattern)
    rep = _free_as_wildcards(pat, _as_expression(replace))
    pattern isa String && _registered_symmetries!(pat)
    return _replace_pattern(exp, pat, rep, repeat, excluded, descend, _chain_reorders(pat), _pattern_turns(pat))
end

# x / c, exact for an integer or rational c
_over(x, c) = (c isa Union{Integer,Rational,Complex{<:Union{Integer,Rational}}} ? 1 // c : 1 / c) * x

# marker for a left-side term, carrying the wildcards' values
const _SUM_RULE_MARK = "⟦Σ⟧"

# sum rule's lhs, terms equal up to symmetries and dummies merged, zeros dropped; ?x left as is
function _merged_sum(lhs::TensorExpression)
    S = summands(lhs)
    idx = _all_indices!(Any[], lhs)
    claimed = IndexTypes[i for i in idx if i isa Index]
    sub = Dict{IndexPair,IndexPair}()
    for w in unique(i for i in idx if i isa DummyPatternIndex)
        isempty(w.index_set.name) && return lhs
        f = _fresh_index(w.index_set, claimed)
        push!(claimed, f)
        sub[w => upper] = f => upper
        sub[w => lower] = f => lower
    end
    concrete = map(S) do (_, tt)
        x = copy(TensorExpression(tt))
        set_indices_deep!(x, sub)
        x
    end
    reps = Int[]                    #the first term of each class
    coefs = Any[]                   #the class's coefficient, on its first term
    for k in eachindex(S)
        _vanishes(concrete[k]) && continue
        # class equal to this term (κ = 1) or to minus it (κ = -1)
        at = findfirst(r -> _same_mark(concrete[r], concrete[k]), reps)
        κ = 1
        if at === nothing
            at = findfirst(r -> _same_mark(concrete[r], -concrete[k]), reps)
            κ = -1
        end
        if at === nothing
            push!(reps, k)
            push!(coefs, S[k][1])
        else
            coefs[at] += κ * S[k][1]
        end
    end
    length(reps) == length(S) && return lhs
    kept = CoeffPair[CoeffPair(c, S[k][2]) for (k, c) in zip(reps, coefs) if !isZero(c)]
    return isempty(kept) ? zero() : TensorExpression(kept)
end
# zero by simplify or hard_simplify?
_vanishes(E::TensorExpression) = isZeroTens(simplify(E)) || isZeroTens(hard_simplify(E; findzeros=true))

# Σ cᵢ Lᵢ -> R: terms λ cᵢ Lᵢ Q become λ R Q. Top-level terms only (an operand's mark cannot
# divide by cᵢ), one pass so nothing is replaced twice
function _sum_rule(E::TensorExpression, lhs::TensorExpression, rhs::TensorExpression)
    pats = summands(lhs)
    ss = summands(E)
    isempty(ss) && return E
    marker = Tensor(_SUM_RULE_MARK, IndexPair[p for p in keys(free_indices(pats[1][2]))]...)
    orders = [_symmetric_orders(Li) for (_, Li) in pats]
    none = Base.IdSet{TensorSuperType}()
    # marks[j][i]: term j with Lᵢ as the marker, and its object names
    marks = [[Tuple{TensorExpression,Vector{String}}[] for _ in pats] for _ in ss]
    for (j, s) in enumerate(ss), (i, (ci, _)) in enumerate(pats)
        seen = Set{String}()
        for (v, sg) in orders[i]
            m = TensorExpression(replace_pattern(TensorExpression(CoeffPair[s]), v, marker, false, none, false))
            _holds_name(m, _SUM_RULE_MARK) || continue
            m = simplify(_over(m, ci * sg))
            (isZeroTens(m) || !_holds_name(m, _SUM_RULE_MARK)) && continue
            k = string(m)
            k in seen && continue
            push!(seen, k)
            push!(marks[j][i], (m, _object_names(m)))
        end
    end
    used = falses(length(ss))
    out = CoeffPair[]
    for j in eachindex(ss)
        for (m, key) in marks[j][1]
            used[j] && break
            group = [j]
            for i in 2:length(pats)
                k = findfirst(k -> !used[k] && !(k in group) &&
                                   any(((m2, key2),) -> key2 == key && _same_mark(m, m2), marks[k][i]), eachindex(ss))
                k === nothing && break
                push!(group, k)
            end
            length(group) == length(pats) || continue
            used[group] .= true
            isZeroTens(rhs) || append!(out, summands(TensorExpression(replace_pattern(m, marker, rhs))))
        end
    end
    any(used) || return E
    append!(out, (ss[j] for j in eachindex(ss) if !used[j]))
    return isempty(out) ? zero() : TensorExpression(out)
end
# a top-level factor named nm?
_holds_name(E::TensorExpression, nm::AbstractString) = any(((_, tt),) -> any(t -> name(t) == nm, terms(tt)), summands(E))
# sorted object names, operands too: a cheap filter before _same_mark
function _object_names(E::TensorExpression)
    out = String[]
    for (_, tt) in summands(E)
        _push_object_names!(out, tt)
    end
    return sort!(out)
end
function _push_object_names!(out, tt::TensorTerm)
    for f in terms(tt)
        push!(out, name(f))
        f isa OperatorSuperType || continue
        op = operand(f)
        op isa Tensorial || continue
        for (_, t2) in summands(TensorExpression(op))
            _push_object_names!(out, t2)
        end
    end
    return out
end
# equal up to symmetries and dummies?
_same_mark(a::TensorExpression, b::TensorExpression) = free_indices(a) == free_indices(b) && _vanishes(a - b)

# L in each order of its (anti)symmetric slots: [(L', s)], L = s L', L first, at most cap
function _symmetric_orders(L::TensorTerm, cap::Int=64)
    out = Tuple{TensorTerm,Int}[(L, 1)]
    for k in eachindex(terms(L))
        f = terms(L)[k]
        f isa OperatorSuperType && continue
        lines = _symmetry_of(f)
        (isempty(lines) || !allunique(reduce(vcat, (t.index_assignment for t in lines)))) && continue
        new = Tuple{TensorTerm,Int}[]
        for (P, s0) in out
            g = terms(P)[k]
            slots = [(copy(indices(g)), s0)]
            for t in lines
                col = length(t.row_lengths) > 1
                sl = t.index_assignment
                slots = [(_permute_at(o, sl, p), s * (col ? permutation_sign(p) : 1))
                         for (o, s) in slots for p in permutations(eachindex(sl))]
            end
            for (o, s) in slots
                length(new) < cap || break
                ts = TensorSuperType[t for t in terms(P)]
                ts[k] = set_indices!(copy(g), o)
                push!(new, (TensorTerm(ts), s))
            end
        end
        out = new
    end
    return out
end
# o with the slots at sl permuted by p
function _permute_at(o, sl, p)
    q = copy(o)
    q[sl] = o[sl[p]]
    return q
end

# rep's free indices named after a free wildcard of pat (a for ??a or ?a) become that wildcard
function _free_as_wildcards(pat::TensorTerm, rep::TensorExpression)
    loose = Index[]
    for s in summands(rep), i in free_indices_nopos(term(s))
        i isa Index && !(i in loose) && push!(loose, i)
    end
    isempty(loose) && return rep
    pfree = free_indices_nopos(pat)
    sub = Dict{IndexPair,IndexPair}()
    for i in loose
        i in pfree && continue
        set_name = _mark_first("ʷ" * i.name)       #the name of ??i (_set_wildcard), a mark of i's first: ̃ʷa for ã
        k = findfirst(w -> w isa DummyPatternIndex &&
                           (w.name == set_name ? w.index_set == i.index_set : w.name == i.name), pfree)
        k === nothing && continue
        sub[i => upper] = pfree[k] => upper
        sub[i => lower] = pfree[k] => lower
    end
    return isempty(sub) ? rep : set_indices_deep!(copy(rep), sub)
end

"""
    contains(E, pattern) -> Bool

Whether a term of `E` holds a match of `pattern` (written as for [`replace_pattern`](@ref)),
operands included. [`keep`](@ref) gives those terms.

    contains(A(a => up) * B(a => lo) + C(), "A^{?x} B_{?x}")     # true
"""
Base.contains(E::Tensorial, pattern::Union{Tensorial,String}) = any(_holds_match(pattern), summands(_as_expression(E)))

"""
    keep(E, pattern)

The terms of `E` holding a match of `pattern` ([`contains`](@ref)); Cadabra's `take_match`.

    keep(A(a => up) * B(a => lo) + C(), "A^{?x} B_{?x}")         # A^a B_a
"""
keep(E::Tensorial, pattern::Union{Tensorial,String}) = _keep_summands(_holds_match(pattern), _as_expression(E))

# summand -> holds a match? (replaced by zero it changes); reorders and turns made once
function _holds_match(pattern::Union{Tensorial,String})
    pat = _as_pattern(pattern)
    pattern isa String && _registered_symmetries!(pat)
    reorders, turns, none = _chain_reorders(pat), _pattern_turns(pat), _as_expression(0)
    return function (s)
        E = TensorExpression(CoeffPair[s])
        return _replace_pattern(E, pat, none, false, Base.IdSet{TensorSuperType}(), true, reorders, turns) != E
    end
end

# reorders and turns made once per call, not per pass (a tenth of a symmetric pattern's time)
function _replace_pattern(exp::Tensorial, pat::TensorTerm, rep::TensorExpression, repeat::Bool,
                          excluded::AbstractSet{<:TensorSuperType}, descend::Bool, reorders, turns)
    out = CoeffPair[]
    for summand in summands(_as_expression(exp))
        # replacement factors excluded by identity, a fresh set per summand
        ex = Base.IdSet{TensorSuperType}(excluded)
        r = descend ? _substitute_in_operands(term(summand), pat, rep, repeat, ex, reorders, turns) : (1, term(summand))
        r === nothing && continue
        for (c, t) in summands(TensorExpression(coef(summand) * r[1] * substitute_terms(r[2], pat, rep, repeat, ex, reorders, turns)))
            isZero(c) || push!(out, CoeffPair(c, t))       # drop summands replaced by zero
        end
    end
    # free indices checked once, as `+` would
    for k in 2:length(out)
        _addable_nonlightcone(out[1][2], out[k][2]) || throw(FreeIndexMismatch())
    end
    return TensorExpression(out)
end

"""
Rewrite inside operands and a bracket's first argument: `(c, term)` (`c` from f(0)), or `nothing`.

Operands are descended into once, on the way in. The `repeat` pass of `substitute_terms` passes
`descend = false`, since by then the only operators left are those the replacement introduced.
`reorders`, `turns`: the pattern's, made once by replace_pattern
"""
function _substitute_in_operands(tt::TensorTerm, pattern::TensorTerm, replace::TensorExpression,
                                 repeat::Bool, excluded::AbstractSet{T}, reorders, turns) where {T<:TensorSuperType}
    fs = terms(tt)
    any(f isa OperatorSuperType for f in fs) || return (1, tt)
    own_dummies = !isempty(dummies(replace))
    out = TensorSuperType[]
    c = 1
    for (k, f) in enumerate(fs)
        if f isa OperatorSuperType && !isZeroTens(operand(f))     #a bare operator is left as it is
            op = _replace_pattern(operand(f), pattern, replace, repeat, excluded, true, reorders, turns)
            # an operator of zero is zero, not a bare operator; a function is f(0)
            if isZeroTens(op)
                v = _at_zero_operand(f)
                isZero(v) && return nothing
                c *= v
                continue
            end
            # operand's dummies renamed apart from the rest of the term, so two operands don't clash
            outer = nothing
            if own_dummies
                outer = OrderedSet{IndexSuperType}(p[1] for p in op_indices(f))
                foreach(g -> collect_indices!(outer, g), out)
                foreach(m -> collect_indices!(outer, fs[m]), (k+1):length(fs))
                rename_dummies_excluded!(op, outer)
            end
            if f isa LieBracketSuperType
                # a bracket's first argument too, its dummies kept apart
                A = _replace_pattern(first(f), pattern, replace, repeat, excluded, true, reorders, turns)
                isZeroTens(A) && return nothing
                outer === nothing || (collect_indices!(outer, op); rename_dummies_excluded!(A, outer))
                f = typeof(f)(A, op, f.grading)
            else
                f = _with_operand(f, op)
            end
        end
        push!(out, f)
    end
    return (c, TensorTerm(out))
end



####################################################################################################
#technical backend

## O(n) runtime approx amortised
"""
Constructs a histogram of frequency of tensors in a term, and includes their positions
"""
function term2histogram(term::TensorTerm, excluded::AbstractSet{T}=Base.IdSet{TensorSuperType}()) where T<:TensorSuperType
    pat = Dict{String,Pair{Int,Vector{Int}}}() # tensor, (counts, [positions in expression]) #dont check indices yet
    #some sort of dictionary with repeated elements, constant time access etc after hashing
    for (i, tens) in enumerate(terms(term))
        tens in excluded && continue #skip some
        old_val = get(pat, name(tens), nothing)
        if old_val === nothing
            push!(pat, name(tens) => (1 => [i])) #if not in hist, add it 
        else

            push!(pat, name(tens) => (old_val[1] + 1 => push!(old_val[2], i))) #increment the count

        end
    end
    return invert_histogram(pat)
end


#change the histogram to make the counts the keys
"""
Inverts a histogram of the form [tensorname => (count, [positions in term])] to [count => [tensorname => [positions in term]]]
"""
function invert_histogram(hist::Dict{String,Pair{Int,Vector{Int}}})
    #maybe n^2 time? less i think. n for going through all, Ordered dict is linked list, at worst O(n) insertion
    new_hist = OrderedDict{Int,Vector{Pair{String,Vector{Int}}}}() #counts => [tensorname =>[positions in term]]
    for (key, value) in zip(keys(hist), values(hist))
        old_val = get(new_hist, value[1], nothing)
        if old_val === nothing
            push!(new_hist, value[1] => [key => value[2]]) #if not in hist, add it 
        else

            push!(new_hist, value[1] => push!(old_val, key => value[2])) #increment the count

        end
    end
    return new_hist

end



"""
Gathering the factors at `order`: `:free` (a sign only), `:drag` (commutator terms) or `:blocked`.
"""
function _crossings(allt, order::Vector{Int})
    how = :free
    length(order) > 1 || return how
    anchor = minimum(order)
    for (k, p) in enumerate(order), x in anchor:(p-1)
        x in order[1:k-1] && continue        # already moved to the anchor
        can_swap(allt[x], allt[p]) && continue
        has_commutation_rel(allt[x], allt[p]) || return :blocked
        how = :drag
    end
    return how
end

"""
Gather the factors at `order` at the leftmost, honouring the registered commutation relations.

Returns a `TensorExpression`: the summand in which the matched factors are adjacent, plus whatever
commutator remainders the moves generated. Those remainders no longer contain all of the matched
factors, so they are simply left for the caller's next matching pass rather than substituted into.

Factors are located by object identity, because after a drag the positions have shifted and some
summands will have lost the factor entirely to a commutator.
"""
function _gather_matched(allt, order::Vector{Int})
    targets = [allt[p] for p in order]
    anchor = minimum(order)
    out = TensorExpression(TensorTerm(copy(allt)))
    for k in eachindex(targets)
        acc = CoeffPair[]
        for (c, tt) in summands(out)
            trms = terms(tt)
            # first target to the anchor, each later one next to the previous
            i = k == 1 ? anchor - 1 : findfirst(t -> t === targets[k-1], trms)
            j = findfirst(t -> t === targets[k], trms)
            if i === nothing || j === nothing || j <= i + 1
                push!(acc, CoeffPair(c, tt))       # adjacent already, or eaten by a commutator
            else
                dragged = drag_to_adjacent(c, trms, i, j)
                append!(acc, dragged === nothing ? [CoeffPair(c, tt)] : summands(TensorExpression(dragged)))
            end
        end
        out = TensorExpression(acc)
    end
    return out
end

"""
Find instances of a tensor term inside a larger term, and replace it with another term. 
Uses pattern matching to find the correct replacements, and accounts for grading. 
Repeats until no more matches are found if repeat is true.
Groups tensors into instances of the term before replacing, so that grading is correctly considered.
"""
function substitute_terms(exp::TensorTerm, pattern::TensorTerm, replace::TensorExpression, repeat::Bool=true, excluded::AbstractSet{T}=Base.IdSet{TensorSuperType}(), chains=true, turns=nothing) where T<:TensorSuperType

    # An empty pattern would match vacuously at every position and substitute nothing, so it is
    # rejected rather than silently rewriting the expression.
    isempty(terms(pattern)) && throw(InvalidReplacementPattern(
        "the pattern is empty", "a pattern must name at least one tensor"))

    # operands are rewritten by `_substitute_in_operands` before this is called
    flg=isTensorTerm(exp)
    if (flg === nothing)
        return exp
    else
        exp=flg
    end

    # quick exits: a longer pattern, or a name the term lacks
    length(terms(pattern)) > length(terms(exp)) && return exp
    for t in terms(pattern)
        n = name(t)
        startswith(n, "?") || any(f -> name(f) == n, terms(exp)) || return exp
    end
    # skip a term lacking the pattern's index pairs, unless a slot reorder could give them
    written = _pairs_present(pattern, exp)
    if !written
        turns === nothing && (turns = _pattern_turns(pattern))
        (isempty(turns) || !_turnable_here(turns, pattern, exp) || !_pairs_present(pattern, exp, turns)) &&
            return _substitute_reordered(exp, pattern, replace, repeat, excluded, chains)
    end
    exp_hist = term2histogram(exp, excluded)
    pat_hist = term2histogram(pattern)
    # first or every match; `let` as exp is reassigned above (a boxed capture otherwise)
    matches = let exp = exp
        (all, flip, written=true) -> patt_match(pat_hist, exp_hist, pattern, exp, Dict{String,String}(), Dict{String,IndexSuperType}(), excluded, all; flip, written)
    end
    # only the first match is substituted
    out = written ? matches(false, nothing) : (matched=false, all_matches=NamedTuple[])
    flip = nothing
    # one factor: every place tried already, listing all finds no more
    single = length(terms(pattern)) == 1
    if !out.matched && written
        # retry: contracted pairs either way up, then all bindings (a later factor may reject one)
        flip = _flippable(pattern, exp)
        flip === nothing || (out = matches(false, flip))
        out.matched || single || (out = matches(true, flip))
        # then a free wildcard at the other level: P_{?x} -> R_{?x} takes P^a to R^a
        if !out.matched
            ff = _free_flips(pattern, exp, flip)
            if ff !== nothing
                flip = ff
                out = matches(false, flip)
                out.matched || single || (out = matches(true, flip))
            end
        end
    end
    if !out.matched
        # last, (anti)symmetric slots in other orders; free wildcards keep levels (else far slower)
        turns === nothing && (turns = _pattern_turns(pattern))
        if !isempty(turns) && _turnable_here(turns, pattern, exp)
            fl = _flippable(pattern, exp)
            tf = _with_turns(fl, turns, _all_turnable(turns, pattern, exp))
            out = matches(false, tf, !single)
            out.matched || single || (out = matches(true, tf))
            out.matched && (flip = tf)
        end
    end
    out.matched || return _substitute_reordered(exp, pattern, replace, repeat, excluded, chains)

    if out.matched
        # non-commuting factors in the way: the move emits commutator terms
        allt = terms(exp)
        order(m) = [v[2] for v in sort(m.position_matches, by=first)]
        k = 1
        if _crossings(allt, order(out.all_matches[1])) !== :free
            # prefer a match that gathers freely, then one that drags; skip blocked ones
            flip === nothing && (flip = _flippable(pattern, exp))
            out = matches(true, flip)
            how = [_crossings(allt, order(m)) for m in out.all_matches]
            k = findfirst(==(:free), how)
            if k === nothing && !(:drag in how) && (flip === nothing || isempty(flip[3]))
                # all blocked: try free wildcards at the other level
                ff = _free_flips(pattern, exp, flip)
                if ff !== nothing
                    flip = ff
                    out = matches(true, flip)
                    how = [_crossings(allt, order(m)) for m in out.all_matches]
                    k = findfirst(==(:free), how)
                end
            end
            if k === nothing && !(:drag in how) && !(flip isa Tuple && length(flip) == 5)
                # all blocked: try (anti)symmetric slots in other orders too
                turns === nothing && (turns = _pattern_turns(pattern))
                if !isempty(turns) && _turnable_here(turns, pattern, exp)
                    tf = _with_turns(_flippable(pattern, exp), turns, _all_turnable(turns, pattern, exp))
                    o2 = matches(true, tf)
                    h2 = [_crossings(allt, order(m)) for m in o2.all_matches]
                    if any(h -> h === :free || h === :drag, h2)
                        out, how, flip = o2, h2, tf
                        k = findfirst(==(:free), how)
                    end
                end
            end
            if k === nothing
                k = findfirst(==(:drag), how)
                k === nothing && return exp
                # copy: the drag finds factors by identity, and one object may sit at several places
                ord = order(out.all_matches[k])
                fs = copy(allt)
                foreach(p -> fs[p] = copy(fs[p]), ord)
                gathered = _gather_matched(fs, ord)
                repeat && return _replace_pattern(gathered, pattern, replace, repeat, excluded, true,
                                                  chains isa Bool ? _chain_reorders(pattern) : chains,
                                                  turns === nothing ? _pattern_turns(pattern) : turns)
                # no repeat: replace in the summand with the whole match only
                targets = fs[ord]
                res = CoeffPair[]
                for (c, tt) in summands(gathered)
                    whole = all(t -> any(f -> f === t, terms(tt)), targets)
                    append!(res, summands(TensorExpression(c * (whole ? substitute_terms(tt, pattern, replace, false, excluded) : tt))))
                end
                return TensorExpression(res)
            end
        end

        new_exp = zero()

        # Only the first match is substituted. `all_matches` holds the alternative ways the pattern
        # could bind, which are choices rather than summands: adding them would multiply-count a
        # single occurrence, and for a wildcard name matching several different tensors the
        # alternatives need not even share free indices. Further occurrences are reached by `repeat`.
        let match = out.all_matches[k]
            # wildcards bound at the other level; a metric or δ in rep turns only over a symmetric g
            flipped = (flip === nothing || isempty(flip[3])) ? String[] :
                      String[f[nextind(f, 1):end] for f in keys(match.index_matches) if startswith(f, _FLIPPED)]
            isempty(flipped) || _levels_turn(replace, flipped, match.index_matches) || return exp
            poss = sort!([v[2] for v in values(match.position_matches)])
            matched = Set(poss)
            anchor = poss[1]

            # The replacement is now spliced in where the match began, not pulled to the front of the term. 
            # Only the matched factors move: each one travels left to the anchor, 
            # past exactly the unmatched factors lying between the anchor and itself. 
            #That is what the graded sign counts.
            grade = 0
            for p in poss
                p == anchor && continue
                for x in (anchor+1):(p-1)
                    x in matched && continue
                    grade += grading(allt[p]) * grading(allt[x])
                end
            end
            # matched factors out of pattern order cross too (sign only; drags handled above)
            for a in match.position_matches, b in match.position_matches
                a[1] < b[1] && a[2] > b[2] && (grade += grading(allt[a[2]]) * grading(allt[b[2]]))
            end
            # signs of slot reorders
            turned = _turns_taken(match, flip)
            grade += flip === nothing ? 0 : _flip_grade(match, pattern, exp, flip[1], turned)
            grade += count(v -> v[2] == -1, values(turned))
            pre = TensorSuperType[allt[i] for i in 1:(anchor-1)]
            post = TensorSuperType[allt[i] for i in (anchor+1):length(allt) if !(i in matched)]

            # How a wildcard in the replacement resolves:
            #   ?A   takes the matched tensor's NAME, and nothing else. Coordinates, tableaux,
            #        labels and the concrete type all come from the replacement as written, so
            #        `?A` can be used to strip or restate them.
            #   ??A  takes the matched OBJECT: its data and its type, with only the index
            #        placement coming from the replacement. `??A -> ??A` is the identity, and a
            #        matched Fermion stays a Fermion rather than losing its grading.
            # Both refer to the same binding, so `??A` looks up the `?A` recorded by the pattern.
            pat_terms = terms(pattern)
            matched_src = Dict{String,TensorSuperType}()
            for pr in match.position_matches
                matched_src[name(pat_terms[pr[1]])] = allt[pr[2]]
            end

            rep2 = copy(replace)
            # operand wildcards ??A: the operands they matched
            bound = Dict{String,TensorExpression}()
            for pr in match.position_matches
                w = _operand_wildcard(pat_terms[pr[1]])
                w === nothing || (bound[w] = _chain_operand(pat_terms[pr[1]], allt[pr[2]]))
            end
            if !isempty(bound)
                opt = OrderedSet{IndexSuperType}()
                foreach(x -> collect_indices!(opt, x), (TensorTerm(allt), new_exp, rep2))
                rep2 = _fill_operands(rep2, bound, opt)
            end
            resolve_wildcard_names!(rep2, match.tensor_name_matches, matched_src)
            #the replacement's own dummies renamed away from everything it is spliced into; its free
            #indices carry the pattern binding and stay
            taken = OrderedSet{IndexSuperType}()
            collect_indices!(taken, TensorTerm(allt))
            collect_indices!(taken, new_exp)
            rename_dummies_excluded!(rep2, taken)
            # flipped free wildcards at the other level in rep too
            isempty(flipped) || _flip_wildcards!(rep2, flipped)
            for summand in summands(rep2)
                for rep in terms(term(summand))
                    operator_index_subs!(match.index_matches, rep)
                    update_indices!(rep)
                end
            end

            # add replacement tensors to excluded so repeat doesn't re-substitute into them
            for summand in summands(rep2)
                for t in terms(term(summand))
                    push!(excluded, t)
                end
            end


            new_exp += ((-1)^grade) * TensorTerm(pre) * rep2 * TensorTerm(post)
            update_indices!(rep2)
        end

        if repeat
            # this call's reorders and turns, made now if not yet
            tex = _replace_pattern(new_exp, pattern, replace, repeat, excluded, false,
                                   chains isa Bool ? _chain_reorders(pattern) : chains,
                                   turns === nothing ? _pattern_turns(pattern) : turns)
            typeof(tex) != TensorExpression && (tex = TensorExpression(tex))
            return tex
        end

        return new_exp
    else
        return exp
    end
end

"""
Resolve wildcard tensor names in a replacement, descending through operator operands.

`names` maps a pattern wildcard to the concrete name it bound; `srcs` maps it to the matched object
itself. A name left unresolved would print as a literal `?A` in the result, so an unbound wildcard is
reported rather than passed through.
"""
function resolve_wildcard_names!(@nospecialize(rep), names::Dict{String,String}, srcs::Dict{String,TensorSuperType})
    if rep isa TensorExpression
        for summand in summands(rep)
            trms = terms(term(summand))
            for i in eachindex(trms)
                trms[i] = resolve_wildcard_names!(trms[i], names, srcs)
            end
        end
        return rep
    elseif rep isa OperatorSuperType
        resolve_wildcard_names!(operand(rep), names, srcs)
        return rep
    end

    pn = name(rep)
    startswith(pn, "?") || return rep
    whole = startswith(pn, "??")                      # ??A adopts the object, ?A only its name
    key = whole ? pn[nextind(pn, 1):end] : pn

    nm = get(names, key, nothing)
    nm === nothing && throw(InvalidReplacementPattern(
        "wildcard tensor '$key' in the replacement has no match in the pattern",
        isempty(names) ? "the pattern names no wildcard tensors" :
                         "available: " * join(sort!(collect(keys(names))), ", ")))

    if whole
        src = get(srcs, key, nothing)
        src !== nothing && applicable(typeof(src), data(src), indices(rep)) &&
            return typeof(src)(data(src), copy(indices(rep)))
    end
    set_name!(rep, nm)
    return rep
end

"""Deep function for replacing dummies in operators"""
function operator_index_subs!(out, @nospecialize(rep))
    if rep isa TensorExpression
        for summand in summands(rep)
            for t in terms(term(summand))
                operator_index_subs!(out, t)
            end
        end
    elseif !(rep isa OperatorSuperType)
        ri = copy(indices(rep))
        for index in eachindex(ri)
            if ri[index][1] isa DummyPatternIndex
                if get(out, ri[index][1].name, nothing) === nothing #problem with checking equality since technically different objects #use names instead
                    throw(InvalidReplacementPattern(
                        "pattern index '?$(ri[index][1].name)' has no match in the replacement",
                        "available: " * join(sort!(collect(keys(out))), ", ")))
                else
                    ri[index] = out[name(ri[index][1])] => ri[index][2] # maps index from original expression to replacement
                end #need a deep version etc to handle operators...
            end
        end
        set_indices!(rep, ri)
    else
        #do op inds
        ri = copy(op_indices(rep))
        for index in eachindex(ri)
            if ri[index][1] isa DummyPatternIndex
                if get(out, ri[index][1].name, nothing) === nothing #problem with checking equality since technically different objects #use names instead
                    throw(InvalidReplacementPattern(
                        "pattern index '?$(ri[index][1].name)' has no match in the replacement",
                        "available: " * join(sort!(collect(keys(out))), ", ")))
                else
                    ri[index] = out[name(ri[index][1])] => ri[index][2] # maps index from original expression to replacement
                end #need a deep version etc to handle operators...
            end
        end
        #recursively do the operand.
        set_op_indices!(rep, ri)                # was missing entirely
        operator_index_subs!(out, operand(rep))
    end
end



"""Matches a pattern dummy tensor to an expression tensor"""
function match_dummy_logic(dummy_matching::Dict{String,String}, dummy_name::String, exp_dummy::String)
    dummy = copy(dummy_matching)
    if get(dummy, dummy_name, nothing) === nothing #if dummy isnt already assigned a val in match
        dummy[dummy_name] = exp_dummy
    elseif dummy[dummy_name] != exp_dummy #dummy doesnt match
        return (false, dummy_matching) #dummy tensor name pattern
    end
    return (true, dummy)

end


"""
Assign every pattern slot of one name class to a distinct expression position.

Each slot is tried against every free position rather than scanned forward, because a forward scan
is order-dependent: it cannot match a pattern whose slots occur in the expression in the opposite
order. That case arises as soon as several factors share a name and are told apart by their labels
or index positions (`k_1` and `k_2`, say) which is precisely what labels are for.

Returns `[([pattern position => expression position], bindings)]`, the first or `all`. The search is
bounded by the size of the name class, which the histogram has already cut down. `written = false`
tries only the other slot orders.
"""
function assign_slots(patpos::Vector{Int}, exppos::Vector{Int}, j::Int, used::AbstractVector{Bool},
                      acc::Dict{String,IndexSuperType}, patt::TensorTerm, expr::TensorTerm, all::Bool=false,
                      flip=nothing, path=Pair{Int,Int}[], found=Tuple{Vector{Pair{Int,Int}},Dict{String,IndexSuperType}}[],
                      written::Bool=true)
    j > length(patpos) && return push!(found, (copy(path), acc))
    for t in eachindex(exppos)
        used[t] && continue
        outt = (written || length(patpos) > 1) ? check_index_match(patpos[j], exppos[t], patt, expr, acc, flip) : (false, acc)
        if outt[1]
            used[t] = true
            push!(path, patpos[j] => exppos[t])
            assign_slots(patpos, exppos, j + 1, used, outt[2], patt, expr, all, flip, path, found, written)
            pop!(path)
            used[t] = false
            all || isempty(found) || return found
        end
        # other slot orders, recorded in the bindings (_TURNED)
        r = _turns_at(flip, patpos[j], expr, exppos[t])
        r === nothing && continue
        etens = terms(expr)[exppos[t]]
        for (σ, sg) in _slot_orders(r, terms(patt)[patpos[j]], etens, expr, acc, flip)
            outt = check_index_match(patpos[j], exppos[t], patt, expr, acc, flip, σ)
            outt[1] || continue
            b = outt[2]
            b[string(_TURNED, patpos[j], ':', sg, ':', join(σ, ','))] = (indices(etens)::Vector{IndexPair})[1][1]
            used[t] = true
            push!(path, patpos[j] => exppos[t])
            assign_slots(patpos, exppos, j + 1, used, b, patt, expr, all, flip, path, found, written)
            pop!(path)
            used[t] = false
            all || isempty(found) || return found
        end
    end
    return found
end

"""
`hist` without the positions `taken`, so no factor is bound twice.
"""
function drop_positions(hist::OrderedDict{Int,Vector{Pair{String,Vector{Int}}}}, taken)
    out = OrderedDict{Int,Vector{Pair{String,Vector{Int}}}}()
    for (_, entries) in hist, (nm, ps) in entries
        rest = filter(p -> !(p in taken), ps)
        isempty(rest) || push!(get!(out, length(rest), Pair{String,Vector{Int}}[]), nm => rest)
    end
    return out
end

"""Uses pattern matching to find a pattern in an expression, and returns the match if found. Accounts for dummy tensors and indices.
Uses a recursive dynamic programming approach, peeling off one term at a time from the pattern and
expression, and checking for matches. `written = false` (assign_slots), for a pattern of one factor,
tries it only in the other orders of its slots."""
function patt_match(pat::OrderedDict{Int,Vector{Pair{String,Vector{Int}}}}, exp::OrderedDict{Int,Vector{Pair{String,Vector{Int}}}},
    tensorpatt::TensorTerm, tensorexp::TensorTerm, dummy_matching::Dict{String,String}=Dict{String,String}(), dummy_index_matching::Dict{String,IndexSuperType}=Dict{String,IndexSuperType}(),
    excluded::AbstractSet{T}=Base.IdSet{TensorSuperType}(), repeat::Bool=false; flip=nothing, written::Bool=true) where T<:TensorSuperType

    matches = NamedTuple[]

    if length(pat) == 1
        (pkeys, pvalues) = first(pat)
        if length(first(pat)[2]) == 1
            if length(exp) == 1
                looper = [first(exp)]
            else
                looper = zip(keys(exp), values(exp))
            end
            for (ekey, evalue) in looper
                if pkeys[1] <= ekey
                    for eval in evalue
                        pdummy = false
                        if pvalues[1][1][1] == '?'
                            pdummy = true
                        end
                        if pdummy || pvalues[1][1] == eval[1]
                            # not an operator: ??A could not rebuild its operand
                            pdummy && terms(tensorexp)[eval[2][1]] isa OperatorSuperType && continue
                            dummy_temp = copy(dummy_matching)
                            if pdummy
                                out = match_dummy_logic(dummy_temp, pvalues[1][1], eval[1])
                                if out[1] == false
                                    continue
                                else
                                    dummy_temp = out[2]
                                end
                            end
                            # Bindings are threaded through the assignment, so a repeated wildcard
                            # must bind consistently: passing the original `dummy_index_matching`
                            # to every check let one rebind freely, and "q_{?x}q^{?x}" then matched
                            # `q^i q_j`, silently zeroing terms that do not vanish.
                            found = assign_slots(pvalues[1][2], eval[2], 1,
                                                 falses(length(eval[2])),
                                                 dummy_index_matching, tensorpatt, tensorexp, repeat, flip,
                                                 Pair{Int,Int}[], Tuple{Vector{Pair{Int,Int}},Dict{String,IndexSuperType}}[], written)
                            if isempty(found)
                                if !pdummy
                                    return (matched=false, all_matches=NamedTuple[])
                                else
                                    continue
                                end
                            end
                            for (match, acc) in found
                                push!(matches, (position_matches=match, tensor_name_matches=copy(dummy_temp), index_matches=copy(acc)))
                            end
                            if !repeat
                                return (matched=true, all_matches=matches)
                            end
                        end
                    end
                end
                continue
            end
            isempty(matches) && return (matched=false, all_matches=NamedTuple[])
            return (matched=true, all_matches=matches)

        else
            if length(exp) == 1
                looper = [first(exp)]
            else
                looper = zip(keys(exp), values(exp))
            end
            for (ekey, evalue) in looper
                for eval in evalue
                    check = patt_match(OrderedDict(first(pat)[1] => [first(pat)[2][1]]), OrderedDict(ekey => [eval]), tensorpatt, tensorexp, dummy_matching, dummy_index_matching, excluded, repeat; flip)
                    if check.matched
                        for cmatch in check.all_matches
                            pat2 = copy(pat)
                            rem = copy(first(pat)[2])
                            popfirst!(rem)
                            push!(pat2, first(pat)[1] => rem)
                            # drop the positions just bound
                            exp2 = drop_positions(exp, [p[2] for p in cmatch.position_matches])
                            out = patt_match(pat2, exp2, tensorpatt, tensorexp, cmatch.tensor_name_matches, cmatch.index_matches, excluded, repeat; flip)
                            if out.matched
                                for omatch in out.all_matches
                                    push!(matches, (
                                        position_matches=vcat(cmatch.position_matches, omatch.position_matches),
                                        tensor_name_matches=copy(omatch.tensor_name_matches),
                                        index_matches=copy(omatch.index_matches)
                                    ))
                                    if !repeat
                                        return (matched=true, all_matches=matches)
                                    end
                                end
                            end
                        end
                    end
                end
            end
            isempty(matches) && return (matched=false, all_matches=NamedTuple[])
            return (matched=true, all_matches=matches)
        end

    else
        # multiple frequencies in pattern, must all match
        # seed with empty match
        all_current = NamedTuple[(position_matches=Pair{Int,Int}[], tensor_name_matches=copy(dummy_matching), index_matches=copy(dummy_index_matching))]

        for (c, (pkeys, pvalues)) in enumerate(pat)
            final = c == length(pat)          # a match must cover every class
            next = NamedTuple[]
            for current in all_current
                # minus the factors earlier classes bound
                rest = isempty(current.position_matches) ? exp : drop_positions(exp, [p[2] for p in current.position_matches])
                out = patt_match(OrderedDict(pkeys => pvalues), rest, tensorpatt, tensorexp, current.tensor_name_matches, current.index_matches, excluded, repeat; flip)
                if out.matched
                    for omatch in out.all_matches
                        push!(next, (
                            position_matches=vcat(current.position_matches, omatch.position_matches),
                            tensor_name_matches=copy(omatch.tensor_name_matches),
                            index_matches=copy(omatch.index_matches)
                        ))
                        if !repeat && final
                            return (matched=true, all_matches=next)
                        end
                    end
                end
            end
            isempty(next) && return (matched=false, all_matches=NamedTuple[])
            all_current = next
        end

        return (matched=true, all_matches=all_current)
    end
end

"""Special logic for remapping indices in a replacement when there are operators."""
function construct_index_rep_map(tenpat::OperatorSuperType, tenact::OperatorSuperType)
    map = Dict{String,Index}()
    for pos in eachindex(op_indices(tenpat))
        if op_indices(tenpat)[pos][2] != op_indices(tenact)[pos][2] || op_indices(tenpat)[pos][1].index_set != op_indices(tenact)[pos][1].index_set #if wrong positions or wrong index set
            pi_, ai = op_indices(tenpat)[pos], op_indices(tenact)[pos]
            if pi_[2] != ai[2]
                throw(InvalidReplacementPattern(
                    "index position mismatch at slot $pos: pattern has $(pi_[1]) $(pi_[2] == upper ? "upper" : "lower"), " *
                    "target has $(ai[1]) $(ai[2] == upper ? "upper" : "lower")"))
            elseif pi_[1].index_set != ai[1].index_set
                throw(InvalidReplacementPattern(
                    "index set mismatch at slot $pos: pattern index $(pi_[1]) is from '$(pi_[1].index_set.name)', " *
                    "target index $(ai[1]) is from '$(ai[1].index_set.name)'"))
            end
        end
        map[indices(tenpat)[pos][1].name] = op_indices(tenact)[pos][1]
    end
    return map
end


"""
The labels of a factor, seen through any operators standing over it. An operator does not carry
its operand's labels, so would otherwise match. A chain over something that is not a single tensor
reports nothing, which leaves it a wildcard over labels exactly as before.
"""
_labels_through_operators(t::Tensorial) = labels(t)
function _labels_through_operators(O::OperatorSuperType)
    ls = labels(O)
    isempty(ls) || return ls
    inner = isTensor(operand(O))
    return inner === nothing ? ls : _labels_through_operators(inner)
end

"""
The `??A` a pattern operator, or chain of them, acts on alone (matching any operand), or `nothing`.
"""
function _operand_wildcard(t)
    w = t isa OperatorSuperType ? _turnable_core(t) : nothing
    return w !== nothing && startswith(name(w), "??") && isempty(indices(w)) ? name(w) : nothing
end

"""
Chain `p`'s (over `??A`) and `e`'s own operator indices, level by level, or `(nothing, nothing)`.
"""
function _chain_op_indices(@nospecialize(p), @nospecialize(e))
    (e isa OperatorSuperType && _same_identity(p, e)) || return (nothing, nothing)
    q = terms(first_summand(operand(p)))[1]
    q isa OperatorSuperType || return (op_indices(p), op_indices(e))
    f = isTensor(operand(e))
    f === nothing && return (nothing, nothing)
    pin, ein = _chain_op_indices(q, f)
    pin === nothing && return (nothing, nothing)
    return (vcat(op_indices(p), pin), vcat(op_indices(e), ein))
end

# what the operand wildcard at the foot of chain p binds in e
function _chain_operand(@nospecialize(p), @nospecialize(e))
    q = terms(first_summand(operand(p)))[1]
    return q isa OperatorSuperType ? _chain_operand(q, isTensor(operand(e))) : operand(e)
end

# inner operators the same (name, kind)? else a chain over another operator matched
function _same_chain(@nospecialize(p), @nospecialize(e))
    while true
        q = isTensor(operand(p))
        q isa OperatorSuperType || return true
        e isa OperatorSuperType || return false
        f = isTensor(operand(e))
        (f isa OperatorSuperType && typeof(f) == typeof(q) && name(f) == name(q)) || return false
        p, e = q, f
    end
end

"""
`rep` with each bound `??A` put in as its operand, dummies kept apart from `taken` and each other.
"""
function _fill_operands(rep::TensorExpression, bound::Dict{String,TensorExpression}, taken::OrderedSet{IndexSuperType})
    own = dummies(rep)
    if !isempty(own)
        frees = OrderedSet{IndexSuperType}()
        for X in values(bound), q in free_indices_ordered(X)
            push!(frees, q[1])
        end
        if any(d -> d in frees, own)
            union!(taken, frees)
            rep = rename_dummies_excluded(rep, taken)
            collect_indices!(taken, rep)
        end
    end
    filled = false
    function put(t)
        if t isa OperatorSuperType
            X = operand(t)
            Y = _fill_operands(X, bound, taken)
            Y === X && return t
            filled = true
            return t isa DifferentiableFunctionSuperType ? Fn(t.f, Y, t.p) : _with_operand(t, Y)
        elseif startswith(name(t), "??") && isempty(indices(t)) && haskey(bound, name(t))
            filled = true
            Y = rename_dummies_excluded(bound[name(t)], taken)
            collect_indices!(taken, Y)
            return Y
        end
        return t
    end
    # typed: put recurses, untyped this ran inference at run time
    parts = Tuple{SymorNum,Vector{Tensorial}}[(c, Tensorial[put(t) for t in terms(tt)]) for (c, tt) in summands(rep)]
    filled || return rep
    out = zero()
    for (c, fs) in parts
        out += c * prod(fs; init=TensorExpression(1))
    end
    return out
end

"""
A factor's tensor name, through operators over it; "" if not one tensor.
"""
_operand_name_through_operators(t::Tensorial) = name(t)
function _operand_name_through_operators(O::OperatorSuperType)
    inner = isTensor(operand(O))
    return inner === nothing ? "" : _operand_name_through_operators(inner)
end

# the pattern with a partial chain in each other order: (graded sign, pattern)
function _chain_reorders(pattern::TensorTerm)
    ts = terms(pattern)
    out = Tuple{Int,TensorTerm}[]
    for (k, f) in enumerate(ts)
        f isa PartialDerivative || continue
        chn = get_operator_chain(f, PartialDerivative)
        length(chn) >= 2 || continue
        root = operand(chn[end])
        for p in _chain_orders(chn)
            p == eachindex(chn) && continue
            v = TensorSuperType[t for t in ts]
            v[k] = rebuild_nested(chn[p], root)
            push!(out, (graded_sign(p, chn), TensorTerm(v)))
        end
    end
    return out
end

# every index in T, operands included, with repeats
function _all_indices!(out, T)
    if T isa TensorExpression
        foreach(s -> _all_indices!(out, s[2]), summands(T))
    elseif T isa TensorTerm
        foreach(t -> _all_indices!(out, t), terms(T))
    elseif T isa OperatorSuperType
        foreach(p -> push!(out, p[1]), op_indices(T))
        _all_indices!(out, operand(T))
    elseif T isa TensorSuperType
        foreach(p -> push!(out, p[1]), indices(T))
    end
    return out
end

# one-row or one-column tableaux of two slots or more
_symmetry_of(t::TensorSuperType) =
    YoungTableau[tab for tab in tableaux(t)
                 if length(tab.index_assignment) >= 2 && (length(tab.row_lengths) == 1 || all(==(1), tab.row_lengths))]

# a string pattern's factors take their registered object's tableaux (for slot reorders)
function _registered_symmetries!(pat::TensorTerm)
    for f in terms(pat)
        t = _turnable_core(f)
        (t !== nothing && isempty(tableaux(t)) && !startswith(name(t), "?")) || continue
        obj = _registered_object(name(t); nslots=length(indices(t)), slots=indices(t), strict=false)
        (obj isa TensorSuperType && !(obj isa OperatorSuperType) && !isempty(tableaux(obj))) || continue
        t.data = _with_tableaux(t.data, Set{YoungTableau}(tableaux(obj)))
    end
    return pat
end

# the tensor slot orders come from: t, or the one tensor operators act on alone
function _turnable_core(t)
    while t isa OperatorSuperType
        X = operand(t)
        (singleterm(X) && length(terms(first_summand(X))) == 1) || return nothing
        t = terms(first_summand(X))[1]
    end
    return t isa TensorSuperType ? t : nothing
end

# (groups, tableaux): t's (anti)symmetric slot groups as (slots, antisymmetric); or nothing
function _slot_groups(t)
    X = _turnable_core(t)
    X === nothing && return nothing
    tabs = _symmetry_of(X)
    isempty(tabs) && return nothing
    off = length(indices(t)) - length(indices(X))
    groups = Tuple{Vector{Int},Bool}[]
    taken = Set{Int}()
    for tab in tabs
        slots = tab.index_assignment .+ off
        any(in(taken), slots) && continue
        union!(taken, slots)
        push!(groups, (slots, length(tab.row_lengths) > 1))
    end
    return groups, tabs
end

# (groups, merged kinds, plain kinds, tableaux, partner per slot, level needed per slot)
const _SlotTurns = Tuple{Vector{Tuple{Vector{Int},Bool}},Vector{Int},Vector{Int},Vector{YoungTableau},
                         Vector{Tuple{Int,Int,String}},Vector{Int8}}
const _PatternTurns = Dict{Int,_SlotTurns}
const _NO_TURNS = _PatternTurns()          #shared and never changed
# slot groups and kinds per factor: orders only swapping slots of one kind are tried once
function _pattern_turns(pattern::TensorTerm)
    any(t -> (X = _turnable_core(t); X !== nothing && !isempty(tableaux(X))), terms(pattern)) || return _NO_TURNS
    pfs = terms(pattern)
    gs = Dict{Int,Tuple{Vector{Tuple{Vector{Int},Bool}},Vector{YoungTableau}}}()
    for (p, t) in enumerate(pfs)
        startswith(name(t), "?") && continue
        g = _slot_groups(t)
        g === nothing || (gs[p] = g)
    end
    isempty(gs) && return _NO_TURNS
    uses = Dict{String,Int}()
    for i in _all_indices!(Any[], pattern)
        i isa DummyPatternIndex && (uses[i.name] = get(uses, i.name, 0) + 1)
    end
    # (factor, slot, level) of each place of a wildcard
    at = Dict{String,Vector{Tuple{Int,Int,IndexPosition}}}()
    for (p, t) in enumerate(pfs), (k, (i, lv)) in enumerate(indices(t)::Vector{IndexPair})
        i isa DummyPatternIndex && push!(get!(at, i.name, Tuple{Int,Int,IndexPosition}[]), (p, k, lv))
    end
    group_of(q, k) = (g = get(gs, q, nothing); g === nothing ? 0 : something(findfirst(gr -> k in gr[1], g[1]), 0))
    turns = _PatternTurns()
    for (p, (groups, tabs)) in gs
        ii = indices(pfs[p])::Vector{IndexPair}
        ids_m, ids_p = Dict{Any,Int}(), Dict{Any,Int}()
        merged, plain = zeros(Int, length(ii)), zeros(Int, length(ii))
        partners = fill((0, 0, ""), length(ii))
        # level needed: ±1 (up/down) in a group, ±2 outside, 0 a wildcard used more than once
        need = zeros(Int8, length(ii))
        for (slots, _) in groups, k in slots
            need[k] = 1
        end
        for (k, (i, lv)) in enumerate(ii)
            n = i isa DummyPatternIndex ? get(uses, i.name, 0) : 0
            need[k] = (i isa DummyPatternIndex && n != 1) ? Int8(0) : Int8((lv == upper ? 1 : -1) * (need[k] == 1 ? 1 : 2))
            pk = n == 1 ? (i.index_set, lv) : k
            mk = pk
            if n == 2 && length(at[i.name]) == 2
                q, k2, l2 = at[i.name][at[i.name][1][1] == p ? 2 : 1]
                h = q == p ? 0 : group_of(q, k2)
                h > 0 && (mk = (i.index_set, lv, q, h, l2))
                q == p || startswith(name(pfs[q]), "?") || (partners[k] = (q, k2, name(pfs[q])))
            end
            plain[k] = get!(ids_p, pk, length(ids_p) + 1)
            merged[k] = get!(ids_m, mk, length(ids_m) + 1)
        end
        any(gr -> !allequal(view(plain, gr[1])), groups) && (turns[p] = (groups, merged, plain, tabs, partners, need))
    end
    return isempty(turns) ? _NO_TURNS : turns
end

# binding key: factor p bound in slot order σ at sign s, _TURNED * "p:s:σ"
const _TURNED = "\x02"
# flip with the slot turns added, merged kinds or not
_with_turns(flip, turns::_PatternTurns, merged::Bool) =
    flip === nothing ? (String[], UInt64[], String[], turns, merged) : (flip[1], flip[2], flip[3], turns, merged)
# t has r's symmetries?
_same_symmetry(r::_SlotTurns, t) = (X = _turnable_core(t); X !== nothing && all(tab -> any(==(tab), tableaux(X)), r[4]))
# t's levels fit some order of r's groups? A pre-filter; sets left to the matcher
function _turn_levels_fit(r::_SlotTurns, t)
    need = r[6]
    ei = indices(t)::Vector{IndexPair}
    length(ei) == length(need) || return true           #compared otherwise (an operand wildcard): left to the matcher
    for k in eachindex(need)
        abs(need[k]) == 2 && (need[k] > 0) != (ei[k][2] == upper) && return false
    end
    for (slots, _) in r[1]
        nu = nl = eu = 0
        for k in slots
            nu += need[k] == 1
            nl += need[k] == -1
            eu += ei[k][2] == upper
        end
        (nu <= eu && nl <= length(slots) - eu) || return false
    end
    return true
end
# r for pattern factor lp against expr's le, if symmetry (and levels) fit; else nothing
function _turns_at(flip, lp::Int, expr::TensorTerm, le::Int)
    (flip isa Tuple && length(flip) == 5) || return nothing
    r = get(flip[4], lp, nothing)
    r === nothing && return nothing
    t = terms(expr)[le]
    (!_same_symmetry(r, t) || (isempty(flip[3]) && !_turn_levels_fit(r, t))) && return nothing
    return r
end
# some factor of exp could take a turned pattern factor?
# _all_turnable: every factor of that name has its symmetry?
_turnable_here(turns::_PatternTurns, pattern::TensorTerm, exp::TensorTerm) =
    any(p -> (n = name(terms(pattern)[p]);
              any(f -> name(f) == n && _same_symmetry(turns[p], f) && _turn_levels_fit(turns[p], f), terms(exp))), keys(turns))
_all_turnable(turns::_PatternTurns, pattern::TensorTerm, exp::TensorTerm) =
    all(p -> (n = name(terms(pattern)[p]); all(f -> name(f) != n || _same_symmetry(turns[p], f), terms(exp))), keys(turns))

# other orders (σ, sign) of ptens's grouped slots that can bind etens's, one per kind, pruned
function _slot_orders(r::_SlotTurns, ptens, etens, expr::TensorTerm, acc::Dict{String,IndexSuperType}, flip)
    groups = r[1]
    kinds = flip[5]::Bool ? r[2] : r[3]
    pii = indices(ptens)::Vector{IndexPair}
    ei = indices(etens)::Vector{IndexPair}
    out = Tuple{Vector{Int},Int}[]
    length(pii) == length(ei) || return out
    here = Dict{String,UInt64}()        #wildcards bound in this factor
    fixed = trues(length(pii))
    for (slots, _) in groups
        fixed[slots] .= false
    end
    for m in eachindex(pii)
        fixed[m] || continue
        _slot_fits(pii[m], ei[m], etens, m, acc, here, flip) || return out
        i = pii[m][1]
        i isa DummyPatternIndex && (here[i.name] = ei[m][1].uid)
    end
    pos, grp = Int[], Int[]
    for (g, (slots, _)) in enumerate(groups)
        append!(pos, slots)
        append!(grp, fill(g, length(slots)))
    end
    # an unbound wildcard shared with another factor: indices at that factor's slots in exp
    allowed = Vector{Union{Nothing,Set{UInt64}}}(nothing, length(pii))
    for k in pos
        q, k2, qn = r[5][k]
        (q == 0 || haskey(acc, (pii[k][1]::DummyPatternIndex).name)) && continue
        a = Set{UInt64}()
        for f in terms(expr)
            (f === etens || name(f) != qn) && continue
            fi = indices(f)::Vector{IndexPair}
            for m2 in _places(flip[4], q, k2)
                m2 <= length(fi) && push!(a, fi[m2][1].uid)
            end
        end
        allowed[k] = a
    end
    _slot_orders!(out, collect(eachindex(pii)), falses(length(pii)), 1, pos, grp, groups, kinds, pii, ei, etens, acc,
                  here, flip, allowed)
    return out
end
function _slot_orders!(out::Vector{Tuple{Vector{Int},Int}}, σ::Vector{Int}, used::BitVector, s::Int, pos::Vector{Int},
                       grp::Vector{Int}, groups::Vector{Tuple{Vector{Int},Bool}}, kinds::Vector{Int},
                       pii::Vector{IndexPair}, ei::Vector{IndexPair}, etens, acc::Dict{String,IndexSuperType},
                       here::Dict{String,UInt64}, flip, allowed::Vector{Union{Nothing,Set{UInt64}}})
    if s > length(pos)
        # as written up to swaps of unbound same-kind slots: skipped
        free(k) = (i = pii[k][1]; !(i isa DummyPatternIndex) || !haskey(acc, i.name))
        all(m -> σ[m] == m || (kinds[σ[m]] == kinds[m] && free(σ[m]) && free(m)), eachindex(σ)) ||
            push!(out, (copy(σ), _slots_sign(σ, groups)))
        return out
    end
    m = pos[s]
    tried = 0                           #kinds tried here, as bits, the few past 64 tried again
    for k in groups[grp[s]][1]
        used[k] && continue
        bit = kinds[k] <= 64 ? UInt64(1) << (kinds[k] - 1) : UInt64(0)
        (tried & bit != 0 || !_slot_fits(pii[k], ei[m], etens, m, acc, here, flip)) && continue
        a = allowed[k]
        (a === nothing || ei[m][1].uid in a) || continue
        tried |= bit
        i = pii[k][1]
        new = i isa DummyPatternIndex && !haskey(here, i.name)
        new && (here[i.name] = ei[m][1].uid)
        used[k] = true
        σ[m] = k
        _slot_orders!(out, σ, used, s + 1, pos, grp, groups, kinds, pii, ei, etens, acc, here, flip, allowed)
        σ[m] = m
        used[k] = false
        new && delete!(here, i.name)
    end
    return out
end
# can pattern slot p bind slot m of etens? as check_index_match compares
function _slot_fits(p::IndexPair, e::IndexPair, etens, m::Int, acc::Dict{String,IndexSuperType},
                    here::Dict{String,UInt64}, flip)
    i = p[1]
    i isa DummyPatternIndex || return p == e
    (isempty(i.index_set.name) || i.index_set == e[1].index_set) || return false
    p[2] == e[2] || (flip !== nothing && i.name in flip[1] && e[1].uid in flip[2]) ||
        (flip !== nothing && i.name in flip[3] && _free_flip_ok(etens, m)) || return false
    b = get(acc, i.name, nothing)
    (b === nothing || b.uid == e[1].uid) || return false
    h = get(here, i.name, nothing)
    return h === nothing || h == e[1].uid
end
# sign of σ: -1 per exchange within an antisymmetric group
function _slots_sign(σ::Vector{Int}, groups)
    s = 1
    for (slots, anti) in groups
        anti || continue
        for a in eachindex(slots), b in (a + 1):length(slots)
            findfirst(==(σ[slots[a]]), slots) > findfirst(==(σ[slots[b]]), slots) && (s = -s)
        end
    end
    return s
end

const _NOT_TURNED = Dict{Int,Tuple{Vector{Int},Int}}()      #shared and never changed
# slots that slot k of pattern factor a may bind: k, or its group
function _places(turns, a::Int, k::Int)
    r = turns === nothing ? nothing : get(turns, a, nothing)
    r === nothing && return (k,)
    for (slots, _) in r[1]
        k in slots && return slots
    end
    return (k,)
end
# pattern position => (slot order, sign) of factors not bound as written
function _turns_taken(match, flip)
    (flip isa Tuple && length(flip) == 5) || return _NOT_TURNED
    out = Dict{Int,Tuple{Vector{Int},Int}}()
    for k in keys(match.index_matches)
        startswith(k, _TURNED) || continue
        p, s, o = split(k[nextind(k, 1):end], ':')
        out[parse(Int, p)] = (parse.(Int, split(o, ',')), parse(Int, s))
    end
    return out
end

# partials commute: retry with the chain reordered (∂_ν∂_ρh for ∂_ρ∂_νh), with its sign;
# `chains`: the reorders, true to make them, false for none
function _substitute_reordered(exp::TensorTerm, pattern::TensorTerm, replace::TensorExpression, repeat::Bool, excluded,
                               chains)
    chains === false && return exp
    for (s, v) in (chains === true ? _chain_reorders(pattern) : chains)
        r = substitute_terms(exp, v, s == 1 ? replace : s * replace, repeat, excluded, false)
        r === exp || return r
    end
    return exp
end

# a factor named by a wildcard (?A, ??A), operands included?
_names_a_wildcard(X::TensorExpression) = any(s -> any(_names_a_wildcard, terms(s[2])), summands(X))
_names_a_wildcard(t::OperatorSuperType) = _names_a_wildcard(operand(t))
_names_a_wildcard(t) = startswith(name(t), "?")

"""
Is `e`'s operand that of pattern operator `p` (bound by `dummy`)? Else exp(2φ) matched exp(3φ).
"""
function _operand_agrees(@nospecialize(p), @nospecialize(e), dummy)
    P = operand(p)
    (isZeroTens(P) || _names_a_wildcard(P)) && return true
    e isa OperatorSuperType || return false
    E = operand(e)
    length(summands(P)) == length(summands(E)) || return false
    P = copy_owned(P)
    try
        operator_index_subs!(dummy, P)
        update_indices!(P)
        return isZeroTens(simplify(P - E))
    catch err
        # unbound wildcard or mismatched free indices: no match
        err isa Union{InvalidReplacementPattern,FreeIndexMismatch,OverusedIndices} || rethrow()
        return false
    end
end

# slot k a dummy inside O's operand? its name need not match, operands compared whole
function _inner_dummy(ii, k, @nospecialize(O))
    O isa OperatorSuperType || return false
    n = length(op_indices(O))
    k > n || return false
    return count(p -> p[1] == ii[k][1], view(ii, (n + 1):length(ii))) == 2
end

# turns only through a metric; a string wildcard's set is checked when bound
_may_turn(w::DummyPatternIndex) = isempty(w.index_set.name) || w.index_set.metric_type !== nothing

"""
Does `exp` hold the index pairs the pattern's repeated wildcards need (by uid)? A pre-filter.
"""
function _pairs_present(pattern::TensorTerm, exp::TensorTerm, turns=nothing)
    pfs, efs = terms(pattern), terms(exp)
    for (a, p) in enumerate(pfs)
        np = name(p)
        startswith(np, "?") && continue
        pin = indices(p)::Vector{IndexPair}
        for (k, (w, _)) in enumerate(pin)
            w isa DummyPatternIndex || continue
            # w's next place: this factor, else a later one
            b, k2 = a, findnext(s -> s[1] isa DummyPatternIndex && s[1].name == w.name, pin, k + 1)
            while k2 === nothing && b < length(pfs)
                b += 1
                k2 = findfirst(s -> s[1] isa DummyPatternIndex && s[1].name == w.name, indices(pfs[b])::Vector{IndexPair})
            end
            k2 === nothing && continue
            nq = name(pfs[b])
            startswith(nq, "?") && continue
            found = false
            if turns === nothing
                for e1 in efs
                    name(e1) == np || continue
                    i1 = indices(e1)::Vector{IndexPair}
                    k <= length(i1) || continue
                    u = i1[k][1].uid
                    found = any(e2 -> name(e2) == nq && k2 <= length(indices(e2)) && (indices(e2)::Vector{IndexPair})[k2][1].uid == u, efs)
                    found && break
                end
            else
                at1, at2 = _places(turns, a, k), _places(turns, b, k2)
                for e1 in efs, m1 in at1
                    name(e1) == np || continue
                    i1 = indices(e1)::Vector{IndexPair}
                    m1 <= length(i1) || continue
                    u = i1[m1][1].uid
                    found = any(e2 -> name(e2) == nq &&
                                      any(m2 -> m2 <= length(indices(e2)) && (indices(e2)::Vector{IndexPair})[m2][1].uid == u, at2), efs)
                    found && break
                end
            end
            found || return false
        end
    end
    return true
end

"""
Contracted wildcard pairs and `exp` dummies that may bind either way up, `(pairs, orient, [])`.
"""
function _flippable(pattern::TensorTerm, exp::TensorTerm)
    ws = Pair{DummyPatternIndex,IndexPosition}[]
    for t in terms(pattern), (i, p) in indices(t)::Vector{IndexPair}     #every factor stores these; asserted, the loop is static
        i isa DummyPatternIndex && push!(ws, i => p)
    end
    pairs = String[]
    for (w, p) in ws
        n = w.name
        _may_turn(w) && count(v -> v[1].name == n, ws) == 2 && any(v -> v[1].name == n && v[2] != p, ws) &&
            !(n in pairs) && push!(pairs, n)
    end
    isempty(pairs) && return nothing
    orient = _orientable_dummies(terms(exp), dummy_uids(exp))
    orient === nothing && return nothing
    return (pairs, orient, String[])
end

"""
`flip` plus the free wildcards of named factors that could bind at the other level; or nothing.
"""
function _free_flips(pattern::TensorTerm, exp::TensorTerm, flip)
    fr = nothing
    pfs = terms(pattern)
    turns = (flip isa Tuple && length(flip) == 5) ? flip[4] : nothing
    for (a, p) in enumerate(pfs)
        nm = name(p)
        startswith(nm, "?") && continue
        for (k, (w, lv)) in enumerate(indices(p)::Vector{IndexPair})
            (w isa DummyPatternIndex && _may_turn(w)) || continue
            # free: the wildcard nowhere else in the pattern
            n = w.name
            sum(q -> count(s -> s[1] isa DummyPatternIndex && s[1].name == n, indices(q)::Vector{IndexPair}), pfs) == 1 || continue
            for e in terms(exp)
                name(e) == nm || continue
                es = indices(e)::Vector{IndexPair}
                if any(m -> m <= length(es) && es[m][2] != lv && _free_flip_ok(e, m), _places(turns, a, k))
                    fr === nothing && (fr = String[])
                    n in fr || push!(fr, n)
                    break
                end
            end
        end
    end
    fr === nothing && return nothing
    flip === nothing && return (String[], UInt64[], fr)
    return turns === nothing ? (flip[1], flip[2], fr) : (flip[1], flip[2], fr, turns, flip[5])
end

# binding key prefix: a free wildcard bound at the other level
const _FLIPPED = "\x01"

"""
May slot `k` of `t` turn level for a free wildcard? Both sides turn alike, so no sign.
"""
function _free_flip_ok(t::TensorSuperType, k::Int)
    inds = indices(t)
    k <= length(inds) || return false
    idx = inds[k][1]
    (isLightcone(idx) || idx isa DummyPatternIndex) && return false
    mt = idx.index_set.metric_type
    sym = mt !== nothing && mt <: SymMetricSuperType
    (sym || (mt !== nothing && mt <: AntisymMetricSuperType)) || return false
    _keeps_levels(t) && return false
    t isa OperatorSuperType || return true
    (t isa PartialSuperType || t isa CovDerivSuperType) || return false
    own = op_indices(t)
    k <= length(own) && return inds[k] == own[k]
    s = summands(operand(t))
    length(s) == 1 || return false
    g = generate_metric(idx => upper, idx => upper)
    (g !== nothing && commutes_with_metric(t, g)) || return false
    j = k - length(own)
    for f in terms(s[1][2])
        n = length(indices(f))
        j <= n && return _free_flip_ok(f, j)
        j -= n
    end
    return false
end

"""
May the free wildcards `names` of `rep` turn level? A metric or δ only over a symmetric metric.
"""
function _levels_turn(rep, names::Vector{String}, bound)
    rep isa TensorExpression && return all(s -> _levels_turn(s[2], names, bound), summands(rep))
    rep isa TensorTerm && return all(t -> _levels_turn(t, names, bound), terms(rep))
    rep isa OperatorSuperType && return _levels_turn(operand(rep), names, bound)
    _keeps_levels(rep) || return true
    ps = indices(rep)::Vector{IndexPair}
    k = findfirst(p -> p[1] isa DummyPatternIndex && p[1].name in names, ps)
    k === nothing && return true
    b = get(bound, ps[k][1].name, nothing)
    sym = rep isa SymMetricSuperType || (rep isa KroneckerSuperType && b !== nothing &&
                                         b.index_set.metric_type !== nothing && b.index_set.metric_type <: SymMetricSuperType)
    return sym && (length(ps) == 2 || all(p -> p[1] isa DummyPatternIndex && p[1].name in names, ps))
end

"""
The free wildcards `names` of `rep` turned, in place; a half-turned metric or δ is the other.
"""
function _flip_wildcards!(rep, names)
    flip(ps) = IndexPair[(p[1] isa DummyPatternIndex && p[1].name in names) ? (p[1] => op_pos(p[2])) : p for p in ps]
    if rep isa TensorExpression
        for (_, tt) in summands(rep)
            _flip_wildcards!(tt, names)
        end
    elseif rep isa TensorTerm
        ts = terms(rep)
        for (i, t) in enumerate(ts)
            ps = indices(t)::Vector{IndexPair}
            if _keeps_levels(t) && length(ps) == 2 && count(p -> p[1] isa DummyPatternIndex && p[1].name in names, ps) == 1
                qs = flip(ps)
                ts[i] = qs[1][2] == qs[2][2] ? Metric(qs) : KroneckerDelta(qs)
            else
                _flip_wildcards!(t, names)
            end
        end
        update_indices!(rep)
    elseif rep isa OperatorSuperType
        set_op_indices!(rep, flip(op_indices(rep)))
        _flip_wildcards!(operand(rep), names)
        update_indices!(rep)
    else
        set_indices!(rep, flip(indices(rep)))
    end
    return rep
end

"""The number of contracted wildcard pairs the match bound with swapped levels under an
antisymmetric metric; each gives a sign. `turned`: the slot order of each factor bound in another
order (_turns_taken)."""
function _flip_grade(match, pattern::TensorTerm, exp::TensorTerm, pairs::Vector{String}, turned=_NOT_TURNED)
    n = 0
    done = String[]
    for (lp, le) in match.position_matches
        pii, ei = indices(terms(pattern)[lp]), indices(terms(exp)[le])
        haskey(turned, lp) && (pii = pii[turned[lp][1]])
        for k in eachindex(pii)
            i = pii[k][1]
            (i isa DummyPatternIndex && i.name in pairs && !(i.name in done)) || continue
            push!(done, i.name)
            pii[k][2] != ei[k][2] && ei[k][1].index_set.metric_type <: AntisymMetricSuperType && (n += 1)
        end
    end
    return n
end

"""
Checks if the indices of a pattern tensor and expression tensor match, accounting for dummy indices. Returns true if they match, false otherwise.
    Also returns a mapping of pattern dummy indices to expression indices if they match.
`flip` ([`_flippable`](@ref)) lets wildcards bind at the other level; `σ` reorders pattern slots.
"""
function check_index_match(loc_pat::Int, loc_exp::Int, pat::TensorTerm, exp::TensorTerm, dumind::Dict{String,IndexSuperType}, flip=nothing, σ=nothing)
    dummy = copy(dumind)
    # i think we dont need this if statement...
    ptens = terms(pat)[loc_pat]
    etens = terms(exp)[loc_exp]
    plabs = _labels_through_operators(ptens)
    if !isempty(plabs) && plabs != _labels_through_operators(etens)
        return (false, dumind)
    end
    whole = false               #an operator over an operand that is not one tensor: the operand is compared below
    if _operand_wildcard(ptens) !== nothing
        # a chain over ??A matches any operand: compare the operators' own indices only
        pin, ein = _chain_op_indices(ptens, etens)
        pin === nothing && return (false, dumind)
        pii, ei = pin::Vector{IndexPair}, ein::Vector{IndexPair}
    else
        ptens isa OperatorSuperType && !_same_chain(ptens, etens) && return (false, dumind)
        pname = _operand_name_through_operators(ptens)
        if !isempty(pname) && pname[1] != '?' && pname != _operand_name_through_operators(etens)
            return (false, dumind)
        end
        whole = ptens isa OperatorSuperType && isempty(pname)
        # coordinates: given ones must agree; none, or a wildcard, matches any
        if isempty(pname) || pname[1] != '?'
            pfo = function_of(ptens)
            (isempty(pfo) || pfo == function_of(etens)) || return (false, dumind)
        end
        pii = indices(ptens)
        σ === nothing || (pii = pii[σ])
        ei = indices(etens)
    end
    if length(pii) != length(ei)
        return (false, dumind)
    end
    for ind = eachindex(pii)
        if typeof(pii[ind][1]) <: DummyPatternIndex
            # a set's wildcard binds that set only; a string's any
            wset = pii[ind][1].index_set
            (isempty(wset.name) || wset == ei[ind][1].index_set) || return (false, dumind)
            # same level, or a flipped contracted pair, or a free wildcard turned
            same = pii[ind][2] == ei[ind][2] || (flip !== nothing && pii[ind][1].name in flip[1] && ei[ind][1].uid in flip[2])
            freeflip = !same && flip !== nothing && pii[ind][1].name in flip[3] && _free_flip_ok(etens, ind)
            (same || freeflip) || return (false, dumind) #if different positions, then no match
            indexx = pii[ind][1]
            if get(dummy, indexx.name, nothing) === nothing #if dummy isnt already assigned a val in match
                dummy[indexx.name] = ei[ind][1]
            elseif dummy[indexx.name].uid != ei[ind][1].uid #dummy doesnt match (compared by uid, not name)
                return (false, dumind) #dummy tensor name pattern
            end
            freeflip && (dummy[_FLIPPED * indexx.name] = ei[ind][1])
        else
            if pii[ind] != ei[ind]
                (whole && _inner_dummy(pii, ind, ptens) && _inner_dummy(ei, ind, etens)) || return (false, dumind)
            end
        end

    end
    whole && !_operand_agrees(ptens, etens, dummy) && return (false, dumind)
    return (true, dummy)
    # else
    #     return (indices(terms(pat)[loc_pat]) == indices(terms(exp)[loc_exp]), dumind)
    # end
end




"""
`s` with each decoration before its letter, as names are stored (ASCII suffixes made marks).
"""
function _pattern_marks(s::AbstractString)
    out = Char[]
    cs = collect(s)
    i = 1
    while i <= length(cs)
        c = cs[i]
        i += 1
        push!(out, c)
        (c in "^_{}*?" || _is_mark(c)) && continue
        rest = String(cs[i:end])
        for suf in index_suffixes
            if startswith(rest, suf)
                insert!(out, length(out), _suffix_mark(suf))
                i += length(suf)
                break
            end
        end
    end
    return _mark_first(String(out))
end

"""One name or index of a pattern string: the character `c` and, if it is a mark, the characters up to the letter it decorates."""
function _take_marked(c::Char, it)
    s = string(c)
    while _is_mark(c)
        nxt = iterate(it)
        nxt === nothing && break
        c = nxt[1]
        s *= c
    end
    return s
end

"""The next slot of a pattern string, at level `pos`: a wildcard `?x` of any set, a wildcard `??x`
of the set of the index x (any index of that set), or a literal index read as `T"..."` reads one
(the index of that name in a registered set, or a label where no set or several have it)."""
function _read_slot!(it, pos::IndexPosition)
    wild = peek(it) == '?'
    wild && iterate(it)
    oneset = wild && peek(it) == '?'
    oneset && iterate(it)
    nm = _take_marked(iterate(it)[1], it)
    wild && !oneset && return IndexPair(DummyPatternIndex(nm), pos)
    idx = try
        _find_registered_index(nm)
    catch e
        e isa ArgumentError || rethrow()
        oneset && throw(InvalidReplacementPattern("`??$nm` is any index of the set of the index `$nm`, and several " *
                                                  "sets have an index `$nm`", "write ?$nm for an index of any set"))
        nothing
    end
    if oneset
        idx === nothing && throw(InvalidReplacementPattern("`??$nm` is any index of the set of the index `$nm`, and " *
            "no set has an index `$nm`", "declare the index first, or write ?$nm for an index of any set"))
        return IndexPair(_set_wildcard(idx), pos)
    end
    return IndexPair(idx === nothing ? Index(nm) : idx, pos)
end

"""
A pattern-string factor: in a replacement (`objects`) the registered object, else plain.
"""
function _pattern_factor(name::String, slots::Vector{IndexPair}, objects::Bool)
    if objects && !startswith(name, '?')
        (δ = _delta_or_metric(name, slots)) !== nothing && return δ
        obj = _registered_object(name; sets=_slot_sets(slots), slots=slots, strict=false)
        (obj === nothing || obj isa OperatorSuperType) || return set_indices!(copy(obj), slots)
    end
    return Tensor(build_tensor(name, slots)...)
end

"""Given a string to represent a replacement pattern, constructs a dummy tensor term out of it.
The syntax is as follows:
    -Tensors are represented by capital letters, eg A, B, C etc. 
    -Indices are represented by lowercase letters, eg a, b, c etc. 
    -Upper indices are denoted by ^, lower indices by _. 
    -If there are multiple upper or lower indices, they should be enclosed in {}, eg ^{ab}, _{cd} etc. 
    -Dummy tensors can be represented by prefixing the tensor name with the wildcard?, eg ?A, ?B etc. Dummy indices can be represented similarly, eg ?a, ?b etc. 
    -Wildcards ?A, ?B etc will match with any tensor, but the same wildcard will match with the same tensor across the pattern. Similarly for dummy indices.
    -A wildcard index ??a matches any index of the set of the index a (a declared index), and ?a an index of any set.
    -A name or index may be decorated as in `T"..."`: typed (`χ̄`, `α̇`) or as an ASCII suffix (`χbar`, `?xdot`).
    -A literal index is read as `T"..."` reads one: the index of that name in a registered set, else a label.
    -Spaces are ignored.
With `objects` (as a replacement is read), a name is the object registered under it, as
[`_pattern_factor`](@ref) says. Nothing read is entered in the registry of named objects."""
function parse_pattern2tensor(pattern::String; objects::Bool=false)
    pattern = _pattern_marks(filter(!isspace, pattern))#remove spaces
    it = Iterators.Stateful(pattern)
    tensor_term = Vector{TensorSuperType}() #array of tensors
    for char in it #should only get here at the start of a tensor if valid syntax!!!!!!!!!!
        if string(char) == "?"
            # "?A" is a wildcard name; "??A" additionally adopts the matched object's data
            prefix = "?"
            if peek(it) == '?'
                iterate(it)
                prefix = "??"
            end
            nxt = iterate(it)
            nxt === nothing && throw(InvalidReplacementPattern(
                "pattern ends with '$prefix', which names no tensor",
                "a wildcard name is '?' (or '??') followed by a single character, as in \"?A\""))
            name = prefix * _take_marked(nxt[1], it)
        else
            name = _take_marked(char, it)
        end
        slots = IndexPair[]
        # Parse this tensor's trailing index groups. PEEK before consuming: consuming the
        # terminator swallows the next tensor's name, which is what broke multi-tensor patterns.
        while true
            nxt = peek(it)
            (nxt === nothing || (nxt != '^' && nxt != '_')) && break
            pos = iterate(it)[1] == '^' ? upper : lower
            if string(peek(it)[1]) == "{"
                iterate(it)
                ## do indices
                ind = 1
                star = false
                while string(peek(it)[1]) != "}"
                    # no '*': continue after the slots written, as in TeX
                    string(peek(it)[1]) == "*" && (star = true)
                    !star && ind <= length(slots) && (ind = length(slots) + 1)
                    if length(slots) < ind #if not already an index, stops out ofbounds error. add new index
                        push!(slots, _read_slot!(it, pos))
                    elseif string(peek(it)[1]) != "*" #if already, and current value is not a *
                        slots[ind] = _read_slot!(it, pos)
                    else
                        iterate(it) # removes *
                    end
                    ind += 1
                end
                iterate(it) #remove }
            else
                push!(slots, _read_slot!(it, pos)) #a single index, wildcard or not
            end
        end
        push!(tensor_term, _pattern_factor(name, slots, objects))
    end
    return TensorTerm(tensor_term) #should construct a term out of our set of patterns
end

"""
    solve_linear(eqn, target) -> (target, value) | (nothing, eqn)

Basic function to olve the linear equation `eqn = 0` for `target`.
`target` may be any single factor, an operator included, so `∂_μ[A]` can be solve_lineard as readily as `A`.

    solve_linear(2*A + B, A)              # (A, -1//2 B)
    solve_linear(∂(A) - B, ∂(A))          # (∂[A], B)
    solve_linear(TensorExpression(B), A)   # (nothing, B)
"""
function solve_linear(eqn::TensorExpression, target::Tensorial)
    coef = 0
    others = CoeffPair[]
    for (k, tt) in summands(eqn)
        fs = terms(tt)
        if length(fs) == 1 && fs[1] == target
            coef += k
        elseif any(f -> f == target, fs)
            return (nothing, eqn)        # multiplied by something else, so not linear in `target`
        else
            push!(others, CoeffPair(k, tt))
        end
    end
    rest = isempty(others) ? zero() : TensorExpression(_RAW, others)   # summands of eqn, merged already
    coef == 0 && return (nothing, eqn)   # `target` does not appear at all
    return (target, simplify((-(1 // 1) / coef) * rest))
end
solve_linear(eqn::Tensorial, target::Tensorial) = solve_linear(TensorExpression(eqn), target)

"""
    substitute(E, s => v, ...)
    substitute(E, Dict(s => v, ...))

`E` with each symbol `s` (`@syms`, `@variables`) set to `v` in its coefficients, also inside
functions and operators (for tensors, [`replace_pattern`](@ref)). Keys `s^n` go first, `s^k` ->
`v^(k ÷ n) s^(k % n)`; the rest at once (`a => b, b => a` swaps). Terms are not merged.

    substitute(3gi^3 * A, gi^2 => v)      # 3 v gi A
"""
function substitute(E::Tensorial, d::AbstractDict)
    powers = Tuple{Any,Int,Any}[]           #(s, n, v) for each key s^n, n ≥ 2
    plain = Dict{Any,Any}()
    for (k, v) in d
        v isa Tensorial && throw(ArgumentError(
            "substitute puts numbers and symbols in coefficients, not the tensor $v: use replace_pattern"))
        sp = _symbol_power(k)
        sp !== nothing && sp[2] >= 2 ? push!(powers, (sp..., v)) : (plain[k] = v)
    end
    function newcoef(c)
        for (s, n, v) in powers
            c = _subst_power(c, s, n, v)
        end
        return isempty(plain) || !_is_symbolic(c) ? c : _number_if_constant(Symbolics.substitute(c, plain))
    end
    return _subst_coefs(TensorExpression(E), newcoef)
end
substitute(E::Tensorial, rules::Pair...) = substitute(E, Dict{Any,Any}(rules...))

# (s, n) for s^n, n ≥ 1, s a Num; else nothing
function _symbol_power(x)
    u = Symbolics.unwrap(x)
    SymbolicUtils.issym(u) && return (Symbolics.Num(u), 1)
    if SymbolicUtils.iscall(u) && SymbolicUtils.operation(u) === (^)
        b, e = SymbolicUtils.arguments(u)
        e = _unwrapnum(e)
        SymbolicUtils.issym(b) && e isa Integer && e > 0 && return (Symbolics.Num(b), Int(e))
    end
    return nothing
end

# Num (@variables) or BasicSymbolic (@syms)?
_is_symbolic(c) = c isa Symbolics.Num || c isa SymbolicUtils.BasicSymbolic

# a symbolic constant as a plain number
function _number_if_constant(r)
    _is_symbolic(r) || return r
    u = _unwrapnum(Symbolics.unwrap(r))
    return u isa Number && !(u isa Symbolics.Num) ? u : r
end

# c with s^n -> v: s^k is v^(k ÷ n) s^(k % n); a Num stays a Num
function _subst_power(c, s, n, v)
    _is_symbolic(c) || return c
    n == 1 && return _number_if_constant(Symbolics.substitute(c, Dict(s => v)))
    su, vu = Symbolics.unwrap(s), Symbolics.unwrap(v)
    r = SymbolicUtils.Postwalk(function (x)
        (SymbolicUtils.iscall(x) && SymbolicUtils.operation(x) === (^)) || return x
        b, e = SymbolicUtils.arguments(x)
        e = _unwrapnum(e)
        (isequal(b, su) && e isa Integer && e >= n) || return x
        return vu^(e ÷ n) * su^(e % n)
    end)(Symbolics.unwrap(c))
    return _number_if_constant(c isa Symbolics.Num ? Symbolics.Num(r) : r)
end

# newcoef on every symbolic coefficient, inside operators and functions too; E if unchanged
function _subst_coefs(E::TensorExpression, newcoef)
    out = CoeffPair[]
    changed = false
    for (c, tt) in summands(E)
        c2 = _subst_coef(c, newcoef)
        fs = Any[_subst_factor(f, newcoef) for f in terms(tt)]
        same_factors = all(k -> fs[k] === terms(tt)[k], eachindex(fs))
        if same_factors
            _same_coef(c2, c) || (changed = true)
            isZero(c2) || push!(out, CoeffPair(c2, tt))
            continue
        end
        changed = true
        x = c2
        for f in fs
            x = x * f
        end
        x isa Number ? (iszero(x) || push!(out, CoeffPair(x, TensorTerm(TensorSuperType[])))) :
                       append!(out, summands(TensorExpression(x)))
    end
    changed || return E
    return isempty(out) ? zero() : TensorExpression(out)
end
function _subst_factor(f, newcoef)
    f isa OperatorSuperType || return f
    X = TensorExpression(operand(f))
    X2 = _subst_coefs(X, newcoef)
    if f isa Fn
        p2 = _subst_coef(f.p, newcoef)
        X2 === X && _same_coef(p2, f.p) && return f
        return f.f === (^) ? X2^p2 : Fn(f.f, X2, p2)
    end
    return X2 === X ? f : _with_operand(f, X2)
end

# newcoef on a symbolic coefficient, or a complex one's parts (real again if imag is 0)
function _subst_coef(c, newcoef)
    _is_symbolic(c) && return newcoef(c)
    (c isa Complex && (_is_symbolic(real(c)) || _is_symbolic(imag(c)))) || return c
    r = _subst_coef(real(c), newcoef) + im * _subst_coef(imag(c), newcoef)
    r isa Complex || return _number_if_constant(r)
    re, i = _number_if_constant(real(r)), _number_if_constant(imag(r))
    return i isa Number && !(i isa Symbolics.Num) && iszero(i) ? re : r
end

# unchanged? a change of type counts (Num vs complex Num)
_same_coef(a, b) = a === b || (typeof(a) === typeof(b) && isequal(a, b))

