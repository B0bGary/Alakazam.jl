struct RegisteredExpansion
    canonical_deriv::CovDerivSuperType
    expansion::TensorExpression
end
const _NO_MATCH = Dict{Index,Index}()
const DERIVATIVE_EXPANSIONS = Dict{String,RegisteredExpansion}()

Base.:(==)(a::RegisteredExpansion, b::RegisteredExpansion) =
    all(getfield(a, f) == getfield(b, f) for f in fieldnames(RegisteredExpansion))

clear_covariant!() = empty!(DERIVATIVE_EXPANSIONS)

# keyed by the derivative's name and coordinates
function register_expansion!(D::CovDerivSuperType, expansion::Tensorial)
    DERIVATIVE_EXPANSIONS[_identified_name(D)] = RegisteredExpansion(D, TensorExpression(expansion))
end

macro covariant(expr)
    @assert expr.head == :(=) "Expected `@register_expansion D[μ] = expansion`"
    lhs, rhs = expr.args
    return quote
        let _D = $(esc(lhs)), _rhs = $(esc(rhs))
            register_expansion!(_D, _rhs)
        end
    end
end

function get_expansion_for(D::CovDerivSuperType)::TensorExpression
    reg = get(DERIVATIVE_EXPANSIONS, _identified_name(D), nothing)
    reg === nothing && throw(KeyError("No expansion registered for $(D.data.name)"))

    canon_op_indices = op_indices(reg.canonical_deriv)
    D_op_indices = op_indices(D)
    if length(canon_op_indices) != length(D_op_indices)
        println("Registered expansion for $(D.data.name) has $(length(canon_op_indices)) operator indices, but found $(length(D_op_indices))")
        throw(FreeIndexMismatch())
    end
    # lightcone components must match exactly
    all(k -> _same_component(canon_op_indices[k], D_op_indices[k]), eachindex(canon_op_indices)) ||
        throw(KeyError("No expansion registered for $(D.data.name) with the components of $(D)"))
    # a slot at the other level is bridged by a metric; the expansion keeps the registered levels
    metrics = TensorSuperType[]
    λ = 1
    if any(k -> canon_op_indices[k][2] != D_op_indices[k][2], eachindex(canon_op_indices))
        claimed = IndexTypes[]
        collect_indices!(claimed, D)
        collect_indices!(claimed, reg.expansion)
        at = copy(D_op_indices)
        for k in eachindex(at)
            canon_op_indices[k][2] == at[k][2] && continue
            _can_raise_lower(at[k][1].index_set) ||
                throw(InvalidReplacementPattern("the expansion of $(D.data.name) is registered with its slot $k at the other level, and its set has no metric"))
            (s, g, slot) = _level_bridge(at[k], claimed)
            λ *= s
            push!(metrics, g)
            at[k] = slot
        end
        D = copy(D)
        set_op_indices!(D, at)
        update_indices!(D)
    end

    # @show reg.canonical_deriv
    mapping = construct_index_rep_map(reg.canonical_deriv, D)
    # @show mapping
    # convert Dict{String,Index} → Dict{Pair{Index,IndexPosition}, Pair{Index,IndexPosition}}
    # using the canonical expansion's index positions as keys
    ref = Dict{Pair{IndexSuperType,IndexPosition},Pair{IndexSuperType,IndexPosition}}()
    for (canon_name, actual_index) in mapping
        # find the canonical index+position pair from the registered expansion
        for summand in reg.expansion.summands
            for tensor in summand[2].terms
                for pair in indices(tensor)
                    if pair[1].name == canon_name
                        ref[pair] = actual_index => pair[2]
                    end
                end
            end
        end
    end

    expansion = copy(reg.expansion)
    for summand in expansion.summands
        for tensor in summand[2].terms
            set_indices_deep!(tensor, ref)
        end
        update_indices!(summand[2])
    end
    isempty(metrics) && return expansion
    return TensorExpression(λ * TensorTerm(metrics) * expansion)
end
function _expand_derivative(TEX::Union{TensorExpression,<:CovDerivSuperType}, D::CovDerivSuperType, outertex=nothing)
    return expand_derivative(TEX, D, get_expansion_for(D), outertex)
end


function expand_derivative(TEX::Union{TensorExpression,<:CovDerivSuperType}, outertex::Union{TensorExpression,Nothing}=nothing)
    if TEX isa CovDerivSuperType
        # @show TEX
        # println("is cov deriv")
        D = set_operand!(copy(TEX), zero())
        expanded = _expand_derivative(TEX, D, outertex)
        return expand_derivative(expanded, outertex)   # sweep again to capture any other derivs
    end

    parts = CoeffPair[]
    for summand in summands(TEX)
        new_summand_terms = summand[1]
        for term in terms(summand[2])
            if term isa CovDerivSuperType
                # @show term ,"cov"
                D = set_operand!(copy(term), zero())
                ex = expand_derivative(_expand_derivative(term, D, outertex), outertex)
                new_summand_terms *= _apart_from_term(ex, term, summand[2], new_summand_terms)
            elseif term isa OperatorSuperType
                # @show term
                if outertex===nothing
                    new_summand_terms *= set_operand!(copy(term), expand_derivative(operand(term), TEX))
                else
                    new_summand_terms *= set_operand!(copy(term), expand_derivative(operand(term), outertex))
                end
            else
                new_summand_terms *= term
            end
        end
        append!(parts, summands(TensorExpression(new_summand_terms)))
    end
    newtex = TensorExpression(parts)

    if any(term isa CovDerivSuperType for summand in summands(newtex) for term in terms(summand[2]))
        return expand_derivative(newtex, outertex)
    end
    return newtex
end

# expansion dummies renamed apart from the term and earlier ones (on a copy: it holds the operand)
function _apart_from_term(ex, term, tt, done)
    taken = IndexTypes[]
    done isa Tensorial && collect_indices!(taken, done)
    for t in terms(tt)
        t === term || collect_indices!(taken, t)
    end
    keep = Set(p[1] for p in free_indices_ordered(ex))
    used = IndexTypes[]
    collect_indices!(used, ex)
    any(q -> !isLightcone(q) && !(q isa DummyPatternIndex) && q in taken && !(q in keep), used) || return ex
    return rename_dummies_excluded(ex, taken)
end

"""Fully expand, apply derivatives and simplify"""
function derive(TEX::Union{TensorExpression,<:CovDerivSuperType})
    #remove prod rule here
    return simplify(apply_derivative(expand_derivative(TEX)))
end
"""Fully expand, apply derivatives and simplify"""
function derive(TEX::T) where T<:GeneratorDerivSuperType
    return simplify(apply_derivative(product_rule(TEX)))
end

"""
Apply derivatives and simplify.

A partial derivative carries no covariant expansion, so `expand_derivative` has nothing to rewrite
and is skipped.
"""
function derive(TEX::T) where T<:PartialSuperType
    return simplify(apply_derivative(TEX))
end
derive(TEX::Tensorial) = derive(TensorExpression(TEX))

#####
#props
######
"""
Returns which coordinates a derivative is with respect to.
"""
coord(D::DerivativeSuperType) = D.coord


###############################################################
###############################################################

#user-level macro for adding deriv actions
macro action(expr)
    @assert expr.head == :(=)

    lhs, rhs = expr.args
    @assert lhs.head == :call

    D = lhs.args[1]
    arg = lhs.args[2]

    return esc(:(add_derivative_action($D, $arg, $rhs)))
end




###############################################################
###############################################################

#derivation actions and patterns


derivative_actions = Dict{DerivativeSuperType,Dict{TensorSuperType,TensorExpression}}() #where {D<:}
# derivative_expansions = Dict{CovDerivSuperType,TensorExpression}()



"""
    metric_compatible(D::Type, g::Type) -> Bool

Whether derivatives of type `D` annihilate metrics of type `g` whatever those depend on, as a
Levi-Civita connection does its own metric. False unless declared with [`@compatible`](@ref).

Such a derivative carries the metric out past itself when popping, and `apply_derivative` sets its
action on the metric to zero.
"""
metric_compatible(::Type, ::Type) = false
metric_compatible(O::DerivativeSuperType, g::TensorSuperType) = metric_compatible(typeof(O), typeof(g))

"""
    @compatible D g

Declare derivatives of type `D` compatible with metrics of type `g`, and with any of their
subtypes: it defines [`metric_compatible`](@ref) to be true for them.

    @compatible Derivative Metric          # ∇g = 0
    @compatible CovDerivSuperType Metric   # every covariant derivative
"""
macro compatible(args...)
    # `@compatible D, g` arrives as a single tuple expression rather than as two arguments
    if length(args) == 1 && args[1] isa Expr && args[1].head === :tuple
        args = Tuple(args[1].args)
    end
    length(args) == 2 || error("@compatible takes a derivative type and a metric type; got $(length(args)) arguments.")
    D, g = esc(args[1]), esc(args[2])
    return quote
        $(_check_compatible)($D, $g)
        (::typeof($metric_compatible))(::Type{<:$D}, ::Type{<:$g}) = true
        nothing
    end
end

function _check_compatible(D, g)
    (D isa Type && D <: DerivativeSuperType) ||
        throw(ArgumentError("@compatible: $D is not a derivative type."))
    (g isa Type && g <: MetricSuperType) ||
        throw(ArgumentError("@compatible: $g is not a metric type."))
    return nothing
end

"""
    commutes_with_metric(O, g) -> Bool

Whether the metric `g` may be carried out past the derivative `O`: whether `O(g·T) = g·O(T)`, which
holds exactly when `O` annihilates `g`: `O` is `metric_compatible` with it, or `g` does not depend
on what `O` differentiates. `pop_metric` consults this before moving a metric it has popped off an
operand out through the derivative.
"""
commutes_with_metric(O::DerivativeSuperType, g) =
    metric_compatible(O, g) || isdisjoint(function_of(g), coord(O))
# commutes_with_metric(::DerivativeSuperType, g) = false

function ==(a::DerivativeSuperType, b::DerivativeSuperType)#check to see if derivatives commute
    #partials: the whole chain up to allowed swaps, so that equality is transitive (and hash agrees)
    if a isa PartialDerivative || b isa PartialDerivative
        return a isa PartialDerivative && b isa PartialDerivative && _chain_signed_equals(a, b, false) == (true, 1)
    end
    return _same_identity(a, b) && op_indices(a) == op_indices(b) && operand(a) == operand(b)
end
"""
A partial is hashed by its whole chain, whose order equality ignores, so the hashes are summed.

"""
function Base.hash(d::DerivativeSuperType, h::UInt)
    acc = zero(UInt)
    op = d
    while true                                      #walked rather than collected: no allocation
        hh = hash(name(op))
        @inbounds for p in op_indices(op)
            hh = hash(p[1].uid, hash(p[2].position, hh))
        end
        acc += hh
        d isa PartialDerivative || break
        op = isTensor(operand(op))
        op isa PartialDerivative || break
    end
    return hash(acc, h)
end

"""
Checks if two derivative expressions are the same, up to an overall sign.
"""
function signed_equals(a::DerivativeSuperType, b::DerivativeSuperType)#check to see if derivatives commute
    if a isa PartialDerivative || b isa PartialDerivative
        (a isa PartialDerivative && b isa PartialDerivative) || return (false, 0)
        return _chain_signed_equals(a, b)
    end
    _same_identity(a, b) || return (false, 0)
    if op_indices(a) == op_indices(b) && operand(a) == operand(b) #basic check
        return (true, 1)
    end
    # indices reordered: the operator's own symmetry may relate them
    if !isempty(tableaux(a)) && op_indices(a) != op_indices(b)
        r = _signed_equals_by_symmetry(a, b)
        r[1] && return r
    end
    opra = isTensor(operand(a))
    oprab = isTensor(operand(b))
    if oprab !== nothing && opra !== nothing
        if opra isa DerivativeSuperType && oprab isa DerivativeSuperType #nested ops
            #check to see if the operand of one derivative is the other, and if the operators are the same (if they commute then this is true)
            #note that i think this is not deep!! if many partials etc
            if op_indices(opra) == op_indices(b) && op_indices(oprab) == op_indices(a) && name(opra) == name(b) && name(oprab) == name(a) && operand(opra) == operand(oprab)
                return derivatives_commute_signed(a::DerivativeSuperType, b::DerivativeSuperType)
            elseif op_indices(a) == op_indices(b)
                # same outer derivative: compare the inner ones (linear, so their sign is the sign)
                return signed_equals(opra, oprab)
            else
                return (false, 0)
            end
        else
            # same name and indices before the operands are compared
            (name(a) == name(b) && op_indices(a) == op_indices(b)) || return (false, 0)
            val = same_tensor_mod_dummies(opra, oprab)
            return (Bool(abs(val)), val)
        end
    end
    return (false, 0)
end

function signed_equals(a::OperatorSuperType, b::OperatorSuperType)#check to see if ops commute
    # different free indices: never equal, and not subtractable below
    if _same_identity(a, b) && op_indices(a) == op_indices(b) && free_indices(operand(a)) == free_indices(operand(b))
        if operand(a) == operand(b) #basic check
            return (true, 1)
        elseif isTensor(operand(a))!==nothing && isTensor(operand(b))!==nothing
            val = same_tensor_mod_dummies(isTensor(operand(a)), isTensor(operand(b)))
            # only a linear operator takes a sign out: a function needs val == 1
            a isa DifferentiableFunctionSuperType && val != 1 && return (false, 0)
            return (Bool(abs(val)), val)
        elseif isZeroTens(collect_terms(operand(a) - operand(b)))
            # equal up to dummy names; +1 always, as the operator need not be linear
            return (true, 1)
        end
    elseif !isempty(tableaux(a)) && _same_identity(a, b) && op_indices(a) != op_indices(b)
        return _signed_equals_by_symmetry(a, b)
    end
    # println("checking operatos")
    return (false, 0)
end

"""
`a = s b` by the operator's own symmetry: both in canonical order, then compared.
"""
function _signed_equals_by_symmetry(a::OperatorSuperType, b::OperatorSuperType)
    n = length(op_indices(a))
    length(op_indices(b)) == n || return (false, 0)
    (sa, ia) = find_canonical_rep(a)
    (sb, ib) = find_canonical_rep(b)
    (sa == 0 || sb == 0 || view(ia, 1:n) != view(ib, 1:n)) && return (false, 0)
    (eq, s) = signed_equals(_set_slots!(copy(a), ia), _set_slots!(copy(b), ib))
    return eq ? (true, sa * sb * s) : (false, 0)
end

"""
Commutation of derivative operators. While partials automatically commute, they do not nec. commute with covariant derivatives.
"""
mutable struct CovariantCommutator
    grading::Int #±1 for commutator or anticommutator
    A::DerivativeSuperType
    B::DerivativeSuperType
    C::TensorExpression
end

derivative_algebra = Dict{Tuple{CommutatorKey,CommutatorKey},CovariantCommutator}() #integer is 1 for comm, -1 for anticommut, expression is the result of the commutator/anticommutator (eg for fermionic derivatives)

# ==(C1::Commutator,C2::Commutator)= f1==f2 for fields in C1,C2
==(a::CovariantCommutator, b::CovariantCommutator) = begin
    a.grading == b.grading &&
        a.A == b.A &&
        a.B == b.B &&
        a.C == b.C
end

"""
Non-commuting derivatives.
"""
function add_commutator!(grading::Integer, A::DerivativeSuperType, B::DerivativeSuperType, C::Union{Tensorial,SymorNum})
    C = TensorExpression(C)                 # C may also be a tensor, a term or a number
    if free_indices(A * B) != free_indices(C) && !isZeroTens(C)
        throw(InvalidCommutatorDefinition(A, B, C))
    end
    derivative_algebra[minmax(_ckey(A), _ckey(B))] = CovariantCommutator(grading, A, B, C)
end
function add_commutator!(va::CovariantCommutator)
    k=minmax(_ckey(va.A), _ckey(va.B))
    derivative_algebra[k]=va
end

# remove the relation of two derivatives
function remove_commutator!(A::DerivativeSuperType, B::DerivativeSuperType)
    key=minmax(_ckey(A),_ckey(B))
    if haskey(derivative_algebra,key)
        delete!(derivative_algebra,key)
    end
end

function get_commutator(A::DerivativeSuperType, B::DerivativeSuperType; context=())
    comrel = get(derivative_algebra, minmax(_ckey(A), _ckey(B)), nothing)
    comrel === nothing && return (0, zero()) #no commutation rels defined, no swap allowed! (different to matrix behaviour)
    return _apply_relation(comrel, A, B, context)
end

function commute(D::DerivativeSuperType)
    r = _swap_outer(D)
    r === nothing && return D #do nothing
    sign, swapped, brought = r
    return sign * swapped + brought
end

# D swapped with the derivative it acts on: (sign, swapped, brought), D = sign swapped + brought;
# nothing without a relation. `context` is kept apart from the relation's pairs
function _swap_outer(D::DerivativeSuperType; context=())
    oprd = isTensor(operand(D))
    oprd isa DerivativeSuperType || return nothing
    (sign, swout) = get_commutator(D, oprd; context=(operand(oprd), context...))
    sign == 0 && return nothing
    oprdoprd = operand(oprd)
    Dp = copy(D)
    set_operand!(Dp, oprdoprd)
    oprdout = copy(oprd)
    set_operand!(oprdout, Dp)
    return sign, oprdout, _act_through_indices(set_operand_deep!(swout, oprdoprd))
end

# a chain's operators j, j + 1 swapped: (sign, chain, brought), as _swap_outer; nothing if none
function _chain_swap(g::DerivativeSuperType, j::Int)
    ops = get_operator_chain(g, DerivativeSuperType)
    r = _swap_outer(ops[j]; context=Tuple(ops[1:(j - 1)]))
    r === nothing && return nothing
    sign, swapped, brought = r
    j == 1 && return sign, swapped, brought
    outer = ops[1:(j - 1)]
    return sign, rebuild_nested(outer, swapped), product_rule(TensorExpression(rebuild_nested(outer, brought)))
end

# swaps bringing a chain to the order `key`: (sign, brought); nothing if a swap has no relation
function _back_in_order(g::DerivativeSuperType, key)
    key = collect(key)
    sign, brought, cur = 1, CoeffPair[], g
    while true
        j = findfirst(k -> key[k] > key[k + 1], 1:(length(key) - 1))
        j === nothing && return sign, brought
        r = _chain_swap(cur, j)
        r === nothing && return nothing
        s, cur, rest = r
        isZeroTens(rest) || append!(brought, summands(sign * rest))
        sign *= s
        key[j], key[j + 1] = key[j + 1], key[j]
    end
end

"""
    commute_right(E, N)

Moves operators named `N` (a name, or a tuple or vector of them) right through the operators they
act on, by their commutation relations. One pass: what a relation brings is not moved again, so
repeat `derive(commute_right(E, N))` to a fixed point, as for `commute_right(D(P(P(X))), "D")`.
"""
function commute_right(D::DerivativeSuperType, N)
    _moves_within(D, N) || return D
    D=product_rule(D)
    if isTensor(D)!==nothing
        D=isTensor(D)
        if D isa DerivativeSuperType
            oprd=isTensor(operand(D))
            if oprd isa DerivativeSuperType && _moves_right(D, N) && !_moves_right(oprd, N)
                (sign, swout)=get_commutator(D, oprd; context=(operand(oprd),))
                if sign!=0
                    oprdoprd=operand(oprd)
                    Dp=copy(D)
                    set_operand!(Dp, oprdoprd)
                    oprdout=copy(oprd)
                    Dp=commute_right(Dp, N)
                    # a relation's pairs kept apart from the operator's own indices
                    set_operand!(oprdout, _apart_from_operator(TensorExpression(Dp), op_indices(oprdout)))
                    return sign*oprdout+_act_through_indices(set_operand_deep!(swout, oprdoprd))
                end
            end
            # it stays where it is, and what it acts on is moved
            inner = commute_right(operand(D), N)
            inner === operand(D) && return D
            D = copy(D)
            set_operand!(D, _apart_from_operator(inner, op_indices(D)))
        end
    else
        return commute_right(D, N)
    end
    return D
end

# rewritten factors' dummies renamed apart from the term
function commute_right(E::TensorExpression, N)
    out = CoeffPair[]
    changed = false
    for (c, tt) in summands(E)
        ts = terms(tt)
        rs = [commute_right(f, N) for f in ts]
        if all(k -> rs[k] === ts[k], eachindex(ts))
            push!(out, CoeffPair(c, tt))
            continue
        end
        changed = true
        acc = c
        for (f, r) in zip(ts, rs)
            acc *= r === f ? f : _action_apart(r, ts, f, acc)
        end
        append!(out, summands(TensorExpression(acc)))
    end
    changed || return E
    return isempty(out) ? zero() : TensorExpression(out)
end
commute_right(tt::Tensorial, N) = commute_right(TensorExpression(tt), N)
commute_right(tt::TensorSuperType, N) = tt

_moves_right(D, N::AbstractString) = name(D) == N
_moves_right(D, N) = name(D) in N
# anything for commute_right to move in D?
function _moves_within(D, N)
    D isa DerivativeSuperType || return false
    inner = (f for (_, tt) in summands(operand(D)) for f in terms(tt))
    _moves_right(D, N) && any(f -> f isa DerivativeSuperType && !_moves_right(f, N), inner) && return true
    return any(f -> _moves_within(f, N), inner)
end

# add_index_action!'s registry: per operator key, (operator, tensor, result) triples
const index_actions = Dict{CommutatorKey,Vector{Tuple{DerivativeSuperType,TensorSuperType,TensorExpression}}}()
const _INDEX_ACTION_NAMES = Set{String}()          #their operators' names, a cheap test before the key
_acts_on_indices(D) = D isa DerivativeSuperType && !isempty(_INDEX_ACTION_NAMES) && name(D) in _INDEX_ACTION_NAMES &&
                      haskey(index_actions, _ckey(D))

"""
    add_index_action!(O, V, rhs)

`O` acts through each free index of `V`'s set as `rhs` gives for `V`'s one index, as a generator:
M_{αβ}V_γ = ½(ε_{γα}V_β + ε_{γβ}V_α). The other level is acted on as the dual (V^a ↦ A^a{}_bV^b
gives W_a ↦ -A^b{}_aW_b); a rule from `add_derivative_action` comes first. Not saved in headers.
"""
function add_index_action!(O::DerivativeSuperType, V::TensorSuperType, rhs)
    rhs = TensorExpression(rhs)
    length(indices(V)) == 1 || throw(ArgumentError("an index action is given by its action on a tensor with one index, not $V"))
    L = indices(V)[1][2]
    Set{IndexPair}(keys(free_indices(rhs))) == Set{IndexPair}(vcat(op_indices(O), indices(V))) ||
        throw(ArgumentError("$rhs should carry the free indices of $O acting on $V"))
    for (_, tt) in summands(rhs)
        vs = [f for f in terms(tt) if !(f isa OperatorSuperType) && name(f) == name(V) && length(indices(f)) == 1]
        (length(vs) == 1 && indices(vs[1])[1][2] == L) ||
            throw(ArgumentError("each term of $rhs should hold $(name(V)) once, at the level it has in $V"))
    end
    push!(get!(Vector{Tuple{DerivativeSuperType,TensorSuperType,TensorExpression}}, index_actions, _ckey(O)),
          (copy(O), copy(V), rhs))
    push!(_INDEX_ACTION_NAMES, name(O))
    return nothing
end

"""
`D` on the factor `X` by its index actions, or `nothing`; levels bridged by the metric.
"""
function _index_action(D::DerivativeSuperType, X::TensorSuperType)
    _acts_on_indices(D) || return nothing
    xi = indices(X)
    taken = IndexTypes[]
    collect_indices!(taken, D)
    out = zero()
    for (O, V, rhs) in index_actions[_ckey(D)]
        length(op_indices(O)) == length(op_indices(D)) || continue
        v, L = indices(V)[1]
        S = v.index_set
        claimed = copy(taken)
        collect_indices!(claimed, rhs)
        # O's indices to D's (metric-bridged where levels differ), V's index to a fresh one
        names = Dict{IndexPair,IndexPair}()
        bridge = 1
        for (p, q) in zip(op_indices(O), op_indices(D))
            if p[2] == q[2]
                names[p] = q
            else
                (λ, g, slot) = _level_bridge(q, claimed)
                names[p] = slot
                bridge = bridge * λ * g
            end
        end
        w = _fresh_index(S, claimed)
        push!(claimed, w)
        names[v=>L] = w => L
        r = rename_dummies_excluded(rhs, claimed)
        collect_indices!(claimed, r)
        r = set_indices_deep!(copy(r), names)
        acc = zero()
        for (f, pos) in xi
            (f.index_set === S && !isLightcone(f) && count(q -> q[1] == f, xi) == 1) || continue
            for (c, tt) in summands(r)
                ts = terms(tt)
                iv = findfirst(t -> !(t isa OperatorSuperType) && name(t) == name(V) && length(indices(t)) == 1, ts)
                x = indices(ts[iv])[1]
                F = c * prod((ts[j] for j in eachindex(ts) if j != iv); init=1)
                if pos == L
                    σ = Dict{IndexPair,IndexPair}((w => L) => (f => L))
                    acc += set_indices_deep!(copy(TensorExpression(F)), σ) *
                           set_indices_deep!(copy(X), Dict{IndexPair,IndexPair}((f => pos) => get(σ, x, x)))
                else
                    # the dual: X's slot taken by a fresh pair with A, with a minus sign
                    e = _fresh_index(S, claimed)
                    push!(claimed, e)
                    Xk = set_indices_deep!(copy(X), Dict{IndexPair,IndexPair}((f => pos) => (e => pos)))
                    if count(q -> q[1] == x[1], indices(tt)) == 2
                        σ = Dict{IndexPair,IndexPair}((w => L) => (e => L), op_pos(x) => (f => pos))
                        acc -= set_indices_deep!(copy(TensorExpression(F)), σ) * Xk
                    else
                        σ = Dict{IndexPair,IndexPair}((w => L) => (e => L))
                        acc -= set_indices_deep!(copy(TensorExpression(F)), σ) * KroneckerDelta([get(σ, x, x), f => pos]) * Xk
                    end
                end
            end
        end
        out += bridge * acc
    end
    return out
end

# act the operators in `E` that act through indices (a commutator's curvature)
function _act_through_indices(E::TensorExpression)
    isempty(_INDEX_ACTION_NAMES) && return E
    any(f -> _acts_on_indices(f), (f for (_, tt) in summands(E) for f in terms(tt))) || return E
    parts = CoeffPair[]
    for (c, tt) in summands(E)
        ts = terms(tt)
        acc = c
        for f in ts
            acc *= _acts_on_indices(f) ? _action_apart(_apply_outer(f), ts, f, acc) : f
        end
        append!(parts, summands(TensorExpression(acc)))
    end
    return isempty(parts) ? zero() : TensorExpression(parts)
end
_act_through_indices(E) = E

"""
    add_commutator!(grading, A, B, C, V => rhs, ...)

A relation [A, B]X = C(X) that also acts through X's free indices of `V`'s set as `rhs` gives for
`V`, as [∇_a, ∇_b]V^c = R^c{}_{dab}V^d; `C` is the rest (a torsion, or 0). See
[`add_index_action!`](@ref).
"""
function add_commutator!(grading::Integer, A::DerivativeSuperType, B::DerivativeSuperType, C, actions::Pair...)
    isempty(actions) && return add_commutator!(grading, A, B, C)
    R = Derivative(string("[", name(A), ",", name(B), "]"), coord(A), vcat(op_indices(A), op_indices(B))...)
    for (V, rhs) in actions
        add_index_action!(R, V, rhs)
    end
    return add_commutator!(grading, A, B, TensorExpression(C) + R)
end



"""
Checks to see if derivatives commute, up to a sign.
"""
function derivatives_commute_signed(D1::DerivativeSuperType, D2::DerivativeSuperType)
    if typeof(D1) <: PartialDerivative && typeof(D2) <: PartialDerivative
        _partials_swap(D1, D2) || return (false, 0)
        #use grading of the derivative itself, not the grading of full object since we commute ops not expressions
        if (op_grading(D1) * op_grading(D2) == 0) #commute if bb or fb
            return (true, 1) #regular partial derivatives commute
        else
            return (true, -1) #fermionic derivatives anticommute... add anti behaviour later
        end
    end
    return (false, 0)       # other pairs are only reordered by `commute`, through a registered relation
end

function derivatives_commute(D1::DerivativeSuperType, D2::DerivativeSuperType)
    return derivatives_commute_signed(D1, D2) == (true, 1)
end

"""
Whether two partials may be exchanged. An index at the default position hides a metric,
∂^a = g^{ab}∂_b, so the partials swap only if each hidden metric passes through the other
derivative, as `commutes_with_metric` decides for the metric the set builds.
"""
function _partials_swap(D1::DerivativeSuperType, D2::DerivativeSuperType)
    for (D, E) in ((D1, D2), (D2, D1)), (i, pos) in op_indices(D)
        S = i.index_set
        (pos == S.default_position && S.metric_type !== nothing) || continue   #nothing hidden
        isempty(S.metric_function) && continue                                  #a constant metric passes
        (metric_compatible(typeof(E), S.metric_type) || isdisjoint(S.metric_function, coord(E))) || return false
    end
    return true
end

"""
    _chain_signed_equals(a, b, mod_dummies=true) -> (Bool, sign)

Whether two partials are equal up to a sign. The chains are the same up to allowed swaps
(`_partials_swap`) when they hold the same derivatives and every pair that may not swap keeps its
relative order
"""
function _chain_signed_equals(a::PartialDerivative, b::PartialDerivative, mod_dummies::Bool=true)
    u, v = get_operator_chain(a, PartialDerivative), get_operator_chain(b, PartialDerivative)
    n = length(u)
    n == length(v) || return (false, 0)
    #the k-th occurrence of a derivative in u is the k-th in v: repeats then never cross
    p = zeros(Int, n)
    used = falses(n)
    for i in 1:n
        j = findfirst(k -> !used[k] && _same_identity(u[i], v[k]) && op_indices(u[i]) == op_indices(v[k]), 1:n)
        j === nothing && return (false, 0)
        used[j] = true
        p[i] = j
    end
    sign = 1
    for i in 1:n, j in (i + 1):n
        p[i] < p[j] && continue
        _partials_swap(u[i], u[j]) || return (false, 0)
        sign *= (-1)^(op_grading(u[i]) * op_grading(u[j]))
    end
    ra, rb = operand(u[end]), operand(v[end])
    ra == rb && return (true, sign)
    mod_dummies || return (false, 0)
    ta, tb = isTensor(ra), isTensor(rb)
    if ta !== nothing && tb !== nothing && !(ta isa DerivativeSuperType) && !(tb isa DerivativeSuperType)
        val = same_tensor_mod_dummies(ta, tb)
        return isZero(val) ? (false, 0) : (true, sign * val)
    end
    return (false, 0)
end


# `levels = false`: either level, for an action read through the metric
function same_operator(D1::DerivativeSuperType, D2::DerivativeSuperType; levels::Bool=true)
    _same_identity(D1, D2) || return (false => _NO_MATCH)
    ind1 = op_indices(D1);
    ind2 = op_indices(D2)
    length(ind1) == length(ind2) || return (false => _NO_MATCH)

    # cheap structural pass: positions and index sets must agree
    @inbounds for i in eachindex(ind1)
        ((!levels || ind1[i][2].position == ind2[i][2].position) &&
         ind1[i][1].index_set === ind2[i][1].index_set) || return (false => _NO_MATCH)
    end

    # only now build the map. lightcone indices must match exactly
    doubles = Dict{Index,Index}()
    @inbounds for i in eachindex(ind1)
        a, b = ind1[i][1], ind2[i][1]
        _same_component(ind1[i], ind2[i]) || return (false => _NO_MATCH)
        if isLightcone(a)
            continue
        elseif haskey(doubles, a)
            doubles[a] == b || return (false => _NO_MATCH)
        else
            doubles[a] = b
        end
    end
    return (true => doubles)
end

function add_derivative_action(D::T, exp, res::E) where {T<:DerivativeSuperType,E<:SymorNum}
    add_derivative_action(D, exp, TensorExpression(res))
end
"""
Define action of a derivative operator on some basis of tensors.
"""
function add_derivative_action(D::T, exp::TensorTerm, res::E) where {T<:DerivativeSuperType,E<:Union{TensorSuperType,TensorExpression,TensorTerm}}
    length(terms(exp)) == 1 || throw(InvalidDerivativeBasis(D, exp))
    return add_derivative_action(D, terms(exp)[1], res)
end

function add_derivative_action(D::T, exp::TensorExpression, res::E) where {T<:DerivativeSuperType,E<:Union{TensorSuperType,TensorExpression,TensorTerm}}
    (length(summands(exp)) == 1 && length(terms(term(summands(exp)[1]))) == 1) ||
        throw(InvalidDerivativeBasis(D, exp))
    return add_derivative_action(D, terms(term(summands(exp)[1]))[1], res)
end
function add_derivative_action(D::T, exp::TensorSuperType, res::E) where {T<:DerivativeSuperType,E<:Union{TensorSuperType,TensorExpression,TensorTerm}}
    key = nothing
    in_dict = false
    pattern_ref = Dict()
    res = TensorExpression(res)
    for ky in keys(derivative_actions)
        out = same_operator(D, ky)
        B = out[1]
        o = out[2]
        if B == true
            key = ky
            in_dict = true
            pattern_ref = o
            break
        end
    end

    #check to make sure action not already defined, else add

    #now we have index pattern if we found a match
    if in_dict
        exp, res = _action_indices_apart(exp, res, pattern_ref)
        action_dict = derivative_actions[key] #all registered derivatives to act on
        for k in keys(action_dict)#looks through all tensors
            if same_tensor_mod_pattern(exp, k, pattern_ref)[1]
                return false #already in the dict
            end
        end
        #no matches found.... proceed

        #need to make sure correct indices
        pat_adj_tensor = index_to_pattern(exp, pattern_ref)
        pat_adj_out = index_to_pattern(res, pattern_ref)
        derivative_actions[key][pat_adj_tensor] = pat_adj_out #adds the expression
        return true
    else
        derivative_actions[D] = Dict()
        derivative_actions[D][exp] = res #adds the expression
        return true
    end
end


"""
`exp`, `res` with indices named like `map`'s targets renamed apart, before storing on them.
"""
function _action_indices_apart(exp, res, map)
    isempty(map) && return exp, res
    targets = Set{IndexSuperType}(values(map))
    used = OrderedSet{IndexSuperType}()
    collect_indices!(used, exp)
    collect_indices!(used, res)
    clash = [q for q in used if q in targets && !haskey(map, q) && !isLightcone(q) && !(q isa DummyPatternIndex)]
    isempty(clash) && return exp, res
    claimed = IndexTypes[q for q in Iterators.flatten((keys(map), values(map), used))]
    rep = Dict{IndexPair,IndexPair}()
    for q in clash
        new = _fresh_index(q.index_set, claimed)
        push!(claimed, new)
        rep[q=>upper] = new => upper
        rep[q=>lower] = new => lower
    end
    exp = copy(exp)
    set_indices_deep!(exp, rep)
    res = copy(res)
    set_indices_deep!(res, rep)
    return exp, res
end

#given an expression/tensor rename/relabel indices according to a particular pattern

function index_to_pattern(T1::TensorExpression, pattern_ref::Dict{Index,Index})
    out = CoeffPair[]
    for summand in summands(T1)
        new_summand = summand[1]
        for term in terms(summand[2])
            new_summand *= index_to_pattern(term, pattern_ref)
        end
        append!(out, summands(TensorExpression(new_summand)))
    end
    return TensorExpression(out)
end


function index_to_pattern(T1::TensorSuperType, pattern_ref::Dict{Index,Index})
    # an operator: its own indices and its operand's, not just its index cache
    if T1 isa OperatorSuperType
        newO = copy(T1)
        set_op_indices!(newO, IndexPair[get(pattern_ref, i, i) => p for (i, p) in op_indices(T1)])
        set_operand!(newO, index_to_pattern(operand(T1), pattern_ref))
        return newO
    end
    newT = copy_owned(T1)
    ind1 = indices(newT)
    for ind in eachindex(ind1)
        if haskey(pattern_ref, ind1[ind][1])
            new_ind = pattern_ref[ind1[ind][1]]
            ind1[ind] = new_ind => ind1[ind][2]
        end
    end
    return newT
end


# checks if tensors are the same in terms of structure of indices, ignoring the specfic name
# eg differentiating between contracted and non contracted
function same_tensor_mod_pattern(T1::T, T2::T_2, index_dict::Dict{Index,Index}; levels::Bool=true) where {T<:TensorSuperType,T_2<:TensorSuperType}
    _same_tensor_kind(T1, T2) || return (false, _NO_MATCH)       # same tensor, coordinates included

    ind1 = indices(T1)
    ind2 = indices(T2)
    n = length(ind1)
    n == length(ind2) || return (false, _NO_MATCH)

    # cheap pass: positions and index sets must agree, no allocation
    @inbounds for i in 1:n
        (!levels || ind1[i][2] == ind2[i][2]) || return (false, _NO_MATCH)
        ind1[i][1].index_set === ind2[i][1].index_set || return (false, _NO_MATCH)
    end

    # second pass: the index map; lightcone components must match
    temp_dict = Dict{Index,Index}()
    sizehint!(temp_dict, n)
    @inbounds for i in 1:n
        a, b = ind1[i][1], ind2[i][1]
        _same_component(ind1[i], ind2[i]) || return (false, _NO_MATCH)
        if isLightcone(a)
            continue
        elseif haskey(index_dict, a)
            index_dict[a] == b || return (false, _NO_MATCH)
        elseif haskey(temp_dict, a)
            temp_dict[a] == b || return (false, _NO_MATCH)
        else
            temp_dict[a] = b
        end
    end
    return (true, temp_dict)
end


##############################################################################################################################
##############################################################################################################################

#applying derivatives

#leibniz out the operands of all derivatives in an expression

function apply_derivative(TEX::TensorExpression)
    s = summands(TEX)
    isempty(s) && return TEX

    found = false
    for (_, tt) in s, t in terms(tt)
        if t isa DerivativeSuperType
            found = true;
            break
        end
    end
    found || return TEX

    out = CoeffPair[]
    sizehint!(out, length(s))
    for (coef, tt) in s
        nt = coef
        ts = terms(tt)
        for t in ts
            if t isa DerivativeSuperType
                d = copy(t)
                # pairs brought from inside kept apart from the derivative's indices
                set_operand!(d, _apart_from_operator(apply_derivative(operand(d)), op_indices(d)))
                r = _apply_outer(d)
                # the chain rule's and an action's own dummies renamed apart
                r = _holds_function(t) ? _dummies_apart(r, ts, t, nt) : _action_apart(r, ts, t, nt)
                nt *= r
            else
                nt *= t
            end
        end
        isZeroTens(nt) && continue
        append!(out, summands(TensorExpression(nt)))
    end
    isempty(out) && return zero()
    return TensorExpression(out)
end
# A single product, or a lone tensor, is not a `TensorExpression`, so neither
# matched a method and an identity written as one product raised a MethodError
# while the same identity written as a difference went through. Both delegate,
# so the semantics are the ones the expression method already has: a term with
# no derivative in it comes back unchanged.
apply_derivative(TT::TensorTerm) = apply_derivative(TensorExpression(TT))
apply_derivative(T::TensorSuperType) = apply_derivative(TensorExpression(T))

# apply D itself to an operand already worked out, dropping annihilated terms
function _apply_outer(D::DerivativeSuperType)
    Dx = product_rule(D)
    s = summands(Dx)
    isempty(s) && return zero()

    out = CoeffPair[]
    sizehint!(out, length(s))
    factors = TensorSuperType[]
    for (coef, tt) in s
        ts = terms(tt)
        empty!(factors)
        sizehint!(factors, length(ts))
        c = coef
        simple = true
        annihilated = false
        for tensor in ts
            if tensor isa DerivativeSuperType
                tens = terms(term(summands(operand(tensor))[1]))[1]
                fo = function_of(tens)
                hit = false
                for cc in coord(tensor)
                    if cc in fo
                        ;
                        hit = true;
                        break;
                    end
                end
                # ∂ of a constant or of a compatible metric: zero (an index action acts regardless)
                if (!hit && !_acts_on_indices(tensor)) || metric_compatible(tensor, tens)
                    annihilated = true
                    break
                end
                res = tens isa DifferentiableFunctionSuperType ? _chain_rule(tensor, tens, ts) :
                      _action_apart(perform_derivative_action(tensor), ts, tensor, factors)
                if res isa TensorSuperType
                    push!(factors, res)
                else
                    sm = summands(TensorExpression(res))
                    if length(sm) == 1
                        c = c * sm[1][1]
                        append!(factors, terms(sm[1][2]))
                    else
                        simple = false
                        break
                    end
                end
            else
                push!(factors, tensor)
            end
        end
        annihilated && continue

        local oterm
        if simple
            term_out = TensorTerm(copy(factors))
            _check_term_indices(term_out)
            oterm = c * term_out
        else
            oterm = coef                       # rare: rebuild the general (quadratic) way
            for tensor in ts
                if tensor isa DerivativeSuperType
                    f = terms(summands(operand(tensor))[1][2])[1]
                    oterm *= f isa DifferentiableFunctionSuperType ? _chain_rule(tensor, f, ts) :
                             _action_apart(perform_derivative_action(tensor), ts, tensor, oterm)
                else
                    oterm *= tensor
                end
            end
        end
        isZeroTens(oterm) && continue
        append!(out, summands(oterm))
    end
    isempty(out) && return zero()
    return TensorExpression(_RAW, out)
end

"""
A rule's result `r` with its own pairs renamed away from `map`'s targets, where they clash.
"""
function _pairs_apart(r, map)
    own = _bound_indices(r)
    isempty(own) && return r
    any(d -> d in values(map), own) || return r
    taken = OrderedSet{IndexSuperType}()
    for (a, b) in map
        push!(taken, a)
        push!(taken, b)
    end
    return rename_dummies_excluded(r, taken)
end

"""
An action's result `r` with clashing pairs renamed apart from `ts` (bar `skip`) and `acc`.
"""
function _action_apart(r, ts, skip, acc=nothing)
    r isa Tensorial || return r
    own = _bound_indices(r)
    isempty(own) && return r
    taken = OrderedSet{IndexSuperType}()
    acc isa Tensorial && collect_indices!(taken, acc)
    acc isa AbstractVector && foreach(t -> collect_indices!(taken, t), acc)
    _collect_but!(taken, ts, skip)
    any(in(taken), own) || return r
    return rename_dummies_excluded(r, taken)
end

# the pairs `r` binds, each summand's in a sum operand (an operator caches its first only)
function _bound_indices(r)
    _has_sum_operand(r) || return dummies(r)
    used = OrderedSet{IndexSuperType}()
    collect_indices!(used, r)
    free = free_indices_ordered(r)
    return IndexSuperType[q for q in used if !isLightcone(q) && !(q isa DummyPatternIndex) && !any(p -> p[1] == q, free)]
end
_has_sum_operand(r::TensorExpression) = any(s -> any(_has_sum_operand, terms(s[2])), summands(r))
_has_sum_operand(r::TensorTerm) = any(_has_sum_operand, terms(r))
function _has_sum_operand(t::OperatorSuperType)
    op = operand(t)
    op isa TensorExpression || return false
    S = summands(op)
    return length(S) > 1 || any(s -> any(_has_sum_operand, terms(s[2])), S)
end
_has_sum_operand(t) = false

"""
Performs the actual derivative operation on tensors for which it is defined.
Assumes already has used product rule.
If there are rules (as defined by add_derivative_action), then the derivative will be performed, else expressions will be left alone eg ∇B
"""
function perform_derivative_action(D::DerivativeSuperType)
    f = terms(summands(operand(D))[1][2])[1]
    f isa DifferentiableFunctionSuperType && return _chain_rule(D, f)
    oinds = indices(operand(D))
    shared = [p for p in op_indices(D) if !isLightcone(p) && any(q -> q[1] == p[1], oinds)]
    isempty(shared) || return _act_apart(D, shared, false)
    oprd = terms(summands(operand(D))[1][2])[1]
    dname = name(D)
    oname = name(oprd)

    for (ky, action_dict) in derivative_actions
        name(ky) == dname || continue                 # cheap reject before same_operator
        matched, o = same_operator(D, ky)
        matched || continue
        for (k, replacement) in action_dict
            name(k) == oname || continue              # cheap reject before the full comparison
            ok, om = same_tensor_mod_pattern(oprd, k, o)
            ok || continue
            # build the inverse map once, in place
            all_invs = Dict{Index,Index}()
            sizehint!(all_invs, length(o) + length(om))
            for (a, b) in o
                ;
                all_invs[b] = a;
            end
            for (a, b) in om
                ;
                all_invs[b] = a;
            end     # om entries win, matching merge(inv_o, inv_om)
            return index_to_pattern(_pairs_apart(replacement, all_invs), all_invs)
        end
    end
    # a self-contracted field matches no rule as is (an index action passes the pair)
    internal = _internal_pairs(oprd)
    if !isempty(internal) && !_acts_on_indices(D)
        r = _act_apart(D, internal, true)
        r === D || return r
    end
    r = _act_other_levels(D, oprd)
    r === D || return r
    # no rule: act through indices
    a = _index_action(D, oprd)
    return a === nothing ? D : a
end

"""
A rule declared at other levels, read through the metric where derivatives allow; `D` if none.
"""
function _act_other_levels(D::DerivativeSuperType, oprd)
    for (ky, action_dict) in derivative_actions
        name(ky) == name(D) || continue
        matched, o = same_operator(D, ky; levels=false)
        matched || continue
        for (k, replacement) in action_dict
            name(k) == name(oprd) || continue
            same_tensor_mod_pattern(oprd, k, o; levels=false)[1] || continue
            # declared slot => matched slot, levels included
            dictout = Dict{IndexPair,IndexPair}()
            all_invs = Dict{Index,Index}()
            regs = vcat(op_indices(ky), indices(k))
            usable = true
            for (rs, as, inside) in ((op_indices(ky), op_indices(D), false), (indices(k), indices(oprd), true))
                for (r, a) in zip(rs, as)
                    dictout[r] = a
                    isLightcone(r[1]) || (all_invs[r[1]] = a[1])
                    r[2] == a[2] || (usable &= _level_moves(D, replacement, r, regs, a, as, inside))
                end
            end
            usable || continue
            claimed = IndexTypes[]
            foreach(t -> collect_indices!(claimed, t), (D, ky, k, replacement))
            return _relevelled(_pairs_apart(replacement, all_invs), dictout, claimed)
        end
    end
    return D
end

# slot `a` at its other level: not a pair, its metric passing D (inside) and the result's ∂s
function _level_moves(D, replacement, r, regs, a, as, inside)
    (count(p -> p[1] == r[1], regs) == 1 && count(p -> p[1] == a[1], as) == 1) || return false
    _can_raise_lower(a[1].index_set) || return false
    g = generate_metric(a[1] => upper, a[1] => upper)
    g === nothing && return false
    inside && !commutes_with_metric(D, g) && return false
    return !_holds(replacement, t -> t isa DerivativeSuperType && !commutes_with_metric(t, g))
end

# the lower ends of a tensor's self-contracted pairs (ψ^{αβ}{}_α)
function _internal_pairs(f)
    (f isa TensorSuperType && !(f isa OperatorSuperType)) || return IndexPair[]
    inds = indices(f)
    out = IndexPair[]
    for (k, p) in enumerate(inds)
        isLightcone(p[1]) && continue
        p[2] == lower || continue
        any(q -> q[1] == p[1] && q[2] == upper, inds) && push!(out, p)
    end
    return out
end

"""
`perform_derivative_action` with `pairs` renamed apart (in the operand or on `D`) and back.
"""
function _act_apart(D::DerivativeSuperType, pairs, in_operand::Bool)
    claimed = IndexTypes[]
    collect_indices!(claimed, D)
    apart, back = Dict{IndexPair,IndexPair}(), Dict{IndexPair,IndexPair}()
    for p in pairs
        new = _fresh_index(p[1].index_set, claimed)
        push!(claimed, new)
        apart[p] = new => p[2]
        back[new=>p[2]] = p
        back[op_pos(new => p[2])] = op_pos(p)     #a rule may hand the index back at the other level
    end
    D2 = copy(D)
    if in_operand
        opd = copy(operand(D))
        set_indices_deep!(opd, apart)
        set_operand!(D2, opd)
    else
        set_op_indices!(D2, IndexPair[get(apart, p, p) for p in op_indices(D)])
        update_indices!(D2)
    end
    res = perform_derivative_action(D2)
    res === D2 && return D
    res = copy(TensorExpression(res))
    set_indices_deep!(res, back)
    return res
end

"""
expand_derivative(TEX,D,DExpansion)

Replaces a symbolic derivative with its full form, eg substituting a covariant derivative D with all of its connection terms.
'TEX' is the original expression. 'D' is the derivative to replace, and 'DExpansion' is a tensor expression that will be a sum of tensors/operators.
For each operator in 'DExpansion', the operand will be replaced by the matching operand in 'TEX'.
"""
function expand_derivative(TEX::Union{TensorExpression,<:DerivativeSuperType}, D::DerivativeSuperType, DExpansion::TensorExpression, outertex=nothing,
                           avoid::Vector{IndexTypes}=IndexTypes[])
    #### keeping all the comments here in case something breaks in future
    if (free_indices(D) != free_indices(DExpansion))
        @show free_indices(D)
        @show free_indices(DExpansion)
        println(D)
        println(DExpansion)
        println(TEX)
        println("It appears that your expansion is not compatible.")
        throw(FreeIndexMismatch())
    end

    #think about: hellish dummie indice relabeling//////

    new_TEX = zero() #construct new expression term by term
    TEX = 1 * TEX #ensures tensor exp
    avail = Dict{IndexSet,Vector{IndexSuperType}}() #pairs of index sets, with the unused indices
    dummymap = Dict{String,Index}()#dict of what to replace pattern indices with
    for summand in TEX.summands
        new_summand = summand[1]
        for tensor in summand[2].terms #look at each tensor in the tensor term
            if typeof(tensor) <: DerivativeSuperType #apply to operands first recursively
                # avoid also what earlier expansions in the term brought (not in `TEX`)
                inner = copy(avoid)
                new_summand isa Tensorial && collect_indices!(inner, new_summand)
                if outertex === nothing
                    set_operand!(tensor, expand_derivative(operand(tensor), D, DExpansion, TEX, inner))
                else
                    set_operand!(tensor, expand_derivative(operand(tensor), D, DExpansion, outertex, inner))
                end
                #feed in term... need to make sure we dont reuse outer indices
                #recursively expand the operand if it has the same derivative in it
                update_ext_indices!(tensor)
            end
            if typeof(tensor) == typeof(D) && first(same_operator(D, tensor)) #operator found, with the same coordinates and components
                oprd = operand(tensor)
                mapping = construct_index_rep_map(D, tensor) #index map so we use correct indices in expansion
                replace = copy(DExpansion) #new copy of expansion to replace in our exp
                # placeholders filled afresh, avoiding earlier expansions (not in `ref`)
                empty!(avail)
                empty!(dummymap)
                here = copy(avoid)
                new_summand isa Tensorial && collect_indices!(here, new_summand)
                #figure out what indices we're allowed to use in the replacement
                sets = get_index_sets(tensor) #Set{IndexSet}()
                if outertex === nothing
                    ref = TEX
                else
                    ref = outertex
                end
                for set in sets

                    a1 = get_unused_indices(ref, set)              # already a Vector now
                    b = get_unused_indices(operand(tensor), set)
                    a = filter(i -> i in b && !(i in here), a1)    # vector intersection
                    push!(avail, set => a) #ones we can replace with
                end
                #construct the replacement
                new_rep_summand = zero()
                for repsummand in replace.summands
                    new_rep_term = repsummand[1]
                    ###############fix index logic for multiple tensors in the expressions
                    ## currently, K^{*β}_{α*}∂^{i*}_{*β}[[0*]]   => goes to K^{*β}_{α*}∂^{i*}_{*β}[[F^{ik**}_{**jβ}]], where F^{ik**}_{**jβ}
                    found_op = false
                    for reptensor in repsummand[2].terms ##add somewhere to handle a term with no op (like a YM covar).
                        # @show reptensor

                        ##println(reptensor)
                        if typeof(reptensor) <: OperatorSuperType
                            found_op = true
                            # #if we found an operator,
                            set_operand!(reptensor, oprd)#set to correct operand
                            opinds = copy(op_indices(reptensor))          # one copy
                            #dums=dummies(reptensor)#gets the placeholder dummy indices from the pattern
                            for pair in eachindex(opinds) # replace dummies with correct etc
                                if haskey(mapping, opinds[pair][1].name) #if the index is fixed already from before
                                    opinds[pair] = mapping[opinds[pair][1].name] => opinds[pair][2]#should replace with the right thing
                                elseif haskey(dummymap, opinds[pair][1].name)
                                    opinds[pair] = dummymap[opinds[pair][1].name] => opinds[pair][2]

                                else #if just a placeholder index in the pattern, take from the list
                                    if !haskey(avail, opinds[pair][1].index_set)
                                        #if we're using a dummy index type thats not in the orignal expression
                                        #changed to ref!!
                                        a11 = get_unused_indices(ref, opinds[pair][1].index_set)
                                        b1 = get_unused_indices(operand(tensor), opinds[pair][1].index_set)
                                        # kept for this set's next placeholder
                                        avail[opinds[pair][1].index_set] = IndexSuperType[i for i in a11 if i in b1 && !(i in here)]
                                    end
                                    new_index = safe_pop!(avail[opinds[pair][1].index_set], opinds[pair][1].index_set) # get an unused index
                                    dummymap[opinds[pair][1].name] = new_index #makes sure summation dummies do the right thing
                                    opinds[pair] = new_index => opinds[pair][2]
                                end
                                # for repindex in reptensor.
                            end
                            set_op_indices!(reptensor, opinds)
                        else
                            inds = copy(indices(reptensor))
                            for pair in eachindex(inds) # replace dummies with correct etc
                                if haskey(mapping, inds[pair][1].name) #if the index is fixed already from before
                                    inds[pair] = mapping[inds[pair][1].name] => inds[pair][2]#should replace with the right thing
                                elseif haskey(dummymap, inds[pair][1].name)
                                    inds[pair] = dummymap[inds[pair][1].name] => inds[pair][2]

                                else #if just a placeholder index in the pattern, take from the list
                                    if !haskey(avail, inds[pair][1].index_set)
                                        #if we're using a dummy index type thats not in the orignal expression
                                        #changed to ref!!!
                                        a11 = OrderedSet{Index}(get_unused_indices(ref, inds[pair][1].index_set))
                                        b1 = OrderedSet{Index}(get_unused_indices(operand(tensor), inds[pair][1].index_set)) ##will check for dummies inside...
                                        # kept for this set's next placeholder
                                        avail[inds[pair][1].index_set] = IndexSuperType[i for i in intersect(a11, b1) if !(i in here)]
                                        # new_index = pop!(get_unused_indices(ref, reptensor.indices[pair][1].index_set))
                                    end
                                    new_index = safe_pop!(avail[inds[pair][1].index_set], inds[pair][1].index_set) # get an unused index
                                    #new_index = pop!(avail[reptensor.indices[pair][1].index_set]) # get an unused index
                                    dummymap[inds[pair][1].name] = new_index #makes sure summation dummies do the right thing
                                    inds[pair] = new_index => inds[pair][2]


                                end

                            end
                            set_indices!(reptensor, inds)
                        end
                        update_indices!(reptensor)
                        new_rep_term *= reptensor
                    end
                    # update_ext_indices!(new_rep_term)
                    # @show new_rep_term
                    # update_ext_indices!(new_rep_summand)
                    if found_op == false
                        new_rep_term *= oprd #if there was no operator, we need to add the operand at the end, since the pattern is just for the operator part
                    end
                    # not the starting zero: an operand led by it reads as index-free
                    new_rep_summand = isZeroTens(new_rep_summand) ? TensorExpression(new_rep_term) : new_rep_summand ⨥ new_rep_term
                end
                new_summand *= new_rep_summand
            else#normal tensor
                new_summand *= tensor
            end
        end
        new_TEX += new_summand #*summand[1] * #might be squaring...
    end
    return new_TEX
end

# graded leibniz
"""
Perform the graded Leibniz product rule for all derivatives in the expression.
"""
function product_rule(TEX::TensorExpression)
    s = summands(TEX)
    isempty(s) && return TEX

    # nothing to expand → return unchanged
    found = false
    for (_, tt) in s, t in terms(tt)
        if t isa LeibnizOperatorSuperType
            found = true;
            break
        end
    end
    found || return TEX

    out = CoeffPair[]
    sizehint!(out, length(s))
    for (coef, tt) in s
        nterm = coef
        for t in terms(tt)
            nterm *= (t isa LeibnizOperatorSuperType ? product_rule(t) : t)
        end
        isZeroTens(nterm) && continue
        append!(out, summands(TensorExpression(nterm)))
    end
    isempty(out) && return zero()
    return TensorExpression(out)
end

function product_rule(O::LeibnizOperatorSuperType)
    O = _with_operand(O, product_rule(operand(O)))      # a new operator, O belongs to the caller's expression
    isderiv = O isa DerivativeSuperType
    isbracket = O isa LieBracketSuperType
    og = op_grading(O)
    cO = coord(O)
    s = summands(operand(O))

    out = CoeffPair[]
    sizehint!(out, sum(length(terms(t)) for (_, t) in s; init=0))   # operand may be zero
    for (coef, tterm) in s
        ts = terms(tterm)
        # Leibniz only for a graded-commutator bracket (each piece with its factor), else whole
        if isbracket && O.grading != og * grading(tterm) % 2
            append!(out, summands(coef * _with_operand(O, TensorExpression(tterm))))
            continue
        end
        grad = 0
        for tensorind in eachindex(ts)
            t = ts[tensorind]

            annihilates = false
            if isderiv
                fo = function_of(t)
                annihilates = true
                for c in cO
                    if c in fo
                        annihilates = false
                        break
                    end
                end
                annihilates |= metric_compatible(O, t)
            end
            if !annihilates
                grd = (-1)^grad
                new_terms = copy(ts)
                new_terms[tensorind] = isbracket ? _with_operand(O, TensorExpression(t), og * grading(t) % 2) :
                                                   _with_operand(O, TensorExpression(t))
                contribution = (grd * coef) * TensorTerm(new_terms)
                isempty(summands(contribution)) || append!(out, summands(contribution))
            end
            grad = (grad + grading(t) * og) % 2
        end
    end
    isempty(out) && return zero()
    return TensorExpression(out)
end

# fast: construct with the new operand directly with no copy
_with_operand(O::DerivativeSuperType, newop::TensorExpression) =
    typeof(O)(OperatorData(op_data(O), op_indices(O), newop), coord(O))

_with_operand(O::OperatorSuperType, newop::TensorExpression) =
    typeof(O)(OperatorData(op_data(O), op_indices(O), newop))

# the bracket's name passed, or it takes its first argument's
_with_operand(O::LieBracketSuperType, newop::TensorExpression, kind::Int=O.grading) =
    typeof(O)(O.A, kind, OperatorData(name(O), newop, op_data(O), op_indices(O)))

_with_operand(O::VariationalSuperType, newop::TensorExpression) =
    typeof(O)(OperatorData(op_data(O), op_indices(O), newop), O.var)
"""
Put every chain of nested partial derivatives into its canonical order.

"""
function symmetrise_partials(TEX::TensorExpression)
    s = summands(TEX)
    isempty(s) && return TEX

    # nothing to reorder, return unchanged, no rebuild
    found = false
    @inbounds for k in eachindex(s)
        for t in terms(s[k][2])
            if t isa PartialDerivative
                found = true;
                break
            end
        end
        found && break
    end
    found || return TEX

    #what is already canonical comes back as the same object, so an expression in order is not rebuilt
    rs = _tmap(p -> symmetrise_partials(p[2]), s, Union{TensorTerm,TensorExpression})
    all(k -> rs[k] === s[k][2], eachindex(s)) && return TEX
    acc = CoeffPair[]
    for (k, (c, tt)) in enumerate(s)
        rs[k] === tt ? push!(acc, s[k]) : append!(acc, summands(c * rs[k]))
    end
    return TensorExpression(acc)
end

"""The term with its chains in canonical order, or the term itself when they already are."""
function symmetrise_partials(TT::TensorTerm)
    ts = terms(TT)
    any(t -> t isa PartialDerivative, ts) || return TT
    rs = Any[t isa PartialDerivative ? symmetrise_partials(t) : t for t in ts]     # a chain may return an expression
    all(k -> rs[k] === ts[k], eachindex(ts)) && return TT
    return TensorExpression(_factor_product(rs))
end

# the most orders of a term's chains compared by signature
const _CHAIN_ORDERS = 64

"""
`E`'s chains holding a dummy in the order of least term signature, once metrics are contracted.
"""
function _chains_by_signature(E::TensorExpression, keep=_ -> true)
    s = summands(E)
    # each term on its own (threaded)
    rs = _tmap(p -> keep(p) ? _chains_by_signature(p[2]) : (1, p[2]), s)
    out = nothing
    for k in eachindex(s)
        c, tt = s[k]
        g, r = rs[k]
        if r === tt
            out === nothing || push!(out, s[k])
        else
            out === nothing && (out = CoeffPair[s[j] for j in 1:(k - 1)])
            g == 0 || push!(out, CoeffPair(g * c, r))
        end
    end
    out === nothing && return E
    # terms may now be equal: callers collect_terms after
    return isempty(out) ? zero() : TensorExpression(_RAW, out)
end
# (sign, term): the term itself if in order, sign 0 if zero
function _chains_by_signature(tt::TensorTerm)
    ts = terms(tt)
    any(t -> t isa PartialDerivative && isTensor(operand(t)) isa PartialDerivative, ts) || return (1, tt)
    dums = dummy_uids(tt)
    isempty(dums) && return (1, tt)
    ks, chns, want = Int[], Vector{Any}[], UInt64[]
    for (k, t) in enumerate(ts)
        t isa PartialDerivative || continue
        chn = get_operator_chain(t, PartialDerivative)
        length(chn) > 1 || continue
        n = length(want)
        for op in chn, (i, _) in op_indices(op)
            i.uid in dums && push!(want, i.uid)
        end
        length(want) > n && (push!(ks, k); push!(chns, chn))
    end
    isempty(ks) && return (1, tt)
    # order by what each partial's index meets; ties fall back to signatures
    sites = _dummy_sites(ts, want)
    ords = Vector{Int}[]
    for (k, chn) in zip(ks, chns)
        ord = _order_by_sites(chn, k, sites, dums)
        ord === nothing && return _order_by_signature(tt, ks, chns)
        push!(ords, ord)
    end
    all(issorted, ords) && return (1, tt)
    fs, g = copy(ts), 1
    for (k, chn, ord) in zip(ks, chns, ords)
        issorted(ord) && continue
        g *= graded_sign(ord, chn)
        fs[k] = rebuild_nested(chn[ord], operand(chn[end]))
    end
    return (g, TensorTerm(fs))
end

# (dummy, factor, kind, what it is on), kind 1 slot, 2 operator index, 3 operand slot; no names
function _dummy_sites(ts, want)
    sites = Tuple{UInt64,Int,Int,UInt}[]
    for (k, t) in enumerate(ts)
        if t isa OperatorSuperType
            chn = get_operator_chain(t)
            root = isTensor(operand(chn[end]))
            single = !(root === nothing || root isa OperatorSuperType)
            rid = UInt(0)                       #what the operators act on, read once a dummy needs it
            for op in chn, (i, _) in op_indices(op)
                i.uid in want || continue
                single && rid == 0 && (rid = _factor_identity(root))
                push!(sites, (i.uid, k, 2, hash(rid, _factor_identity(op))))
            end
            single || continue
            cls = nothing
            for (s, (i, _)) in enumerate(indices(root))
                i.uid in want || continue
                rid == 0 && (rid = _factor_identity(root))
                cls === nothing && (cls = Some(_slot_classes(root)))
                push!(sites, (i.uid, k, 3, hash(_slot_class(something(cls), s), rid)))
            end
        else
            id, cls = UInt(0), nothing
            for (s, (i, _)) in enumerate(indices(t))
                i.uid in want || continue
                cls === nothing && (id = _factor_identity(t); cls = Some(_slot_classes(t)))
                push!(sites, (i.uid, k, 1, hash(_slot_class(something(cls), s), id)))
            end
        end
    end
    return sites
end

"""
A chain's order by what each partial's index meets (`_dummy_sites`), `nothing` on a tie.
"""
function _order_by_sites(chn, k, sites, dums)
    n = length(chn)
    keys = Vector{Tuple{String,String,Int,Int,UInt}}(undef, n)
    uids = zeros(UInt64, n)
    for (j, op) in enumerate(chn)
        oi = op_indices(op)
        length(oi) == 1 || return nothing
        i, pos = oi[1]
        S = i.index_set
        if !(i.uid in dums)
            keys[j] = (name(op), S.name, 1, 0, hash(i.name, hash(pos.position)))
            continue
        end
        # the pair's two ends
        e1 = e2 = (UInt64(0), 0, 0, UInt(0)); c = 0
        for e in sites
            e[1] == i.uid || continue
            c += 1
            c == 1 ? (e1 = e) : (e2 = e)
        end
        c == 2 || return nothing
        mine1, mine2 = e1[2] == k && e1[3] == 2, e2[2] == k && e2[3] == 2
        if mine1 && mine2
            flips = S.metric_type !== nothing && S.metric_type <: SymMetricSuperType && isempty(S.metric_function)
            flips || return nothing
            keys[j], uids[j] = (name(op), S.name, 0, 4, UInt(0)), i.uid
        else
            other = mine1 ? e2 : e1
            keys[j] = (name(op), S.name, 0, other[3], other[4])
        end
    end
    remaining, order = collect(1:n), Int[]
    while !isempty(remaining)
        best = 0
        for (r, j) in enumerate(remaining)
            all(q -> _partials_swap(chn[q], chn[j]), @view remaining[1:(r - 1)]) || continue
            (best == 0 || keys[j] < keys[best]) && (best = j)
        end
        for (r, j) in enumerate(remaining)
            (j == best || keys[j] != keys[best]) && continue
            all(q -> _partials_swap(chn[q], chn[j]), @view remaining[1:(r - 1)]) || continue
            (uids[j] != 0 && uids[j] == uids[best]) || return nothing
        end
        push!(order, best)
        deleteat!(remaining, findfirst(==(best), remaining))
    end
    return order
end

# the chain orders whose term has the least canonical signature
function _order_by_signature(tt::TensorTerm, ks, chns)
    ts = terms(tt)
    ords = [_chain_orders(chn) for chn in chns]
    prod(length, ords) > _CHAIN_ORDERS && return (1, tt)
    best, bg, bkey, bsign = tt, 1, UInt64[], 0
    for combo in Iterators.product(ords...)
        fs, g = ts, 1
        for (k, chn, ord) in zip(ks, chns, combo)
            issorted(ord) && continue
            fs === ts && (fs = copy(ts))
            g *= graded_sign(ord, chn)
            fs[k] = rebuild_nested(chn[ord], operand(chn[end]))
        end
        cand = fs === ts ? tt : TensorTerm(fs)
        s, key, tie = canonical_signature(cand)
        tie == 0 || ((s, key, tie) = canonical_signature(cand, true))
        s == 0 && return (0, nothing)
        if bsign == 0 || key < bkey
            best, bg, bkey, bsign = cand, g, key, g * s
        elseif key == bkey && g * s != bsign
            return (0, nothing)
        end
    end
    return (bg, best)
end

"""The orders a chain may take, as permutations of its partials: every pair that cannot swap keeps its order."""
function _chain_orders(chn)
    n = length(chn)
    n > 4 && return [collect(1:n)]
    fixed = [(i, j) for i in 1:n for j in (i + 1):n if !_partials_swap(chn[i], chn[j])]
    return [p for p in collect.(permutations(1:n)) if all(((i, j),) -> findfirst(==(i), p) < findfirst(==(j), p), fixed)]
end

"""
`D` with its chain of partials in canonical order, times the graded sign of the reordering, and the
chains inside what it acts on likewise; `D` itself when it already is.
"""
function symmetrise_partials(D::PartialDerivative)
    chn = get_operator_chain(D, PartialDerivative)
    oldroot = operand(chn[end])
    root = symmetrise_partials(oldroot)
    #a lone partial has nothing to order
    length(chn) == 1 && return root === oldroot ? D : TensorExpression(_with_operand(D, root))
    frees = Set(p[1] for p in free_indices_ordered(D))
    keys = [(name(op), [(i.index_set.name, pos.position, i in frees ? i.name : "") for (i, pos) in op_indices(op)])
            for op in chn]
    remaining = collect(eachindex(chn))
    order = Int[]
    while !isempty(remaining)
        best = 0
        for (r, k) in enumerate(remaining)
            #it may move to the front only past partials it swaps with
            all(j -> _partials_swap(chn[j], chn[k]), @view remaining[1:(r - 1)]) || continue
            (best == 0 || isless(keys[k], keys[best])) && (best = k)
        end
        push!(order, best)
        deleteat!(remaining, findfirst(==(best), remaining))
    end
    issorted(order) && root === oldroot && return D
    return graded_sign(order, chn) * TensorExpression(rebuild_nested(chn[order], root))
end

"""Innermost operand of a nest of derivatives, partial or covariant."""
function root_oprnd(D::DerivativeSuperType)
    opr = isTensor(operand(D))
    if opr isa DerivativeSuperType
        return root_oprnd(opr)
    else
        return operand(D)
    end
end


function update_operator_data!(T::TensorExpression)
    for summand in summands(T)
        for term in terms(summand[2])
            if typeof(term) <: OperatorSuperType
                update_operator_data!(term)
            end
        end
    end
end

#yeah deep right?? didnt finish... TODO?
function update_operator_data!(O::OperatorSuperType)
    for summand in operand(O).summands
        for term in terms(summand[2])
            if typeof(term) <: OperatorSuperType
                update_operator_data!(term)
            end
        end
    end
end



"""
    rebuild_nested(ops, root)

Rebuild a nested chain of operators over `root`, `ops` given outermost-first. Inverse of
`strip_derivatives`, and the way back from a permuted chain in `symmetrise_partials`.

`root` may be a tensor or an expression.
"""
function rebuild_nested(ops, root)
    out = root
    for k in length(ops):-1:1
        out = _with_operand(ops[k], out isa TensorExpression ? out : TensorExpression(out))
    end
    return out
end

"""Gets the sign of reordering `ops` into `ops[perm]`, a -1 for each pair of odd operators that swap order."""
function graded_sign(perm, ops)
    sign = 1
    for i in 1:length(perm)
        for j in (i+1):length(perm)
            # inversion in permutation
            if perm[i] > perm[j]
                gi = grading(op_indices(ops[perm[i]]))
                gj = grading(op_indices(ops[perm[j]]))
                sign *= (-1)^(gi * gj)
            end
        end
    end
    return sign
end

function swap_to_perm(N, swap)
    perm = collect(1:N)
    i, j = swap
    perm[i], perm[j] = perm[j], perm[i]
    return perm
end

function graded_swap(ops, perm)
    perm2 = swap_to_perm(length(ops), perm)
    perm_full = ops[perm2]
    sign = graded_sign(perm2, ops)
    return (perm_full, sign)
end

"""
    get_operator_chain(T, through=OperatorSuperType)

Collect the nested operators of `T`, descending only through operators that are instances of
`through`. Used to find chains of nested partials derivs over which to symmetrise.
"""
function get_operator_chain(T::OperatorSuperType, through::Type=OperatorSuperType)
    chain = Any[T]                        # the head is always included, so the chain is never empty
    current = T
    while current isa through
        nxt = isTensor(operand(current))  #get the operand tensor
        (nxt isa OperatorSuperType && nxt isa through) || break
        push!(chain, nxt)
        current = nxt
    end
    return chain
end
function update_ext_indices!(O::OperatorSuperType) #probably needs to include dummies...
    if operand(O) isa TensorSuperType || operand(O) isa TensorTerm
        set_indices!(O, vcat(operator_indices(O), indices(operand(O))))
    elseif operand(O) isa TensorExpression
        if !isempty(operand(O).summands)
            set_indices!(O, vcat(op_indices(O), indices(operand(O).summands[1][2])))
        else
            set_indices!(O, op_indices(O))
        end
    end
end

function *(TEx::TensorExpression, T::OperatorSuperType)
    # println("doing this sort of multiplcation5")
    return update_indices!(TEx * TensorExpression(T))
end

function *(T::OperatorSuperType, TEx::TensorExpression)
    # println("doing this sort of multiplcation6")
    return update_indices!(TensorExpression(T) * TEx)
end

# function copy(T::DerivativeSuperType)
#     # return typeof(T)((isa(getfield(T, f), TensorDataSuperType) ? copy(getfield(T, f),:copy) : deepcopy(getfield(T, f)) for f in fieldnames(typeof(T)))...)
#     return typeof(T)((deepcopy(getfield(T, f)) for f in fieldnames(typeof(T)))...)
# end
# function copy(T::DerivativeSuperType)
#     return typeof(T)((symcopy(getfield(T, f)) for f in fieldnames(typeof(T)))...)
# end
#faster w/ concrete fields
copy(T::DerivativeSuperType) = typeof(T)(symcopy(T.data), symcopy(T.coord))
