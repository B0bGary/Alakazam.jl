##############################################################################################
# Cadabra 2's notation read into Alakazam: expressions (parse_cadabra, @cadabra, cdb"..."), rules
# (cadabra_rules, substitute_cadabra), declarations (declare_cadabra); names through the registry.
# position=free: an index at either level, a pair at one level summed (X_α Y_α is X_α Y^α)
##############################################################################################

const _CDB_TOKEN = r"(\\[A-Za-z]+[0-9]*\?\??)|(\\[A-Za-z]+[0-9]*#?)|([\p{L}][\p{L}\p{N}]*\?\??)|([\p{L}][\p{L}\p{N}]*#?)|([0-9]+)|(\*\*|->|::|\.\.|[_^{}()\[\]+\-*/,;.@#=|%])"

# tokens (kind, text): :cmd \alpha, :wild a? A??, :id A e5, :num, :sym
function _cdb_tokens(s::AbstractString)
    out = Tuple{Symbol,String}[]
    pos = firstindex(s)
    while true
        while pos <= lastindex(s) && isspace(s[pos])
            pos = nextind(s, pos)
        end
        pos > lastindex(s) && break
        m = match(_CDB_TOKEN, s, pos)
        (m === nothing || m.offset != pos) &&
            throw(ArgumentError("Cadabra: cannot read $(repr(first(s[pos:end], 30))) in $(repr(s))"))
        for (kind, g) in zip((:wild, :cmd, :wild, :id, :num, :sym), m.captures)
            g === nothing || (push!(out, (kind, String(g))); break)
        end
        pos = m.offset + ncodeunits(m.match)
    end
    return out
end

# parsed: a sum is [(coefficient, [factors])], a factor an object, power, @(name) or sum
struct _CdbObj
    name::String
    idx::Vector{Tuple{String,IndexPosition}}
    arg::Any                    #an operator's argument (a sum), or nothing
end
struct _CdbPow
    base::Any
    exp::Any
end
struct _CdbAt
    name::String
end

mutable struct _CdbParser
    t::Vector{Tuple{Symbol,String}}
    k::Int
    isop::Function              #whether a name (as written) is an operator, which takes the argument after it
end
_cdb_peek(p::_CdbParser) = p.k <= length(p.t) ? p.t[p.k] : (:none, "")
function _cdb_take(p::_CdbParser, v=nothing)
    tok = _cdb_peek(p)
    v !== nothing && tok[2] != v && throw(ArgumentError("Cadabra: expected $v, found $(repr(tok[2]))"))
    p.k += 1
    return tok
end

function _cdb_sum(p::_CdbParser, stop)
    out = Any[]
    sign = 1
    while true
        k, v = _cdb_peek(p)
        if v in ("+", "-")
            _cdb_take(p)
            v == "-" && (sign = -sign)
            continue
        end
        (k == :none || v in stop) && break
        c, fs = _cdb_term(p, stop)
        push!(out, (sign * c, fs))
        sign = 1
    end
    return out
end

function _cdb_term(p::_CdbParser, stop)
    c = 1 // 1
    fs = Any[]
    while true
        k, v = _cdb_peek(p)
        (k == :none || v in stop || v in ("+", "-")) && break
        if v == "*"
            _cdb_take(p)
        elseif v == "/"
            _cdb_take(p)
            den = _cdb_atom(p)
            den isa Rational ? (c //= den) : push!(fs, _CdbPow(den, -1 // 1))
        else
            a = _cdb_atom(p)
            a isa Rational ? (c *= a) : push!(fs, a)
        end
    end
    return c, fs
end

# the number a sum is, or nothing
function _cdb_number(e)
    isempty(e) && return 0 // 1
    length(e) == 1 && isempty(e[1][2]) && return e[1][1]
    return nothing
end

function _cdb_indexgroups(p::_CdbParser)
    idx = Tuple{String,IndexPosition}[]
    while true
        # skip an empty {} between index groups (T^{r}{}_{n s})
        if !isempty(idx) && _cdb_peek(p)[2] == "{" && p.k < length(p.t) && p.t[p.k + 1][2] == "}"
            p.k += 2
            continue
        end
        _cdb_peek(p)[2] in ("_", "^") || break
        pos = _cdb_take(p)[2] == "_" ? lower : upper
        if _cdb_peek(p)[2] == "{"
            _cdb_take(p)
            while _cdb_peek(p)[2] != "}"
                _cdb_peek(p)[1] == :none && throw(ArgumentError("Cadabra: an index group is not closed"))
                push!(idx, (_cdb_take(p)[2], pos))
            end
            _cdb_take(p, "}")
        else
            push!(idx, (_cdb_take(p)[2], pos))
        end
    end
    return idx
end

function _cdb_atom(p::_CdbParser)
    k, v = _cdb_peek(p)
    if k == :num
        _cdb_take(p)
        return _cdb_pow(p, parse(Int, v) // 1)
    elseif v == "\\frac"
        _cdb_take(p)
        _cdb_take(p, "{"); a = _cdb_sum(p, ("}",)); _cdb_take(p, "}")
        _cdb_take(p, "{"); b = _cdb_sum(p, ("}",)); _cdb_take(p, "}")
        na, nb = _cdb_number(a), _cdb_number(b)
        na !== nothing && nb !== nothing && return _cdb_pow(p, na // nb)
        return _cdb_pow(p, [(1 // 1, Any[a, _CdbPow(b, -1 // 1)])])
    elseif v == "@"
        # @(name): a Python name, or % for the last expression
        _cdb_take(p)
        _cdb_take(p, "(")
        nm = IOBuffer()
        while _cdb_peek(p)[2] != ")"
            _cdb_peek(p)[1] == :none && throw(ArgumentError("Cadabra: @( is not closed"))
            print(nm, _cdb_take(p)[2])
        end
        _cdb_take(p, ")")
        return _cdb_pow(p, _CdbAt(String(take!(nm))))
    elseif v in ("(", "{")
        _cdb_take(p)
        close = v == "(" ? ")" : "}"
        e = _cdb_sum(p, (close,))
        _cdb_take(p, close)
        # an empty group is refused, never read as zero
        isempty(e) && throw(ArgumentError("Cadabra: an empty $v$close where a factor was expected"))
        n = _cdb_number(e)
        n !== nothing && _cdb_peek(p)[2] != "**" && return n
        return _cdb_pow(p, e)
    elseif k in (:id, :cmd, :wild)
        _cdb_take(p)
        idx = _cdb_indexgroups(p)
        if v == "\\int" && _cdb_peek(p)[2] == "{"           #an integral, as its integrand
            _cdb_take(p); e = _cdb_sum(p, ("}",)); _cdb_take(p, "}")
            if _cdb_peek(p)[2] == "{"
                _cdb_take(p); _cdb_sum(p, ("}",)); _cdb_take(p, "}")
            end
            return _cdb_pow(p, e)
        end
        if p.isop(v) && _cdb_peek(p)[2] in ("{", "(")
            close = _cdb_take(p)[2] == "{" ? "}" : ")"
            arg = _cdb_sum(p, (close,))
            _cdb_take(p, close)
            return _cdb_pow(p, _CdbObj(v, idx, arg))
        end
        return _cdb_pow(p, _CdbObj(v, idx, nothing))
    end
    throw(ArgumentError("Cadabra: did not expect $(repr(v))"))
end

function _cdb_pow(p::_CdbParser, base)
    _cdb_peek(p)[2] == "**" || return base
    _cdb_take(p)
    k, v = _cdb_peek(p)
    if v in ("(", "{")
        _cdb_take(p)
        close = v == "(" ? ")" : "}"
        e = _cdb_sum(p, (close,))
        _cdb_take(p, close)
        n = _cdb_number(e)
        ex = n === nothing ? e : n
    elseif v == "-"
        _cdb_take(p)
        ex = -(parse(Int, _cdb_take(p)[2]) // 1)
    elseif k == :num
        ex = parse(Int, _cdb_take(p)[2]) // 1
    else
        _cdb_take(p)
        ex = [(1 // 1, Any[_CdbObj(v, Tuple{String,IndexPosition}[], nothing)])]
    end
    base isa Rational && ex isa Rational && isinteger(ex) && return base^Int(ex)
    return _CdbPow(base, ex)
end

function _cdb_parse(s::AbstractString, ctx=_CDB_PLAIN)
    t = _cdb_tokens(s)
    # skip a } that closes nothing, as Cadabra does
    depth, stray = 0, Int[]
    for (k, (_, v)) in enumerate(t)
        v == "{" && (depth += 1)
        v == "}" && (depth == 0 ? push!(stray, k) : (depth -= 1))
    end
    if !isempty(stray)
        @warn "Cadabra: $(length(stray)) } that close nothing passed over in $(repr(first(s, 80)))"
        deleteat!(t, stray)
    end
    p = _CdbParser(t, 1, w -> w in ctx.operators || _cdb_isop(w))
    e = _cdb_sum(p, (";", "->", ",", "."))
    k, v = _cdb_peek(p)
    (k == :none || (v in (";", ".") && p.k == length(p.t))) ||
        throw(ArgumentError("Cadabra: cannot read past $(repr(v)) in $(repr(s))"))
    return e
end

# ------------------------------------------------------------------ names

# a written name as Alakazam keeps it (\alpha1 -> α1)
function _cdb_name(s::AbstractString)
    startswith(s, "\\") || return String(s)
    m = match(r"^\\([A-Za-z]+)([0-9]*)$", s)
    m === nothing && return String(s)
    return _tex_name("\\" * m.captures[1]) * m.captures[2]
end

# symbols, exprs and a script's hooks; untyped, so the compiled reader serves any
struct _CdbContext
    symbols::Dict{String,Any}
    exprs::Dict{String,Any}
    index::Any
    object::Any
    operator::Any
    symbol::Any
    operators::Set{String}
end
# a reading with no hooks
const _CDB_PLAIN = _CdbContext(Dict{String,Any}(), Dict{String,Any}(), nothing, nothing, nothing, nothing, Set{String}())

# the operators declare_cadabra declared for any slots
const _CDB_OPERATORS = Set{String}()
# index families (M# makes M1, M2, ...): prefix => set
const _CDB_FAMILIES = Dict{String,IndexSet}()
# declared indices by name: a name stays its set's, even once a dummy of another set takes it
const _CDB_DECLARED = Dict{String,IndexSuperType}()

# declared for any slots (\partial{#}): name => maker on index pairs; δᴱ always
const _CDB_ANY_SLOTS = Dict{String,Function}("δᴱ" => pairs -> SymmetricTensor("δᴱ", pairs...))

# reset the reader's tables (at load, as the registry)
function _reset_cadabra!()
    empty!(_CDB_ANY_SLOTS)
    _CDB_ANY_SLOTS["δᴱ"] = pairs -> SymmetricTensor("δᴱ", pairs...)
    empty!(_CDB_OPERATORS)
    empty!(_CDB_FAMILIES)
    empty!(_CDB_DECLARED)
    return nothing
end

# an operator, registered or declared?
function _cdb_isop(written::AbstractString)
    nm = _cdb_name(written)
    nm in _CDB_OPERATORS && return true
    return any(v -> v.kind <: OperatorSuperType, registered(nm))
end

# an index: a?, a?? any; else declared, registered, or of a # family
function _cdb_index(n::AbstractString, ctx=_CDB_PLAIN)
    if ctx.index !== nothing
        i = ctx.index(String(n))
        i === nothing || return i
    end
    # M#: a new member of M's family, named M♯
    if endswith(n, "#")
        base = _cdb_name(rstrip(n, '#'))
        S = get(_CDB_FAMILIES, base, nothing)                  #a family declared alone ({i#}) has no index i
        S === nothing && (S = _cdb_index(rstrip(n, '#'), ctx).index_set)
        return Index([base * "♯"], S)[1]
    end
    endswith(n, "?") && return DummyPatternIndex("ʷ" * _cdb_name(rstrip(n, '?')))
    nm = _cdb_name(n)
    i = get(_CDB_DECLARED, nm, nothing)
    i === nothing || get(SET_REGISTRY, i.index_set.name, nothing) !== i.index_set || return i
    i = _find_registered_index(nm)
    i === nothing || return i
    # a numbered name joins its family's set (M1) or its stem's (β1 beside β), as Cadabra does
    m = match(r"^(.*?)(\d+)$", nm)
    if m !== nothing
        haskey(_CDB_FAMILIES, m.captures[1]) && return Index([nm], _CDB_FAMILIES[m.captures[1]])[1]
        b = _find_registered_index(m.captures[1])
        b === nothing || return Index([nm], b.index_set)[1]
    end
    throw(ArgumentError("Cadabra: no index named `$nm`: declare its set first ({$nm, ...}::Indices, " *
                        "or Index([\"$nm\", ...], set))"))
end

# pairs at one level: X_α Y^α with a metric, else X_α δᴱ^{αα'} Y_α' (δᴱ not a metric)
function _cdb_euclidean(fs, ctx=_CDB_PLAIN)
    seen = Dict{String,IndexPosition}()
    out, extra, k = Any[], Any[], 0
    for f in fs
        f isa _CdbObj || (push!(out, f); continue)
        idx = copy(f.idx)
        for (j, (n, pos)) in enumerate(idx)
            (endswith(n, "?") || all(isdigit, n)) && continue
            flip = op_pos(pos)
            if get(seen, n, nothing) == pos && _cdb_index(n, ctx).index_set.metric_type !== nothing
                idx[j] = (n, flip)
            elseif get(seen, n, nothing) == pos
                k += 1
                n2 = n * string(90 + k)                #a numbered name of the same set no rule writes
                idx[j] = (n2, pos)
                push!(extra, _CdbObj("δᴱ", [(n, flip), (n2, flip)], nothing))
            else
                seen[n] = pos
            end
        end
        push!(out, _CdbObj(f.name, idx, f.arg))
    end
    return vcat(out, extra)
end

# an index's set, nothing for a wildcard of any set
_cdb_set(i) = i isa Index ? i.index_set : (i isa DummyPatternIndex && i.index_set.name != "" ? i.index_set : nothing)

# an object through the registry, or an operator on its argument
function _cdb_object(o::_CdbObj, ctx)
    nm = _cdb_name(o.name)
    written = o.name
    # a numeric index: registered (F^{a 4}), else part of the name (e_{4} is e_4)
    nums = String[]
    pairs = IndexPair[]
    for (n, p) in o.idx
        if all(isdigit, n)
            i = ctx.index === nothing ? nothing : ctx.index(n)
            i === nothing && (i = _find_registered_index(n))
            i === nothing ? push!(nums, n) : push!(pairs, i => p)
        else
            push!(pairs, _cdb_index(n, ctx) => p)
        end
    end
    isempty(nums) || (nm *= "_" * join(nums); written *= "_" * join(nums))
    if o.arg !== nothing
        operand = _cdb_build(o.arg, ctx)
        op = ctx.operator === nothing ? nothing : ctx.operator(written, pairs)
        op === nothing && (op = _cdb_operator(nm, pairs))
        # ∂ of a number or symbol is zero
        operand isa Number && op isa DerivativeSuperType && return 0
        return op(TensorExpression(operand))
    end
    endswith(o.name, "??") && return Tensor("??" * _cdb_name(rstrip(o.name, '?')))
    if isempty(pairs)
        s = ctx.symbol === nothing ? nothing : ctx.symbol(written)
        s === nothing && (s = get(ctx.symbols, nm, nothing))
        s === nothing || return s
    end
    if ctx.object !== nothing
        t = ctx.object(written, pairs)
        t === nothing || return t
    end
    # declared for any slots; the maker gives nothing for slots it does not take
    f = get(_CDB_ANY_SLOTS, nm, nothing)
    t = f === nothing ? nothing : f(pairs)
    t === nothing || return t
    # a wildcard slot may fit several objects: then none (not strict), a plain tensor
    sets = Any[_cdb_set(i) for (i, _) in pairs]
    p = _registered_object(nm; nslots=length(pairs), sets=sets, kind=TensorSuperType, slots=pairs,
                           strict=!any(isnothing, sets))
    if p !== nothing && !(p isa OperatorSuperType)
        q = copy(p)
        set_indices!(q, pairs)
        return q
    end
    return Tensor(nm, pairs...)
end

# an operator on these own indices: declared for any slots, or registered (rebuilt on them)
function _cdb_operator(nm, pairs)
    f = get(_CDB_ANY_SLOTS, nm, nothing)
    o = f === nothing ? nothing : f(pairs)
    o === nothing || return o
    vs = [v for v in registered(nm) if v.kind <: OperatorSuperType]
    isempty(vs) && throw(ArgumentError("Cadabra: `$nm` is applied to an argument but is no operator: declare it " *
                                       "(\\$nm{#}::PartialDerivative, ::Derivative) or make the Alakazam operator first"))
    sets = Any[_cdb_set(i) for (i, _) in pairs]
    fits = [v for v in vs if length(v.sets) == length(sets) && all(k -> sets[k] === nothing || sets[k] === v.sets[k], eachindex(sets))]
    isempty(fits) && (fits = vs)                       #rebuilt on the indices given
    kinds = unique((v.kind, v.coords) for v in fits)
    length(kinds) > 1 && throw(ArgumentError("Cadabra: `$nm` names $(length(kinds)) operators that differ in kind or " *
                                             "coordinates; it cannot be read from the name alone"))
    v = fits[1]
    v.kind <: DerivativeSuperType || throw(ArgumentError("Cadabra: `$nm` is a $(v.kind), which is not read on an argument"))
    return v.kind(name(v.object), copy(v.coords), pairs...)
end

# a parsed sum as a TensorExpression, or a number
function _cdb_build(e, ctx)
    acc = nothing
    num = 0
    for (c, fs) in e
        t = c
        at = false
        # a pair at one level across an argument or bracket (X_α ∂_m(Y_α)): the later one turned
        nested = any(f -> !(f isa _CdbObj) || f.arg !== nothing, fs)
        for f in _cdb_euclidean(fs, ctx)
            x = _cdb_factor(f, ctx)
            (nested && !(t isa Number) && !(x isa Number)) && (x = _cdb_free_levels(x, t; pair=true))
            # @(A) @(A): dummies renamed apart, as Cadabra inserts one
            a = f isa _CdbAt || (f isa _CdbPow && f.base isa _CdbAt)
            if (a || at) && !(t isa Number) && !(x isa Number)
                t = a ? t * rename_dummies_excluded(x, t) : rename_dummies_excluded(t, x) * x
            else
                t = t * x
            end
            at |= a
        end
        if t isa Number
            num += t
        elseif acc === nothing
            acc = TensorExpression(t)
        else
            # position=free: a free index turned to the first summand's level
            acc = try
                acc + t
            catch e
                e isa FreeIndexMismatch || rethrow()
                acc + _cdb_free_levels(t, acc)
            end
        end
    end
    acc === nothing && return num
    iszero(num) || (acc = acc + num)
    return acc
end

# x's free indices shared with ref (metric sets) turned to ref's level; with `pair`, off it
function _cdb_free_levels(x, ref; pair::Bool=false)
    at = Dict(i => p for (i, p) in keys(free_indices(ref)))
    moves(i, p) = (q = get(at, i, nothing); q !== nothing && (q == p) == pair && i isa Index && i.index_set.metric_type !== nothing)
    any(((i, p),) -> moves(i, p), keys(free_indices(x))) || return x
    return _map_free_positions(x, ((i, p),) -> moves(i, p) ? op_pos(p) : p)
end

function _cdb_factor(f, ctx)
    f isa _CdbObj && return _cdb_object(f, ctx)
    f isa Vector && return _cdb_build(f, ctx)
    if f isa _CdbAt
        haskey(ctx.exprs, f.name) || throw(ArgumentError("Cadabra: @($(f.name)) is not given (exprs=Dict(\"$(f.name)\" => ...))"))
        return copy(ctx.exprs[f.name])
    end
    if f isa _CdbPow
        b = _cdb_factor(f.base, ctx)
        x = f.exp isa Rational ? (isinteger(f.exp) ? Int(f.exp) : f.exp) : _cdb_exponent(f.exp, ctx)
        return b^x
    end
    throw(ArgumentError("Cadabra: cannot read $f"))
end

# an exponent: a number, or an expression in symbols (Symbolics variables)
function _cdb_exponent(e, ctx)
    total = 0
    for (c, fs) in e
        t = c
        for f in fs
            if f isa _CdbObj && isempty(f.idx) && f.arg === nothing
                nm = _cdb_name(f.name)
                v = ctx.symbol === nothing ? nothing : ctx.symbol(f.name)
                t *= v !== nothing ? v : get(() -> Symbolics.variable(Symbol(nm)), ctx.symbols, nm)
            elseif f isa _CdbPow
                t *= _cdb_exponent([(1 // 1, Any[f.base])], ctx)^(f.exp isa Rational ? f.exp : _cdb_exponent(f.exp, ctx))
            elseif f isa Vector
                t *= _cdb_exponent(f, ctx)
            elseif f isa Rational
                t *= f
            else
                throw(ArgumentError("Cadabra: an exponent with tensors"))
            end
        end
        total += t
    end
    total isa Rational && isinteger(total) && return Int(total)
    return total
end

"""
    parse_cadabra(s; symbols=Dict(), exprs=Dict(), hooks...) -> expression
    @cadabra s
    cdb"..."

An expression in Cadabra 2's notation; names resolve through the registry ([`registered`](@ref),
[`declare_cadabra`](@ref)), a pair at one level is summed, `@(name)` comes from `exprs`. Hooks
`index`, `object`, `operator`, `symbol` (`nothing`: the registry's) and `operators`.

    parse_cadabra(raw"\\partial_{m}{A_{n}} - \\partial_{n}{A_{m}}")      cdb"F_{m n} F^{m n}"
"""
parse_cadabra(s::AbstractString; kw...) = (ctx = _cdb_context(; kw...); _cdb_build(_cdb_parse(s, ctx), ctx))

_cdb_context(; symbols=Dict{String,Any}(), exprs=Dict{String,Any}(), index=nothing, object=nothing, operator=nothing,
             symbol=nothing, operators=()) =
    _CdbContext(Dict{String,Any}(symbols), Dict{String,Any}(exprs), index, object, operator, symbol, Set{String}(operators))

"""See [`parse_cadabra`](@ref); text with a backslash needs `raw"..."`, as Julia reads `"\\nu"` as a newline and u."""
macro cadabra(s)
    any(p -> p isa String && any(iscntrl, p), Meta.isexpr(s, :string) ? s.args : (s,)) &&
        throw(ArgumentError("@cadabra: text with a backslash or a line break needs raw\"...\" (or cdb\"...\")"))
    return :($(parse_cadabra)($(esc(s))))
end

"""See [`parse_cadabra`](@ref)."""
macro cdb_str(s)
    return :($(parse_cadabra)($s))
end

# ------------------------------------------------------------------ rules

# drop lines starting with # (a # in \partial{#} or M# is no comment)
_cdb_uncomment(s::AbstractString) = join((l for l in split(s, '\n') if !startswith(lstrip(l), "#")), "\n")

"""
    cadabra_rules(s; symbols=Dict(), exprs=Dict()) -> Vector{Pair}

A rule list `l1 -> r1, l2 -> r2, ...` for [`substitute_cadabra`](@ref), each left index any index
of its set. A product gives `TensorTerm => rhs` (`c X -> R` is `X -> R/c`), a sum a
`TensorExpression` pair, a symbol (`gi**2 -> 1/2`) a Symbolics pair; a zero lhs is dropped.
"""
function cadabra_rules(s::AbstractString; kw...)
    s = strip(_cdb_uncomment(s))
    startswith(s, "{") && endswith(s, "}") && (s = s[nextind(s, 1):prevind(s, lastindex(s))])
    out = Pair{Any,Any}[]
    ctx = _cdb_context(; kw...)
    for r in _cdb_split(s)
        occursin("->", r) || continue
        l, rh = split(r, "->"; limit=2)
        L = _cdb_build(_cdb_parse(l, ctx), ctx)
        if L isa Symbolics.Num && _symbol_power(L) !== nothing
            push!(out, L => _cdb_build(_cdb_parse(rh, ctx), ctx))
            continue
        end
        (L isa Number || isZeroTens(L)) && continue
        R = _cdb_build(_cdb_parse(rh, ctx), ctx)
        L = TensorExpression(L)
        if length(summands(L)) > 1                             #a sum: applied where a sum holds its terms
            push!(out, cadabra_rule(L, R))
        else                                                   #c X -> R is X -> R / c
            c, tt = summands(L)[1]
            push!(out, cadabra_rule(tt, isone(c) ? R : _over(R, c)))
        end
    end
    return out
end

"""
    cadabra_rule(lhs, rhs) -> Pair{TensorTerm,Any}

A rule from Alakazam objects, as Cadabra reads one: each index of `lhs` any index of its set, a
free index `rhs` writes at the other level turned by the metric. Made by [`cadabra_rules`](@ref).
"""
function cadabra_rule(lhs, rhs)
    rhs isa Number || (rhs = _cdb_free_levels(rhs, lhs))
    rep = Dict{IndexPair,IndexPair}()
    for i in _all_indices!(Any[], lhs)
        i isa Index || continue
        w = _set_wildcard(i)
        rep[i => upper] = w => upper
        rep[i => lower] = w => lower
    end
    L = lhs isa TensorExpression ? copy(lhs) : TensorTerm([copy(t) for t in terms(TensorTerm(lhs))])
    set_indices_deep!(L, rep)
    R = rhs isa Number ? rhs : set_indices_deep!(copy(TensorExpression(rhs)), rep)
    return L => R
end

# a rule list split at its top-level commas
function _cdb_split(s::AbstractString)
    parts, depth, cur = String[], 0, IOBuffer()
    for ch in s
        ch in ('{', '(', '[') && (depth += 1)
        ch in ('}', ')', ']') && (depth -= 1)
        if ch == ',' && depth == 0
            push!(parts, String(take!(cur)))
        else
            print(cur, ch)
        end
    end
    push!(parts, String(take!(cur)))
    return parts
end

"""
    substitute_cadabra(E, rules; repeat=false, hooks...) -> expression

Cadabra's `substitute(E, rules)`: each rule (text, or [`cadabra_rules`](@ref)'s) in turn at every
occurrence; `repeat=true` reruns the list until nothing changes. (Anti)symmetric factors match in
any order with their signs, sum rules as [`replace_pattern`](@ref), symbol rules in coefficients.
"""
function substitute_cadabra(E, rules; repeat::Bool=false, kw...)
    rules isa AbstractString && (rules = cadabra_rules(rules; kw...))
    E = TensorExpression(E)
    while true
        E0 = E
        E = _cdb_substitute_once(E, rules)
        (repeat && !isZeroTens(E) && E != E0) || return E
    end
end

# one pass of the rule list
function _cdb_substitute_once(E::TensorExpression, rules)
    for (lhs, rhs) in rules
        # a symbol or bare-name rule also goes into coefficients and exponents
        sp = _cdb_symbol_rule(lhs, rhs)
        sp === nothing || (E = substitute(E, sp[1]^sp[2] => sp[3]))
        lhs isa TensorExpression && (E = TensorExpression(replace_pattern(E, lhs, rhs, false)))   #a sum rule
        lhs isa TensorTerm || continue
        E = TensorExpression(replace_pattern(E, lhs, rhs))
        isZeroTens(E) && return zero()
    end
    return isZeroTens(E) ? zero() : E
end

# (s, n, value) for a rule on s^n (a symbol, or n factors of one bare name); else nothing
function _cdb_symbol_rule(lhs, rhs)
    rhs isa Number || return nothing
    if lhs isa Symbolics.Num
        sp = _symbol_power(lhs)
        return sp === nothing ? nothing : (sp..., rhs)
    end
    lhs isa TensorTerm || return nothing
    ts = terms(lhs)
    (isempty(ts) || any(t -> t isa OperatorSuperType || !isempty(indices(t)) || name(t) != name(ts[1]), ts)) && return nothing
    return (Symbolics.variable(Symbol(name(ts[1]))), length(ts), rhs)
end

# ------------------------------------------------------------------ declarations

# (subject, property, arguments) of each statement; # lines are comments
function _cdb_statements(s::AbstractString)
    out = Tuple{String,String,String}[]
    s = _cdb_uncomment(s)
    # a statement ends at . ; : or the end of its line
    for m in eachmatch(r"(.+?)::\s*([A-Za-z]+)\s*(\((?:[^()]|\([^()]*\))*\))?[ \t]*(?:[.;:]|(?=\r?\n)|$)", s)
        push!(out, (strip(m.captures[1]), m.captures[2], m.captures[3] === nothing ? "" : m.captures[3][2:(end - 1)]))
    end
    return out
end

# {a, b, c} as its names, else the one subject
_cdb_subjects(subj) = startswith(subj, "{") && endswith(subj, "}") ? strip.(_cdb_split(subj[2:(end - 1)])) : [subj]

"""
    declare_cadabra(s)

A notebook's declarations made into Alakazam objects, which the registry gives
[`parse_cadabra`](@ref) by name. Without `::Integer` a set's dimension is the symbol `d_<set>`; a
property not read is named in a warning.

    declare_cadabra(raw\"\"\"
        {m,n,p,q}::Indices(vector, position=free).
        {m,n,p,q}::Integer(0..3).
        g_{m n}::Metric.
        F_{m n}::AntiSymmetric.
        \\partial{#}::PartialDerivative.
        A_{m}::Depends(\\partial).
    \"\"\")
"""
function declare_cadabra(s::AbstractString)
    st = _cdb_statements(s)
    # index sets from ::Indices and ::Integer
    sets = Dict{String,Any}()                   #set name => (names, position, dimension)
    setof = Dict{String,String}()                #index name => set name
    families = Dict{String,String}()             #a family declared with # => set name
    for (subj, prop, args) in st
        prop == "Indices" || continue
        written = _cdb_subjects(subj)
        names = String[_cdb_name(n) for n in written if !endswith(n, "#")]
        a = strip.(split(args, ","))
        nm = isempty(a) || occursin("=", a[1]) ? "indices$(length(sets) + 1)" : String(a[1])
        for x in a
            occursin("=", x) && strip(split(x, "=")[1]) == "name" && (nm = String(strip(split(x, "=")[2])))
        end
        pos = something(match(r"position\s*=\s*(\w+)", args), (captures=["free"],)).captures[1]
        before = get(sets, nm, (String[], pos, nothing))
        sets[nm] = (union(before[1], names), pos, before[3])
        foreach(n -> setof[n] = nm, names)
        foreach(n -> endswith(n, "#") && (families[_cdb_name(rstrip(n, '#'))] = nm), written)
    end
    for (subj, prop, args) in st
        prop == "Integer" || continue
        m = match(r"^\s*(-?\w+)\s*\.\.\s*(-?\w+)\s*$", args)
        m === nothing && continue
        lo, hi = tryparse(Int, m.captures[1]), tryparse(Int, m.captures[2])
        # 1..N: a symbolic dimension
        d = lo !== nothing && hi !== nothing ? hi - lo + 1 :
            lo !== nothing ? Symbolics.variable(Symbol(m.captures[2])) - lo + 1 : continue
        for n in _cdb_subjects(subj)
            nm = endswith(n, "#") ? get(families, _cdb_name(rstrip(n, '#')), nothing) : get(setof, _cdb_name(n), nothing)
            nm === nothing || (sets[nm] = (sets[nm][1], sets[nm][2], d))
        end
    end
    metrics = Set{String}(setof[_cdb_name(i)] for (subj, prop, _) in st if prop in ("Metric", "InverseMetric")
                          for (_, i) in _cdb_written_indices(subj) if haskey(setof, _cdb_name(i)))
    made = Dict{String,IndexSet}()
    for (nm, (names, pos, d)) in sets
        # no ::Integer: dimension d_<set>, unknown as in Cadabra
        d === nothing && (d = Symbolics.variable(Symbol("d_" * nm)))
        # independent: no metric, Euclidean (Cadabra's ϵ ϵ is +d!)
        S = pos == "independent" ? IndexSet(nm, d, upper, (0, d), nothing) :
            (nm in metrics || pos in ("free", "fixed")) ? IndexSet(nm, d, upper, Metric) : IndexSet(nm, d, upper)
        # a family M# adds M1, ..., M9, Cadabra's new dummies
        names = vcat(names, String[f * string(k) for (f, s) in sort!(collect(families)) if s == nm for k in 1:9
                                   if !(f * string(k) in names)])
        isempty(names) || foreach(i -> _CDB_DECLARED[i.name] = i, Index(collect(names), S))
        made[nm] = S
    end
    foreach(((f, nm),) -> _CDB_FAMILIES[f] = made[nm], families)
    # derivatives, each along its own coordinate
    allsets = IndexSet[S for S in values(made)]
    coords = Dict{String,Coordinate}()
    unread = String[]
    for (subj, prop, _) in st
        prop in ("PartialDerivative", "Derivative") || continue
        list = _cdb_subjects(subj)
        for s in list
            head = _cdb_head(s)
            head === nothing && (push!(unread, "$s::$prop"); continue)
            nm = _cdb_name(head)
            c = get!(() -> Coordinate("x" * nm, isempty(allsets) ? collect(values(SET_REGISTRY)) : allsets), coords, nm)
            K = prop == "PartialDerivative" ? PartialDerivative : Derivative
            _CDB_ANY_SLOTS[nm] = pairs -> K(nm, Coordinate[c], pairs...)
            push!(_CDB_OPERATORS, nm)
        end
    end
    # objects, each made once with all its properties
    props = Dict{String,Vector{Tuple{String,String}}}()
    order = String[]
    for (subj, prop, args) in st
        prop in ("Indices", "Integer", "PartialDerivative", "Derivative") && continue
        prop in _CDB_OBJECT_PROPERTIES || (push!(unread, "::$prop"); continue)
        list = _cdb_subjects(subj)
        for s in list
            haskey(props, s) || push!(order, s)
            push!(get!(props, s, Tuple{String,String}[]), (prop, args))
        end
    end
    for subj in order
        try
            _cdb_declare_object(subj, props[subj], coords, unread)
        catch e
            e isa ArgumentError || e isa ErrorException || rethrow()
            push!(unread, "$subj ($(first(sprint(showerror, e), 120)))")
        end
    end
    isempty(unread) || @warn "declare_cadabra: not read: $(join(unique(unread), ", "))"
    return nothing
end

# the properties declare_cadabra gives an object
const _CDB_OBJECT_PROPERTIES = Set(["Symmetric", "AntiSymmetric", "TableauSymmetry", "RiemannTensor", "Metric",
                                    "InverseMetric", "KroneckerDelta", "EpsilonTensor", "Depends", "AntiCommuting",
                                    "SelfAntiCommuting", "Weight"])

# the name a subject is written under (A_{m n} -> A, \partial{#} -> \partial)
function _cdb_head(subj)
    m = match(r"^\s*(\\?[\p{L}][\p{L}\p{N}]*)", subj)
    return m === nothing ? nothing : m.captures[1]
end
# the index names a subject writes, with their levels
function _cdb_written_indices(subj)
    p = _CdbParser(_cdb_tokens(subj), 1, _ -> false)
    _cdb_take(p)
    return [(pos, n) for (n, pos) in _cdb_indexgroups(p) if n != "#"]
end

function _cdb_declare_object(subj, ps, coords, unread)
    head = _cdb_head(subj)
    head === nothing && (append!(unread, ["$subj::$(x[1])" for x in ps]); return)
    nm = _cdb_name(head)
    written = _cdb_written_indices(subj)
    # S^{A? B?}: any indices, its own standing for them
    pairs = IndexPair[_cdb_index(rstrip(n, '?')) => pos for (pos, n) in written]
    has(p) = any(x -> x[1] == p, ps)
    if occursin("#", subj) && isempty(pairs)               #for any slots: made where it is read
        if has("KroneckerDelta")
            # δ at one level: the metric, or δᴱ without one
            _CDB_ANY_SLOTS[nm] = pairs -> length(pairs) == 2 && pairs[1][2] == pairs[2][2] ? _cdb_pairing(pairs) :
                                          KroneckerDelta(nm, pairs...)
        elseif has("EpsilonTensor")
            _CDB_ANY_SLOTS[nm] = pairs -> EpsilonTensor(nm, pairs...)
        end
        foreach(x -> x[1] in ("KroneckerDelta", "EpsilonTensor") || push!(unread, "$subj::$(x[1])"), ps)
        return
    end
    args = Any[pairs...]
    weights = Dict{String,Number}()
    for (p, a) in ps
        if p == "Depends"
            for d in strip.(split(a, ","))
                c = get(coords, _cdb_name(d), nothing)
                c === nothing ? push!(unread, "$subj::Depends($d)") : push!(args, c)
            end
        elseif p == "Weight"                                 #Weight(label=w, value=1)
            l = match(r"label\s*=\s*([^,\s)]+)", a)
            v = match(r"value\s*=\s*(-?\d+(?:\s*/\s*\d+)?)", a)
            (l === nothing || v === nothing) && (push!(unread, "$subj::Weight($a)"); continue)
            q = parse.(Int, strip.(split(v.captures[1], "/")))
            weights[l.captures[1]] = length(q) == 1 ? q[1] : q[1] // q[2]
        end
    end
    isempty(weights) || push!(args, weights)
    K = has("AntiCommuting") || has("SelfAntiCommuting") ? Fermion : Tensor
    if has("Metric") || has("InverseMetric")
        Metric(nm, pairs...)
    elseif has("KroneckerDelta")
        KroneckerDelta(nm, pairs...)
    elseif has("EpsilonTensor")
        EpsilonTensor(nm, pairs...)
    elseif has("RiemannTensor")
        RiemannTensor(nm, args...)
    else
        t = K(build_tensor(nm, args...)...)
        for (p, a) in ps
            if p == "Symmetric"
                add_tableau!(t, generate_symmetric_tableau(length(pairs)))
            elseif p == "AntiSymmetric"
                add_tableau!(t, generate_antisymmetric_tableau(length(pairs)))
            elseif p == "TableauSymmetry"
                for (shape, slots) in _cdb_tableaux(a)
                    add_tableau!(t, YoungTableau(shape, slots))
                end
            elseif !(p in ("Depends", "AntiCommuting", "SelfAntiCommuting", "Weight"))
                push!(unread, "$subj::$p")
            end
        end
        _register!(t)
        # on wildcards (S^{A? B?}): any indices, with its symmetries
        if !isempty(written) && all(x -> endswith(x[2], "?"), written)
            n = length(pairs)
            _CDB_ANY_SLOTS[nm] = q -> length(q) == n ? (u = copy(t); set_indices!(u, q); u) : nothing
        end
    end
    return
end

# a δ pair at one level: the metric, or δᴱ on a set without one
function _cdb_pairing(pairs)
    S = _cdb_set(pairs[1][1])
    S !== nothing && S.metric_type !== nothing && return Metric(pairs[1], pairs[2])
    return SymmetricTensor("δᴱ", pairs...)
end

# TableauSymmetry(shape={2,1}, indices={0,1,2}, ...) -> (row lengths, slots from 1)
function _cdb_tableaux(a)
    shapes = [parse.(Int, split(m.captures[1], ",")) for m in eachmatch(r"shape\s*=\s*\{([^}]*)\}", a)]
    slots = [parse.(Int, split(m.captures[1], ",")) .+ 1 for m in eachmatch(r"indices\s*=\s*\{([^}]*)\}", a)]
    return zip(shapes, slots)
end
