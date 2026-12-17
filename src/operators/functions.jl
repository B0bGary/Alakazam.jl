"""
    Fn

A function of a scalar operand, made by calling it on a tensor expression: `sin(A_μA^μ)`,
`X^(3//2)`. Derivatives use the chain rule, `f′` from Symbolics; `p`, a constant argument such as an
exponent, is part of the name. The operand: no free indices, Grassmann-even, no matrix factor.
"""
mutable struct Fn <: DifferentiableFunctionSuperType
    data::OperatorData
    f::Function
    p::Any
end

function Fn(f::F, X::Tensorial, p=nothing) where {F<:Function}
    Base.issingletontype(F) || throw(ArgumentError("Fn needs a named function, not a closure: $f"))
    X = TensorExpression(X)
    isZeroTens(X) && return _value_at_zero(f, p)
    _check_fn_operand(f, X, p !== nothing)
    nm = p === nothing ? string(nameof(f)) : string(nameof(f), "(", p, ")")
    return Fn(OperatorData(nm, X), f, p)
end

"""
Throw unless the chain rule holds for `X`: scalar, even, no matrix, real if `f` needs it.
"""
function _check_fn_operand(f, X::TensorExpression, haspar::Bool=false)
    _real_only(f, haspar) && !_real_valued(X) &&
        throw(ArgumentError("$(nameof(f)) of the complex $X: its derivative holds on the real line only, as |w|, " *
                            "|w|² and sign(w) are no functions of w alone; write it through w and its conjugate"))
    isempty(free_indices(X)) ||
        throw(ArgumentError("$(nameof(f)) needs a scalar operand, but $X has free indices"))
    for (_, tt) in summands(X)
        g = 0
        for t in terms(tt)
            _matrix_valued(t) && throw(ArgumentError("$(nameof(f)) of a matrix: the chain rule needs " *
                                                     "an operand that commutes with its derivative"))
            g += grading(t)
        end
        iseven(g) || throw(ArgumentError("$(nameof(f)) of a Grassmann-odd operand: a function of an " *
                                         "odd variable is its truncated series, so write that instead"))
    end
end

"""
Functions taking their constant argument first; extensions add to it.
"""
const _PARAM_FIRST = Set{Pair{Function,Bool}}()      # keyed like _FN_TEMPLATES
_param_first(f) = Pair{Function,Bool}(f, true) in _PARAM_FIRST

"""`f(x)`, with the constant argument `p`, if any, in the position `f` takes it."""
_fn_apply(f, x, p) = p === nothing ? f(x) : _param_first(f) ? f(p, x) : f(x, p)

"""`f(0)`, as an `Int` when it is a whole number. Throws if `f` is singular at zero."""
function _value_at_zero(f, p)
    v = _fn_apply(f, 0, p)
    v isa Number && !isfinite(v) && throw(DomainError(0, "$(nameof(f)) is singular where its operand vanishes"))
    return v isa AbstractFloat && isinteger(v) ? Int(v) : v
end

_fn_function(F::Fn) = F.f

copy(F::Fn) = Fn(symcopy(F.data), F.f, F.p)
factor_coef(F::DifferentiableFunctionSuperType) = (1, F)     # f(cX) ≠ c f(X), so no coefficient is taken out
copy_owned(F::Fn) = Fn(copy_owned(F.data), F.f, F.p)
_with_operand(F::Fn, newop::TensorExpression) =
    Fn(OperatorData(op_data(F), op_indices(F), newop), F.f, F.p)

# √ and ∛ for display
const _FN_SIGNS = Dict{Symbol,String}(:sqrt => "√", :cbrt => "∛")
# LaTeX commands; any other function gets \operatorname
const _FN_LATEX = Dict{Symbol,String}(
    :sin => "\\sin", :cos => "\\cos", :tan => "\\tan", :cot => "\\cot", :sec => "\\sec", :csc => "\\csc",
    :sinh => "\\sinh", :cosh => "\\cosh", :tanh => "\\tanh", :coth => "\\coth",
    :asin => "\\arcsin", :acos => "\\arccos", :atan => "\\arctan",
    :exp => "\\exp", :log => "\\log", :log10 => "\\log_{10}", :log2 => "\\log_{2}")

# inverse for the LaTeX reader, bar the subscripted logs (read from \log and the subscript)
const _FN_FROM_TEX = Dict{String,Symbol}(v[2:end] => k for (k, v) in _FN_LATEX if !occursin('_', v))

"""
Whether `X` needs no brackets as the base of a power.
"""
function _fn_atomic(X::TensorExpression)
    (singleterm(X) && isone(first_coef(X))) || return false
    ts = terms(first_summand(X))
    length(ts) == 1 || return false
    t = ts[1]
    return t isa Fn ? _fn_function(t) !== (^) : isempty(indices(t))
end

_exponent_string(p::Integer) = string(p)
_exponent_string(p::Rational) = "(" * string(numerator(p)) * "/" * string(denominator(p)) * ")"
_exponent_string(p) = p isa Symbolics.Num && SymbolicUtils.issym(Symbolics.unwrap(p)) ? string(p) : "(" * string(p) * ")"

_latex_exponent(p::Integer) = string(p)
_latex_exponent(p::Rational) = (p < 0 ? "-" : "") * "\\frac{" * string(abs(numerator(p))) * "}{" * string(denominator(p)) * "}"
_latex_exponent(p) = _tex(p)

function Base.show(@nospecialize(io::IO), F::Fn)
    f, X = _fn_function(F), operand(F)
    if f === (^)
        _fn_atomic(X) ? print(io, X) : print(io, "(", X, ")")
        print(io, "^", _exponent_string(F.p))
    elseif f === abs
        print(io, "|", X, "|")
    elseif F.p !== nothing
        print(io, nameof(f), "(", _param_first(f) ? string(F.p, ", ", X) : string(X, ", ", F.p), ")")
    else
        print(io, get(_FN_SIGNS, nameof(f), string(nameof(f))), "(", X, ")")
    end
end

function to_latex(F::Fn)
    f = _fn_function(F)
    X = rstrip(to_latex(operand(F)))
    tex = if f === (^)
        # bracket a symbolic exponent's base, or the exponent reads as an index
        (_fn_atomic(operand(F)) && !(F.p isa Symbolics.Num) ? X : "\\left(" * X * "\\right)") * "^{" * _latex_exponent(F.p) * "}"
    elseif f === sqrt
        "\\sqrt{" * X * "}"
    elseif f === cbrt
        "\\sqrt[3]{" * X * "}"
    elseif f === abs
        "\\left|" * X * "\\right|"
    elseif F.p !== nothing
        p = _latex_exponent(F.p)
        "\\operatorname{" * string(nameof(f)) * "}\\left(" * (_param_first(f) ? p * ", " * X : X * ", " * p) * "\\right)"
    else
        get(_FN_LATEX, nameof(f), "\\operatorname{" * string(nameof(f)) * "}") * "\\left(" * X * "\\right)"
    end
    return tex * " "
end

# 1/X and inv(X) give the same power as X^-1
Base.inv(X::Tensorial) = _power_fn(X, -1)

# derivative templates by `f => has a constant argument`, under _FN_LOCK (filled lazily)
const _FN_TEMPLATES = Dict{Pair{Function,Bool},Any}()
const _FN_LOCK = ReentrantLock()

"""
`f′` as an `Expr` in `_fn_x` (and `_fn_p`), from Symbolics, cached.
"""
function _fn_template(@nospecialize(f), haspar::Bool)
    key = Pair{Function,Bool}(f, haspar)
    @lock _FN_LOCK begin
        t = get(_FN_TEMPLATES, key, nothing)
        t === nothing || return t
        x = Symbolics.variable(:_fn_x)
        ex = _fn_apply(f, x, haspar ? Symbolics.variable(:_fn_p) : nothing)
        return _FN_TEMPLATES[key] = Symbolics.toexpr(Symbolics.derivative(ex, x))
    end
end

# Fn methods for Base's differentiable one-argument functions, bar operators and our own
const _FN_BASE = Function[sign]
_FN_TEMPLATES[Pair{Function,Bool}(abs, false)] = Expr(:call, sign, :_fn_x)
for (M, f, nargs) in Symbolics.DiffRules.diffrules(filter_modules=nothing)
    (M === :Base && nargs == 1 && !Base.isoperator(f)) || continue
    fn = getfield(Base, f)
    hasmethod(fn, Tuple{TensorExpression}) && which(fn, Tuple{TensorExpression}).module === (@__MODULE__) && continue
    try
        _fn_template(fn, false)
    catch                                   # no derivative, so skipped
        continue
    end
    @eval Base.$f(X::Tensorial) = Fn(Base.$f, X)
    push!(_FN_BASE, fn)
end
Base.sign(X::Tensorial) = Fn(sign, X)       # the derivative of abs
_fn_template(sign, false)

"""The functions the LaTeX reader recognises by name: those of Base, and any a package extension adds."""
const _FN_BY_NAME = Dict{Symbol,Function}(nameof(f) => f for f in _FN_BASE)

"""`X^p` for an integer `p`: 1 for zero, a repeated product for positive `p`, and a power `Fn` for negative `p`."""
function _scalar_power(X::Tensorial, p::Integer)
    p == 0 && return 1
    p < 0 && return _power_fn(X, p)
    isempty(free_indices(X)) ||
        throw(ArgumentError("a power of $X, which has free indices: write the contraction out"))
    r = X
    for _ in 2:p
        r = r × X                               # × renames each copy's dummies to avoid clashes
    end
    return r
end
"""
`X^p` as an `Fn`, integer `p`, a single term's real coefficient out: `(cY)^p = c^p Y^p`.
"""
function _power_fn(X::Tensorial, p::Integer)
    X = TensorExpression(X)
    if singleterm(X)
        c, t = summands(X)[1]
        # a number's power is a number (a field set to a constant)
        isempty(terms(t)) && c isa Union{Integer,Rational,AbstractFloat} && !iszero(c) && return _exact_power(c, p)
        if c isa Union{Integer,Rational,AbstractFloat} && !iszero(c) && !isone(c)
            return _exact_power(c, p) * Fn(^, TensorExpression(t), p)
        end
    end
    return Fn(^, X, p)
end
Base.:^(X::Union{TensorTerm,TensorExpression}, p::Integer) = _scalar_power(X, p)
# a literal power is the same as any other power, not inv(X)^n
Base.literal_pow(::typeof(^), X::Tensorial, ::Val{p}) where {p} = X^p
Base.:^(X::Tensorial, p::Rational) = isone(denominator(p)) ? X^numerator(p) : Fn(^, X, p)
function Base.:^(X::Tensorial, p::Number)
    q = _exp_value(p)                       # a symbolic exponent that is a constant becomes its number
    return q isa Symbolics.Num || q === p ? Fn(^, X, q) : X^q
end

Base.:/(a::SymorNum, B::Tensorial) = a * inv(B)
Base.:/(A::Tensorial, B::Tensorial) = A × inv(B)
Base.:-(a::SymorNum, B::Tensorial) = a + (-1) * B
Base.:-(A::Tensorial, b::SymorNum) = A + (-b)

_fn_template(^, true)

"""
The template `e` evaluated at `X` and `p` with the tensor methods.
"""
function _from_template(e, X, p)
    e === :_fn_x && return X
    e === :_fn_p && return p
    e isa Symbol && throw(ArgumentError("a derivative in a variable other than the operand: $e"))
    e isa Expr || return e                  # a number or a constant
    e.head === :call || throw(ArgumentError("a derivative the chain rule cannot read: $e"))
    op = e.args[1]
    xs = map(a -> _from_template(a, X, p), e.args[2:end])
    # division by an integer gives a rational coefficient
    op === (/) && length(xs) == 2 && xs[2] isa Integer && return (1 // xs[2]) * xs[1]
    # × renames dummies, since the product may hold X more than once
    return op === (*) ? foldl(×, xs) : op(xs...)
end

"""`f′(X)` for the function `F = f(X)`."""
_fn_derivative(F::Fn) = _from_template(_fn_template(_fn_function(F), F.p !== nothing), operand(F), F.p)

"""
Whether `f`'s derivative holds only on the real line (`abs`, `sign`, ...).
"""
_real_only(f, haspar::Bool) = f in (abs, abs2, sign) || _calls_any(_fn_template(f, haspar), _NONHOLOMORPHIC)
const _NONHOLOMORPHIC = (abs, abs2, sign, signbit, real, imag, conj, angle)
_calls_any(e, fs) = e isa Expr ? any(a -> _calls_any(a, fs), e.args) : any(g -> g === e, fs)

"""Whether `X` is real: real coefficients, and every factor, operands included, over ℝ."""
function _real_valued(X::TensorExpression)
    for (c, tt) in summands(X)
        c isa Complex && !iszero(imag(c)) && return false
        for t in terms(tt)
            if t isa OperatorSuperType
                (_isReal(numberfield(op_data(t))) && _real_valued(operand(t))) || return false
            else
                _isReal(numberfield(t)) || return false
            end
        end
    end
    return true
end

"""The value of an operator whose operand is zero: `f(0)` for a function, 0 for any other operator, which is linear."""
_at_zero_operand(t::OperatorSuperType) = t isa DifferentiableFunctionSuperType ? _value_at_zero(_fn_function(t), t.p) : 0

# F of a number, where exact: an integer power, or any power or root of 1; else nothing
function _fn_at_number(F, op)
    (F isa Fn && op isa TensorExpression && singleterm(op) && isempty(terms(first_summand(op)))) || return nothing
    c, f = first_coef(op), _fn_function(F)
    c isa Union{Integer,Rational} && isone(c) && f in (^, sqrt, cbrt, inv) && return 1
    f === (^) || return nothing
    p = _exp_value(F.p)
    (c isa Union{Integer,Rational} && !iszero(c) && _isinteger_exp(p)) || return nothing
    return _exact_power(c, Int(p))
end

"""
The chain rule ∂f(X) = f′(X)∂X, dummies kept apart from the term's other factors `ts`.
"""
function _chain_rule(D::DerivativeSuperType, F::DifferentiableFunctionSuperType, ts=())
    r = _apart_times(_fn_derivative(F), _apply_outer(_with_operand(D, operand(F))))
    isempty(ts) && return r
    return _dummies_apart(r, ts, D, 1)
end

"""
`fd * d`, `fd`'s dummies renamed away from `d`.
"""
_apart_times(fd, d) = _dummies_apart(fd, (), nothing, d) * d

"""`r` with its dummies renamed to avoid every index of `acc` and of the factors `ts` other than `skip`."""
function _dummies_apart(r, ts, skip, acc)
    taken = OrderedSet{IndexSuperType}()
    acc isa Tensorial && collect_indices!(taken, acc)
    _collect_but!(taken, ts, skip)
    return r isa Tensorial ? rename_dummies_excluded(r, taken) : r
end

"""Collect into `taken` every index of the factors `ts` other than `skip`."""
function _collect_but!(taken, ts, skip=nothing)
    for t in ts
        t === skip || collect_indices!(taken, t)
    end
    return taken
end

"""
`F`'s simplified operand, dummies renamed away from `done`, `ts` and the enclosing `ctx`.
"""
function _simplified_operand(F::DifferentiableFunctionSuperType, done, ts, @nospecialize(ctx=nothing))
    # compared whole, so its pairs are turned to one orientation
    op = simplify(operand(F), 4, true)
    op isa Tensorial || return op
    taken = _collect_but!(_collect_but!(OrderedSet{IndexSuperType}(), done), ts, F)
    while ctx !== nothing
        (cdone, cts, holder, ctx) = ctx
        _collect_but!(taken, cdone)
        for t in cts
            t === holder ? foreach(p -> push!(taken, p[1]), op_indices(holder)) : collect_indices!(taken, t)
        end
    end
    return rename_dummies_excluded(op, taken)
end

"""
The chain rule δf(X)/δφ = f′(X) δX/δφ, dummies kept apart from `ts`.
"""
_variational_chain(F::DifferentiableFunctionSuperType, var, ts) =
    _dummies_apart(_apart_times(_fn_derivative(F), apply_derivative(VariationalDerivative(operand(F), var))), ts, F, nothing)

"""The factors of `L`, and those inside the operands of its functions, at any depth."""
function _factors_through_functions(L::TensorExpression, out=TensorSuperType[])
    for (_, tt) in summands(L), t in terms(tt)
        push!(out, t)
        t isa DifferentiableFunctionSuperType && _factors_through_functions(operand(t), out)
    end
    return out
end

"""Whether `T` contains a factor for which `pred` holds (or of type `typ`) anywhere, including inside operands."""
_holds(T::TensorSuperType, pred::Function) = pred(T) || (T isa OperatorSuperType && _holds(operand(T), pred))
_holds(T::TensorTerm, pred::Function) = any(t -> _holds(t, pred), terms(T))
_holds(T::TensorExpression, pred::Function) = any(s -> _holds(s[2], pred), summands(T))
_holds(T, pred::Function) = false
_holds(T, typ::Type) = _holds(T, Base.Fix2(isa, typ))

"""Whether `T` contains a function anywhere, including inside operands."""
_holds_function(T) = _holds(T, DifferentiableFunctionSuperType)

# merging powers of a base, X^a X^b = X^(a+b): (X^a)^b only for integer b ((Y^2)^(1/2) = |Y|),
# and the real ∛B kept apart from B's powers

_isinteger_exp(p) = p isa Real && !(p isa Symbolics.Num) && isinteger(p)

"""
A symbolic exponent in canonical form (expanded; a constant as its number), so equal ones match.
"""
function _exp_value(p)
    p isa Symbolics.Num || return p
    u = _unwrapnum(Symbolics.unwrap(Symbolics.expand(p)))
    u isa Number && return u isa Rational && isone(denominator(u)) ? numerator(u) : u
    return Symbolics.Num(_WHOLE_RATIONALS(u))
end
const _WHOLE_RATIONALS = SymbolicUtils.Postwalk(function (x)
    SymbolicUtils.isconst(x) || return x
    v = SymbolicUtils.unwrap_const(x)
    return v isa Rational && isone(denominator(v)) ? SymbolicUtils.Const{SymbolicUtils.SymReal}(numerator(v)) : x
end)

"""`c^q` for an integer `q`, exact for an integer or rational `c`."""
_exact_power(c, q::Integer) = q < 0 && c isa Union{Integer,Complex{<:Integer}} ? (1 // c)^(-q) : c^q

"""
Push `t^n` onto `forms` as `(base, exponent, through ∛)`; the coefficient taken out, or `nothing`.
"""
function _power_forms!(forms, t, n::Integer=1)
    t isa Fn || return nothing
    f = _fn_function(t)
    f === sqrt && return (push!(forms, (operand(t), n // 2, false)); 1)
    f === cbrt && return (push!(forms, (operand(t), n // 3, true)); 1)
    f === (^) || return nothing
    B, p = operand(t), _exp_value(t.p)
    _isinteger_exp(p) || return (push!(forms, (B, isone(n) ? p : n * p, false)); 1)
    q = n * Int(p)
    c = singleterm(B) ? first_coef(B) : nothing
    # take out a real coefficient, as _power_fn does
    (c isa Union{Integer,Rational,AbstractFloat} && !iszero(c)) || return (push!(forms, (B, q, false)); 1)
    ts = terms(first_summand(B))
    # nothing to split: coefficient 1 and one non-power factor, or no lone scalar factor
    if isone(c) && (length(ts) == 1 ? !(ts[1] isa Fn && _fn_function(ts[1]) in (^, sqrt, cbrt)) : !any(_alone, ts))
        push!(forms, (B, q, false))
        return 1
    end
    k = _exact_power(c, q)
    group = TensorSuperType[]
    for u in ts
        if _alone(u)
            ku = _power_forms!(forms, u, q)
            ku === nothing ? push!(forms, (TensorExpression(u), q, false)) : (k *= ku)
        else
            push!(group, u)
        end
    end
    isempty(group) || push!(forms, (TensorExpression(TensorTerm(group)), q, false))
    return k
end

"""Whether the factor `u` of a product can be raised to a power on its own: a Grassmann-even scalar."""
_alone(u) = iseven(grading(u)) && isempty(free_indices(u))

"""Whether the power `t`, read as the single form `(B, e)`, is already in the form merging produces."""
function _as_merged(t, (B, e, _))
    _fn_function(t) === (^) || return true                            # √ and ∛
    B === operand(t) && (e === t.p || e isa Symbolics.Num && isequal(e, t.p)) || return false
    return e isa Symbolics.Num || (e isa Integer ? e < 0 : !(_isinteger_exp(e) || e == 1 // 2))   # X^(1/2) is √X
end

"""
`λ` with `B = λb`, or `nothing`; different factors skip simplify.
"""
function _base_ratio(b::TensorExpression, B::TensorExpression)
    b == B && return 1
    ids(X) = sort!([_factor_identity(t) for (_, tt) in summands(X) for t in terms(tt)])
    ids(b) == ids(B) || return nothing
    isZeroTens(simplify(b - B)) && return 1
    (singleterm(b) && singleterm(B)) || return nothing
    cb, cB = first_coef(b), first_coef(B)
    (cb isa Number && cB isa Number && !(cb isa Symbolics.Num) && !(cB isa Symbolics.Num)) || return nothing
    ub = TensorExpression(first_summand(b))
    uB = TensorExpression(first_summand(B))
    λ = cB * _exact_power(cb, -1)
    (ub == uB || isZeroTens(simplify(ub - uB))) && return λ
    isZeroTens(simplify(ub + uB)) && return -λ
    return nothing
end

"""
Positions in `rest` of factors `Y` with `B = λY`, and `1/λ`; or `nothing`.
"""
function _find_base(rest, B::TensorExpression)
    singleterm(B) || return nothing
    bts = terms(first_summand(B))
    # B a number: the empty product would match it forever
    isempty(bts) && return nothing
    all(t -> iseven(grading(t)), bts) || return nothing
    cands = [findall(r -> typeof(r) == typeof(bt) && name(r) == name(bt), rest) for bt in bts]
    any(isempty, cands) && return nothing
    for (k, pick) in enumerate(Iterators.product(cands...))
        k > 64 && break
        allunique(pick) || continue
        sub = TensorExpression(TensorTerm(TensorSuperType[rest[i] for i in pick]))
        isempty(free_indices(sub)) || continue          # factors contracted with others outside are not a scalar
        λ = _base_ratio(sub, B)                         # B = λ sub, so B^e sub = B^(e+1)/λ
        λ === nothing || return (sort!(collect(pick)), _exact_power(λ, -1))
    end
    return nothing
end

"""
`B^e (∛B)^(3t)` in merged form, `B^(e+q) (∛B)^s` with `s` < 3.
"""
function _power_piece(B::TensorExpression, e, t)
    q, s = fldmod(Int(3t), 3)
    e = _exp_value(e + q)
    p = e isa Symbolics.Num ? Fn(^, B, e) : iszero(e) ? 1 : _isinteger_exp(e) ? _scalar_power(B, Int(e)) :
        e == 1 // 2 ? sqrt(B) : Fn(^, B, e)
    return s == 0 ? p : p × _scalar_power(cbrt(B), s)
end

"""
`(kept, merged)`: `E`'s terms with powers of a base merged, or `(E, nothing)`.
"""
function _merge_powers(E::TensorExpression)
    first_fn = 0
    for (k, s) in enumerate(summands(E))
        any(t -> t isa DifferentiableFunctionSuperType, terms(s[2])) && (first_fn = k; break)
    end
    first_fn == 0 && return (E, nothing)
    kept, merged = CoeffPair[], CoeffPair[]
    for (k, s) in enumerate(summands(E))
        m = k >= first_fn && any(t -> t isa DifferentiableFunctionSuperType, terms(s[2])) ? _merge_powers(terms(s[2]), s[1]) : nothing
        m === nothing ? push!(kept, s) : append!(merged, summands(TensorExpression(m)))
    end
    isempty(merged) && return (E, nothing)
    return (isempty(kept) ? zero() : TensorExpression(kept), TensorExpression(merged))
end

"""
`c` times the factors `fs`, powers of each base merged, or `nothing`.
"""
function _merge_powers(fs, @nospecialize(c))        #c a coefficient of any type
    forms = Tuple{TensorExpression,Any,Bool}[]
    rest = Any[]
    changed = false
    for t in fs
        nf = length(forms)
        k = _power_forms!(forms, t)
        if k === nothing
            push!(rest, t)
            continue
        end
        c *= k
        changed |= !(isone(k) && length(forms) == nf + 1 && _as_merged(t, forms[end]))
    end
    isempty(forms) && return nothing
    # each base once: exponents outside and through ∛, with counts (one outside, two ∛B: no change);
    # B = λb joins b, taking out λ^e
    bases, outside, through, nout, nthr = TensorExpression[], Any[], Rational{Int}[], Int[], Int[]
    for (B, e, r) in forms
        k = nothing
        for i in eachindex(bases)
            λ = _base_ratio(bases[i], B)
            λ === nothing && continue
            isone(λ) && (k = i; break)
            if !r && _isinteger_exp(e)
                c *= _exact_power(λ, Int(e))
            elseif iszero(through[i]) && _isinteger_exp(outside[i])
                c *= _exact_power(λ, -Int(outside[i]))
                bases[i] = B
            else
                continue
            end
            k = i
            changed = true
            break
        end
        if k === nothing
            push!(bases, B); push!(outside, r ? 0 : e); push!(through, r ? e : 0)
            push!(nout, r ? 0 : 1); push!(nthr, r ? 1 : 0)
        elseif r
            through[k] += e
            changed |= (nthr[k] += 1) > 2
        else
            outside[k] += e
            changed |= (nout[k] += 1) > 1
        end
    end
    for k in eachindex(bases)
        while (pick = _find_base(rest, bases[k])) !== nothing
            deleteat!(rest, pick[1])
            c *= pick[2]
            outside[k] += 1
            changed = true
        end
    end
    changed || return nothing
    r = _factor_product(rest, c)
    for k in eachindex(bases)
        r = r × _power_piece(bases[k], outside[k], through[k])
    end
    return r
end
