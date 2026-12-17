"""
SpecialFunctions on tensor expressions (`erf(X)`, `gamma(X)`, `besselj(ν, X)`), with DiffRules'
derivatives. Not included: two-variable functions (`beta`), Hankel functions, `airybix(prime)x`.
"""
module AlakazamSpecialFunctions

using Alakazam, SpecialFunctions
using Alakazam: Fn, Tensorial

const SF = SpecialFunctions
const DR = Alakazam.Symbolics.DiffRules

const _COMPLEX = (:hankelh1, :hankelh2, :hankelh1x, :hankelh2x, :besselh, :besselhx)

"""Whether the rule `e` branches, i.e. contains an `if`."""
_branches(e) = e isa Expr && (e.head === :if || any(_branches, e.args))

# (function, has a constant argument, f′ in terms of _fn_x and _fn_p)
const _RULES = Tuple{Function,Bool,Any}[]
for (M, f, n) in DR.diffrules(filter_modules=nothing)
    (M === :SpecialFunctions && f ∉ _COMPLEX) || continue
    if n == 1
        rule = DR.diffrule(M, f, :_fn_x)
        _branches(rule) && continue
        @eval SF.$f(X::Tensorial) = Fn(SF.$f, X)
        push!(_RULES, (getfield(SF, f), false, rule))
    elseif n == 2
        ∂p, ∂x = DR.diffrule(M, f, :_fn_p, :_fn_x)
        ∂p === :NaN || continue             # no derivative in the first argument, so it is a constant parameter
        _branches(∂x) && continue
        @eval SF.$f(ν::Number, X::Tensorial) = Fn(SF.$f, X, ν)
        push!(_RULES, (getfield(SF, f), true, ∂x))
    end
end

"""The rule `e` with each name replaced by the function or value it names, as Alakazam's templates store it."""
_resolve(e) = e
function _resolve(e::Symbol)
    (e === :_fn_x || e === :_fn_p) && return e
    isdefined(SF, e) && return getfield(SF, e)
    return getfield(Base, e)
end
function _resolve(e::Expr)
    e.head === :. && return getfield(_resolve(e.args[1]), e.args[2].value)   # a qualified name, Module.f
    return Expr(e.head, Any[_resolve(a) for a in e.args]...)
end

# resolved when the extension is precompiled
const _TEMPLATES = Pair{Pair{Function,Bool},Any}[Pair{Function,Bool}(f, haspar) => _resolve(rule) for (f, haspar, rule) in _RULES]

function __init__()
    for (key, template) in _TEMPLATES
        Alakazam._FN_TEMPLATES[key] = template
        key.second ? push!(Alakazam._PARAM_FIRST, key) : (Alakazam._FN_BY_NAME[nameof(key.first)] = key.first)
    end
end

end
