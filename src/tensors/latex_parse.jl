###############################################################################
# LT"..." read TeX markup back into tensors.
#
# Accepts what a person would actually type, eg: `A^\mu_\nu`, `F_{\mu\nu}`, `\bar\psi_\alpha`.
###############################################################################

"""
Spellings a person may type that `latexify` never produces, so they cannot be recovered by
inverting its table. Only aliases belong here
"""
const _TEX_EXTRA = Dict{String,String}(
    "hbar" => "ħ",          # latexify writes ħ as \hslash, so \hbar is never produced
)

const _TEX_TO_UNI = let d = Dict{String,String}()
    if isdefined(Latexify, :unicodedict)
        pat = Regex("^" * "\\\\" * "([A-Za-z]+)\$")
        for (uni, tex) in Latexify.unicodedict
            tex isa AbstractString || continue
            m = match(pat, tex)
            m === nothing && continue
            get!(d, String(m.captures[1]), string(uni))
        end
    end
    for (k, v) in _TEX_EXTRA
        get!(d, k, v)
    end
    d
end

"""Letters `latexify` writes as a font command on a letter, as `\\mathscr{D}` for 𝒟, by command and
argument: read from its table as `_TEX_TO_UNI` is"""
const _TEX_FONT_TO_UNI = let d = Dict{Tuple{String,String},String}()
    if isdefined(Latexify, :unicodedict)
        pat = Regex("^" * "\\\\" * "([A-Za-z]+)\\{([^{}]+)\\}\$")
        for (uni, tex) in Latexify.unicodedict
            tex isa AbstractString || continue
            m = match(pat, tex)
            m === nothing && continue
            get!(d, (String(m.captures[1]), String(m.captures[2])), string(uni))
        end
    end
    d
end

"""Commands that set their argument in a font: one of `_TEX_FONT_TO_UNI`'s, `\\mathcal` read as
`\\mathscr` (Unicode has one script alphabet), and the upright ones a word is set in, as
`\\mathrm{Tr}`, which give the word"""
const _TEX_FONTS = union(Set(first.(keys(_TEX_FONT_TO_UNI))), Set(["mathcal", "mathrm", "text", "textrm", "textnormal"]))

"""Accents TeX writes around a name, and the combining mark each stands for. `\\overline` and
`\\bar` are the same mark; so are `\\dot` and `\\Dot`, which `latexify` may emit."""
const _TEX_ACCENTS = Dict{String,Char}(
    "dot" => COMBINING_DOT, "Dot" => COMBINING_DOT,
    "overline" => COMBINING_MACRON, "bar" => COMBINING_MACRON,
    "hat" => COMBINING_HAT, "widehat" => COMBINING_HAT,
    "tilde" => COMBINING_TILDE, "widetilde" => COMBINING_TILDE,
)

"""Spacing and delimiter commands that carry no meaning here and are dropped."""
const _TEX_IGNORED = Set(["quad", "qquad", "left", "right", "!", ",", ";", ":", " ", "displaystyle", "cdot"])

const _TEX_MARK_TO_SUFFIX = Dict(COMBINING_DOT => "dot", COMBINING_MACRON => "bar",
                                 COMBINING_HAT => "hat", COMBINING_TILDE => "tilde")

#------------------------------------------------------------------ character-level reader

mutable struct _TeXReader
    s::String
    i::Int
end
_TeXReader(s::AbstractString) = _TeXReader(String(s), 1)

_eof(r::_TeXReader) = r.i > lastindex(r.s)
_peek(r::_TeXReader) = _eof(r) ? '\0' : r.s[r.i]
_bump!(r::_TeXReader) = (c = r.s[r.i]; r.i = nextind(r.s, r.i); c)

function _skipspace!(r::_TeXReader)
    while !_eof(r) && isspace(_peek(r))
        _bump!(r)
    end
end

"""Read a control word, the backslash having been consumed. `\\alpha` gives `"alpha"`; a control
symbol such as `\\,` gives that single character."""
function _read_command!(r::_TeXReader)
    _eof(r) && return ""
    isletter(_peek(r)) || return string(_bump!(r))
    start = r.i
    while !_eof(r) && isletter(_peek(r))
        _bump!(r)
    end
    return r.s[start:prevind(r.s, r.i)]
end

"""Read the text of a `{...}` group, the opening brace having been consumed, honouring nesting."""
function _read_group!(r::_TeXReader)
    depth = 1
    start = r.i
    while !_eof(r)
        c = _peek(r)
        if c == '{'
            depth += 1
        elseif c == '}'
            depth -= 1
            depth == 0 && break
        end
        _bump!(r)
    end
    txt = r.s[start:prevind(r.s, r.i)]
    _eof(r) || _bump!(r)          # closing brace
    return txt
end

"""The argument of an accent or a script: either a braced group or the single token after it."""
function _read_argument!(r::_TeXReader)
    _skipspace!(r)
    _eof(r) && return ""
    if _peek(r) == '{'
        _bump!(r)
        return _read_group!(r)
    elseif _peek(r) == '[' || _peek(r) == '('
        # an unbraced symmetry group, as the tensor strings write it: A_[ab] as well as A_{[ab]}
        open = _bump!(r)
        close = open == '[' ? ']' : ')'
        start = r.i
        while !_eof(r) && _peek(r) != close
            _bump!(r)
        end
        body = r.s[start:prevind(r.s, r.i)]
        _eof(r) || _bump!(r)
        return string(open) * body * string(close)
    elseif _peek(r) == '\\'
        _bump!(r)
        return "\\" * _read_command!(r)
    else
        return string(_bump!(r))
    end
end

#------------------------------------------------------------------ names

"""
    _tex_name(text) -> String

All of `text` as one name (`{\\beta}1` is β1). Accents become a leading combining mark, which
is the same convention `uni_to_TeX` decodes, so `\\dot{\\alpha}` and `̇α` are the same name.
"""
function _tex_name(text::AbstractString)
    r = _TeXReader(text)
    out = ""
    while true
        _skipspace!(r)
        _eof(r) && return out
        c = _bump!(r)
        if c == '\\'
            cmd = _read_command!(r)
            cmd in _TEX_IGNORED || (out *= _tex_command!(r, cmd))
        elseif c == '{'                       # a brace group within a name, as {\beta}1
            out *= _tex_name(_read_group!(r))
        elseif c != '$'
            out *= string(c)
        end
    end
end

"""
A control word's name: an accent on its argument, a font letter (`\\mathscr{D}` is 𝒟), a character.
"""
function _tex_command!(r::_TeXReader, cmd::AbstractString)
    haskey(_TEX_ACCENTS, cmd) && return string(_TEX_ACCENTS[cmd]) * _tex_name(_read_argument!(r))
    cmd in _TEX_FONTS || return get(_TEX_TO_UNI, cmd, cmd)
    arg = strip(_read_argument!(r))
    isempty(arg) && return cmd
    return get(_TEX_FONT_TO_UNI, (cmd == "mathcal" ? "mathscr" : cmd, arg), _tex_name(arg))
end

"""
    _identifier_spelling(name) -> Union{Symbol,Nothing}

How the index would be written as a Julia variable, so that the caller's scope can be consulted.
"""
function _identifier_spelling(name::AbstractString)
    isempty(name) && return nothing
    c = first(name)
    if haskey(_TEX_MARK_TO_SUFFIX, c)
        cand = chop(name, head=1, tail=0) * _TEX_MARK_TO_SUFFIX[c]
        return Base.isidentifier(cand) ? Symbol(cand) : nothing
    end
    return Base.isidentifier(name) ? Symbol(name) : nothing
end

#------------------------------------------------------------------ index groups

"""
    _parse_script(text, slot0) -> (slots, groups, nextslot)

Read the body of one script into its slots and any symmetry groups written over them.

`{\\mu\\nu}` is two slots, and so is `{ab}`: a run of plain letters is one index each, the rule the
tensor-string parser follows; a brace group is one name (`{ }_{{ab}}` the index ab). `?` marks the
slot after it as a wildcard, `??` one of the set it names: the slot's second entry is 0, 1 or 2.

Round brackets make the enclosed slots symmetric and square brackets antisymmetric, as they are
written in the literature, and a pair of vertical bars holds slots out of the group being
accumulated, so that `R_{a[bc|d|e]}` antisymmetrises over `b`, `c` and `e` while leaving `d` alone.
Slot numbers are counted from `slot0` across the whole tensor, since a tableau indexes the tensor's
slots and not the script's.
"""
function _parse_script(text::AbstractString, slot0::Int)
    slots = Tuple{String,Int}[]
    groups = Tuple{Bool,Vector{Int}}[]
    r = _TeXReader(text)
    slotnum = slot0
    acc = Int[]
    open_sym = nothing          # true for a row (symmetric), false for a column
    paused = false

    function take!(nm, wild)
        slotnum += 1
        push!(slots, (nm, wild))
        (open_sym === nothing || paused) || push!(acc, slotnum)
    end

    while true
        _skipspace!(r)
        _eof(r) && break
        c = _peek(r)

        if c == '(' || c == '['
            _bump!(r)
            open_sym === nothing ||
                error("LT: a symmetry group is already open in \"$text\"; nested groups are not " *
                      "part of the notation, close the first before opening another.")
            open_sym = (c == '(')
            acc = Int[]
            paused = false
            continue
        elseif c == ')' || c == ']'
            _bump!(r)
            open_sym === nothing &&
                error("LT: `$c` closes a symmetry group that was never opened, in \"$text\".")
            (open_sym == (c == ')')) ||
                error("LT: mismatched symmetry brackets in \"$text\"; a group opened with one " *
                      "kind must close with the same kind.")
            push!(groups, (open_sym, copy(acc)))
            open_sym = nothing
            continue
        elseif c == '|'
            _bump!(r)
            paused = !paused
            continue
        elseif c == '$'
            _bump!(r)          # math delimiters carry no slot
            continue
        end

        wild = 0
        if c == '?'
            _bump!(r)
            wild = 1
            if !_eof(r) && _peek(r) == '?'
                _bump!(r)
                wild = 2
            end
            _skipspace!(r)
            _eof(r) && break
        end

        if _peek(r) == '\\'
            _bump!(r)
            cmd = _read_command!(r)
            cmd in _TEX_IGNORED && continue
            take!(_tex_command!(r, cmd), wild)
        elseif _peek(r) == '{'
            _bump!(r)
            inner = strip(_read_group!(r))
            occursin(r"[\[\]()|]", inner) &&
                error("LT: a symmetry group inside a nested brace in \"$text\" is not read; " *
                      "write the brackets in the script itself, as in A_{[ab]}.")
            w = startswith(inner, "??") ? 2 : startswith(inner, '?') ? 1 : 0
            nm = _tex_name(inner[w+1:end])
            isempty(nm) || take!(nm, max(wild, w))
        elseif isdigit(_peek(r))
            start = r.i                      # a label such as the 1 of k_1, kept whole
            while !_eof(r) && isdigit(_peek(r))
                _bump!(r)
            end
            take!(r.s[start:prevind(r.s, r.i)], wild)
        else
            take!(string(_bump!(r)), wild)
        end
    end

    open_sym === nothing ||
        error("LT: a symmetry group opened in \"$text\" is never closed. Antisymmetrisation " *
              "written across separate factors, as in \\partial_{[a}A_{b]}, is not a symmetry of " *
              "any one tensor and so cannot be read as one; expand it into terms instead.")

    return (slots, groups, slotnum)
end

#------------------------------------------------------------------ the parse plan
#
# The reader produces a plan rather than either tensors or code, so that the macro and the runtime
# function share every line of the parsing and differ only in how a name is resolved.

struct _LTSlot
    name::String
    wild::Int               # 0 an index or label, 1 a wildcard of any set (?a), 2 one of the set of the index named (??a)
    pos::IndexPosition
end

struct _LTFactor
    name::String
    slots::Vector{_LTSlot}
    coords::Vector{String}
    groups::Vector{Tuple{Bool,Vector{Int}}}   # (symmetric?, the slots it covers)
    operand::Any                              # the plan of a bracket right after it, as an operator's, or nothing
end

"""
Read one factor: a name, then any number of scripts and an optional coordinate list. Returns
`nothing` when the reader is not looking at a factor.
"""
function _parse_factor!(r::_TeXReader)
    _skipspace!(r)
    _eof(r) && return nothing

    name = ""
    while true
        _skipspace!(r)
        _eof(r) && break
        c = _peek(r)
        if c == '{'
            save = r.i
            _bump!(r)
            body = _read_group!(r)
            if isempty(strip(body))
                r.i = save                   # `{ }` introduces a script, it is not a name
                break
            end
            name = _tex_name(body)
            break
        elseif c == '\\'
            _bump!(r)
            cmd = _read_command!(r)
            cmd in _TEX_IGNORED && continue
            name = _tex_command!(r, cmd)
            break
        elseif c == '(' || c == ')'
            _bump!(r)          # a grouping paren, from \left( ... \right) or plain
            continue
        elseif c == '?' || isletter(c) || isdigit(c)
            start = r.i
            _peek(r) == '?' && _bump!(r)
            _peek(r) == '?' && _bump!(r)     # ??A adopts the matched object's data
            _eof(r) || _bump!(r)
            name = r.s[start:prevind(r.s, r.i)]
            break
        else
            return nothing
        end
    end
    isempty(name) && return nothing

    slots = _LTSlot[]
    coords = String[]
    groups = Tuple{Bool,Vector{Int}}[]
    while true
        save = r.i
        _skipspace!(r)
        if _eof(r)
            r.i = save
            break
        end
        c = _peek(r)
        if c == '{'                                    # the `{ }` standing before a printed slot
            _bump!(r)
            body = _read_group!(r)
            isempty(strip(body)) && continue
            r.i = save
            break
        elseif c == '^' || c == '_'
            _bump!(r)
            pos = c == '^' ? upper : lower
            arg = _read_argument!(r)
            # a negative or fractional power is a power, not an index
            if c == '^' && _numeric_exponent(arg) !== nothing
                r.i = save
                break
            end
            (sl, gr, _) = _parse_script(arg, length(slots))
            for (nm, wild) in sl
                push!(slots, _LTSlot(nm, wild, pos))
            end
            append!(groups, gr)
        elseif c == '('
            _bump!(r)
            for piece in split(_read_group_paren!(r), ',')
                nm = _tex_name(piece)
                isempty(nm) || push!(coords, nm)
            end
        else
            r.i = save
            break
        end
    end

    return _LTFactor(name, slots, coords, groups, nothing)
end

"""Read to the matching `)`, the opening parenthesis having been consumed."""
function _read_group_paren!(r::_TeXReader)
    depth = 1
    start = r.i
    while !_eof(r)
        c = _peek(r)
        if c == '('
            depth += 1
        elseif c == ')'
            depth -= 1
            depth == 0 && break
        end
        _bump!(r)
    end
    txt = r.s[start:prevind(r.s, r.i)]
    _eof(r) || _bump!(r)
    return txt
end

# ------------------------------------------------------------------ functions

"""
A function in the markup: `f` its name, `:^` (exponent `p`) or `:group`; `arg` its operand's plan.
"""
struct _LTFun
    f::Symbol
    arg::Vector{Tuple{Any,Vector{Any}}}
    p::Any
end

"""
An exponent that cannot be an index (negative, fraction, decimal), else `nothing`.
"""
function _numeric_exponent(s::AbstractString)
    t = replace(strip(s), " " => "")
    occursin(r"^-\d+$", t) && return parse(Int, t)
    m = match(r"^(-?)\\frac\{(\d+)\}\{(\d+)\}$", t)
    m !== nothing && return (m[1] == "-" ? -1 : 1) * parse(Int, m[2]) // parse(Int, m[3])
    occursin(r"^-?\d+\.\d+$", t) && return parse(Float64, t)
    return nothing
end

"""
An exponent after a bracket: a number, or a Julia expression.
"""
function _exponent(s::AbstractString)
    t = strip(s)
    v = tryparse(Int, replace(t, " " => ""))
    v === nothing || return v
    v = _numeric_exponent(t)
    v === nothing || return v
    # strip \mathtt, \mathrm, \mathit from names
    j = replace(replace(t, r"\\math(?:tt|rm|it)\{([^{}]*)\}" => s"\1"), "\\_" => "_")
    j = replace(j, r"\\frac\{(\d+)\}\{(\d+)\}" => s"((\1)//(\2))")      # numeric fractions as exact rationals
    j = replace(j, r"\\frac\{([^{}]*)\}\{([^{}]*)\}" => s"((\1)/(\2))")
    j = replace(j, "\\cdot" => "*", "{" => "(", "}" => ")")
    ex = try
        Meta.parse(j)
    catch
        nothing
    end
    _exponent_ok(ex) || error("LT: cannot read the exponent `$s`")
    return ex
end
_exponent_ok(ex) = ex isa Union{Number,Symbol} ||
    (ex isa Expr && ex.head === :call && ex.args[1] in (:+, :-, :*, :/, :^, ://) && all(_exponent_ok, ex.args[2:end]))

"""Read an exponent `^...` if there is one (only a numeric one with `numeric_only`), else return `nothing` with the reader unmoved."""
function _read_exponent!(r::_TeXReader, numeric_only::Bool)
    save = r.i
    _skipspace!(r)
    if _eof(r) || _peek(r) != '^'
        r.i = save
        return nothing
    end
    _bump!(r)
    arg = _read_argument!(r)
    v = numeric_only ? _numeric_exponent(arg) : _exponent(arg)
    v === nothing && (r.i = save)
    return v
end

"""Read the text up to the `\\right` closing an opened `\\left`, both followed by the delimiter `close`."""
function _read_until_right!(r::_TeXReader, close::Char)
    depth = 1
    start = r.i
    while !_eof(r)
        if _peek(r) == '\\'
            j = r.i
            _bump!(r)
            cmd = _read_command!(r)
            if cmd == "left" && _peek(r) == close
                depth += 1
            elseif cmd == "right" && _peek(r) == close
                depth -= 1
                if depth == 0
                    txt = r.s[start:prevind(r.s, j)]
                    _bump!(r)
                    return txt
                end
            end
            continue
        end
        _bump!(r)
    end
    error("LT: a \\left$close is not closed")
end

"""Read the bracketed operand after a function's name: `\\left(...\\right)`, `(...)` or `{...}`."""
function _read_fn_argument!(r::_TeXReader, cmd)
    _skipspace!(r)
    if _peek(r) == '\\'
        save = r.i
        _bump!(r)
        if _read_command!(r) == "left"
            _skipspace!(r)
            if _peek(r) == '('
                _bump!(r)
                return _read_group_paren!(r)
            end
        end
        r.i = save
    elseif _peek(r) == '('
        _bump!(r)
        return _read_group_paren!(r)
    elseif _peek(r) == '{'
        _bump!(r)
        return _read_group!(r)
    end
    error("LT: \\$cmd needs its operand in brackets")
end

"""Read a bracketed group, the opening bracket having been consumed, as one factor with any power after it."""
function _lt_group!(r::_TeXReader)
    inner = _read_group_paren!(r)
    p = _read_exponent!(r, false)
    return _LTFun(p === nothing ? :group : :^, _lt_plan(inner), p)
end

"""
A function application (`\\sin(...)`, `\\sqrt{...}`, a group, ...) with its power, or `nothing`.
"""
function _parse_function!(r::_TeXReader)
    save = r.i
    _skipspace!(r)
    _eof(r) && return nothing
    if _peek(r) == '('
        _bump!(r)
        return _lt_group!(r)
    end
    _peek(r) == '\\' || return nothing
    _bump!(r)
    cmd = _read_command!(r)
    fn = if cmd == "left"
        _skipspace!(r)
        if _peek(r) == '|'
            _bump!(r)
            _LTFun(:abs, _lt_plan(_read_until_right!(r, '|')), nothing)
        elseif _peek(r) == '('
            _bump!(r)
            return _lt_group!(r)
        else
            r.i = save
            return nothing
        end
    elseif cmd == "sqrt"
        _skipspace!(r)
        root = :sqrt
        if _peek(r) == '['
            k = strip(chop(_read_argument!(r); head=1, tail=1))
            k == "3" || error("LT: only a square or cube root is read, not \\sqrt[$k]")
            root = :cbrt
        end
        _LTFun(root, _lt_plan(_read_argument!(r)), nothing)
    elseif cmd == "operatorname" || haskey(_FN_FROM_TEX, cmd)
        f = cmd == "operatorname" ? Symbol(strip(_read_argument!(r))) : _FN_FROM_TEX[cmd]
        if f === :log
            s = r.i
            _skipspace!(r)
            if _peek(r) == '_'
                _bump!(r)
                b = strip(_read_argument!(r))
                f = b == "10" ? :log10 : b == "2" ? :log2 : error("LT: \\log_{$b} is not a function Alakazam reads")
            else
                r.i = s
            end
        end
        haskey(_FN_BY_NAME, f) || error("LT: `$f` is not a function Alakazam can differentiate")
        _LTFun(f, _lt_plan(_read_fn_argument!(r, cmd)), nothing)
    else
        r.i = save
        return nothing
    end
    p = _read_exponent!(r, false)               # a power of the whole application
    return p === nothing ? fn : _LTFun(:^, Tuple{Any,Vector{Any}}[(1, Any[fn])], p)
end

"""An exponent as a value, its symbols as Symbolics variables of the same names."""
_lt_exponent_value(p::Number) = p
_lt_exponent_value(p::Symbol) = Symbolics.variable(p)
_lt_exponent_value(p::Expr) = getfield(Base, p.args[1])(map(_lt_exponent_value, p.args[2:end])...)

"""An exponent as code for the macro: a symbol is the caller's variable of that name if defined, else a Symbolics variable."""
_lt_exponent_expr(p::Number) = p
_lt_exponent_expr(p::Symbol) = :($(esc(:(@isdefined $p))) ? $(esc(p)) : $(Symbolics.variable)($(QuoteNode(p))))
_lt_exponent_expr(p::Expr) = Expr(:call, getfield(Base, p.args[1]), map(_lt_exponent_expr, p.args[2:end])...)

"""A coefficient, if one stands here: an integer, a decimal or `\\frac{n}{d}`, each perhaps
imaginary as `to_latex` writes it (`3i`, `\\frac{2i}{3}`), or the imaginary unit `i` alone"""
function _parse_coefficient!(r::_TeXReader)
    _skipspace!(r)
    _eof(r) && return nothing
    if _peek(r) == '\\'
        save = r.i
        _bump!(r)
        cmd = _read_command!(r)
        if cmd == "frac"
            num = _read_argument!(r)
            den = _read_argument!(r)
            m = match(r"^\s*(\d*)\s*(i?)\s*$", num)
            d = tryparse(Int, strip(den))
            (m === nothing || isempty(m[1] * m[2]) || d === nothing) &&
                error("LT: only a numeric fraction is read as a coefficient, got " *
                      "a numerator `$num` and denominator `$den`.")
            n = isempty(m[1]) ? 1 : parse(Int, m[1])
            return isempty(m[2]) ? n // d : n * im // d
        end
        r.i = save
        return nothing
    end
    if isdigit(_peek(r))
        start = r.i
        while !_eof(r) && (isdigit(_peek(r)) || _peek(r) == '.')
            _bump!(r)
        end
        txt = r.s[start:prevind(r.s, r.i)]
        after = r.i
        _skipspace!(r)
        if !_eof(r) && (_peek(r) == '^' || _peek(r) == '_')
            r.i = start          # a digit carrying a script is a tensor name, not a coefficient
            return nothing
        end
        v = tryparse(Int, txt)
        v === nothing && (v = parse(Float64, txt))
        r.i = after
        return _imaginary_unit!(r) ? v * im : v
    end
    return _imaginary_unit!(r) ? im : nothing
end

"""Whether the imaginary unit `i` stands here, reading it if so: an `i` carrying no slot, brace or
coordinates, which a tensor named i would. So a scalar named i reads as the imaginary unit"""
function _imaginary_unit!(r::_TeXReader)
    (_eof(r) || _peek(r) != 'i') && return false
    save = r.i
    _bump!(r)
    after = r.i
    _skipspace!(r)
    if _eof(r) || !(_peek(r) in ('^', '_', '{', '('))
        r.i = after
        return true
    end
    r.i = save
    return false
end

"""
    _lt_plan(expr) -> Vector{Tuple{Any,Vector{Any}}}

The whole string as a list of terms, each a coefficient together with the factors multiplied.
"""
function _lt_plan(expr::AbstractString)
    r = _TeXReader(expr)
    out = Tuple{Any,Vector{Any}}[]
    sgn = 1
    coeff = nothing
    factors = Any[]

    function flush!()
        (isempty(factors) && coeff === nothing) ||
            push!(out, (sgn * (coeff === nothing ? 1 : coeff), copy(factors)))
        empty!(factors)
        coeff = nothing
        sgn = 1
    end

    while true
        _skipspace!(r)
        _eof(r) && break
        c = _peek(r)
        if c == '+'
            _bump!(r); flush!(); continue
        elseif c == '-'
            _bump!(r); flush!(); sgn = -1; continue
        elseif c == '$' || c == '&' || c == ')'
            _bump!(r); continue
        end
        if isempty(factors) && coeff === nothing
            v = _parse_coefficient!(r)
            if v !== nothing
                coeff = v
                continue
            end
        end
        fn = _parse_function!(r)
        if fn !== nothing
            # a bracket after a bare name: an operator's operand (to_latex), else a product
            prev = isempty(factors) ? nothing : factors[end]
            if fn.f === :group && prev isa _LTFactor && prev.operand === nothing && isempty(prev.coords) &&
               isempty(prev.groups)
                factors[end] = _LTFactor(prev.name, prev.slots, prev.coords, prev.groups, fn.arg)
            else
                push!(factors, fn)
            end
            continue
        end
        if _peek(r) == '('
            # a stray paren is decoration: a coordinate list is taken by its factor
            _bump!(r); continue
        end
        f = _parse_factor!(r)
        if f === nothing
            _eof(r) && break        # trailing decoration, nothing left to read
            error("LT: cannot read `" * r.s[r.i:end] * "` in \"" * expr * "\".")
        end
        p = _read_exponent!(r, true)                # a numeric power of the tensor, not an index
        push!(factors, p === nothing ? f : _LTFun(:^, Tuple{Any,Vector{Any}}[(1, Any[f])], p))
    end
    flush!()
    return out
end

#------------------------------------------------------------------ resolution

"""
    _lt_slot(scoped, name, wild, pos) -> Pair

One parsed slot as the pair a tensor constructor expects. A wildcard is always a
`DummyPatternIndex` (of `a`'s set for `??a`). Otherwise the caller's own binding wins, then any
index of that name already registered in a set, and failing both the slot is a label
"""
function _lt_slot(scoped, name::String, wild::Integer, pos::IndexPosition)
    wild == 1 && return Pair{IndexTypes,IndexPosition}(DummyPatternIndex(name), pos)
    idx = scoped isa IndexSuperType ? scoped : _find_registered_index(name)
    if wild == 2
        idx isa IndexSuperType && !isempty(idx.index_set.name) ||
            throw(ArgumentError("LT: `??$name` is any index of the set of the index `$name`, and no index `$name` is " *
                                "in scope or registered in a set"))
        return Pair{IndexTypes,IndexPosition}(_set_wildcard(idx), pos)
    end
    idx === nothing && return Pair{String,IndexPosition}(name, pos)
    return Pair{IndexTypes,IndexPosition}(idx, pos)
end

"""
The index of this name in any registered set, or `nothing`. This is what lets a printed expression
be read back without the indices being in scope under the same variable names.
Throws if the name is registered in more than one set.
"""
function _find_registered_index(name::AbstractString)
    found, sets = nothing, String[]
    for setname in sort!(collect(keys(SET_REGISTRY)))
        idx = _named_index(SET_REGISTRY[setname], String(name))
        idx === nothing && continue
        found === nothing && (found = idx)
        push!(sets, setname)
    end
    length(sets) > 1 && throw(ArgumentError("the index name `$name` is registered in more than one index " *
        "set ($(join(sets, ", "))), so which one is meant cannot be read from the name: bind the index you " *
        "mean to a variable named `$name` in scope"))
    return found
end

"""A coordinate named in a function-of list, from the caller's scope or the registry."""
function _lt_coord(scoped, name::String)
    scoped isa Coordinate && return scoped
    haskey(COORD_REGISTRY, name) && return COORD_REGISTRY[name]
    error("LT: no Coordinate named `" * name * "`. A parenthesised list after a tensor gives " *
          "the coordinates it depends on, so each entry must already be a declared Coordinate.")
end

"""A symmetry group as the tableau standing for it: a row when symmetric, a column when not."""
_lt_tableau(sym::Bool, acc::Vector{Int}) =
    sym ? YoungTableau([length(acc)], acc) : YoungTableau(fill(1, length(acc)), acc)

_lt_tableaux(f::_LTFactor) = [_lt_tableau(sym, acc) for (sym, acc) in f.groups]

_lt_build(f::_LTFactor) = _lt_tensor(f.name, Any[_lt_slot(nothing, s.name, s.wild, s.pos) for s in f.slots],
                                      _lt_tableaux(f), Coordinate[_lt_coord(nothing, c) for c in f.coords],
                                      f.operand === nothing ? nothing : _lt_assemble(f.operand, _lt_build))

# each slot's set for a registry lookup, nothing for ?a (fits any)
_slot_sets(ps) = Union{IndexSet,Nothing}[(i isa DummyPatternIndex && isempty(i.index_set.name)) ? nothing : i.index_set
                                         for (i, _) in ps]

# before the registry: δ^a_b Kronecker, the metric's name at one level its metric, ϵ on d slots
function _delta_or_metric(nm::AbstractString, ps::Vector{IndexPair})
    isempty(ps) && return nothing
    S = ps[1][1].index_set
    (isempty(S.name) || any(p -> p[1].index_set !== S, ps)) && return nothing
    nm == "ϵ" && return S.range isa Int && length(ps) == S.range && all(p -> p[2] == ps[1][2], ps) ?
                        EpsilonTensor(ps) : nothing
    length(ps) == 2 || return nothing
    ps[1][2] != ps[2][2] && return nm == "δ" ? KroneckerDelta(ps) : nothing
    (S.metric_type !== nothing && S.metric_type <: SymMetricSuperType && nm == _sym_metric_name(S, metric_function(S))) ||
        return nothing
    return generate_metric(ps[1], ps[2])
end

"""
A tensor from markup: the registered object that fits, on the coordinates written if any, else
plain; with `X`, an operator on `X`.
"""
function _lt_tensor(name::String, slots::Vector{Any}, tabs, coords::Vector{Coordinate}, X=nothing)
    isop = name == "∂"
    if isempty(tabs) && all(s -> s isa Pair{<:IndexSuperType}, slots)
        ps = IndexPair[s for s in slots]
        sets = _slot_sets(ps)
        if X === nothing
            # first: a plain δ registered before must not stand for it
            isempty(coords) && (δ = _delta_or_metric(name, ps)) !== nothing && return δ
            obj = _registered_object(name; sets=sets, slots=ps, strict=false)
            if obj !== nothing && !(obj isa OperatorSuperType)
                t = set_indices!(copy(obj), ps)
                (isempty(coords) || issetequal(function_of(obj), coords)) && return t
                if !_keeps_levels(obj)
                    d = data(t)
                    t.data = TensorData(d.name, coords, d.weights, d.tableaux, d.labels, d.numberfield)
                    return _register_read!(t)
                end
            end
            isop |= obj isa OperatorSuperType
        elseif isempty(coords)
            op = _registered_object(name; sets=sets, kind=OperatorSuperType, strict=false)
            op === nothing || return set_op_indices!(copy(op), ps)(X)
            name == "∂" && !isempty(ps) && return _lt_partial(ps, X)
        end
    end
    X === nothing || return _lt_tensor(name, slots, tabs, coords) * X
    t = Tensor(build_tensor(name, slots..., tabs, coords...)...)
    return isop ? t : _register_read!(t)                  #an operator's name is entered as no tensor
end

# is t a derivative's name and indices, written without a bracket?
_lt_acts(t) = t isa Tensor && !isempty(indices(t)) && isempty(tableaux(t)) && isempty(function_of(t)) && isempty(labels(t)) &&
              (name(t) == "∂" || _registered_object(name(t); sets=_slot_sets(indices(t)), slots=indices(t),
                                                    strict=false) isa DerivativeSuperType)

"""
The factors multiplied as written; a derivative without a bracket acts on the factor after it.
"""
function _lt_product(fs)
    out = Any[last(fs)]
    for k in length(fs)-1:-1:1
        t = fs[k]
        _lt_acts(t) ? (out[1] = _lt_tensor(name(t), Any[indices(t)...], YoungTableau[], Coordinate[], out[1])) : pushfirst!(out, t)
    end
    return foldl(*, out)
end

"""
`\\partial` on `X`, no operator registered: one ∂ per slot, along `X`'s coordinate of that set.
"""
function _lt_partial(ps::Vector{IndexPair}, X)
    cs = function_of(X)
    for p in Iterators.reverse(ps)
        q = IndexPair[p]
        op = _registered_object("∂"; sets=_slot_sets(q), kind=OperatorSuperType, strict=false)
        if op !== nothing
            X = set_op_indices!(copy(op), q)(X)
            continue
        end
        S = p[1].index_set
        along = isempty(S.name) ? Coordinate[] : Coordinate[c for c in cs if any(s -> s === S, c.index_set)]
        isempty(along) && !isempty(S.name) && length(cs) == 1 && (along = Coordinate[cs[1]])
        length(along) == 1 ||
            throw(ArgumentError("LT: \\partial with the index $(p[1].name) on $X: no ∂ is made on the set of " *
                                "$(p[1].name), and which coordinate it is along cannot be read from what it acts on, " *
                                "which depends on $(isempty(cs) ? "none" : join((c.name for c in cs), ", ")). Make the ∂ " *
                                "first, as PartialDerivative(\"∂\", x, $(p[1].name) => lower)"))
        X = PartialDerivative("∂", X, along[1], p)
    end
    return X
end

"""Combine the parsed terms into one object: a bare tensor when the markup holds a single factor
with unit coefficient, so that the simple case behaves as `T"..."` does, and a sum otherwise."""
function _lt_assemble(plan, build)
    isempty(plan) && return zero()
    if length(plan) == 1
        (c, fs) = plan[1]
        isempty(fs) && return TensorExpression(c)
        c == 1 && length(fs) == 1 && return _lt_one(fs[1], build)
        p = _lt_product([_lt_one(f, build) for f in fs])
        return c == 1 ? _lt_term(p) : c * TensorExpression(p)
    end
    total = nothing
    for (c, fs) in plan
        piece = isempty(fs) ? TensorExpression(c) : c * TensorExpression(_lt_product([_lt_one(f, build) for f in fs]))
        total = total === nothing ? piece : total + piece
    end
    return total
end

"""One factor of a plan: a tensor built by `build`, or a function applied to its assembled operand."""
_lt_one(f::_LTFactor, build) = build(f)
function _lt_one(f::_LTFun, build)
    X = _lt_assemble(f.arg, build)
    f.f === :group && return X
    return f.f === :^ ? X^_lt_exponent_value(f.p) : _FN_BY_NAME[f.f](X)
end

"""The counterpart of [`_lt_assemble`](@ref) for the macro, combining expressions not values."""
function _lt_assemble_expr(plan, build)
    isempty(plan) && return :($(zero)())
    if length(plan) == 1
        (c, fs) = plan[1]
        isempty(fs) && return :($(TensorExpression)($c))
        c == 1 && length(fs) == 1 && return _lt_one_expr(fs[1], build)
        p = :($(_lt_product)(($((_lt_one_expr(f, build) for f in fs)...),)))
        return c == 1 ? :($(_lt_term)($p)) : :($c * $(TensorExpression)($p))
    end
    total = nothing
    for (c, fs) in plan
        piece = isempty(fs) ? :($(TensorExpression)($c)) :
                :($c * $(TensorExpression)($(_lt_product)(($((_lt_one_expr(f, build) for f in fs)...),))))
        total = total === nothing ? piece : :($total + $piece)
    end
    return total
end

_lt_one_expr(f::_LTFactor, build) = build(f)
function _lt_one_expr(f::_LTFun, build)
    X = _lt_assemble_expr(f.arg, build)
    f.f === :group && return X
    return f.f === :^ ? :($(Base.:^)($X, $(_lt_exponent_expr(f.p)))) : :($(_FN_BY_NAME[f.f])($X))
end

"""A product as a term, unless it is an expression or one derivative."""
_lt_term(p) = p isa Union{TensorExpression,TensorSuperType} ? p : TensorTerm(p)

"""
    parse_latex(s) -> tensor

Read TeX markup held in a `String` at run time, as [`@LT_str`](@ref) does at parse time. Names
resolve against the registered index sets and coordinates only, there being no caller scope to
consult, which is what is wanted when reading back something [`to_latex`](@ref) wrote.
Tensor names resolve against the [`registered`](@ref) objects, as in `LT"..."`.
"""
parse_latex(s::AbstractString) = _lt_assemble(_lt_plan(String(s)), _lt_build)

"""
    LT"..."

Read genuine TeX markup as a tensor, inverting [`to_latex`](@ref).

What we print round-trips, so an expression can be copied out of a document and pasted back:

    LT"A { }_{\\mu}{ }^{\\nu}"        LT"\\partial{ }_{m}\\left(\\varphi (Y)\\right)"

and so does what one would ordinarily type, where the `{ }` are absent and one script may carry
several indices:

    LT"F_{\\mu\\nu}"        LT"A^\\mu B_\\mu"        LT"\\bar\\psi_{\\dot\\alpha}"

Accents become the combining mark Alakazam stores, so that `\\dot{\\alpha}`, `\\dot\\alpha` and the
bare decorated character all name one index. A slot is an index if the caller has a variable of
that name, or if an index of that name is registered in some set; failing both it is a label, which
is the rule `T"..."` follows. `\\mathscr{D}` is 𝒟 and `{vW}` one name; `?a` is a wildcard of any
set, `??a` of `a`'s set; a parenthesised list gives the coordinates a tensor depends on (with none,
those it was declared with), and terms may be added or subtracted with a numeric coefficient, perhaps imaginary (`3i`, `\\frac{2i}{3}`).

A bracket after a name is the operand of the operator [`registered`](@ref) under it, as `to_latex`
writes one (the ∂ above); a product where none fits. Without a bracket, `\\partial` or a registered
derivative acts on the next factor alone: `\\partial_\\mu A_\\nu B` is ∂(A) B.

Symmetry is written as it is in the literature. Round brackets make the enclosed slots symmetric
and square brackets antisymmetric, and a pair of bars holds slots out of the group:

    LT"A_{(ab)}"      LT"F_{[\\mu\\nu]}"      LT"R_{a[bc|d|e]}"

These build the same tableaux the tensor strings do, and the braces around them are optional. Note
that `to_latex` does not write the brackets, so symmetry is the one thing that does not survive a
round trip through the printed form; it has to be read from markup that states it, or from the
[`registered`](@ref) object of that name that fits. `\\delta^a_b`, the metric's name at one level
and `\\epsilon` on all d slots are first read as δ, the metric and ϵ.
Antisymmetrisation spread across two factors, as in `\\partial_{[a}A_{b]}`, is not a symmetry of
either tensor and is refused rather than misread.

Only a numeric coefficient is read as one. A named factor is always a tensor, because in the
printed form a symbolic coefficient and a tensor carrying no indices are the same markup: both
`c * A_mu` and `Tensor("c") * A_mu` print as `c A { }_{\\mu}`, differing by a space. So

    parse_latex(to_latex(c * A)) == Tensor("c") * A

and `\\frac{q}{2}` is refused; `i` with no slot is the imaginary unit.

Use [`parse_latex`](@ref) for markup that is only known at run time.
"""
macro LT_str(expr::String)
    plan = _lt_plan(expr)
    function build(f)
        slots = map(f.slots) do s
            sym = s.wild == 1 ? nothing : _identifier_spelling(s.name)
            scoped = sym === nothing ? :(nothing) :
                     :($(esc(:(@isdefined $sym))) ? $(esc(sym)) : nothing)
            :($(_lt_slot)($scoped, $(s.name), $(s.wild), $(s.pos)))
        end
        coords = map(f.coords) do c
            sym = _identifier_spelling(c)
            scoped = sym === nothing ? :(nothing) :
                     :($(esc(:(@isdefined $sym))) ? $(esc(sym)) : nothing)
            :($(_lt_coord)($scoped, $c))
        end
        tabs = _lt_tableaux(f)
        X = f.operand === nothing ? nothing : _lt_assemble_expr(f.operand, build)
        :($(_lt_tensor)($(f.name), Any[$(slots...)], $tabs, $(Coordinate)[$(coords...)], $X))
    end
    return _lt_assemble_expr(plan, build)
end
