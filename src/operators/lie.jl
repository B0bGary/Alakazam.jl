copy(O::LieBracketSuperType) = typeof(O)(symcopy(O.A),O.grading,symcopy(O.data))
copy_owned(O::LieBracketSuperType) = typeof(O)(copy_owned(O.A), O.grading, copy_owned(O.data))
# grading tells [A,B] from {A,B}; name from the first argument
_extra_identity(L::LieBracketSuperType) = L.grading
# the grading of a bracket is the grading of its first argument
op_grading(L::LieBracketSuperType) = isZeroTens(L.A) ? 0 : grading(L.A)

# a bracket's indices are its first argument's, so both are renamed together
function set_op_indices!(L::LieBracketSuperType, inds::Vector{<:Pair{<:IndexSuperType,IndexPosition}})
    old = op_indices(L)
    if old != inds && length(old) == length(inds)
        A = copy_owned(L.A)                      # copy first, A may be shared
        set_indices_deep!(A, Dict(zip(old, inds)))
        L.A = A
    end
    data(L).operator_indices = inds
    return L
end
# also renames the first argument, its own dummies included
function set_indices_deep!(L::LieBracketSuperType, rep_guide::Dict{<:Pair{<:IndexSuperType,IndexPosition},<:Pair{<:IndexSuperType,IndexPosition}})
    A = copy_owned(L.A)                        # copy first, A may be shared
    set_indices_deep!(A, rep_guide)
    L.A = A
    data(L).operator_indices = IndexPair[get(rep_guide, k, k) for k in op_indices(L)]
    set_indices_deep!(operand(L), rep_guide)
    update_indices!(L)
    return L
end

"""
Lie Bracket Operator. Obeys derivation rule thanks to subtyping LeibnizOperatorSuperType. 
Antisymmetry is encoded in LieBracketSuperType.
For [A,B], B is the operand, allowing for graded Leibniz naturally.
    """
mutable struct Lie <: LieBracketSuperType
    A::TensorExpression
    grading::Int
    data::OperatorData
    function Lie(A::Tensorial, B::Tensorial, grading::Int=0)
        @assert grading in (0, 1) "grading must be 0 (bosonic) or 1 (fermionic)"
        return new(TensorExpression(A), grading, _bracket_data(A, B))
    end
    function Lie(v::Vector, grading::Int)
        @assert length(v) == 2 "Lie vector form requires exactly two elements; nest vectors for deeper brackets"
        left = v[1] isa Tensorial ? v[1] : error("Lie: left element must be Tensorial or nested bracket, got $(typeof(v[1]))")
        right = v[2] isa Tensorial ? v[2] : error("Lie: right element must be Tensorial or nested bracket, got $(typeof(v[2]))")
        return Lie(left, right, grading)
    end
    function Lie(T::TensorExpression, grade::Int, data::OperatorData)
        return new(T, grade, data)
    end
end

"""
Bracket data from the first argument: a tensor's own, else its free indices and coordinates.
"""
function _bracket_data(A::Tensorial, B::Tensorial)
    nm = "Lie" * sprint(print, A)
    t = isTensor(A)
    (t isa TensorSuperType && !(t isa OperatorSuperType)) &&
        return OperatorData(nm, TensorExpression(B), data(t), indices(t))
    return OperatorData(nm, TensorExpression(B), function_of(A), free_indices_ordered(A))
end

""" ── @Lie macro ────────────────────────────────────────────────────────────────
Recursively rewrites nested [] / {} into Lie(A, B, grading) calls,
with grading determined per-node from bracket type:   @Lie [A, {B, {C, D}}]
→ Lie(A, Lie(B, Lie(C, D, 1), 1), 0)
"""
macro Lie(expr)
    return esc(_expand_lie(expr))
end

# ── recursive macro helper ────────────────────────────────────────────────────
#
#   Each call handles one bracket node.
#   Returns a Julia Expr that constructs the appropriate Lie or passes through
#   a bare symbol.
#
function _expand_lie(expr)
    # ── bracket node: [] or {} ────────────────────────────────────────────────
    if expr isa Expr && expr.head in (:vect, :braces, :bracescat)
        grading = expr.head === :vect ? :0 : :1

        args = expr.args
        @assert length(args) == 2 """
            @Lie: each bracket must have exactly two elements; nest brackets for deeper structure.
            Got $(length(args)) elements in: $expr
            """

        left = _expand_lie(args[1])   # recurse: may itself be a bracket node
        right = _expand_lie(args[2])   # recurse: may itself be a bracket node

        return :(Lie($left, $right, $grading))

        # ── leaf: bare symbol or pre-built Tensorial expression ──────────────────
    elseif expr isa Symbol || expr isa Expr
        return expr   # passed through as-is; runtime will check <: Tensorial

    else
        error("@Lie: unexpected expression type $(typeof(expr)): $expr")
    end
end

function Base.show(@nospecialize(io::IO), T::LieBracketSuperType)
    T.grading==0 ? print(io, "[") : print(io, "{")
    print(io, T.A)
    print(io, ",")
    print(io, operand(T))
    T.grading==0 ? print(io, "]") : print(io, "}")
end


function to_latex(T::LieBracketSuperType)
    out=""
    T.grading==0 ? out*="\\left[" : out*="\\left\\{"
    out*=to_latex(T.A)
    out*=","
    out*=to_latex(operand(T))
    T.grading==0 ? out*="\\right]" : out*="\\right\\}"
    return out
end

"""Gets the first argument of a Lie bracket."""
function Base.first(bracket::LieBracketSuperType)
    return bracket.A
end
function second(bracket::LieBracketSuperType)
    return operand(bracket)
end

function set_first!(bracket::LieBracketSuperType, Anew::Tensorial)
    # rebuild the bracket data from the new first argument
    bracket.A = TensorExpression(Anew)
    bracket.data = _bracket_data(Anew, operand(bracket))
    return bracket
end
function set_second!(bracket::LieBracketSuperType, Anew::Tensorial)
    set_operand!(bracket, Anew)
    return bracket
end
#### add copy no bang version.


function swap(exp::TensorExpression)
    out = CoeffPair[]
    for summand in summands(exp)
        append!(out, summands(TensorExpression(summand[1]*swap(summand[2]))))
    end
    return TensorExpression(out)
end
function swap(tt::TensorTerm)
    out=1
    for term in terms(tt)
        out*=swap(term)
    end
    return out
end
swap(t::Tensorial) = t


"""Applies (anti)symmetric of the Lie bracket."""
function swap(bracket::LieBracketSuperType)
    A1=first(bracket)
    B1=second(bracket)
    b=copy(bracket)
    set_second!(b, A1)
    set_first!(b, B1)
    return (-1)^(b.grading+1)*b #[,] vs {,}
end

# function expand_commutator(bracket::LieBracketSuperType)
#     return bracket.A*operand(bracket)-(-1)^(bracket.grading)*operand(bracket)*bracket.A
# end
function expand_commutators(TEX::TensorExpression)
    _expand_commutators(product_rule(TEX))
end

# context: the term's other factors, renamed around
function _expand_commutators(TEX::TensorExpression, context=())
    parts = CoeffPair[]
    for (c, tt) in summands(TEX)
        ts = terms(tt)
        nterm = c
        for (k, term) in enumerate(ts)
            nterm *= term isa LieBracketSuperType ? _expand_commutators(term, (context..., ts[1:k-1]..., ts[k+1:end]...)) : term
        end
        append!(parts, summands(TensorExpression(nterm)))
    end
    return TensorExpression(parts)
end

function _expand_commutators(bracket::LieBracketSuperType, context=())
    A = bracket.A
    B = operand(bracket)
    # ── check for a known commutation relation ────────────────────────────────
    if isTensor(A) isa MatrixSuperType && isTensor(B) isa MatrixSuperType
        grading, result = get_commutator(isTensor(A), isTensor(B); context=context)
        # a relation only for its own bracket kind, else expand
        if grading == (bracket.grading == 0 ? 1 : -1) && result != zero()
            return result
        end
    end
    # ── no known relation: expand explicitly ──────────────────────────────────
    # each argument's dummies renamed apart from the other and the context
    A_expanded = _expand_commutators(A isa TensorExpression ? A : TensorExpression(A), (context..., B))
    taken = IndexTypes[]
    foreach(t -> collect_indices!(taken, t), (B, context...))
    A_expanded = rename_dummies_excluded(A_expanded, taken)
    B_expanded = _expand_commutators(B isa TensorExpression ? B : TensorExpression(B), (context..., A))
    taken = IndexTypes[]
    foreach(t -> collect_indices!(taken, t), (A_expanded, context...))
    B_expanded = rename_dummies_excluded(B_expanded, taken)
    return A_expanded * B_expanded - (-1)^(bracket.grading) * B_expanded * A_expanded
end
# passthrough for bare tensors
expand_commutators(T::Union{TensorSuperType,TensorTerm}) = expand_commutators(TensorExpression(T))



# compared by arguments, in either order
same_tensor_mod_syms(a::LieBracketSuperType, b::LieBracketSuperType) = signed_equals(a, b)

function signed_equals(a::LieBracketSuperType, b::LieBracketSuperType)#check to see if ops commute
    if a.grading!=b.grading
        return (false, 0)
    elseif first(a)==first(b) && second(a)==second(b)
        return (true, 1)
    elseif first(a)==second(b) && second(a)==first(b)
        return (true, (-1)^(a.grading+1))
    end
    return (false, 0)
end