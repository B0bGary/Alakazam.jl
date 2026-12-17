##############################################################################################
# Default identities, registered into a session by load_defaults!.
# @commutator/@anticommutator write into the global commutators table, which is emptied by clear_global!
# @mrule defines methods on reduce_matrix/reduce_trace, which clear_global! cannot reach.
##############################################################################################
"""
    load_gamma_defaults!()

Register the parts of the gamma algebra that hold in every dimension and for every index set.
These are just patterns, so the indexset is a holder
"""
function load_gamma_defaults!()
    st = IndexSet("_alakazam_clifford", 4, upper, Metric)
    a, b = Index("_γa", "_γb", st)
    ga = Gamma(a => upper)
    gb = Gamma(b => upper)
    @anticommutator {ga, gb} = 2 * Metric([a => upper, b => upper])
    c5 = @anticommutator {Gamma5(), ga} = zero()
    _DEFAULT_DOMAINS[c5] = S -> S.range isa Int && iseven(S.range)       # γ5 anticommutes with the gammas only in an even dimension
    delete!(SET_REGISTRY, st.name) # the temp indexset not needed after pattern is made
    return nothing
end

"""
    load_pauli_defaults!()

Register {σ^i, σ^j} = 2η^{ij} on any index set of at most three dimensions.
"""
function load_pauli_defaults!()
    st = IndexSet("_alakazam_pauli", 3, upper, Metric)
    a, b = Index("_σa", "_σb", st)
    cσ = @anticommutator {Pauli(a => upper), Pauli(b => upper)} = 2 * Metric([a => upper, b => upper])
    _DEFAULT_DOMAINS[cσ] = S -> S.range isa Int && S.range <= 3          # at most three 2×2 matrices mutually anticommute
    delete!(SET_REGISTRY, st.name) # the temp indexset not needed after pattern is made
    return nothing
end

"""
Load default package commutators and other properties to restore to a clean session
"""
function load_defaults!()
   empty!(_DEFAULT_DOMAINS)
   load_gamma_defaults!()
   load_pauli_defaults!()
    return nothing
end


##############################################################################################
# Identities
##############################################################################################


############################################
# Gamma-matrix traces.
"""
    spinor_dimension(st) -> Int

The number of components a Dirac spinor has over the spacetime `st`, namely `2^⌊d/2⌋`
"""
spinor_dimension(st::IndexSet) = st.range isa Int ? 2^(st.range ÷ 2) : throw(ArgumentError(
    "a spinor over $(st.name), of symbolic dimension $(st.range), has no number of components: declare " *
    "IndexSet(\"spinor_$(st.name)\", N) to give it N, and tr(𝟙) = N"))

"""
    spinor_indexset(st) -> IndexSet

A helper indexset. The spinor space belonging to the spacetime `st`: a real index set whose `range` is the number of
components a Dirac spinor carries there. Built once per spacetime and reused, so that identities raised over the 
same spacetime compare equal while those over genuinely different spaces stay apart.
"""
function spinor_indexset(st::IndexSet)
    name = "spinor_" * st.name
    haskey(SET_REGISTRY, name) && return SET_REGISTRY[name]
    return IndexSet(name, spinor_dimension(st), upper)
end

"""The size of the space a gamma matrix acts on, read from the spacetime it is built over."""
_spinor_dimension(g::MatrixSuperType) = spinor_indexset(indices(g)[1][1].index_set).range

const MAX_GAMMA_TRACE = 8

"""
The metric pairing two gamma indices. `η` wants both at the same level, so one raised against one
lowered is a Kronecker delta instead.
"""
_gamma_pair(i1, p1, i2, p2) =
    p1 == p2 ? Metric([i1 => p1, i2 => p2]) : KroneckerDelta([i1 => p1, i2 => p2])

"""
Recursive helper for `tr(γ^{μ1}⋯γ^{μn})` in a space of spinor dimension `dim`.
"""
function _gamma_trace(gs::Vector{TensorSuperType}, dim)
    n = length(gs)
    isodd(n) && return zero()
    n == 0 && return TensorExpression(dim)
    out = CoeffPair[]
    (i1, p1) = indices(gs[1])[1]
    for k in 2:n
        (ik, pk) = indices(gs[k])[1]
        rest = TensorSuperType[gs[j] for j in 2:n if j != k]
        append!(out, summands(TensorExpression((iseven(k) ? 1 : -1) * _gamma_pair(i1, p1, ik, pk) * _gamma_trace(rest, dim))))
    end
    return TensorExpression(out)
end

"""
Trace of gammas with one index each; odd products vanish except in odd d with ≥ d gammas.
"""
function _reduce_gamma_trace(gs::Vector{TensorSuperType}, ::TensorTerm)
    all(length(indices(g)) == 1 for g in gs) || return (false, zero())
    d = indices(gs[1])[1][1].index_set.range
    isodd(length(gs)) && return (d isa Int && (iseven(d) || length(gs) < d), zero())     #left in a symbolic dimension
    return (true, _gamma_trace(gs, _spinor_dimension(gs[1])))
end

for _n in 1:MAX_GAMMA_TRACE
    _args = [:($(Symbol(:g, i))::GammaSuperType) for i in 1:_n]
    _names = [Symbol(:g, i) for i in 1:_n]
    @eval reduce_trace($(_args...), tterm::TensorTerm) =
        _reduce_gamma_trace(TensorSuperType[$(_names...)], tterm)
end

"""
`tr(𝟙)` is the range of the space the identity was built on. An `IdMatrix` carrying no
space has no size to report, so the trace is not reduced.
"""
function reduce_trace(m::IdMatrix, ::TensorTerm)
    m.index_set === nothing && return (false, zero())
    return (true, TensorExpression(m.index_set.range))
end

# γ5 alone: zero in even d, left otherwise
function reduce_trace(g::Gamma5SuperType, ::TensorTerm)
    st = g isa Gamma5 ? g.index_set : nothing
    return (st !== nothing && st.range isa Int && iseven(st.range), zero())
end
# tr(γ5γγ): zero only in even d > 2
function reduce_trace(::Gamma5SuperType, g::GammaSuperType, ::GammaSuperType, ::TensorTerm)
    d = indices(g)[1][1].index_set.range
    return (d isa Int && iseven(d) && d > 2, zero())
end

