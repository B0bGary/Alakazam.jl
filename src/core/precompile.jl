using InteractiveUtils: subtypes

function _concretes(T)
    out = Type[]
    for S in subtypes(T)
        isconcretetype(S) && push!(out, S)
        isabstracttype(S) && append!(out, _concretes(S))
    end
    unique(out)
end


module _PC
using Symbolics
using Alakazam
using Alakazam.Lightcone

macro test(ex)
    ;
    esc(ex);
end
macro test_throws(T, ex)
    ;
    esc(:(
        try
            $ex
        catch
        end
    ));
end
macro testset(args...)
    ;
    esc(args[end]);
end
macro test_nowarn(ex)
    ;
    esc(ex);
end
macro test_warn(msg, ex)
    ;
    esc(ex);
end
macro test_logs(args...)
    esc(:(Base.CoreLogging.with_logger(() -> $(args[end]), Base.CoreLogging.NullLogger())))
end
macro test_broken(ex)
    ;
    esc(:(
        try
            $ex
        catch
        end
    ));
end
macro test_skip(ex)
    ;
    nothing;
end
macro inferred(ex)
    ;
    esc(ex);
end

const _DIR = joinpath(pkgdir(Alakazam), "test")

const TEST_FILES = [
    "test_arithmetic.jl",
    "test_basic.jl",
    "test_indices.jl",
    "test_replacements.jl",
    "test_arithmetic_adv.jl",
    "test_derivatives.jl",
    "test_parts.jl",
    "test_tableaux.jl",
    "test_tterm_equivs.jl",
    "test_commuting.jl",
    "test_epsdelta.jl",
    # test_matrices.jl now not included, could override userfacing commutators and reduce methods etc
    "test_lie.jl",
    # "test_conjugation.jl",
    "test_spin.jl",
    "test_serialise.jl",
    "test_serialise_load.jl",
    "test_algebras.jl",
    "test_variational.jl",
    "test_new_macros.jl",
    "test_superspace.jl",
    "test_superspace_adv.jl",
    "test_lightcone.jl",
    "test_forms.jl",
    # "test_compton.jl",
    "test_latex.jl",
    "test_functions.jl",
    "test_cadabra.jl",
    "test_registry.jl",
    "test_workflows.jl"
]

_TESTDIR = mktempdir(cleanup=false)
_TESTFILE1 = joinpath(_TESTDIR, "test_expression")
_TESTFILE2 = joinpath(_TESTDIR, "test_expression_headers")
for f in TEST_FILES
    include(joinpath(_DIR, f))
end
end


let
    precompile(Base.deepcopy_internal, (IndexSet, IdDict))
    fi = IndexSet("fi", 2, upper);
    @indices a:c ∈ fi;
    x = Coordinate("x", fi)
    T = Tensor("T", [a=>lower, b=>lower, c=>lower], x)
    S2 = Tensor("S", [a=>upper, b=>upper, c=>upper], x)
    T * S2

    precompile(Tensor, (String, Coordinate))


    precompile(TensorTerm, (Vector{TensorSuperType},))
end

# common products, to compile what they reach
let
    st = IndexSet("_pc_ev_st", 4, upper, Metric)
    s3 = IndexSet("_pc_ev_s3", 3, upper, Metric)
    sp = IndexSet("_pc_ev_sp", 2, lower, EpsilonTensor, fermionic)
    xs = Coordinate("_pc_ev_x", [st])
    m = Index(["_pa", "_pb", "_pc", "_pd", "_pe", "_pf", "_pg", "_ph"], st)
    i = Index(["_pi", "_pj", "_pk", "_pl"], s3)
    al = Index(["_pα", "_pβ", "_pγ", "_pδ"], sp)
    makers = (k -> Tensor("A", [m[k] => upper], xs),
              k -> Fermion("ψ", [al[k] => upper]),
              k -> Boson("B", [m[k] => lower]),
              k -> SymmetricTensor("S", [m[k] => upper, m[k+4] => upper]),
              k -> Metric([m[k] => lower, m[k+4] => lower]),
              k -> KroneckerDelta(m[k] => upper, m[k+4] => lower),
              k -> EpsilonTensor([al[k] => lower, al[k+2] => lower]),
              k -> Gamma(m[k] => upper),
              k -> Pauli(i[k] => upper))
    for a in makers, b in makers
        simplify(a(1) * b(2))
    end
    # and with contracted indices
    simplify(Pauli(i[1] => upper) * Pauli(i[2] => upper))
    simplify(Pauli(i[1] => upper) * Pauli(i[1] => lower))
    simplify(Gamma(m[1] => upper) * Gamma(m[1] => lower))
    simplify(Gamma(m[1] => upper) * Gamma(m[2] => upper) * Gamma(m[1] => lower))
    simplify(EpsilonTensor([al[1] => lower, al[2] => lower]) * Fermion("ψ", [al[1] => upper]) * Fermion("χ", [al[2] => upper]))
    simplify(Metric([m[1] => lower, m[2] => lower]) * Tensor("A", [m[1] => upper], xs) * Tensor("C", [m[2] => upper]))
    simplify(KroneckerDelta(m[1] => upper, m[2] => lower) * Tensor("C", [m[2] => upper]))
    (Tensor("Z", ℂ, [m[1] => upper]) * Tensor("W", [m[1] => lower]))'
end

let
    # each concrete type's own operations; keep, and after the above (or simplify slows)
    for A in [_concretes(TensorSuperType); TensorTerm; TensorExpression]
        precompile(copy, (A,))
        precompile(deepcopy, (A,))
        precompile(TensorTerm, (Vector{A},))
        precompile(-, (A,))
        precompile(/, (A, SymorNum))
        precompile(//, (A, SymorNum))
        precompile(+, (SymorNum, A))
        precompile(+, (A, SymorNum))
        precompile(simplify, (A,))
    end
end


let
    for T in (Pair{IndexSuperType,IndexPosition}, Pair{String,IndexPosition},
        Pair{Index,IndexPosition}, Pair{DummyPatternIndex,IndexPosition},
        Coordinate, IndexSet, YoungTableau, TensorSuperType, TensorTerm)
        precompile(Memory{T}, (UndefInitializer, Int))
        precompile(Vector{T}, (UndefInitializer, Int))
    end
    for I in (Index, DummyPatternIndex)
        precompile(Pair, (I, IndexPosition))
    end
    precompile(Pair, (String, IndexPosition))
end

let
    IDX = (Index, DummyPatternIndex)
    PR = (Pair{Index,IndexPosition}, Pair{DummyPatternIndex,IndexPosition},
        Pair{IndexSuperType,IndexPosition})
    IOS = (IOBuffer, IOContext{IOBuffer}, Base.TTY, IOContext{Base.TTY})

    # ── construction ──────────────────────────────────
    precompile(IndexSet, (String,))
    precompile(IndexSet, (String, Int))
    precompile(IndexSet, (String, Int, IndexPosition))
    precompile(IndexSet, (String, Int, IndexGrading))
    precompile(IndexSet, (String, Int, IndexPosition, IndexGrading))
    precompile(IndexSet, (String, Tuple{Int64,Int64}))
    precompile(IndexSet, (String, Int, Type{Metric}))
    precompile(IndexSet, (String, Int, IndexPosition, Type{Metric}))

    precompile(Index, (String,))
    precompile(Index, (String, IndexSet))
    precompile(Index, (Char, IndexSet))
    precompile(Index, (Vector{Char}, IndexSet))      # ← the @indices path
    precompile(Index, (Vector{String}, IndexSet))
    precompile(valid_name, (String,))

    precompile(DummyPatternIndex, (String,))
    precompile(DummyPatternIndex, (String, IndexSet))
    precompile(DummyPatternIndex, (Vector{String}, IndexSet))

    precompile(Coordinate, (String, IndexSet))
    precompile(Coordinate, (String, Vector{IndexSet}))

    # ── scalar accessors ──────────────────────────────
    for I in IDX
        precompile(grading, (I,))
        precompile(det, (I,))
        precompile(name, (I,))
        precompile(dimension, (I,))
        precompile(isLightcone, (I,))
        precompile(==, (I, I))
        precompile(Base.hash, (I, UInt))
        precompile(Base.isless, (I, I))
        precompile(string, (I,))
    end

    precompile(==, (IndexSet, IndexSet))
    precompile(==, (IndexPosition, IndexPosition))
    precompile(==, (Coordinate, Coordinate))
    precompile(Base.hash, (IndexSet, UInt))
    precompile(Base.hash, (IndexPosition, UInt))
    precompile(Base.hash, (Coordinate, UInt))
    precompile(Base.isless, (IndexPosition, IndexPosition))

    # ── pair / position machinery ─────────────────────
    precompile(op_pos, (IndexPosition,))
    for P in PR
        precompile(op_pos, (P,))
        precompile(op_pos, (Vector{P},))
        precompile(op_pos, (OrderedSet{P},))
        precompile(in_default_pos, (P,))
        precompile(dimension, (P,))
        precompile(isLightcone, (P,))
        precompile(Base.isless, (P, P))
        precompile(sort!, (Vector{P},))
        precompile(copy, (Vector{P},))
    end

    # ── index-set operations ──────────────────────────
    precompile(get_index, (String, IndexSet))
    precompile(get_index, (String, String))
    precompile(generate_indices, (IndexSet,))
    precompile(safe_pop!, (IndexSet, Int))
    for I in IDX
        precompile(safe_pop!, (OrderedSet{I}, IndexSet))
    end
    precompile(safe_pop!, (OrderedSet{IndexSuperType}, IndexSet))
    precompile(clear_coords!, ())
    precompile(clear_indexsets!, ())
    precompile(Base.deepcopy_internal, (IndexSet, IdDict{Any,Any}))

    # ── printing ──────────────────────────────────────
    for IO_ in IOS, I in IDX
        precompile(Base.show, (IO_, I))
    end
    for IO_ in IOS
        precompile(Base.show, (IO_, IndexSet))
        precompile(Base.show, (IO_, IndexPosition))
        precompile(Base.show, (IO_, Coordinate))
        precompile(Base.show, (IO_, Vector{Coordinate}))
    end

end


let
    TENS = (Tensor, Fermion, Boson)
    IDX = (Index, DummyPatternIndex)
    IPV = (Vector{IndexPair}, Vector{Pair{Index,IndexPosition}},
        Vector{Pair{DummyPatternIndex,IndexPosition}})
    NUMS = (Int, Rational{Int}, Rational{BigInt}, Float64, Complex{Int})

    #TensorData ────────────────────────────────────
    precompile(TensorData, (String,))
    for V in IPV
        precompile(TensorData, (String, V))
        precompile(TensorData, (String, V, Coordinate))
        precompile(TensorData, (String, V, Vector{Any}, Vector{Coordinate}))  # @Tensor macro shape
        precompile(TensorData, (String, V, Vector{YoungTableau}, Vector{Coordinate}))
        # precompile(_absorb!, (V, Vector{IndexPair}, OrderedSet{Coordinate},
        #                       Dict{String,Number}, OrderedSet{YoungTableau}, Vector{LabelPair}))
    end

    # leaf tensors ──────────────────────────────────
    for T in TENS
        precompile(T, (TensorData,))
        precompile(T, (String,))
        for V in IPV
            precompile(T, (String, V))
            precompile(T, (String, V, Coordinate))
        end
    end
    for V in IPV
        precompile(SymmetricTensor, (String, V))
        precompile(AntisymmetricTensor, (String, V))
        precompile(RiemannTensor, (String, V))
    end

    # ── terms ─────────────────────────────────────────
    precompile(TensorTerm, (Vector{TensorSuperType},))
    for T in TENS
        precompile(TensorTerm, (Vector{T},))
        precompile(TensorTerm, (T,))
    end
    precompile(TensorTerm, (TensorTerm,))

    # ── expressions ───────────────────────────────────
    precompile(TensorExpression, ())
    precompile(TensorExpression, (Vector{CoeffPair},))
    precompile(TensorExpression, (TensorTerm,))
    precompile(TensorExpression, (TensorExpression,))
    precompile(TensorExpression, (Vector{TensorTerm},))
    precompile(TensorExpression, (TensorExpression, TensorExpression))
    for T in TENS
        precompile(TensorExpression, (T,))
        precompile(TensorExpression, (Vector{T},))
        precompile(TensorExpression, (TensorExpression, T))
        for N in NUMS
            precompile(TensorExpression, (N, T))
            precompile(TensorExpression, (Pair{N,T},))
            precompile(TensorExpression, (Vector{Pair{N,T}},))
        end
    end
    for N in NUMS
        precompile(TensorExpression, (N,))
        precompile(TensorExpression, (Pair{N,TensorTerm},))
        precompile(TensorExpression, (Vector{Pair{N,TensorTerm}},))
    end
    precompile(merge_sum, (TensorExpression,))

    # ── tableaux ──────────────────────────────────────
    precompile(generate_symmetric_tableau, (Vector{IndexPair},))
    precompile(generate_antisymmetric_tableau, (Vector{IndexPair},))
    precompile(generate_symmetric_tableau, (Int,))
    precompile(generate_antisymmetric_tableau, (Int,))
    precompile(generate_riemann_tableau, ())
    precompile(reduce_tableaux, (Set{YoungTableau},))
    precompile(Base.push!, (Set{YoungTableau}, YoungTableau))
end
# dealing with the slowness of symbolics
# The first call into Symbolics' rewriting system costs several seconds to compile, and Alakazam
# reaches it from `coeff_equal` whenever two coefficients are not already `isequal` i.e. from
# any merge involving non-trivial symbolic coefficients. 
let
    Symbolics.@syms pce pcs pcu
    si = IndexSet("_pc_sym", 4, upper)
    m = Index("_pcm", si); n = Index("_pcn", si)
    A = Tensor("A", [m => lower]); B = Tensor("B", [m => upper]); C = Tensor("C", [n => upper])
    Z = Tensor("Z")

    # rational symbolic coefficients through the merge/simplify pipeline
    ex = (pce / (2 * pcs)) * TensorExpression(A * B) + (pce / (2 * pcu)) * TensorExpression(A * B)
    simplify(ex)
    hard_simplify(ex)
    collect_terms(ex)
    coeff_equal(pce / (2 * pcs), pce / (2 * pcs) + 1)

    # Symbolics' own rewriting, on an expression carrying a division
    v = (2 * pce^4 * pcs^2 - 10 * pce^4 * pcs * pcu) / (-pcs * pcu)
    Symbolics.simplify(Symbolics.expand(Symbolics.substitute(v, Dict(pcs => pcs - pcu))))

    # multi-tensor patterns, and object patterns built by T"..."
    replace_pattern(TensorExpression(A * B * C), "A_{?x}B^{?x}", Z)
    replace_pattern(TensorExpression(A * B * C), TensorTerm(T"A_?x"), TensorExpression(Z))
    op_pos(TensorExpression(A * B))

    # A Feynman-amplitude shaped calculation
    let
        k(nm, ix, pos) = Tensor(nm, [ix => pos])
        vert(u, v) = -im * pce * (u + v)
        amp(ix, jx, pos) = begin
            mm(nm, z) = k(nm, z, pos)
            vert(mm("r", ix), mm("r", ix) + mm("p", ix)) * (-im / (2 * pcs)) *
                vert(-mm("t", jx), -mm("r", jx) - mm("p", jx)) +
            vert(mm("r", jx), mm("r", jx) - mm("q", jx)) * (-im / (-2 * pcu)) *
                vert(-mm("r", ix) + mm("q", ix), -mm("t", ix)) +
            2 * im * pce^2 * Metric([ix => pos, jx => pos])
        end
        ww = DummyPatternIndex("w", si)
        cons(X, pos) = replace_pattern(X, pos === upper ? "t^{?w}" : "t_{?w}",
                                       k("p", ww, pos) + k("r", ww, pos) - k("q", ww, pos))
        sq = simplify(-(cons(amp(m, n, lower), lower) * cons(amp(m, n, upper), upper)))
        sq = replace_pattern(sq, "p_{?x}p^{?x}", zero())
        sq = replace_pattern(sq, "p_{?x}r^{?x}", TensorExpression(pcs))
        is_const(sq) || isZeroTens(sq)
    end

    # derivatives: the partial-only path skips expand_derivative
    xc = Coordinate("_pcx", si)
    D = PartialDerivative("∂", xc, m => lower)
    derive(D(Tensor("X", [n => upper], xc)))
end

# a 5D superspace reduction: compiles the SymplecticForm, GammaT and Derivative paths
let
    S = IndexSet("_pc_s5", 4, lower, fermionic, SymplecticForm)
    U = IndexSet("_pc_u2", 2, upper, EpsilonTensor)
    V = IndexSet("_pc_v5", 5, upper, Metric)
    Z = [Coordinate("_pc_x5", V), Coordinate("_pc_θ5", S)]
    α, β, γ, δ, ρ, τ = Index(["_pcα", "_pcβ", "_pcγ", "_pcδ", "_pcρ", "_pcτ"], S)
    i, j, k, l = Index(["_pci", "_pcj", "_pck", "_pcl"], U)
    a, b, c, d, e = Index(["_pca", "_pcb", "_pcc", "_pcd", "_pce"], V)
    up, lo = upper, lower
    sym(s...) = YoungTableau([length(s)], collect(s))
    asym(s...) = YoungTableau(fill(1, length(s)), collect(s))
    ε(p, q) = SymplecticForm([p, q])
    εu(p, q) = EpsilonTensor([p, q])
    δk(p, q) = KroneckerDelta([p, q])
    η(p, q) = Metric([p, q])
    Γ(x, p, q) = Gamma("Γ", x, p, q)
    Σ(x, y, p, q) = Gamma("Γ", x, y, p, q, asym(1, 2))
    W() = Tensor("_pcW", Z)
    λ(p, q) = Tensor("_pcλ", [p, q], Z)
    F(p, q) = Tensor("_pcF", [p, q], Z, sym(1, 2))
    X(p, q) = Tensor("_pcX", [p, q], Z, sym(1, 2))
    X2(p, q, r, s) = Tensor("_pcX2", [p, q, r, s], Z, [sym(1, 2), sym(3, 4)])
    Fv(x, y) = Tensor("_pcFv", [x, y], Z, asym(1, 2))
    Cv(p, q, r, s) = Tensor("_pcC", [p, q, r, s], Z, YoungTableau([2, 2], [1, 3, 2, 4]))
    ∇(p, q) = Derivative("_pc∇", Z, p, q)
    𝒟(p, q) = Derivative("_pc𝒟", Z, p, q, asym(1, 2))
    Dv(x) = Derivative("_pc𝒟v", Z, x)
    M(p, q) = Derivative("_pcM", Z, p, q, sym(1, 2))
    𝔻 = Derivative("_pc𝔻", Z)

    # a multiplet's transformations, derivative algebra, a generator on spinor indices
    add_derivative_action(∇(i => up, α => lo), W(), TensorExpression(im * δk(β => up, α => lo) * δk(i => up, j => lo) * λ(j => up, β => lo)))
    add_derivative_action(∇(i => up, α => lo), λ(j => up, β => lo),
                          -2 * εu(i => up, j => up) * F(α => lo, β => lo) - ε(α => lo, β => lo) * X(i => up, j => up) +
                          im * εu(i => up, j => up) * ε(α => lo, γ => lo) * ε(β => lo, δ => lo) * 𝒟(γ => up, δ => up)(W()))
    add_derivative_action(∇(i => up, α => lo), F(β => lo, γ => lo),
                          (im // 2) * (ε(α => lo, β => lo) * ε(γ => lo, ρ => lo) * 𝒟(ρ => up, δ => up)(λ(i => up, δ => lo)) +
                                       ε(α => lo, γ => lo) * ε(β => lo, ρ => lo) * 𝒟(ρ => up, δ => up)(λ(i => up, δ => lo))))
    add_derivative_action(∇(i => up, α => lo), X(j => up, k => up),
                          im * (εu(i => up, j => up) * ε(α => lo, β => lo) * 𝒟(β => up, γ => up)(λ(k => up, γ => lo)) +
                                εu(i => up, k => up) * ε(α => lo, β => lo) * 𝒟(β => up, γ => up)(λ(j => up, γ => lo))))
    add_derivative_action(𝔻, W(), TensorExpression(W()))
    add_derivative_action(𝔻, λ(i => up, α => lo), (3 // 2) * λ(i => up, α => lo))
    add_derivative_action(𝔻, F(α => lo, β => lo), 2 * F(α => lo, β => lo))
    add_derivative_action(𝔻, X(i => up, j => up), 2 * X(i => up, j => up))
    add_commutator!(-1, ∇(i => up, α => lo), ∇(j => up, β => lo),
                    -2im * εu(i => up, j => up) * ε(α => lo, γ => lo) * ε(β => lo, δ => lo) * 𝒟(γ => up, δ => up))
    add_commutator!(1, ∇(i => up, α => lo), 𝒟(β => up, γ => up),
                    (δk(β => up, α => lo) * ε(γ => up, δ => up) - δk(γ => up, α => lo) * ε(β => up, δ => up)) * W() * ∇(i => up, δ => lo))
    add_commutator!(1, 𝔻, ∇(i => up, α => lo), (1 // 2) * ∇(i => up, α => lo))
    add_commutator!(1, 𝔻, 𝒟(α => up, β => up), TensorExpression(𝒟(α => up, β => up)))
    let Vt(p) = Tensor("_pcV", [p], Z)
        add_index_action!(M(α => lo, β => lo), Vt(γ => lo),
                          (1 // 2) * (ε(γ => lo, α => lo) * Vt(β => lo) + ε(γ => lo, β => lo) * Vt(α => lo)))
    end

    # the reduction: derivatives act and move right to the fields
    passes(E) = (for _ in 1:6
                     E1 = collect_terms(eliminate_kronecker(commute_right(apply_derivative(E), ("_pc∇", "_pc𝔻", "_pcM"))))
                     E1 == E && break
                     E = E1
                 end;
                 E)
    H = -(im // 2) * ε(α => up, β => up) * λ(i => up, α => lo) * λ(j => up, β => lo) +
        (3im // 2) * ε(α => up, γ => up) * ε(β => up, δ => up) * F(γ => lo, δ => lo) * X2(α => lo, β => lo, i => up, j => up) +
        W() * X(i => up, j => up)
    H = hard_simplify(H)
    R1 = passes(TensorExpression(∇(k => lo, ρ => lo)(H)))
    R2 = passes(TensorExpression(∇(l => lo, τ => lo)(R1)))
    passes(TensorExpression(M(α => lo, β => lo)(λ(i => up, γ => lo) * F(δ => lo, τ => lo))))
    passes(TensorExpression(𝔻(R1)))

    # Γ identities and the invariant form, spinor and vector form
    final(E) = invariant_form(contract_metrics(eliminate_epsilon(reduce_clifford(hard_simplify(E); sign=-1, orientation=-1)));
                              sign=-1, orientation=-1, traceless=("_pc𝒟",))
    FG = final((im // 4) * Γ(a => up, ρ => up, τ => up) * rename_dummies_excluded(R2, [a, ρ, τ]))
    p1, p2 = DummyPatternIndex("_pcp1", S), DummyPatternIndex("_pcp2", S)
    Fpat = F(p1 => lo, p2 => lo)
    Frep = (-1 // 4) * Σ(b => lo, c => lo, p1 => lo, p2 => lo) * Fv(b => up, c => up)
    tovec(E) = apply_derivative(replace_pattern(pop_metric(expand_derivative(copy(pop_metric(TensorExpression(E))), 𝒟(α => up, β => up),
                                                                               TensorExpression(Γ(e => lo, α => up, β => up) * Dv(e => up)))),
                                                Fpat, Frep))
    FV = final(tovec(FG))

    # vector classes: ϵ, a Riemann-tableau tensor, metrics
    T1 = EpsilonTensor([a => up, b => up, c => up, d => up, e => up]) * Fv(a => lo, b => lo) * Fv(c => lo, d => lo) * Dv(e => lo)(W()) +
         η(a => lo, c => lo) * Cv(a => up, b => up, c => up, d => up) * Fv(b => lo, d => lo) * W() +
         Cv(a => up, b => up, c => up, d => up) * Fv(a => lo, b => lo) * Fv(c => lo, d => lo)
    invariant_form(hard_simplify(T1); sign=-1, orientation=-1)

    # four fermions: Fierz and Schouten, two conventions
    L4 = λ(i => up, α => lo) * λ(j => up, β => lo) * λ(k => up, γ => lo) * λ(l => up, δ => lo)
    Q = L4 * (ε(α => up, β => up) * ε(γ => up, δ => up) * εu(i => lo, k => lo) * εu(j => lo, l => lo) +
              Γ(c => up, α => up, β => up) * Γ(c => lo, γ => up, δ => up) * εu(i => lo, l => lo) * εu(j => lo, k => lo) +
              Σ(c => up, d => up, α => up, γ => up) * Σ(c => lo, d => lo, β => up, δ => up) * εu(i => lo, j => lo) * εu(k => lo, l => lo))
    invariant_form(Q; sign=-1, orientation=-1)
    reduce_clifford(Q; sign=-1, orientation=-1, fierz=true)
    reduce_clifford(Q)
    invariant_form(Q)

    # what the above misses: lone vector classes, classes without Γ, rationals, powers
    Wi = W()^(-1)
    T2 = (1 // 2) * Γ(a => up, α => up, β => up) * λ(i => up, α => lo) * λ(j => up, β => lo) * εu(i => lo, j => lo) * Dv(a => lo)(W()) * Wi +
         (3 // 4) * η(a => lo, c => lo) * η(b => lo, d => lo) * Fv(a => up, b => up) * Fv(c => up, d => up) * Wi +
         (1 // 4) * Cv(a => up, b => up, c => up, d => up) * Fv(a => lo, b => lo) * Fv(c => lo, d => lo) +
         (2 // 3) * EpsilonTensor([a => up, b => up, c => up, d => up, e => up]) * Fv(a => lo, b => lo) * Fv(c => lo, d => lo) * Dv(e => lo)(W())
    invariant_form(hard_simplify(T2); sign=-1, orientation=-1)
    T3 = (1 // 3) * εu(i => lo, k => lo) * εu(j => lo, l => lo) * X(i => up, j => up) * X(k => up, l => up) * Wi +
         (2im // 3) * ε(α => up, γ => up) * ε(β => up, δ => up) * εu(i => lo, j => lo) * λ(i => up, α => lo) * λ(j => up, β => lo) * F(γ => lo, δ => lo)
    invariant_form(hard_simplify(T3))

    # the results shown and kept
    sprint(show, FG)
    sprint(show, MIME"text/plain"(), FV)
    to_latex(FG)
    let f = joinpath(mktempdir(), "_pc_expr")
        save(FV, f)
        load(f)
    end
end

clear_global!()
