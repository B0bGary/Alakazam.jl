#The identities the package ships with. Makes sure theyre registered
@testset "Default identities" begin

    st = IndexSet("ident_spacetime", (1, 3), upper, Metric)
    @indices μ:τ ∈ st
    g(i, p=upper) = Gamma(i => p)
    ca(x) = contract_adjacent(x, Gamma)

    @test st.range == 4

    ###############################################
    ### Clifford algebra
    ###############################################
    # gammas must not report as freely commuting: if they did, expressions would reduce towrong answers rather than simply failing to reduce
    @test !Alakazam.can_swap(g(μ), g(ν))
    @test sort(TensorExpression(g(ν) * g(μ))) == -g(μ) * g(ν) + 2 * Metric([μ => upper, ν => upper])
    @test sort(TensorExpression(Gamma5() * g(ν))) == -(g(ν) * Gamma5())
    # γ5 γ5 = 1, in any dimension and any representation
    @test contract_adjacent(TensorExpression(Gamma5() * Gamma5()), Gamma5) == TensorExpression(1)

    ###############################################
    ### contraction identities: dimension read at reduction time
    ###############################################
    @test ca(g(μ) * g(μ, lower)) == TensorExpression(4)
    @test ca(g(μ) * g(ν) * g(μ, lower)) == -2 * g(ν)
    # The four- and five-gamma identities in closed form, asserted on what contract_adjacent itself
    # returns. These used to be checked through simplify, which canonicalises the unreduced
    # 2γ^ργ^ν + 2γ^νγ^ρ into 4η^{νρ} - so they passed while contract_adjacent was handing back the
    # three-gamma rule applied recursively rather than the identity.
    @test ca(g(μ) * g(ν) * g(ρ) * g(μ, lower)) == TensorExpression(4 * Metric([ν => upper, ρ => upper]))
    @test ca(g(μ) * g(ν) * g(ρ) * g(σ) * g(μ, lower)) == TensorExpression(-2 * g(σ) * g(ρ) * g(ν))
    # longer runs recurse onto those, and the six-gamma case comes out as its standard identity
    @test ca(g(μ) * g(ν) * g(ρ) * g(σ) * g(τ) * g(μ, lower)) ==
          2 * g(τ) * g(ν) * g(ρ) * g(σ) + 2 * g(σ) * g(ρ) * g(ν) * g(τ)
    # one index raised against one lowered is a delta rather than a metric
    @test ca(g(μ) * g(ν) * g(ρ, lower) * g(μ, lower)) ==
          TensorExpression(4 * KroneckerDelta([ν => upper, ρ => lower]))

    ###############################################
    ### traces, with nothing loaded
    ###############################################
    # these need no setup at all, should work from fresh session
    @test isZeroTens(reduce_trace(Trace(g(μ))))
    @test isZeroTens(reduce_trace(Trace(g(μ) * g(ν) * g(ρ))))
    # tr(γ5) is zero over an even-dimensional spacetime, left when γ5 has none
    @test isZeroTens(reduce_trace(Trace(Gamma5(st))))
    @test !isZeroTens(reduce_trace(Trace(Gamma5())))
    # γ5 keeps its spacetime through copies, as the identity does
    @test isZeroTens(reduce_trace(Trace(Alakazam.copy_owned(Gamma5(st)))))
    @test isZeroTens(reduce_trace(Trace(Alakazam.symcopy(Gamma5(st)))))
    @test reduce_trace(Trace(Alakazam.copy_owned(IdMatrix(st)))) == TensorExpression(4)
    @test isZeroTens(reduce_trace(Trace(Gamma5() * g(μ) * g(ν))))
    # matched up to cyclic rotation, so γ5 need not be written first
    @test isZeroTens(reduce_trace(Trace(g(μ) * g(ν) * Gamma5())))
    # the one carrying tr(𝟙), which takes the Dirac value 2^{d/2} from the index set
    @test reduce_trace(Trace(g(μ) * g(ν))) == 4 * Metric([μ => upper, ν => upper])
    # exactly 4, not 4.0: a Float here would silently destroy exact arithmetic downstream
    @test first_coef(reduce_trace(Trace(g(μ) * g(ν)))) isa Integer
    @test first_coef(reduce_trace(Trace(g(μ) * g(ν)))) === 4
    # a metric wants both indices at one level, so one raised against one lowered is a delta
    @test reduce_trace(Trace(g(μ) * g(ν, lower))) == 4 * KroneckerDelta([μ => upper, ν => lower])

    ###############################################
    ### two index sets at once, with no registration and no interference
    ###############################################
    big = IndexSet("bigspacetime", (1, 9), upper, Metric)
    @indices a:d ∈ big
    @test big.range == 10
    @test ca(Gamma(a => upper) * Gamma(a => lower)) == TensorExpression(10)
    @test ca(Gamma(a => upper) * Gamma(b => upper) * Gamma(a => lower)) == -8 * Gamma(b => upper)
    # the (d-4) parts of the closed forms survive away from four dimensions
    @test ca(Gamma(a => upper) * Gamma(b => upper) * Gamma(c => upper) * Gamma(a => lower)) ==
          4 * Metric([b => upper, c => upper]) + 6 * Gamma(b => upper) * Gamma(c => upper)
    @test ca(Gamma(a => upper) * Gamma(b => upper) * Gamma(c => upper) * Gamma(d => upper) *
             Gamma(a => lower)) ==
          -2 * Gamma(d => upper) * Gamma(c => upper) * Gamma(b => upper) -
          6 * Gamma(b => upper) * Gamma(c => upper) * Gamma(d => upper)
    # the 4d set is unaffected
    @test ca(g(μ) * g(μ, lower)) == TensorExpression(4)
    # and the Clifford relation adapts to the other set too
    @test sort(TensorExpression(Gamma(b => upper) * Gamma(a => upper))) ==
          -Gamma(a => upper) * Gamma(b => upper) + 2 * Metric([a => upper, b => upper])
    # traces likewise: 2^{10/2} = 32 here and 2^{4/2} = 4 there, in the same session. 
    @test reduce_trace(Trace(Gamma(a => upper) * Gamma(b => upper))) ==
          32 * Metric([a => upper, b => upper])
    @test reduce_trace(Trace(g(μ) * g(ν))) == 4 * Metric([μ => upper, ν => upper])
    # not zero: tr(γ^aγ^bγ^c) ∝ ϵ^{abc} in 3D, tr(γ5γ^aγ^b) in 2D, where γ5 ∝ γ^0γ^1
    st3 = IndexSet("ident_three", (1, 2), upper, Metric)
    @indices p:r ∈ st3
    t3 = Trace(Gamma(p => upper) * Gamma(q => upper) * Gamma(r => upper))
    @test !isZeroTens(reduce_trace(t3)) && !isZeroTens(eliminate_trace(TensorExpression(t3)))
    @test isZeroTens(reduce_trace(Trace(Gamma(p => upper))))
    @test reduce_trace(Trace(Gamma(p => upper) * Gamma(q => upper))) == 2 * Metric([p => upper, q => upper])
    # in 3D γ5 is ∝ the identity, so its trace is left
    @test !isZeroTens(reduce_trace(Trace(Gamma5(st3))))
    # γ5 of different spacetimes are different
    @test Gamma5(st) == Gamma5(st) && Gamma5(st) != Gamma5(st3)
    @test !isZeroTens(simplify(Gamma5(st) - Gamma5(st3))) && isZeroTens(simplify(Gamma5(st) - Gamma5(st)))
    # a single gamma traces to zero, except in 1D, where it is a number
    st1 = IndexSet("ident_one", (1, 0), upper, Metric)
    w1 = Index("ident_w", st1)
    @test !isZeroTens(reduce_trace(Trace(Gamma(w1 => upper))))
    st2 = IndexSet("ident_two", (1, 1), upper, Metric)
    @indices s:t ∈ st2
    @test !isZeroTens(reduce_trace(Trace(Gamma5() * Gamma(s => upper) * Gamma(t => upper))))
    # γ5 anticommutes only in even dimensions; in 3D it is ∝ the identity
    @test !isZeroTens(simplify(Gamma5() * Gamma(p => upper) + Gamma(p => upper) * Gamma5()))
    @test !isZeroTens(reduce_trace(Trace(Gamma5() * Gamma(p => upper) * Gamma(q => upper))))

    ###############################################
    ### simplify reduces gammas that are already adjacent
    ###############################################
    @test simplify(g(μ) * g(ν) * g(μ, lower)) == -2 * g(ν)
    @test simplify(g(μ) * g(μ, lower)) == TensorExpression(4)
    @test simplify(g(μ) * g(ν) * g(ρ) * g(μ, lower)) == TensorExpression(4 * Metric([ν => upper, ρ => upper]))

    ###############################################
    ### Pauli algebra over a Euclidean set
    ###############################################
    sp = IndexSet("ident_pauli", (0, 3), upper, Metric)
    @indices i:k ∈ sp
    σ(x, p=upper) = Pauli(x => p)
    @test !Alakazam.can_swap(σ(i), σ(j))
    @test Alakazam.has_commutation_rel(σ(i), σ(j)) && Alakazam.get_commutator(σ(i), σ(j))[1] == -1
    @test simplify(σ(i) * σ(i, lower)) == TensorExpression(3)
    @test simplify(σ(i) * σ(j) * σ(i, lower)) == -σ(j)
    # pair at mixed levels, σ^iσ_jσ^j = 3σ^i
    @test simplify(σ(i) * σ(j, lower) * σ(j)) == 3 * σ(i)
    # symmetric metric contracted with two indices of one ϵ is zero
    @test isZeroTens(simplify(Metric([i => lower, k => lower]) * EpsilonTensor([i => upper, j => upper, k => upper])))
    # σ^iσ^j = δ^{ij} + iϵ^{ijk}σ_k only over a 3D Euclidean set
    noϵ(x) = !any(t -> t isa EpsilonTensorSuperType, (t for (_, tt) in summands(TensorExpression(x)) for t in terms(tt)))
    lz = IndexSet("ident_pauli_lor", (1, 2), upper, Metric)
    @indices l:n ∈ lz
    @test noϵ(simplify(Pauli(l => upper) * Pauli(m => upper)))
    p4 = IndexSet("ident_pauli_four", (0, 4), upper, Metric)
    @indices u:v ∈ p4
    @test noϵ(simplify(Pauli(u => upper) * Pauli(v => upper)))
    # no Pauli anticommutator in four dimensions, where σ^μ = (1, σ⃗)
    @test !Alakazam.has_commutation_rel(Pauli(u => upper), Pauli(v => upper))

    ###############################################
    ### clear_global! empties the registries but puts the defaults back
    ###############################################
    clear_global!()
    @test !Alakazam.can_swap(Pauli(i => upper), Pauli(j => upper))
    # the Clifford relations survive, because `clear_global!` reloads them on the way out
    @test !Alakazam.can_swap(Gamma(μ => upper), Gamma(ν => upper))
    # the contraction and trace identities are methods, so nothing had to be reloaded for them
    @test ca(Gamma(μ => upper) * Gamma(μ => lower)) == TensorExpression(4)
    @test reduce_trace(Trace(g(μ) * g(ν))) == 4 * Metric([μ => upper, ν => upper])
    # loading again by hand harmless
    load_gamma_defaults!()
    @test !Alakazam.can_swap(Gamma(μ => upper), Gamma(ν => upper))

end
