@testset "Index generation" begin

    #names are generated when an operation needs a dummy and the set has none
    #spare, so these surface inside simplify rather than at construction

    ###############################################
    #own pool is still used first, so nothing changes when one alphabet is enough
    small = IndexSet("gen_small", 4, lower)
    Index(["a", "b"], small)
    nxt = Alakazam.generate_indices(small)
    @test nxt.name ∈ Alakazam.LATIN_LOWER
    @test nxt.name ∉ ["a", "b"]
    @test nxt.name == "c"

    ###############################################
    #an exhausted alphabet falls through to the next pool
    full = IndexSet("gen_full", 4, lower)
    Index(copy(Alakazam.LATIN_LOWER), full)
    @test length(full.indices) == length(Alakazam.LATIN_LOWER)

    beyond = Alakazam.generate_indices(full)
    @test beyond isa Alakazam.IndexSuperType
    @test beyond.name ∉ Alakazam.LATIN_LOWER
    @test beyond.name ∉ [i.name for i in full.indices[1:end-1]]

    #and it keeps going, so the supply is not one alphabet
    for _ in 1:30
        @test_nowarn Alakazam.generate_indices(full)
    end
    names = [i.name for i in full.indices]
    @test length(names) == length(unique(names))
    @test length(names) > length(Alakazam.LATIN_LOWER)

    ###############################################
    #a template name in no pool. the Index constructor accepts one, so
    #generation has to cope rather than raise
    odd = IndexSet("gen_odd", 4, lower)
    Index(["i1", "i2"], odd)
    @test all(n -> !any(p -> n in p, Alakazam.ORDERED_POOLS), ["i1", "i2"])

    fresh = Alakazam.generate_indices(odd)
    @test fresh isa Alakazam.IndexSuperType
    @test fresh.name ∉ ["i1", "i2"]

    ###############################################
    #every pool used up returns nothing, which is what the callers all test for
    #with `nid === nothing && throw(OutOfIndices(...))`
    every = IndexSet("gen_every", 4, lower)
    Index(unique(reduce(vcat, Alakazam.ORDERED_POOLS)), every)
    @test Alakazam.generate_indices(every) === nothing

    #so safe_pop! reaches the OutOfIndices it has always tested for
    drained = copy(every.indices)
    empty!(drained)
    @test_throws Alakazam.OutOfIndices safe_pop!(drained, every)

    ###############################################
    #safe_pop!, which is the path the simplifier takes
    popset = IndexSet("gen_pop", 4, lower)
    Index(copy(Alakazam.LATIN_LOWER), popset)
    pool = copy(popset.indices)
    popped = [safe_pop!(pool, popset) for _ in 1:(length(Alakazam.LATIN_LOWER) + 12)]
    @test length(popped) == length(Alakazam.LATIN_LOWER) + 12
    @test length(unique(p.name for p in popped)) == length(popped)

    ###############################################
    #an expression with more contracted pairs than one alphabet holds
    # `let` so the loop updates `expr` rather than shadowing it: at module top level (as when this
    # file is used as a precompile workload) a bare `expr = 1` is a global and the for-loop body
    # would introduce a new local instead.
    let
        wide = IndexSet("gen_wide", 4, lower)
        widx = Index(copy(Alakazam.LATIN_LOWER), wide)
        expr = 1
        for k in 1:12
            p, q = widx[2k-1], widx[2k]
            expr = expr * SymmetricTensor("A", [p => upper, q => upper]) *
                   SymmetricTensor("B", [p => lower, q => lower])
        end
        @test_nowarn Alakazam.simplify(expr)
    end


    ###############################################
    ### raise_all / lower_all / flip_all: free indices only, dummies preserved
    ###############################################
    pset = IndexSet("posn_test", 4, upper)
    pm, pn = Index("pm", pset), Index("pn", pset)
    A1 = Tensor("A", [pm => upper])
    B1 = Tensor("B", [pm => lower, pn => lower])      # pm is a dummy, pn is free
    trm = A1 * B1

    @test Set(Alakazam.name.(dummies(trm))) == Set(["pm"])
    # the free index moves, the dummy pair does not
    @test indices(terms(raise_all(trm))[2]) == [pm => lower, pn => upper]
    @test indices(terms(lower_all(trm))[2]) == [pm => lower, pn => lower]
    @test indices(terms(flip_all(trm))[2])  == [pm => lower, pn => upper]
    # op_pos on a whole expression is an alias for flip_all
    @test op_pos(trm) == flip_all(trm)
    # raise_all through an operand with a constant summand
    let ps2 = IndexSet("posn_test2", 3, upper, Metric), pa2 = Index("pa2", ps2)
        @test raise_all(TensorExpression(Tensor("F", [pa2 => lower]) * sin(1 + Tensor("G")))) isa Tensorial
    end
    # ... but remains the primitive on a bare position
    @test op_pos(upper) == lower && op_pos(lower) == upper
    # flip_all is its own inverse
    @test flip_all(flip_all(trm)) == trm

    # building M_{ij} from M^{ij} so the two contract
    Mup = Tensor("M", [pm => upper, pn => upper])
    @test indices(flip_all(Mup)) == [pm => lower, pn => lower]
    @test length(free_indices(Alakazam.simplify(flip_all(Mup) * Mup))) == 0

    # a contracted spinor pair is left alone: under an antisymmetric metric reversing it would
    # change the sign, and Alakazam does not relate the two forms
    sset = IndexSet("posn_spin", 2, upper, EpsilonTensor, Alakazam.fermionic)
    sa = Index("sa", sset)
    spair = Tensor("psi", [sa => upper]) * Tensor("chi", [sa => lower])
    @test flip_all(spair) == spair

    # δ, metric and ϵ take only levels they can hold; else their dummies move instead, with no sign
    pg, pdd = Index("pg", pset), Index("pd", pset)
    dl = KroneckerDelta(pm => upper, pg => lower)
    Ag(p) = Tensor("A", [pg => p])
    @test lower_all(dl) == TensorExpression(Metric([pm => lower, pg => lower]))
    @test raise_all(dl) == TensorExpression(Metric([pm => upper, pg => upper]))
    @test flip_all(dl) == TensorExpression(KroneckerDelta(pm => lower, pg => upper))
    # over a set with no metric it is left as it is
    let S3 = IndexSet("posn_su3", upper, SLAlgebra(3))
        x, y = Index(["posn_su3x", "posn_su3y"], S3)
        for f in (lower_all, raise_all, flip_all)
            @test f(KroneckerDelta(x => upper, y => lower)) == TensorExpression(KroneckerDelta(x => upper, y => lower))
        end
    end
    # over a metric a δ moves into it: contracted it is the vector moved, and δ + F moves as a whole
    let
        for S in (IndexSet("posn_g", 4, upper, Metric), IndexSet("posn_e", 2, upper, EpsilonTensor, Alakazam.fermionic))
            x, y = Index([S.name * "x", S.name * "y"], S)
            V(i, p) = Tensor(S.name * "V", [i => p])
            δxy = KroneckerDelta(x => upper, y => lower)
            s = Alakazam._pair_flip_sign(S)
            @test isZeroTens(simplify(lower_all(δxy) * V(y, upper) - V(x, lower)))
            @test isZeroTens(simplify(raise_all(δxy) * V(y, lower) - s * V(x, upper)))
            @test isZeroTens(simplify(flip_all(δxy) * V(y, lower) - s * V(x, lower)))
            @test isZeroTens(simplify(lower_all(δxy) - Metric([x => lower, y => lower])))   # X_a = ϵ_{ab}X^b here
            E = δxy + Tensor(S.name * "F", [x => upper, y => lower])
            @test isZeroTens(simplify(lower_all(E) * V(y, upper) - lower_all(E * V(y, upper))))
            @test isZeroTens(simplify(raise_all(E) * V(y, lower) - s * raise_all(E * V(y, upper))))
        end
    end
    # a metric or ϵ with every index free moves
    @test raise_all(Metric([pm => lower, pg => lower])) == TensorExpression(Metric([pm => upper, pg => upper]))
    @test lower_all(EpsilonTensor([pm => upper, pn => upper, pg => upper, pdd => upper])) ==
          TensorExpression(EpsilonTensor([pm => lower, pn => lower, pg => lower, pdd => lower]))
    # lowering a δ alone and then contracting, or in the product, lowers the free index
    @test simplify(Ag(upper) * lower_all(dl)) == TensorExpression(Tensor("A", [pm => lower]))
    @test lower_all(Ag(upper) * dl) == Ag(lower) * KroneckerDelta(pm => lower, pg => upper)
    @test simplify(lower_all(Ag(upper) * dl)) == TensorExpression(Tensor("A", [pm => lower]))
    @test raise_all(Ag(upper) * dl) == Ag(upper) * dl
    @test lower_all(Metric([pm => upper, pdd => upper]) * Tensor("A", [pdd => lower])) ==
          Metric([pm => lower, pdd => lower]) * Tensor("A", [pdd => upper])
    # a δ-metric chain: lowered, the metric moves and the δ follows; raised, nothing changes
    dgchain = KroneckerDelta(pm => upper, pg => lower) * Metric([pg => upper, pn => upper])
    @test lower_all(dgchain) == KroneckerDelta(pm => lower, pg => upper) * Metric([pg => lower, pn => lower])
    @test raise_all(dgchain) == dgchain
    # δδ and gg chains are left as they are by lower_all and raise_all
    ddch = KroneckerDelta(pm => upper, pg => lower) * KroneckerDelta(pg => upper, pn => lower)
    gg = Metric([pm => upper, pg => upper]) * Metric([pg => lower, pn => lower])
    for f in (lower_all, raise_all)
        @test f(ddch) == ddch
        @test f(gg) == gg
    end
    # flip_all moves both ends and every pair
    @test flip_all(ddch) == KroneckerDelta(pm => lower, pg => upper) * KroneckerDelta(pg => lower, pn => upper)
    @test flip_all(gg) == Metric([pm => lower, pg => lower]) * Metric([pg => upper, pn => upper])
    # the rest of the term is still lowered
    @test lower_all(ddch * Tensor("A", [pdd => upper])) == ddch * Tensor("A", [pdd => lower])
    # no sign over an antisymmetric metric
    sbe, sce = Index("sb", sset), Index("sc", sset)
    ε2(x, y, l) = EpsilonTensor([x => l, y => l])
    @test lower_all(ε2(sa, sbe, upper)) == TensorExpression(ε2(sa, sbe, lower))
    @test lower_all(ε2(sa, sbe, upper) * Tensor("psi", [sbe => lower])) == ε2(sa, sbe, lower) * Tensor("psi", [sbe => upper])
    # lowering reaches the operand of an operator
    px = Coordinate("posn_x", pset)
    Apx(i, p) = Tensor("A", [i => p], px)
    Dl = PD("∂", Alakazam.TensorTerm(Alakazam.TensorSuperType[Apx(pm, upper)]), px, pn => upper)
    Dlow = only(terms(lower_all(Dl)))
    @test op_indices(Dlow) == [pn => lower] && indices(Dlow) == [pn => lower, pm => lower]
    @test only(terms(Alakazam.term(only(summands(Alakazam.operand(Dlow)))))) == Apx(pm, lower)
    # a δ in the operand flips the pair it shares with a factor outside
    Ddel = PD("∂", KroneckerDelta(pm => upper, pg => lower) * Tensor("f", px), px, pn => lower)
    @test lower_all(Ag(upper) * Ddel) ==
          Ag(lower) * PD("∂", KroneckerDelta(pm => lower, pg => upper) * Tensor("f", px), px, pn => lower)
    # every summand of an operand is lowered
    Ds = PD("∂", Apx(pm, upper) + Tensor("B", [pm => upper], px), px, pn => lower)
    @test lower_all(Ds) == TensorExpression(PD("∂", Apx(pm, lower) + Tensor("B", [pm => lower], px), px, pn => lower))

    # _relevel: a Levi-Civita ϵ partly moved gets a metric, wholly moved is relabelled
    lcset = IndexSet("posn_lc", (0, 3), upper, Metric)
    li, lj, lk, lmx = Index(["li", "lj", "lk", "la"], lcset)
    εl(p1, p2, p3, i=li) = EpsilonTensor([i => p1, lj => p2, lk => p3])
    claimed = Alakazam.IndexTypes[li, lj, lk]
    @test Alakazam._relevel(εl(upper, upper, upper), [li => lower, lj => upper, lk => upper], copy(claimed)) ==
          Metric([li => lower, lmx => lower]) * εl(upper, upper, upper, lmx)
    @test Alakazam._relevel(εl(upper, upper, upper), [li => lower, lj => lower, lk => lower], copy(claimed)) ==
          εl(lower, lower, lower)
    # through a relation: [Q^i, Q^j] = ϵ^{ijk}R_k gives g_{im}ϵ^{mjk}R_k for Q_i Q^j
    Qlc(i, p) = Alakazam.Matrix("Q", i => p)
    @commutator [Qlc(li, upper), Qlc(lj, upper)] = TensorExpression(εl(upper, upper, upper) * Tensor("R", [lk => lower]))
    rel = Alakazam.get_commutator(Qlc(li, lower), Qlc(lj, upper))[2]
    @test isZeroTens(simplify(rel - Metric([li => lower, lmx => lower]) * EpsilonTensor([lmx => upper, lj => upper, lk => upper]) *
                                    Tensor("R", [lk => lower])))
    Alakazam.remove_commutator!(Qlc(li, upper), Qlc(lj, upper))
    # symplectic: the two-slot form becomes a δ, the four-slot one gets a metric
    spf = IndexSet("posn_sp", 4, SymplecticForm, upper)
    sa4, sb4, sc4, sd4, se4 = Index(["a", "b", "c", "d", "e"], spf)
    ωsp(p, i=sa4) = SymplecticForm([i => p, sb4 => p, sc4 => p, sd4 => p])
    @test Alakazam._relevel(SymplecticForm([sa4 => upper, sb4 => upper]), [sa4 => lower, sb4 => upper],
                            Alakazam.IndexTypes[sa4, sb4]) == TensorExpression(KroneckerDelta(sa4 => lower, sb4 => upper))
    @test Alakazam._relevel(ωsp(upper), [sa4 => lower, sb4 => upper, sc4 => upper, sd4 => upper],
                            Alakazam.IndexTypes[sa4, sb4, sc4, sd4]) ==
          Alakazam.generate_metric(sa4 => lower, se4 => lower) * ωsp(upper, se4)

    @testset "an index set with no metric" begin
        #An algebra with no quadratic invariant - SU(N≥3), whose ε is invariant but not a metric -
        #gives a set with no metric. Its indices cannot be raised or lowered, and whatever would need
        #to either declines or says why, rather than failing somewhere else.
        #not `nm`: the precompile workload replays these files at top level, where that name would
        #become a global that test_latex.jl's loop variable then collides with
        nomet = IndexSet("nometric_su3", upper, SLAlgebra(3))
        na, nb, nc = Index(["na", "nb", "nc"], nomet)
        @test nomet.metric_type === nothing

        #asked for directly, a metric is refused with a reason rather than handed back as nothing
        @test_throws ArgumentError Metric(na => upper, nb => upper)
        @test_throws ArgumentError Metric([na => upper, nb => upper])

        #there is nothing to pop an index with, so it stays where it is
        Tl = Tensor("T", [na => lower])
        @test pop_metric(Tl) == TensorExpression(Tl)
        #and T^a S_a and T_a S^a are different contractions, not one term written twice
        @test length(summands(simplify(Tensor("T", [na => upper]) * Tensor("S", [na => lower]) -
                                       Tensor("T", [na => lower]) * Tensor("S", [na => upper])))) == 2

        #the invariant ε still contracts, although no metric does; its sign used to test
        #nothing <: AntisymMetricSuperType, a TypeError
        @test !isZeroTens(eliminate_epsilon(TensorExpression(
            EpsilonTensor([na => lower, nb => lower, nc => lower]) *
            EpsilonTensor([na => upper, nb => upper, nc => upper]))))

        #flavour, not spacetime: beside a real vector index, :dim is taken from the vector one
        @test !Alakazam._is_spacetime_set(nomet)
        vset = IndexSet("nometric_vec", 7, lower)
        vμ = Index("vμ", vset)
        @test Alakazam._matched_dimension([Tensor("G", [na => upper, vμ => upper])]) == 7

        #σσ = δ + iεσ needs a metric, so with none the product is left alone rather than erroring
        σσ = Pauli(na => upper) * Pauli(nb => upper)
        @test contract_adjacent(σσ, Pauli) == σσ

        #A matrix rule that disagrees with the term on a level cannot bridge it, so it does not match -
        #and must not have relabelled the term on the way out, as the matcher writes in place
        P1, P2 = Mat("X", na => upper), Mat("Y", na => lower)
        A1, A2 = Mat("X", nb => lower), Mat("Y", nb => upper)
        before = string(A1) * string(A2)
        (hit, _) = Alakazam.match_and_apply_rule(Alakazam.TensorSuperType[P1, P2],
            Alakazam.TensorSuperType[A1, A2], TensorExpression(1), A1 * A2)
        @test !hit
        @test string(A1) * string(A2) == before

        #varying by the other level of a field is zero with no metric: they are different fields
        xm = Coordinate("x_nometric", vset)
        L = Tensor("φ", [na => lower], xm) * Tensor("J", [na => upper], xm)
        @test !isZeroTens(simplify(apply_derivative(VariationalDerivative(L, Tensor("φ", [nb => lower])))))
        @test isZeroTens(simplify(apply_derivative(VariationalDerivative(L, Tensor("φ", [nb => upper])))))

        #and so has nothing to depend on a coordinate
        @test_throws ErrorException metric_function!(nomet, xm)
    end

    @testset "a metric depending on coordinates" begin
        cst = IndexSet("mf_spacetime", 4, lower, Metric)
        cμ, cν, cρ = Index(["cμ", "cν", "cρ"], cst)
        cx = Coordinate("mf_x", cst)
        cfl = IndexSet("mf_flat", 3, lower, Metric)
        ca, cb = Index(["ca", "cb"], cfl)
        cy = Coordinate("mf_y", cfl)

        #flat by default
        @test isempty(metric_function(cst))
        η = Metric(cμ => lower, cν => lower)
        @test name(η) == "η" && isempty(function_of(η))

        @test metric_function!(cst, cx) === cst
        @test metric_function(cst) == [cx] && metric_function(cμ) == [cx]
        #every metric the set builds now varies, and is named apart from a constant one
        g = Metric(cμ => lower, cν => lower)
        @test name(g) == "g" && function_of(g) == [cx]
        @test g != η
        #the metrics in the first term of a term or expression
        mets(e) = [t for t in terms(summands(TensorExpression(e))[1][2]) if t isa Metric]
        #popping puts g(x) beside the tensor
        @test any(t -> function_of(t) == [cx], mets(pop_metric(Tensor("A", [cμ => upper], cx))))
        #and a derivative in x no longer moves it out, ∂(gA) ≠ g∂A, so it is popped inside, next to A.
        #The derivatives here sit at their own level, upper for this set (opposite its default), so
        #that they carry no metric of their own to pop
        cA = Tensor("A", [cμ => upper], cx)
        ∂A = PartialDerivative("∂", cA, [cx], [cν => upper])
        let p = isTensor(pop_metric(∂A))
            @test p isa PartialDerivative && function_of(mets(operand(p))[1]) == [cx]
            @test isempty(mets(pop_metric(∂A)))                     #nothing outside it
            @test Set(free_indices(p)) == Set(free_indices(∂A))
            @test all(t -> t isa Metric || in_default_pos(indices(t)[1]), terms(summands(operand(p))[1][2]))
        end
        @test isZeroTens(simplify(∂A - ∂A)) && isZeroTens(simplify(pop_metric(∂A) - ∂A))
        #nested, it stays in the innermost derivative
        let p = isTensor(pop_metric(PartialDerivative("∂", ∂A, [cx], [cρ => upper])))
            @test isempty(mets(operand(p))) && !isempty(mets(operand(isTensor(operand(p)))))
        end
        #with several summands, each is popped where it stands
        let p = isTensor(pop_metric(PartialDerivative("∂", cA + Tensor("C", [cμ => upper], cx), [cx], [cρ => upper])))
            @test p isa PartialDerivative && all(s -> any(t -> t isa Metric, terms(s[2])), summands(operand(p)))
        end
        #undeclared, a covariant derivative is not compatible, so it keeps the metric too
        #(declaring one is tested in test_metric_compatible.jl, which is not replayed at precompile)
        ∇A = Derivative("∇", cA, [cx], [cν => upper])
        @test !metric_compatible(∇A, g) && isTensor(pop_metric(∇A)) isa Derivative
        #at the default level a covariant derivative hides a metric of its own, ∇_ν = g_{νρ}∇^ρ, which
        #is exact with the metric outside, so that one does come out (a partial's chain accounts for it)
        let p = pop_metric(Derivative("∇", cA, [cx], [cν => lower]))
            @test length(mets(p)) == 1 && Set(free_indices(p)) == Set(free_indices(Derivative("∇", cA, [cx], [cν => lower])))
        end
        #copy on write: popping and contracting leave what they were given as it was
        let D = Derivative("∇", Tensor("A", [cμ => upper], cx) * Tensor("B", [cρ => upper], cx), [cx], [cν => lower])
            oi, ii, s = copy(op_indices(D)), copy(indices(D)), string(D)
            pop_metric(D)
            Alakazam.contract_metrics(TensorExpression(Metric(cν => upper, Index("cσ", cst) => upper) * D), Metric)
            @test op_indices(D) == oi && indices(D) == ii && string(D) == s
        end
        #nor treats it as a constant
        @test !isZeroTens(apply_derivative(PartialDerivative("∂", TensorExpression(g), [cx], [cρ => lower])))

        #another set is untouched, and its metric still pops out of its own derivative
        @test name(Metric(ca => lower, cb => lower)) == "η"
        dB = PartialDerivative("∂", Tensor("B", [ca => upper], cy), [cy], [cb => upper])
        @test !isempty(mets(pop_metric(dB)))

        #a partial's own level is opposite to the default position: cst is lower by default, so ∂^μ.
        #At the default position it hides a varying metric, ∂_μ = g_{μν}∂^ν, and does not swap
        cφ = Tensor("φ", cx)
        ∂mf(i, T) = PartialDerivative("∂", T, [cx], [i])
        @test !isZeroTens(simplify(∂mf(cμ => lower, ∂mf(cμ => upper, cφ)) - ∂mf(cμ => upper, ∂mf(cμ => lower, cφ))))
        @test !isZeroTens(simplify(∂mf(cμ => upper, ∂mf(cν => lower, cφ)) - ∂mf(cν => lower, ∂mf(cμ => upper, cφ))))
        @test !isZeroTens(simplify(∂mf(cμ => lower, ∂mf(cν => lower, cφ)) - ∂mf(cν => lower, ∂mf(cμ => lower, cφ))))
        #at their own level they always do
        @test isZeroTens(simplify(∂mf(cμ => upper, ∂mf(cν => upper, cφ)) - ∂mf(cν => upper, ∂mf(cμ => upper, cφ))))
        #and relabelling a dummy is not a swap
        @test isZeroTens(simplify(∂mf(cμ => lower, ∂mf(cμ => upper, cφ)) - ∂mf(cν => lower, ∂mf(cν => upper, cφ))))
        #the swap rule itself: one partial hiding g(x) blocks it, two at their own level do not
        @test !Alakazam._partials_swap(∂mf(cμ => lower, cφ), ∂mf(cν => upper, cφ))
        @test !Alakazam._partials_swap(∂mf(cμ => lower, cφ), ∂mf(cν => lower, cφ))
        @test Alakazam._partials_swap(∂mf(cμ => upper, cφ), ∂mf(cν => upper, cφ))
        #so a chain is reordered past only what it may swap with: ∂^μ∂^ρ may, ∂_ν between them may not
        @test isZeroTens(simplify(∂mf(cμ => upper, ∂mf(cρ => upper, ∂mf(cν => lower, cφ))) -
                                  ∂mf(cρ => upper, ∂mf(cμ => upper, ∂mf(cν => lower, cφ)))))
        @test !isZeroTens(simplify(∂mf(cμ => upper, ∂mf(cν => lower, ∂mf(cρ => upper, cφ))) -
                                   ∂mf(cρ => upper, ∂mf(cν => lower, ∂mf(cμ => upper, cφ)))))
        #a derivative in another coordinate leaves the metric alone, so the swap is allowed
        @test Alakazam._partials_swap(∂mf(cμ => lower, cφ), PartialDerivative("∂", cφ, [cy], [ca => lower]))

        #a derivative's own raised index is a metric too, ∇^a = g^{ab}∇_b. With g(x) and ∇ not
        #declared compatible, ∇_a∇^a u = ∇_a(g^{ab}∇_b u) differs from g^{ab}∇_a∇_b u by ∇_a g^{ab}
        ∇mf(i, T) = Derivative("∇", T, [cx], [i])
        g2 = Metric([cμ => upper, cν => upper])
        @test !isZeroTens(simplify(g2 * ∇mf(cμ => lower, ∇mf(cν => lower, cφ)) - ∇mf(cμ => lower, ∇mf(cμ => upper, cφ))))
        #but with the metric outside every derivative the two are the same
        @test isZeroTens(simplify(g2 * ∇mf(cμ => lower, ∇mf(cν => lower, cφ)) - ∇mf(cμ => upper, ∇mf(cμ => lower, cφ))))

        #declaring no coordinates makes it constant again
        metric_function!(cst)
        #and then the metric passes through, so all three are the same
        @test isZeroTens(simplify(g2 * ∇mf(cμ => lower, ∇mf(cν => lower, cφ)) - ∇mf(cμ => lower, ∇mf(cμ => upper, cφ))))
        @test isZeroTens(simplify(∇mf(cμ => lower, ∇mf(cμ => upper, cφ)) - ∇mf(cμ => upper, ∇mf(cμ => lower, cφ))))
        #and with a constant metric every level swaps
        @test Alakazam._partials_swap(∂mf(cμ => lower, cφ), ∂mf(cν => upper, cφ))
        @test isZeroTens(simplify(∂mf(cμ => lower, ∂mf(cμ => upper, cφ)) - ∂mf(cμ => upper, ∂mf(cμ => lower, cφ))))
        @test isempty(metric_function(cst)) && name(Metric(cμ => lower, cν => lower)) == "η"
    end

    @testset "rename_dummies_excluded!: dummies away from a list" begin
        rst = IndexSet("ra_st", 4, upper)
        rμ, rν = Index(["rμ", "rν"], rst)
        E = TensorExpression(Tensor("A", [rμ => upper]) * Tensor("B", [rμ => lower]) * Tensor("C", [rν => lower]))
        uses(X, i) = any(p -> p[1] == i, Alakazam.indices(X))
        F = rename_dummies_excluded!(copy(E), [rμ, rν])
        #by default only dummies move, so the value and the free rν are kept
        @test !uses(F, rμ) && Alakazam.free_indices_ordered(F) == Alakazam.free_indices_ordered(E)
        @test isZeroTens(simplify(F - E))
        @test !uses(rename_dummies_excluded!(copy(E), [rμ => upper]), rμ)          #index pairs are taken as their index
        @test !uses(rename_dummies_excluded!(copy(E), [rν], ()), rν)                #keep=() moves free indices too
        @test uses(E, rμ)                                               #a copy leaves the original alone
        G = rename_dummies_excluded(E, [rμ])                            #as does the form without the bang
        @test !uses(G, rμ) && uses(E, rμ) && isZeroTens(simplify(G - E))
        # an expression stands for every index it uses, at any depth
        (rσ,) = Index(["rσ"], rst)
        rx = Coordinate("ra_x", rst)
        X = Partial("ra_∂", rx, rσ => lower)(Tensor("ra_P", [rν => lower], rx) +
                                             Tensor("ra_Q", [rμ => upper, rν => lower], rx) * Tensor("ra_R", [rμ => lower], rx))
        H = rename_dummies_excluded(E, X)
        @test !uses(H, rμ) && uses(H, rν) && isZeroTens(simplify(H - E))           #the free rν is kept
        @test !uses(rename_dummies_excluded(E, Any[2, X]), rμ)                       #a list of them; numbers skipped
        @test !uses(rename_dummies_excluded(E, Any[Tensor("ra_D", [rν => upper]), rμ => lower]), rμ)   #mixed with pairs
        @test rename_dummies_excluded(E, Tensor("ra_D", [rν => upper])) == E         #nothing clashes, nothing moves
    end

    @testset "split_index: a sum over a set as the sums over its two parts" begin let   #let: the precompile workload runs this at top level
        S, S1, S2 = IndexSet("spl_full", 6, lower), IndexSet("spl_p", 4, lower), IndexSet("spl_q", 2, lower)
        M, N, P, Q = Index(["spl_M", "spl_N", "spl_P", "spl_Q"], S)
        m, n = Index(["spl_m", "spl_n"], S1)
        a, b = Index(["spl_a", "spl_b"], S2)
        x = Coordinate("spl_x", S)
        A(p) = Tensor("spl_A", [p])
        B(p) = Tensor("spl_B", [p])
        C(p, q) = Tensor("spl_C", [p, q])
        F(p) = Tensor("spl_F", [p], x)
        G(p) = Tensor("spl_G", [p], x)
        D(p) = Derivative("spl_∂", x, p)
        AB(i) = A(i => lower) * B(i => upper)
        FG(i) = F(i => upper) * G(i => lower)
        same(X, Y) = isZeroTens(simplify(TensorExpression(X) - TensorExpression(Y)))
        @test same(split_index(AB(M), S => (S1, S2)), AB(m) + AB(a))
        # a free index is left as it is
        @test same(split_index(AB(M) * A(N => lower), S => (S1, S2)), (AB(m) + AB(a)) * A(N => lower))
        # each pair is split: 2^k terms
        r = split_index(C(M => lower, N => lower) * C(M => upper, N => upper), S => (S1, S2))
        CC(i, j) = C(i => lower, j => lower) * C(i => upper, j => upper)
        @test length(summands(r)) == 4 && same(r, CC(m, n) + CC(m, a) + CC(a, m) + CC(a, b))
        # through a derivative's index
        @test same(split_index(D(M => lower)(F(M => upper)), S => (S1, S2)), D(m => lower)(F(m => upper)) + D(a => lower)(F(a => upper)))
        # inside an operand: once per summand of it, not per choice made for the others
        r = split_index(D(N => lower)(FG(M) + FG(P) * AB(Q)), S => (S1, S2))
        @test length(summands(r)) == 1 && same(apply_derivative(r),
            apply_derivative(D(N => lower)(FG(m) + FG(a) + FG(m) * AB(n) + FG(m) * AB(b) + FG(a) * AB(n) + FG(a) * AB(b))))
        # the names the term uses outside are not handed to the operand's pairs
        @test same(split_index(AB(m) * D(N => lower)(FG(M)), S => (S1, S2)), AB(m) * D(N => lower)(FG(n) + FG(a)))
        # nested operators
        r = split_index(D(N => lower)(D(M => lower)(F(M => upper)) * G(P => upper) * G(P => lower)), S => (S1, S2))
        DF(i) = D(i => lower)(F(i => upper))
        GG(i) = G(i => upper) * G(i => lower)
        @test same(apply_derivative(r), apply_derivative(D(N => lower)(DF(m) * GG(n) + DF(m) * GG(a) + DF(a) * GG(m) + DF(a) * GG(b))))
        # graded sets keep their order of factors, so no sign enters
        Sf, Sf1, Sf2 = IndexSet("spl_f", 4, lower, fermionic), IndexSet("spl_fp", 2, lower, fermionic), IndexSet("spl_fq", 2, lower, fermionic)
        Mf, = Index(["spl_Mf"], Sf); mf, = Index(["spl_mf"], Sf1); af, = Index(["spl_af"], Sf2)
        ψχ(i) = Tensor("spl_ψ", [i => lower]) * Tensor("spl_χ", [i => upper])
        @test same(split_index(ψχ(Mf), Sf => (Sf1, Sf2)), ψχ(mf) + ψχ(af))
        # the input is not modified
        E = AB(M)
        s = string(E)
        split_index(E, S => (S1, S2))
        @test string(E) == s
        # refused: parts that do not add up, another grading, a metric on a split pair
        @test_throws ArgumentError split_index(AB(M), S => (S1, IndexSet("spl_r", 1, lower)))
        @test_throws ArgumentError split_index(AB(M), S => (S1, IndexSet("spl_s", 2, lower, fermionic)))
        @test_throws ArgumentError split_index(Metric([M => upper, N => upper]) * A(M => lower) * B(N => lower), S => (S1, S2))
        # a number, or nothing of the set, comes back as it is
        @test split_index(AB(m), S => (S1, S2)) == TensorExpression(AB(m)) && split_index(3, S => (S1, S2)) == 3
        # no symmetry across two sets: S1's slots first, at the antisymmetric sign
        crossed(r) = any(length(Alakazam._tableau_sets(Alakazam.indices(t), tab)) > 1
                         for (_, tt) in summands(r) for t in Alakazam.terms(tt) for tab in tableaux(t))
        Fa(i, j) = Tensor("spl_Fa", [i => upper, j => upper], YoungTableau([1, 1], [1, 2]))
        Fb(i, j) = Tensor("spl_Fa", [i => upper, j => upper])
        XY(i, j) = A(i => lower) * B(j => lower)
        r = split_index(Fa(M, N) * XY(M, N), S => (S1, S2))
        @test !crossed(r) && same(r, Fa(m, n) * XY(m, n) + Fb(m, a) * XY(m, a) - Fb(m, a) * XY(a, m) + Fa(a, b) * XY(a, b))
        # a free index of S is placed after the parts' slots
        Sa(i, j) = SymmetricTensor("spl_Sa", [i => upper, j => upper])
        Sb(i, j) = Tensor("spl_Sa", [i => upper, j => upper])
        r = split_index(Sa(N, M) * A(M => lower), S => (S1, S2))
        @test !crossed(r) && same(r, Sb(m, N) * A(m => lower) + Sb(a, N) * A(a => lower))
        # three antisymmetric slots: H_{man} = -H_{mna}, H_{amn} = H_{mna}
        o, c = Index("spl_o", S1), Index("spl_c", S2)
        H(i, j, k) = AntisymmetricTensor("spl_H", [i => lower, j => lower, k => lower])
        H12(i, j, k) = Tensor("spl_H", [i => lower, j => lower, k => lower], YoungTableau([1, 1], [1, 2]))
        H23(i, j, k) = Tensor("spl_H", [i => lower, j => lower, k => lower], YoungTableau([1, 1], [2, 3]))
        ABF(i, j, k) = A(i => upper) * B(j => upper) * F(k => upper)
        r = split_index(H(M, N, P) * ABF(M, N, P), S => (S1, S2))
        @test !crossed(r) && length(summands(r)) == 8
        @test same(r, H(m, n, o) * ABF(m, n, o) + H12(m, n, a) * ABF(m, n, a) - H12(m, n, a) * ABF(m, a, n) + H12(m, n, a) * ABF(a, m, n) +
                      H23(m, a, b) * ABF(m, a, b) - H23(m, a, b) * ABF(a, m, b) + H23(m, a, b) * ABF(a, b, m) + H(a, b, c) * ABF(a, b, c))
        # inside an operand, a pair shared with the factors outside: blocks in the same order
        Gs(i, j) = SymmetricTensor("spl_Gs", [i => upper, j => upper], x)
        r = split_index(D(N => lower)(Gs(M, N) * A(M => lower)) + Gs(M, N) * A(M => lower) * B(N => lower), S => (S1, S2))
        gs = Alakazam.TensorSuperType[]
        collectG(T) = T isa TensorExpression ? foreach(p -> collectG(p[2]), summands(T)) :
                      T isa Alakazam.TensorTerm ? foreach(collectG, Alakazam.terms(T)) :
                      T isa OperatorSuperType ? collectG(operand(T)) : (name(T) == "spl_Gs" && push!(gs, T); nothing)
        collectG(r)
        mixed = [t for t in gs if Alakazam.indices(t)[1][1].index_set !== Alakazam.indices(t)[2][1].index_set]
        @test length(mixed) == 4 && all(t -> Alakazam.indices(t)[1][1].index_set === S1, mixed) && !crossed(r)
        # a symmetry of another shape would relate the blocks: refused
        @test_throws ArgumentError split_index(Tensor("spl_R", [M => lower, N => lower, P => lower, Q => lower], YoungTableau([2, 2], [1, 3, 2, 4])) *
                                               C(M => upper, N => upper) * C(P => upper, Q => upper), S => (S1, S2))
        # a part of fixed components (lightcone) takes each, repeated for every pair
        Sx, Sx3 = IndexSet("spl_x", 4, upper), IndexSet("spl_x3", 3, upper)
        Sx.metric_type = Sx3.metric_type = nothing
        Sfix, Spm = IndexSet("spl_fix", 1, upper, true), IndexSet("spl_pm", 2, upper, true)
        Mx, Nx = Index(["spl_Mx", "spl_Nx"], Sx)
        mx, nx = Index(["spl_mx", "spl_nx"], Sx3)
        four, = Index(["spl_4"], Sfix)
        pl, mi = Index(["spl_+", "spl_-"], Spm)
        xx = Coordinate("spl_xx", [Sx, Sx3, Sfix])
        Ax(i) = Tensor("spl_Ax", [i => lower], xx)
        DB(i, j) = Partial("spl_∂x", xx, i => upper)(Tensor("spl_Bx", [j => upper], xx))
        r = split_index(Ax(Mx) * DB(Mx, Nx) * Ax(Nx), Sx => (Sx3, Sfix))
        @test length(Sfix.indices) == 1 && length(summands(r)) == 4 &&
              same(r, Ax(mx) * DB(mx, nx) * Ax(nx) + Ax(mx) * DB(mx, four) * Ax(four) + Ax(four) * DB(four, mx) * Ax(mx) +
                      Ax(four) * DB(four, four) * Ax(four))
        Sy, Sy2 = IndexSet("spl_y", 4, upper), IndexSet("spl_y2", 2, upper)
        Sy.metric_type = Sy2.metric_type = nothing
        My, = Index(["spl_My"], Sy); my, = Index(["spl_my"], Sy2)
        AyBy(i) = Tensor("spl_Ay", [i => lower]) * Tensor("spl_By", [i => upper])
        @test same(split_index(AyBy(My), Sy => (Sy2, Spm)), AyBy(my) + AyBy(pl) + AyBy(mi))
        # every component of the set must be named
        @test_throws ArgumentError split_index(AyBy(My), Sy => (Sy2, IndexSet("spl_pm2", 2, upper, true)))
    end end

    @testset "an index set of symbolic dimension" begin let   #let: the precompile workload runs this at top level
        sD = Symbolics.variable(:sym_D)
        sS = IndexSet("sym_st", sD, upper)
        sa, sb, sc = Index(["sym_a", "sym_b", "sym_c"], sS)
        @test isequal(sS.range, sD) && isequal(sS.signature, (1, sD - 1)) && isequal(dimension(sa), sD)
        @test IndexSet("sym_four", Symbolics.Num(4), upper).range === 4          #a symbolic dimension that is a number
        @test_throws ArgumentError IndexSet("sym_half", Symbolics.Num(1 // 2), upper)
        # traces and contractions give the dimension
        sX(i) = Tensor("sym_X", [i]); sY(i) = Tensor("sym_Y", [i])
        isD(E) = (E = TensorExpression(E); length(summands(E)) == 1 && isempty(terms(first_summand(E))) &&
                                           isequal(Symbolics.simplify(first_coef(E) - sD), 0))
        @test isD(simplify(KroneckerDelta([sa => upper, sb => lower]) * KroneckerDelta([sb => upper, sa => lower])))
        @test isD(simplify(Metric([sa => upper, sb => upper]) * Metric([sa => lower, sb => lower])))
        @test isD(eliminate_kronecker(TensorExpression(KroneckerDelta([sa => upper, sa => lower]))))
        @test isZeroTens(simplify(KroneckerDelta([sa => upper, sa => lower]) * sX(sb => lower) - sD * sX(sb => lower)))
        # symbolic D: γ^aγ_a = D, γ^aγ^bγ_a = (2 - D)γ^b
        @test isD(simplify(Gamma(sa => upper) * Gamma(sa => lower)))
        @test isZeroTens(simplify(Gamma(sa => upper) * Gamma(sb => upper) * Gamma(sa => lower) - (2 - sD) * Gamma(sb => upper)))
        # what needs a number is refused or left: an ϵ, the identities of a dimension
        @test_throws InvalidEpsilonIndices EpsilonTensor([sa => upper, sb => upper, sc => upper])
        @test hard_simplify(TensorExpression(sX(sa => lower) * sY(sa => upper)); dimensional=true) ==
              hard_simplify(TensorExpression(sX(sa => lower) * sY(sa => upper)))
        @test_throws ArgumentError spinor_dimension(sS)
        # split into parts whose dimensions add up symbolically
        sP, sQ = IndexSet("sym_p", sD - 1, upper), IndexSet("sym_q", 1, upper)
        sm, = Index(["sym_m"], sP); sz, = Index(["sym_z"], sQ)
        r = split_index(sX(sa => lower) * sY(sa => upper), sS => (sP, sQ))
        @test isZeroTens(simplify(r - sX(sm => lower) * sY(sm => upper) - sX(sz => lower) * sY(sz => upper)))
        @test_throws ArgumentError split_index(sX(sa => lower) * sY(sa => upper), sS => (sP, IndexSet("sym_q2", 2, upper)))
        # sets compare by their dimension
        @test !(IndexSet("sym_cmp", sD, upper) == IndexSet("sym_cmp", sD + 1, upper))
        # D hashes alike in every Julia build (Symbolics' own hash does not): canonical forms order
        # factors by it
        @test hash(IndexSet("sym_cmp", sD, upper)) != hash(IndexSet("sym_cmp", sD + 1, upper))
        @test Alakazam._stable_hash(sD) == hash("sym_D")
        @test Alakazam._stable_hash(2sD + 1) == Alakazam._stable_hash(1 + sD * 2) != Alakazam._stable_hash(2sD - 1)
        @test Alakazam._stable_hash(sD * (sD - 1)) == Alakazam._stable_hash((sD - 1) * sD) != Alakazam._stable_hash(sD * (sD + 1))
        @test Alakazam._stable_hash(Complex(sD, 1)) != Alakazam._stable_hash(Complex(1, sD))
        @test Alakazam._stable_hash(3) == hash(3) && Alakazam._stable_hash(-1 // 2, UInt(7)) == hash(-1 // 2, UInt(7))
    end end

    @testset "an index and a wildcard of one name are refused" begin let
        nst = IndexSet("nm_st", 4, upper)
        nM, = Index(["nm_M"], nst)
        nw = DummyPatternIndex("nm_w", nst)
        # asked for again, each is the same object
        @test Index("nm_M", nst) === nM && DummyPatternIndex("nm_w", nst) === nw
        # a wildcard named as an index, or the reverse, is refused
        @test_throws ArgumentError DummyPatternIndex("nm_M", nst)
        @test_throws ArgumentError Index("nm_w", nst)
    end end

    @testset "a set without a metric: nothing for the metric, and raise_all/lower_all leave its indices" begin
        nmS = IndexSet("nmr_set", 3, upper, nothing)
        @test nmS.metric_type === nothing && nmS.signature == (0, 3)
        @test IndexSet("nmr_first", nothing, 3, lower).metric_type === nothing     #in any place, as every argument
        @test IndexSet("nmr_alg", 3, upper).metric_type === Metric                 #and a metric where none is given
        gS = IndexSet("nmr_gauge", 3, (0, 3), lower)
        p, q = Index(["nmr_p", "nmr_q"], nmS)
        u, v = Index(["nmr_u", "nmr_v"], gS)
        H = Tensor("H", p => upper, u => upper)
        @test lower_all(H) == Tensor("H", p => upper, u => lower)
        @test raise_all(Tensor("H", p => lower, u => lower)) == Tensor("H", p => lower, u => upper)
        @test flip_all(H) == Tensor("H", p => upper, u => lower)
        @test lower_all(Tensor("K", p => upper, q => lower)) == Tensor("K", p => upper, q => lower)
        # a dummy pair is left as it is, on either set
        T = Tensor("A", p => upper, v => upper) * Tensor("B", p => lower, u => upper)
        @test TensorExpression(lower_all(T)) ==
              TensorExpression(Tensor("A", p => upper, v => lower) * Tensor("B", p => lower, u => lower))
    end

end
