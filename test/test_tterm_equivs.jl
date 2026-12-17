@testset "Tensor Equalities" begin


    ####setup

    spacetime_indices = IndexSet("spacetimelc", 2, lower)
    flavour_indices = IndexSet("flavour_indices", 2, upper,fermionic)
    lightcone_indices = IndexSet("lightcone", 2, lower)
    spinor_indices=IndexSet("spinor_indices", 2, lower)
    spinor_conj_indices=IndexSet("spinor_conj_indices", 2, lower)
    @indices a:z ∈ flavour_indices
    x = Coordinate("x", [spacetime_indices, spacetime_indices])
    θ = Coordinate("θ", [spacetime_indices])
    θbar = Coordinate("Θ", [spacetime_indices])

    #############

    ####
    #simple tensors
    @test Tensor("A", [i=>upper, j=>upper])≅Tensor("A", [i=>upper, j=>upper]) #should be exactly equal
    @test ! (Tensor("A", [i=>upper, j=>upper])≅Tensor("A", [j=>upper, i=>upper])) #not equal since no syms
    @test SymmetricTensor("A", [i=>upper, j=>upper])≅SymmetricTensor("A", [j=>upper, i=>upper]) # equal since syms
    @test !(SymmetricTensor("A", [i=>upper, j=>upper])≅SymmetricTensor("B", [j=>upper, i=>upper])) # not equal since different names
    @test !(AntisymmetricTensor("A", [i=>upper, j=>upper]) ≅ AntisymmetricTensor("A", [j=>upper, i=>upper])) # not equal since antisym
    @test AntisymmetricTensor("A", [i=>upper, i=>lower]) ≅ AntisymmetricTensor("A", [i=>lower, i=>upper]) # equal, both traces are zero
    #over an ε the see-saw itself costs the sign
    let es = IndexSet("tterm_eps", 2, upper, EpsilonTensor), e1 = Index("e1", es)
        @test !(AntisymmetricTensor("A", [e1=>upper, e1=>lower]) ≅ AntisymmetricTensor("A", [e1=>lower, e1=>upper]))
        @test Alakazam.same_tensor_mod_dummies(AntisymmetricTensor("A", [e1=>upper, e1=>lower]), AntisymmetricTensor("A", [e1=>lower, e1=>upper])) == -1
    end
    #so over any antisymmetric metric, and both zero over a symmetric one, whatever the grading
    for (dim, M) in ((4, Metric), (8, Metric), (4, SymplecticForm), (8, SymplecticForm)), gr in (bosonic, fermionic)
        let es = IndexSet("tterm_$(M)_$(dim)_$(gr.grading)", dim, upper, M, gr), e1 = Index("e1", es),
            A1 = AntisymmetricTensor("A", [e1=>upper, e1=>lower]), A2 = AntisymmetricTensor("A", [e1=>lower, e1=>upper])
            @test (A1 ≅ A2) == (M === Metric) && (A1 ≅ zero()) == (M === Metric)
            @test A1 ≅ -1 * TensorExpression(A2)
        end
    end

    ####
    #simple products and contractions
    #should be not equal by antisym
    @test !((AntisymmetricTensor("A", [i=>upper, j=>upper], x)*SymmetricTensor("B", [i=>lower, k=>lower], x)) ≅ (AntisymmetricTensor("A", [j=>upper, i=>upper], x)*SymmetricTensor("B", [i=>lower, k=>lower], x)))
    #should be equal since contractions imply equal to  zero(), even tho they look unequal by antisymmetry.
    @test (AntisymmetricTensor("A", [i=>upper, j=>upper], x)*SymmetricTensor("B", [i=>lower, j=>lower], x))≅(AntisymmetricTensor("A", [j=>upper, i=>upper], x)*SymmetricTensor("B", [i=>lower, j=>lower], x))
    #equal by double antisym
    @test (AntisymmetricTensor("A", [i=>upper, j=>upper], x)*AntisymmetricTensor("B", [i=>lower, j=>lower], x)) ≅ (AntisymmetricTensor("A", [j=>upper, i=>upper], x)*AntisymmetricTensor("B", [j=>lower, i=>lower], x))


    ####
    #testing the grading and swaps 
    #should be equal by grading (even*odd=even)
    @test (Tensor("A", [i=>upper], x)*Tensor("B", [j=>lower, k=>lower], x))≅(Tensor("B", [j=>lower, k=>lower], x) * Tensor("A", [i=>upper], x))
    #should be equal by grading (even*even=even)
    @test (Tensor("A", [i=>upper, t=>upper], x)*Tensor("B", [j=>lower, k=>lower], x))≅(Tensor("B", [j=>lower, k=>lower], x) * Tensor("A", [i=>upper, t=>upper], x))
    #should be not equal by grading (odd*odd=odd) 
    @test ! ((Tensor("A", [i=>upper, t=>upper, s=>upper], x)*Tensor("B", [j=>lower, k=>lower, l=>lower], x))≅(Tensor("B", [j=>lower, k=>lower, l=>lower], x) * Tensor("A", [i=>upper, t=>upper, s=>upper], x)))

    #should be equal by grading plus antisymm (odd*odd=odd) 
    @test (AntisymmetricTensor("A", [i=>upper, t=>upper, s=>upper], x)*Tensor("B", [j=>lower, k=>lower, l=>lower], x))≅(Tensor("B", [j=>lower, k=>lower, l=>lower], x) * AntisymmetricTensor("A", [i=>upper, s=>upper, t=>upper], x))
    #should be equal by two graded swaps
    @test (Tensor("A", [i=>upper], x)*Tensor("B", [j=>lower], x)*Tensor("C", [k=>lower], x))≅(Tensor("C", [k=>lower], x)*Tensor("A", [i=>upper], x)*Tensor("B", [j=>lower], x))
    #should be not equal
    @test ! ((Tensor("A", [i=>upper], x)*Tensor("B", [j=>lower], x)*Tensor("C", [k=>lower], x))≅(Tensor("C", [k=>lower], x)*Tensor("B", [j=>lower], x)*Tensor("A", [i=>upper], x)))

    #should be equal by grading plus antisymm thanks to the contraction relabelling
    @test (AntisymmetricTensor("A", [i=>upper, t=>upper, s=>upper], x)*Tensor("B", [t=>lower], x)*Tensor("B", [s=>lower], x))≅(AntisymmetricTensor("A", [i=>upper, s=>upper, t=>upper], x)*Tensor("B", [s=>lower], x)*Tensor("B", [t=>lower], x))

    #should be equal since equal to  zero() via contraction
    #sort of have to use sort here... i think this is a bad case, not sure how to get around  zero() both sides are really equal to  zero()
    @test (sort(SymmetricTensor("A", [i=>upper, t=>upper, s=>upper], x)*Tensor("B", [t=>lower], x)*Tensor("B", [s=>lower], x)))≅(SymmetricTensor("A", [i=>upper, t=>upper, s=>upper], x)*Tensor("B", [s=>lower], x)*Tensor("B", [t=>lower], x))

    #should be equal since the tableaux encodes totally symmetric
    @test (Tensor("A", [i=>upper, j => upper, k=>upper, l=>upper], x, YoungTableau([4], [1, 2, 3, 4]))≅Tensor("A", [j=>upper, i => upper, l=>upper, k=>upper], x, YoungTableau([4], [1, 2, 3, 4])))

    @test (1*Tensor("A", [i=>upper, j => upper, k=>upper, l=>upper], x, YoungTableau([1, 1, 1, 1], [1, 2, 3, 4]))≅-Tensor("A", [j=>upper, i => upper, k=>upper, l=>upper], x, YoungTableau([1, 1, 1, 1], [1, 2, 3, 4])))


    ###############################################
    ### type is a discriminator on every "same tensor" path, not only ==
    ###############################################
    # A Boson, a Fermion, a Gamma and a plain Tensor of the same name and indices are different by type
    let ty = IndexSet("ttype", 4, upper), a = Index("ttya", ty), y = Coordinate("ttyy", ty),
        Tn = Tensor("Q", [a => lower], y), Bo = Boson("Q", [a => lower], y),
        Fe = Fermion("Q", [a => lower], y)

        @test typeof(Tn) != typeof(Bo) != typeof(Fe)
        @test Tn != Bo && Tn != Fe && Bo != Fe
        @test hash(Tn) != hash(Bo)
        @test Alakazam.same_tensor_mod_syms(Tn, Bo) == (false, 0)
        @test Alakazam.same_tensor_mod_syms(Tn, Tn)[1]
        @test !Alakazam.same_tensorterm_mod_syms(TensorTerm(Tn), TensorTerm(Bo))
        @test Alakazam._graph_vertex_name(Tn) != Alakazam._graph_vertex_name(Bo)
        # the merge paths: a difference of two different types is not zero
        @test length(summands(Alakazam.simplify(TensorExpression(Tn) + TensorExpression(Bo)))) == 2
        @test !isZeroTens(Alakazam.simplify(TensorExpression(Tn) - TensorExpression(Bo)))
        @test !isZeroTens(Alakazam.hard_simplify(TensorExpression(Tn) - TensorExpression(Bo)))
        # while the same type still merges, so nothing has been made over-cautious
        @test Alakazam.simplify(TensorExpression(Tn) + TensorExpression(Tn)) == 2 * Tn
        @test isZeroTens(Alakazam.simplify(TensorExpression(Bo) - TensorExpression(Bo)))
        # a Gamma is not a tensor that happens to be called γ
        let g = Gamma(a => lower), tg = Tensor("γ", [a => lower])
            @test !isZeroTens(Alakazam.hard_simplify(TensorExpression(g) - TensorExpression(tg)))
        end
    end

    #a covariant derivative is not a partial, and root_oprnd used to have a
    #method for the partial alone, so it raised on anything carrying one
    if 1==1
        cdx = Coordinate("xcd", [spacetime_indices])
        uu = Tensor("ucd", cdx)
        cd(ii, pp, arg) = Derivative("∇cd", cdx, ii=>pp)(arg)
        #the tensor at the bottom of a covariant nest
        @test Alakazam.root_oprnd(cd(i, lower, cd(i, upper, uu))) == TensorExpression(uu)
        #a nest of two different derivative kinds resolves to its innermost operand
        @test Alakazam.root_oprnd(cd(i, lower, PartialDerivative("∂cd", cdx, j=>lower)(uu))) ==
              TensorExpression(uu)
        #≅ answers rather than raising
        @test cd(i, lower, cd(i, upper, uu)) ≅ cd(i, lower, cd(i, upper, uu))
    end

    #renaming dummies never moves a slot: X_i^{si} and X_i^{is} hold the free s in different slots
    let su = IndexSet("tterm_su2", upper, SLAlgebra(2)), (iq, jq, sq, mq, nq, oq) = Index(["iq", "jq", "sq", "mq", "nq", "oq"], su)
        xq = Coordinate("tterm_x", [spacetime_indices])
        μd = Index("μd", spacetime_indices)
        X(p...) = Tensor("X", Pair{IndexSuperType,IndexPosition}[p...], xq)
        ∂q(T) = PartialDerivative("∂", T, [xq], [μd => lower])
        Xa, Xb = X(iq => lower, sq => upper, iq => upper), X(iq => lower, iq => upper, sq => upper)
        @test Alakazam.same_tensor_mod_dummies(Xa, Xb) == 0
        @test Alakazam.same_tensor_mod_dummies(Xa, X(jq => lower, sq => upper, jq => upper)) == 1
        @test Alakazam.same_tensor_mod_dummies(Xa, X(iq => upper, sq => upper, iq => lower)) == -1   #ε see-saw
        #which used to cancel inside a derivative, and in a pair of ε's contracted into one
        @test !isZeroTens(Alakazam.simplify(∂q(Xa) - ∂q(Xb)))
        @test isZeroTens(Alakazam.simplify(∂q(Xa) - ∂q(X(jq => lower, sq => upper, jq => upper))))
        @test !isZeroTens(Alakazam.simplify(EpsilonTensor([sq => upper, mq => upper]) * EpsilonTensor([nq => lower, oq => lower]) *
                                            ∂q(X(mq => lower, oq => upper, nq => upper))))
    end

    #a relabelling the simplify fast path sees only through a slot symmetry
    let st = IndexSet("tterm_st", 4, upper, Metric), (μq, νq) = Index(["μq", "νq"], st)
        A(i) = Tensor("A", [i => upper]); B(i) = Tensor("B", [i => upper])
        S = SymmetricTensor("S", [μq => lower, νq => lower]); F = AntisymmetricTensor("F", [μq => lower, νq => lower])
        @test isZeroTens(Alakazam.simplify(S * A(μq) * B(νq) - S * A(νq) * B(μq)))
        @test isZeroTens(Alakazam.simplify(F * A(μq) * B(νq) + F * A(νq) * B(μq)))
        @test Alakazam.simplify(F * A(μq) * B(νq) - F * A(νq) * B(μq)) == Alakazam.simplify(2 * F * A(μq) * B(νq))
        T = Tensor("T", [μq => lower, νq => lower])          #with no symmetry nothing merges
        @test length(summands(Alakazam.simplify(T * A(μq) * B(νq) - T * A(νq) * B(μq)))) == 2
    end

    #a trace is over one set: T^i_i over an ε is not T^a_a over a δ, which the signature once merged
    let es = IndexSet("tterm_tre", upper, SLAlgebra(2)), ds = IndexSet("tterm_trd", 3, upper, Metric, (0, 3)),
        ie = Index("ie", es), ad = Index("ad", ds)
        T(p...) = TensorExpression(Tensor("T", Pair{IndexSuperType,IndexPosition}[p...]))
        @test length(summands(Alakazam.simplify(T(ie => upper, ie => lower) - T(ad => upper, ad => lower)))) == 2
        #and the term graph, which named no dummy, let hard_simplify and ≅ merge them too
        @test !isZeroTens(Alakazam.hard_simplify(T(ie => upper, ie => lower) - T(ad => upper, ad => lower)))
        @test !(Tensor("T", [ie => upper, ie => lower]) ≅ Tensor("T", [ad => upper, ad => lower]))
        @test isZeroTens(Alakazam.simplify(T(ie => upper, ie => lower) + T(ie => lower, ie => upper)))
        #a pair repeated at one level is not a contraction at all
        @test_throws SameLevelDummyError Alakazam.same_tensor_mod_dummies(Tensor("T", [ie => upper, ie => upper]),
                                                                          Tensor("T", [ie => lower, ie => lower]))
    end

    # terms of tied factors merge when equal, whatever their order
    let S4 = [IndexSet("tterm_tie$k", 4, (0, 4)) for k in 1:4]
        c, d, e, f, g, h = ([Index("$(x)tie$k", S4[k]) for k in 1:4] for x in "cdefgh")
        T(p...) = Tensor("T", Pair{IndexSuperType,IndexPosition}[p...])
        A = T(e[1] => upper, c[2] => upper, c[3] => upper, d[4] => upper) * T(c[1] => upper, d[2] => upper, e[3] => upper, e[4] => upper) *
            T(d[1] => upper, e[2] => upper, d[3] => upper, c[4] => upper) * T(e[1] => lower, d[2] => lower, c[3] => lower, c[4] => lower) *
            T(d[1] => lower, e[2] => lower, d[3] => lower, d[4] => lower) * T(c[1] => lower, c[2] => lower, e[3] => lower, e[4] => lower)
        B = T(g[1] => upper, h[2] => upper, g[3] => upper, f[4] => upper) * T(f[1] => upper, g[2] => upper, h[3] => upper, h[4] => upper) *
            T(h[1] => upper, f[2] => upper, f[3] => upper, g[4] => upper) * T(h[1] => lower, g[2] => lower, f[3] => lower, f[4] => lower) *
            T(f[1] => lower, f[2] => lower, h[3] => lower, h[4] => lower) * T(g[1] => lower, h[2] => lower, g[3] => lower, g[4] => lower)
        @test isZeroTens(Alakazam.simplify(A - B))
        @test isZeroTens(Alakazam.hard_simplify(A - B))
        @test Alakazam.simplify(A + B) == Alakazam.simplify(2 * A)
        # the same factors contracted differently: also tied, but not equal
        C = T(e[1] => upper, c[2] => upper, c[3] => upper, d[4] => upper) * T(c[1] => upper, d[2] => upper, e[3] => upper, e[4] => upper) *
            T(d[1] => upper, e[2] => upper, d[3] => upper, c[4] => upper) * T(e[1] => lower, d[2] => lower, c[3] => lower, c[4] => lower) *
            T(d[1] => lower, e[2] => lower, e[3] => lower, d[4] => lower) * T(c[1] => lower, c[2] => lower, d[3] => lower, e[4] => lower)
        @test length(summands(Alakazam.simplify(A - C))) == 2
    end

    # odd factors over an ε: the permutation's sign, and X^α Y_α = -X_α Y^α
    let F = IndexSet("tterm_tief", 2, upper, fermionic, EpsilonTensor), E = IndexSet("tterm_tiee", 4, upper)
        α = Index(["αtie$k" for k in 1:3], F); i = Index(["itie$k" for k in 1:3], E); j = Index(["jtie$k" for k in 1:3], E)
        W(p...) = Tensor("W", Pair{IndexSuperType,IndexPosition}[p...])
        fs = [W(α[1] => upper, i[1] => upper, j[1] => upper), W(α[1] => lower, i[2] => upper, j[2] => upper),
              W(α[2] => upper, i[1] => lower, j[3] => upper), W(α[2] => lower, i[3] => upper, j[1] => lower),
              W(α[3] => upper, i[2] => lower, j[2] => lower), W(α[3] => lower, i[3] => lower, j[3] => lower)]
        t = prod(fs)
        # an odd permutation and the α[2] pair turned: t2 = (-1)(-1) t
        gs = copy(fs)
        gs[3] = W(α[2] => lower, i[1] => lower, j[3] => upper); gs[4] = W(α[2] => upper, i[3] => upper, j[1] => lower)
        t2 = prod(gs[[2, 1, 3, 4, 5, 6]])
        @test isZeroTens(Alakazam.simplify(t2 - t))
        @test !isZeroTens(Alakazam.simplify(t2 + t))
        @test isZeroTens(Alakazam.hard_simplify(t2 - t))
    end

    # a tied term that is its own negative: P^{αi} P_α^j A_ij
    let F = IndexSet("tterm_tien", 2, upper, fermionic, EpsilonTensor), E = IndexSet("tterm_tiem", 4, upper)
        α = Index("αtn", F); i, j = Index(["itn", "jtn"], E)
        P(p...) = Tensor("P", Pair{IndexSuperType,IndexPosition}[p...])
        x = P(α => upper, i => upper) * P(α => lower, j => upper)
        @test Alakazam.canonical_signature(x * AntisymmetricTensor("A", [i => lower, j => lower]), true)[1] == 0
        @test Alakazam.canonical_signature(x * SymmetricTensor("S", [i => lower, j => lower]), true)[1] != 0
    end

    # ψ^aψ_a is minus itself: an odd ψ over a symmetric metric, an even T over an antisymmetric
    @testset "a pair joining two copies of one tensor" begin
    let                                         #local names, as the precompile workload shares one module
        st = IndexSet("jp_st", 4, upper, Metric)
        a, b = Index(["jp_a", "jp_b"], st)
        x = Coordinate("jp_x", [st])
        fl = IndexSet("jp_fl", 2, upper, fermionic)                 #graded, symmetric metric
        i = Index("jp_i", fl)
        sp = IndexSet("jp_sp", 2, upper, EpsilonTensor, fermionic)   #graded, antisymmetric metric
        α, β = Index(["jp_α", "jp_β"], sp)
        sy = IndexSet("jp_sy", 2, upper, SymplecticForm)
        γ = Index("jp_γ", sy)
        jpψ(ix...) = Fermion("jp_ψ", x, ix...)
        jpχ(ix...) = Fermion("jp_χ", x, ix...)
        jpT(ix...) = Tensor("jp_T", x, ix...)
        jpP(j, p) = Partial("∂", x, j => p)
        vanishes(e) = isZeroTens(simplify(e)) && isZeroTens(hard_simplify(e))
        stays(e) = (s = simplify(e); !isZeroTens(s) && simplify(s) == s && !isZeroTens(hard_simplify(e)))
        for e in (jpψ(a => upper) * jpψ(a => lower), jpψ(a => lower) * jpψ(a => upper), jpψ(i => upper) * jpψ(i => lower),
                  jpT(i => upper) * jpT(i => lower), jpT(γ => upper) * jpT(γ => lower),
                  jpψ(a => upper, b => lower) * jpψ(a => lower, b => upper), jpψ(α => upper, β => upper) * jpψ(α => lower, β => lower),
                  jpψ(α => upper) * jpψ(α => lower) * jpχ(a => upper) * jpχ(a => lower),
                  jpψ(a => upper) * jpψ(a => lower) * Gamma(b => upper),        #next to a matrix
                  jpP(a, upper)(jpψ()) * jpP(a, lower)(jpψ()), jpP(a, upper)(jpP(b, upper)(jpψ())) * jpP(a, lower)(jpP(b, lower)(jpψ())))
            @test vanishes(e)
        end
        @test isZeroTens(simplify(jpψ(a => upper) * jpψ(a => lower) - simplify(jpψ(a => upper) * jpψ(a => lower))))
        @test simplify(jpT(γ => upper) * jpT(γ => lower) + jpT()) == simplify(TensorExpression(jpT()))
        # kept as written: an odd pair over ε, an even one over a metric, two fields, lightcone
        for e in (jpψ(α => upper) * jpψ(α => lower), jpT(α => upper) * jpT(α => lower), jpT(a => upper) * jpT(a => lower),
                  jpψ(a => upper) * jpχ(a => lower), jpP(a, upper)(jpψ()) * jpP(a, lower)(jpχ()),
                  jpP(a, upper)(jpP(b, upper)(jpψ())) * jpP(a, lower)(jpP(b, lower)(jpχ())),
                  jpψ(α => upper) * jpψ(α => lower) * jpψ(β => upper) * jpψ(β => lower))
            @test stays(e)
        end
        l = Index("jp_ℓ", Alakazam.Lightcone.lightcone_indices)
        @test stays(jpψ(l => upper) * jpψ(l => lower))
        # S^{ab}∂_aψ ∂_bχ is kept, S^{ab}∂_aψ ∂_bψ vanishes
        S = SymmetricTensor("jp_S", a => upper, b => upper)
        @test stays(S * jpP(a, lower)(jpψ()) * jpP(b, lower)(jpχ()))
        @test isZeroTens(hard_simplify(S * jpP(a, lower)(jpψ()) * jpP(b, lower)(jpψ())))
    end
    end

    # δ^b_a F^a_b, F antisymmetric: zero only over a symmetric metric
    @testset "the trace of an antisymmetric tensor through δ" begin
    let
        for (M, zero_) in ((Metric, true), (EpsilonTensor, false), (SymplecticForm, false))
            S = IndexSet("tr_$(nameof(M))", 2, upper, M)
            a, b = Index(["tr_a_$(nameof(M))", "tr_b_$(nameof(M))"], S)
            E = KroneckerDelta(b => upper, a => lower) * AntisymmetricTensor("trF_$(nameof(M))", [a => upper, b => lower])
            @test isZeroTens(simplify(E)) == zero_ && isZeroTens(hard_simplify(E)) == zero_
            @test isZeroTens(simplify(E - AntisymmetricTensor("trF_$(nameof(M))", [a => upper, a => lower])))
        end
    end
    end

    # ∂_μΦ ∂^μΦb merges with itself in any order, whichever end is raised
    @testset "derivatives of different fields, in either order" begin
    let
        st = IndexSet("do_st", (1, 3), lower)
        μ, ν = Index(["do_μ", "do_ν"], st)
        x = Coordinate("do_x", st)
        dP(i, p) = Partial("∂", x, i => p)
        Φ, Φb, α = Tensor("do_Φ", x), Tensor("do_Φb", x), Tensor("do_α", x)
        t1 = α * dP(μ, lower)(Φ) * dP(μ, upper)(Φb)
        for c in (1, im, 1//2, 1 + im), t2 in (α * dP(ν, lower)(Φb) * dP(ν, upper)(Φ), α * dP(μ, upper)(Φ) * dP(μ, lower)(Φb),
                                              dP(ν, upper)(Φ) * α * dP(ν, lower)(Φb))
            @test isZeroTens(simplify(c * t1 - c * t2)) && isZeroTens(hard_simplify(c * t1 - c * t2))
            @test isZeroTens(Alakazam.collect_terms(c * t1 - c * t2))
        end
        @test length(summands(simplify(t1 + α * dP(ν, lower)(Φb) * dP(ν, upper)(Φ)))) == 1
        # not merged with the same field twice, or another field
        @test !isZeroTens(simplify(t1 - α * dP(μ, lower)(Φ) * dP(μ, upper)(Φ)))
        @test !isZeroTens(simplify(t1 - α * dP(μ, lower)(Φ) * dP(μ, upper)(α)))
        @test !isZeroTens(hard_simplify(t1 - α * dP(μ, lower)(Φb) * dP(μ, upper)(Φb)))
    end
    end

    # 𝔡_a𝔡_b = -𝔡_b𝔡_a, through the term graph
    @testset "odd derivatives anticommute through the term graph" begin
    let
        Sθ = IndexSet("og_θ", 2, upper, EpsilonTensor, fermionic)
        a, b = Index(["og_a", "og_b"], Sθ)
        x = Coordinate("og_x", IndexSet("og_x", 3, upper, Metric)); θ = Coordinate("og_θ", Sθ)
        Φ = Tensor("og_Φ", [x, θ])
        𝔡(i, T) = Partial("𝔡", θ, i)(T)
        @test !isZeroTens(hard_simplify(𝔡(a => lower, 𝔡(b => lower, Φ)) - 𝔡(b => lower, 𝔡(a => lower, Φ))))
        @test isZeroTens(hard_simplify(𝔡(a => lower, 𝔡(b => lower, Φ)) + 𝔡(b => lower, 𝔡(a => lower, Φ))))
        @test isZeroTens(hard_simplify(𝔡(a => lower, 𝔡(a => upper, Φ)) + 𝔡(a => upper, 𝔡(a => lower, Φ))))
    end
    end

    # ∂_a(ηζ) is not ∂_a(φψ)
    @testset "a derivative of a product is compared whole" begin
    let
        st = IndexSet("dp_st", 3, upper, Metric)
        a, b = Index(["dp_a", "dp_b"], st)
        x = Coordinate("dp_x", st)
        ∂(i, T) = Partial("∂", x, i)(T)
        φ, ψ = Tensor("dp_φ", x), Tensor("dp_ψ", x)
        η, ζ = Fermion("dp_η", x), Fermion("dp_ζ", x)
        V(i) = Tensor("dp_V", x, i); W(i) = Tensor("dp_W", x, i)
        @test !isZeroTens(hard_simplify(∂(a => upper, ψ) * ∂(a => lower, η * ζ) - ∂(a => upper, ψ) * ∂(a => lower, φ * ψ)))
        @test !isZeroTens(hard_simplify(∂(a => upper, V(b => upper) * W(a => lower)) - ∂(a => upper, W(b => upper) * V(a => lower))))
    end
    end

    # by their coordinates, and by an operand that is itself an operator
    @testset "operators and tensors distinguished by more than their names" begin
    let
        st = IndexSet("oi_st", 3, upper, Metric)
        a, b = Index(["oi_a", "oi_b"], st)
        x, y = Coordinate("oi_x", st), Coordinate("oi_y", st)
        Φ = Tensor("oi_Φ", [x, y])
        φ, ψ = Tensor("oi_φ", x), Tensor("oi_ψ", x)
        ∂x(i, T) = Partial("∂", x, i)(T); ∂y(i, T) = Partial("∂", y, i)(T)
        # ∂ along x and along y, with the same name
        @test !isZeroTens(∂x(a => lower, Φ) - ∂y(a => lower, Φ))
        @test !isZeroTens(simplify(∂x(a => lower, ∂y(b => lower, Φ)) - ∂x(b => lower, ∂y(a => lower, Φ))))
        @test !isZeroTens(Derivative("∇", x, a => lower)(Φ) - Derivative("∇", y, a => lower)(Φ))
        # a field at x and at y, with the same name
        @test !isZeroTens(hard_simplify(Tensor("oi_T", x) - Tensor("oi_T", y)))
        @test !isZeroTens(hard_simplify(Tensor("oi_T", x) - Tensor("oi_T")))
        # an operand that is itself an operator is compared whole
        @test !isZeroTens(canonicalise(∂x(a => lower, sin(φ)) - ∂x(a => lower, sin(ψ))))
        @test !(TensorExpression(∂x(a => lower, sin(φ))) ≅ TensorExpression(∂x(a => lower, sin(ψ))))
        @test !isZeroTens(canonicalise(sin(sin(φ)) - sin(sin(ψ))))
        # a relabelling sign does not pass through a function: cos(-X) is cos(X)
        ε = IndexSet("oi_eps", 2, upper, EpsilonTensor)
        α = Index("oi_α", ε)
        A(i, j) = AntisymmetricTensor("oi_A", [i, j], x)
        @test !isZeroTens(canonicalise(cos(A(α => upper, α => lower)) + cos(A(α => lower, α => upper))))
        @test !isZeroTens(canonicalise(Base.exp(A(α => upper, α => lower)) + Base.exp(A(α => lower, α => upper))))   #test_basic defines a global exp
        # ≅ does not modify its arguments
        V(i) = Tensor("oi_V", x, i); W(i) = Tensor("oi_W", x, i)
        P = TensorExpression(V(a => upper) * W(a => lower)) + TensorExpression(V(b => upper) * W(b => lower))
        @test P ≅ TensorExpression(2 * V(a => upper) * W(a => lower))
        @test length(summands(P)) == 2
        # a chain with an operator other than a partial; partials in another order
        Sθ = IndexSet("oi_θs", 2, upper, EpsilonTensor, fermionic)
        β, γ = Index(["oi_β", "oi_γ"], Sθ)
        θ = Coordinate("oi_θ", Sθ)
        Ψ = Tensor("oi_Ψ", [x, θ])
        𝔡(i, T) = Partial("𝔡", θ, i)(T); ∇(i, T) = Derivative("∇", x, i)(T)
        E = ∂x(a => lower, ∇(a => upper, φ)) * 𝔡(β => lower, 𝔡(β => upper, Ψ)) + ∂x(b => lower, ∇(b => upper, φ)) * 𝔡(γ => upper, 𝔡(γ => lower, Ψ))
        r = hard_simplify(E)
        @test isZeroTens(r) || length(summands(r)) == 2          #𝔡_β𝔡^β = -𝔡^β𝔡_β: cancelled, or left as two terms
        # and by their indices: (□φ)² is not ∇_b∇^aφ ∇_a∇^bφ
        G = ∇(a => lower, ∇(a => upper, φ)) * ∇(b => lower, ∇(b => upper, φ)) - ∇(b => lower, ∇(a => upper, φ)) * ∇(a => lower, ∇(b => upper, φ))
        @test !isZeroTens(G) && !isZeroTens(sort(G)) && !isZeroTens(canonicalise(G)) && !isZeroTens(hard_simplify(G))
        # product_rule does not modify the operator it is given
        D = ∇(a => lower, ∂x(b => lower, φ * ψ)); D0 = string(D)
        Alakazam.product_rule(TensorExpression(D))
        @test string(D) == D0
        B(i, j) = AntisymmetricTensor("oi_B", [i, j], x)
        c3(o) = foldr((k, acc) -> (k == 1 ? 𝔡(β => lower, acc) : k == 2 ? ∂x(a => lower, acc) : 𝔡(γ => lower, acc)), o; init=Ψ)
        for o in ([2, 3, 1], [3, 1, 2], [3, 2, 1])     #each minus the chain in order 1, 2, 3
            s = hard_simplify(c3(o) * B(β => upper, γ => upper) + c3([1, 2, 3]) * B(β => upper, γ => upper))
            @test isZeroTens(s) || length(summands(s)) == 2
            @test !isZeroTens(hard_simplify(c3(o) * B(β => upper, γ => upper) - c3([1, 2, 3]) * B(β => upper, γ => upper)))
        end
        # functions in the operands of two derivatives keep separate dummies
        χ(i) = Fermion("oi_χ", x, i); λ(i) = Fermion("oi_λ", x, i)
        δ1, δ2 = Index(["oi_δ1", "oi_δ2"], Sθ)
        F = im * ∂x(a => upper, sin(λ(δ1 => lower) * χ(δ1 => upper))) * ∂x(a => lower, sin(λ(δ2 => upper) * χ(δ2 => lower)))
        sF = simplify(F)
        @test !isZeroTens(sF)
        @test isZeroTens(simplify(sF - F))
        # a function or a derivative of a product is compared whole
        oχ = Tensor("oi_χ", x)
        @test TensorExpression(Φ * sin(φ * ψ)) != TensorExpression(Φ * sin(φ * oχ))
        @test TensorExpression(∂x(a => lower, φ * ψ) * V(a => upper)) != TensorExpression(∂x(a => lower, φ * oχ) * V(a => upper))
        @test !isZeroTens(simplify(sqrt(Φ * sin(φ * ψ)) * sqrt(Φ * sin(φ * oχ)) - Φ * sin(φ * ψ)))
        # operators distinguished by their labels
        Dl(l) = Derivative("oi_Dl", [x], [a => lower], l => lower)
        @test !isZeroTens(TensorExpression(Dl("(1)")(φ)) - TensorExpression(Dl("(2)")(φ)))
        # a pair in one summand of an operand is not the term's: over an ε neither cancels
        Cα(p) = Tensor("oi_Cα", [α => p], x); Dα(p) = Tensor("oi_Dα", [α => p], x)
        E1 = ∂x(a => lower, V(a => upper) * Cα(lower) * Dα(upper) + W(a => upper))
        E2 = ∂x(a => lower, V(a => upper) * Cα(upper) * Dα(lower) + W(a => upper))
        @test !isZeroTens(Alakazam.collect_terms(TensorExpression(E1) + TensorExpression(E2)))
        @test isZeroTens(simplify(apply_derivative(TensorExpression(E1) + TensorExpression(E2) - 2 * ∂x(a => lower, W(a => upper)))))
        α2 = Index("oi_α2", ε)
        Sε(nm, i, p) = Tensor(nm, [i => p])
        T2 = Sε("oi_Xs", α, upper) * Sε("oi_Ys", α, lower) * sin(Sε("oi_As", α2, upper) * Sε("oi_Bs", α2, lower) + Sε("oi_Cs", α, lower) * Sε("oi_Ds", α, upper))
        T3 = Sε("oi_Xs", α, lower) * Sε("oi_Ys", α, upper) * sin(Sε("oi_As", α2, upper) * Sε("oi_Bs", α2, lower) + Sε("oi_Cs", α, upper) * Sε("oi_Ds", α, lower))
        @test !isZeroTens(Alakazam.collect_terms(TensorExpression(T2) + TensorExpression(T3)))
    end
    end

    @testset "hard_simplify reduces what simplify reduces" begin
    let st = IndexSet("hs_st", (1, 3), upper, Metric)
        μ, ν, ρ, σ = Index(["hs_m", "hs_n", "hs_r", "hs_s"], st)
        x = Coordinate("hs_x", st)
        V(n, i, p=upper) = Tensor(n, [i => p], x)
        g(i, p, j, q) = Metric([i => p, j => q])
        φ, η = Tensor("hs_φ", x), Tensor("hs_η", x)
        ∂(i, p, T) = Partial("∂", x, i => p)(T)
        γ(i, p=upper) = Gamma(i => p)
        ϵ4(p) = EpsilonTensor([μ => p, ν => p, ρ => p, σ => p])
        sp = IndexSet("hs_sp", (0, 3), upper, Metric); i = Index("hs_i", sp)
        X = V("hs_A", μ) * V("hs_A", μ, lower)
        AB(k) = V("hs_A", k) * V("hs_B", k, lower)
        zero_by_both(e) = isZeroTens(simplify(e)) && isZeroTens(hard_simplify(e))
        # metrics, δ and ϵ contracted, matrix rules applied
        @test zero_by_both(g(μ, lower, ν, lower) * V("hs_A", μ) * V("hs_B", ν) - AB(μ))
        @test zero_by_both(KroneckerDelta(μ => upper, ν => lower) * V("hs_A", ν) - V("hs_A", μ))
        @test zero_by_both(ϵ4(upper) * ϵ4(lower) + 24)
        @test zero_by_both(γ(μ) * γ(μ, lower) - 4) && zero_by_both(γ(μ) * γ(ν) * γ(μ, lower) + 2 * γ(ν))
        @test zero_by_both(Pauli(i => upper) * Pauli(i => lower) - 3)
        # inside operands, and functions of zero
        @test zero_by_both(∂(μ, upper, ∂(μ, lower, φ)) - g(μ, upper, ν, upper) * ∂(μ, lower, ∂(ν, lower, φ)))
        @test zero_by_both(∂(μ, lower, AB(ν) - AB(ρ)))
        @test zero_by_both(∂(μ, lower, g(μ, upper, ν, upper) * V("hs_A", ν, lower)) - ∂(μ, lower, V("hs_A", μ)))
        @test zero_by_both(φ * cos(AB(μ) - AB(ν)) - φ)
        @test zero_by_both(sin(g(μ, lower, ν, lower) * V("hs_A", μ) * V("hs_A", ν)) - sin(X))
        # powers merged
        @test zero_by_both(sqrt(X) × sqrt(X) - X)
        # a chain written in another order with a pair on it raised the other way
        @test zero_by_both(∂(σ, lower, ∂(ν, upper, η)) * g(ν, lower, μ, lower) * ∂(μ, upper, φ) -
                           ∂(μ, upper, φ) * g(ν, lower, μ, lower) * ∂(ν, upper, ∂(σ, lower, η)))
        # plain tensors are left to the graph comparison, which finds S^mnF_mn = 0
        @test isZeroTens(hard_simplify(SymmetricTensor("hs_S", [μ => upper, ν => upper]) * AntisymmetricTensor("hs_F", [μ => lower, ν => lower])))
    end
    end

    @testset "partial chains in any order, with their pairs at either level" begin
    let st = IndexSet("pc_st", (1, 3), upper, Metric)
        a, b, c, d = Index(["pc_a", "pc_b", "pc_c", "pc_d"], st)
        x = Coordinate("pc_x", st)
        φ, η = Tensor("pc_φ", x), Tensor("pc_η", x)
        W(i, p) = Tensor("pc_W", [i => p], x)
        y = Index("pc_y", st)
        ∂(i, p, T) = Partial("∂", x, i => p)(T)
        g(i, p, j, q) = Metric([i => p, j => q])
        both(e) = isZeroTens(simplify(e)) && isZeroTens(hard_simplify(e))
        # a chain reordered, with a pair on it at the other level
        @test both(∂(a, upper, W(b, lower)) * ∂(b, upper, ∂(a, lower, η)) - ∂(a, upper, W(b, upper)) * ∂(a, lower, ∂(b, lower, η)))
        # two chains, one pair written through the metric
        @test both(∂(a, upper, ∂(b, upper, η)) * W(c, lower) * ∂(c, upper, ∂(a, lower, η)) * ∂(b, lower, φ) -
                   ∂(a, upper, ∂(b, upper, η)) * W(c, upper) * ∂(c, lower, ∂(d, upper, η)) * ∂(b, lower, φ) * g(a, lower, d, lower))
        # with a free index on the chain
        @test both(∂(a, lower, ∂(y, lower, φ)) * ∂(a, upper, φ) - ∂(y, lower, ∂(b, upper, φ)) * ∂(a, upper, φ) * g(a, lower, b, lower))
        # but not something it is not
        @test !isZeroTens(simplify(∂(a, upper, W(b, lower)) * ∂(b, upper, ∂(a, lower, η)) - ∂(a, upper, W(b, upper)) * ∂(a, lower, ∂(b, lower, φ))))
        # a metric depending on x hides in ∂^a: such partials do not swap
        metric_function!(st, x)
        @test !isZeroTens(simplify(∂(a, upper, ∂(b, lower, φ)) - ∂(b, lower, ∂(a, upper, φ))))
        @test !isZeroTens(hard_simplify(∂(a, upper, ∂(b, lower, φ)) - ∂(b, lower, ∂(a, upper, φ))))
        metric_function!(st)
        @test both(∂(a, upper, ∂(b, lower, φ)) - ∂(b, lower, ∂(a, upper, φ)))
    end
    # odd partials anticommute: zero against a symmetric tensor, not an antisymmetric one
    let Sθ = IndexSet("pc_θ", 2, upper, EpsilonTensor, fermionic)
        α, β = Index(["pc_α", "pc_β"], Sθ)
        θ = Coordinate("pc_θ", Sθ)
        Φ = Tensor("pc_Φ", [θ])
        𝔡(i, p, T) = Partial("𝔡", θ, i => p)(T)
        @test isZeroTens(simplify(SymmetricTensor("pc_S", [α => upper, β => upper]) * 𝔡(α, lower, 𝔡(β, lower, Φ))))
        @test isZeroTens(hard_simplify(SymmetricTensor("pc_S", [α => upper, β => upper]) * 𝔡(α, lower, 𝔡(β, lower, Φ))))
        @test !isZeroTens(simplify(AntisymmetricTensor("pc_A", [α => upper, β => upper]) * 𝔡(α, lower, 𝔡(β, lower, Φ))))
        @test !isZeroTens(hard_simplify(AntisymmetricTensor("pc_A", [α => upper, β => upper]) * 𝔡(α, lower, 𝔡(β, lower, Φ))))
    end
    end

    # ≅ simplifies where the structures do not match, terms and expressions alike, and changes neither argument
    @testset "≅ sees through metrics, deltas, gammas and derivatives" begin
        let S = IndexSet("cg_st", 4, upper), Sα = IndexSet("cg_sp", 2, EpsilonTensor, fermionic), up = upper, lo = lower
            a, b, c, d = Index(["cg_a", "cg_b", "cg_c", "cg_d"], S)
            α, β = Index(["cg_α", "cg_β"], Sα)
            x = Coordinate("cg_x", S)
            A(i, l=lo) = Tensor("cg_A", i => l, x)
            B(i, l=lo) = Tensor("cg_B", i => l, x)
            φ = Tensor("cg_φ", x)
            F(i, j) = AntisymmetricTensor("cg_F", [i => lo, j => lo])
            R(i, j, k, l) = RiemannTensor("cg_R", [i => lo, j => lo, k => lo, l => lo])
            ψ(i, l) = Tensor("cg_ψ", i => l)
            χ(i, l) = Tensor("cg_χ", i => l)
            ∂(i, T) = Partial("∂", T, x, i => lo)
            E(t) = TensorExpression(t)
            for (p, q) in ((A(a, up) * B(a), A(a) * B(a, up)), (Metric(a => up, b => up) * A(b), A(a, up)),
                           (KroneckerDelta(a => up, b => lo) * A(b, up), A(a, up)),
                           (Gamma(a => up) * Gamma(b => up) * Gamma(a => lo), -2 * E(Gamma(b => up))),
                           (∂(a, A(b) * φ), ∂(a, A(b)) * φ + A(b) * ∂(a, φ)), (∂(a, φ * φ), 2 * φ * ∂(a, φ)),
                           (R(a, b, c, d) + R(a, c, d, b), -1 * E(R(a, d, b, c))),
                           (ψ(α, up) * χ(α, lo), -1 * E(ψ(α, lo) * χ(α, up))))
                sp, sq = string(p), string(q)
                @test p ≅ q && q ≅ p && E(p) ≅ E(q) && cong(p, q)
                @test !(p ≅ 2 * E(q)) && !(E(p) ≅ -1 * E(q))
                @test string(p) == sp && string(q) == sq
            end
            # a sign, the order of matrices, the fields of a derivative
            for (p, q) in ((F(a, b) * A(b, up), F(b, a) * A(b, up)), (ψ(α, lo) * χ(β, lo), χ(β, lo) * ψ(α, lo)),
                           (Gamma(a => up) * Gamma(b => up), Gamma(b => up) * Gamma(a => up)), (∂(a, A(b)), ∂(b, A(a))),
                           (ψ(α, up) * χ(α, lo), ψ(α, lo) * χ(α, up)))
                @test !(p ≅ q) && !(E(p) ≅ E(q))
            end
            # other free indices, or the same at another level: false, not an error
            for (p, q) in ((A(a), A(b)), (A(a) * φ, A(b) * φ), (A(a) * φ, A(a, up) * φ), (A(a), φ))
                @test !(p ≅ q) && !(E(p) ≅ E(q)) && !(E(p) ≅ q)
            end
            @test SymmetricTensor("cg_S", [a => up, b => up]) * F(a, b) ≅ zero() && !(A(a) ≅ zero())
        end
    end

end
