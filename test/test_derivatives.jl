@testset "Derivatives and Calculus" begin

    #setup
    if 1 == 1
        flavour_indices = IndexSet("flavour", 2, upper,fermionic)
        spacetime_indices = IndexSet("spacetime", 4, upper)
       @indices λ:τ ∈ spacetime_indices
       @indices i:z ∈ flavour_indices
        x = Coordinate("x", [spacetime_indices])
        θ = Coordinate("θ", [flavour_indices])
    end
    ###############################################
    ### begin test cases
    ###############################################

    ###############################################
    #streamlined deriv rego
    @test_nowarn D=PartialDerivative("∂", x,μ=>lower)
    X=Tensor("X",x,ν=>upper)
    res=KroneckerDelta(μ=>lower,ν=>upper)
    @action D(X)=res
    #basic check registration worked
    @test apply_derivative(D(X))==res
    @test res==apply_derivative(D(X))

    #shorthand Partial
    D=Partial("∂", x,ρ=>lower)
    X=Tensor("X",x,σ=>upper)
    res=Delta(ρ=>lower,σ=>upper)
    #test that deriv works symbolically on the basis
    @test apply_derivative(D(X))==res


    ###############################################
    #basic product rule on a multivar polynomial
    eq=(SymmetricTensor("A", [μ => lower, ν => lower])*
    Tensor("X", [μ => upper], x)*Tensor("X", [ν => upper], x)
    +Tensor("B", [μ => lower])*Tensor("X", [μ => upper], x)
    +Tensor("C"))

    derivedeq=(2*SymmetricTensor("A", [μ => lower, ρ => lower])*
    Tensor("X", [μ => upper], x)
    +Tensor("B", [ρ=> lower]))
    @test Alakazam.simplify(apply_derivative(D(eq)))==derivedeq

    @test (simplify(D(X));true)

    ###############################################
    #nested partials compare up to any allowed reordering of the chain, not one swap at a time,
    #whatever the chain acts on
    ∂dv(i, T) = PartialDerivative("∂", T, [x], [i])
    ∂θv(i, T) = PartialDerivative("∂", T, [θ], [i])
    Xs, Ys, Zs = Tensor("X", x), Tensor("Y", x), Tensor("Z", x)
    #deep enough that single swaps no longer connect every ordering
    @test isZeroTens(simplify(∂dv(λ => lower, ∂dv(μ => lower, ∂dv(ν => lower, ∂dv(ρ => lower, Xs)))) -
                              ∂dv(ρ => lower, ∂dv(ν => lower, ∂dv(μ => lower, ∂dv(λ => lower, Xs))))))
    box2 = ∂dv(μ => lower, ∂dv(ν => lower, ∂dv(μ => upper, ∂dv(ν => upper, Xs))))
    @test isZeroTens(simplify(box2 - ∂dv(ν => upper, ∂dv(μ => upper, ∂dv(ν => lower, ∂dv(μ => lower, Xs))))))
    #a single term stays a single term, rather than an average of its orderings
    let s = summands(simplify(box2))
        @test length(s) == 1 && isequal(s[1][1], 1)
    end
    #the root is an arbitrary expression
    @test isZeroTens(simplify(∂dv(μ => lower, ∂dv(ν => lower, Xs * Ys + Zs)) - ∂dv(ν => lower, ∂dv(μ => lower, Ys * Xs + Zs))))
    #and may hold chains of its own
    @test isZeroTens(simplify(∂dv(μ => lower, Ys * ∂dv(ν => lower, ∂dv(λ => lower, Xs))) -
                              ∂dv(μ => lower, Ys * ∂dv(λ => lower, ∂dv(ν => lower, Xs)))))
    #fermionic partials anticommute
    ψs = Tensor("ψ", [x, θ])
    @test isZeroTens(simplify(∂θv(i => lower, ∂θv(j => lower, ψs)) + ∂θv(j => lower, ∂θv(i => lower, ψs))))
    @test !isZeroTens(simplify(∂θv(i => lower, ∂θv(j => lower, ψs)) - ∂θv(j => lower, ∂θv(i => lower, ψs))))
    #and a bosonic one commutes past them
    @test isZeroTens(simplify(∂dv(μ => lower, ∂θv(i => lower, ψs)) - ∂θv(i => lower, ∂dv(μ => lower, ψs))))
    #reorderings that are equal hash alike, as merging relies on
    let p = ∂dv(λ => lower, ∂dv(μ => lower, ∂dv(ν => lower, Xs))), q = ∂dv(ν => lower, ∂dv(λ => lower, ∂dv(μ => lower, Xs)))
        @test p == q && hash(p) == hash(q)
    end
    #and symmetrise_partials puts both orders of a chain in the same canonical one
    @test symmetrise_partials(∂dv(μ => lower, ∂dv(ρ => lower, Tensor("A", [ν => lower], x)))) ==
          symmetrise_partials(∂dv(ρ => lower, ∂dv(μ => lower, Tensor("A", [ν => lower], x))))

    ###############################################
    # apply_derivative on a single PRODUCT, not a sum. `TensorTerm` matched no
    # method, so an identity written as one product raised a MethodError while
    # the same identity written as a difference went through.
    p = Tensor("p", x)
    q = Tensor("q", x)
    Dm = Partial("∂", x, μ => lower)
    @test apply_derivative(p * Dm(q)) == p * Dm(q)
    Dn = Partial("∂", x, ν => lower)
    @test apply_derivative(Dm(p) * Dn(q)) == Dm(p) * Dn(q)
    # a metric or a delta alongside the derivative is the case that surfaced it
    @test (apply_derivative(Metric([μ => upper, ν => upper]) * Dm(q)); true)
    # a term with no derivative in it at all is returned unchanged
    @test apply_derivative(p * q) == p * q
    @test apply_derivative(p) == p
    # and the sum form keeps working, so the new methods shadow nothing
    @test apply_derivative(p * Dm(q) - p * Dm(q)) == zero()

    ###############################################
    # × renames apart from everything the other factor uses, inside its operands too: a derivative over
    # a sum shows only its first summand's indices, so a dummy in another summand was missed and only
    # met its twin when the derivative was expanded
    let fx = IndexSet("xd_flav", 2, upper, Metric), (id, jd) = Index(["id", "jd"], fx)
        Cd, Ed = Tensor("C", [id => upper], x), Tensor("E", [id => lower], x)
        inner = Tensor("F", x) + Cd * Ed
        prod_ = TensorExpression(Tensor("A", [id => upper], x) * Tensor("B", [id => lower], x)) × Dm(inner)
        @test (apply_derivative(prod_); true)
        # and an operand's own dummies are renamed away from the operator's index, while its free ones
        # are what the operator contracts with
        Dj = Partial("∂", x, jd => lower)
        @test free_indices(Dj(Tensor("G", [jd => upper], x))) == free_indices(TensorExpression(1))
        @test (apply_derivative(TensorExpression(Dj(Tensor("C", [jd => upper], x) * Tensor("E", [jd => lower], x)))); true)
    end

    # a metric raising a derivative's own index must refresh THAT derivative's cached indices. The
    # refresh used to land on the factor after it, so ∂^b kept the cache of ∂_a: the term then had no
    # dummies, was never relabelled, and two equal terms never merged
    let s2 = IndexSet("c2_contract", (0, 2), lower)
        ka, kb, kc, kd = Index(["ka", "kb", "kc", "kd"], s2)
        kx = Coordinate("kx", [s2])
        kp = Tensor("kp", kx)
        Dk(i) = PartialDerivative("∂", kp, [kx], [i => lower])
        gu(i, j) = Metric([i => upper, j => upper])
        gl(i, j) = Metric([i => lower, j => lower])
        w = gu(kc, kd) * Dk(kc) * Dk(kd)
        @test isZeroTens(simplify(gu(ka, kb) * gl(ka, kb) * w - 2 * w))
        @test isZeroTens(simplify(gu(ka, kb) * (-2 * Dk(ka) * Dk(kb)) + gu(ka, kb) * gl(ka, kb) * w))
        let tt = summands(Alakazam.contract_metrics(TensorExpression(gu(ka, kb) * Dk(ka) * Dk(kb)), Metric))[1][2]
            @test all(t -> indices(t) == op_indices(t), terms(tt))
            @test length(dummies(tt)) == 1
        end
    end

    # rules hold only for what they were declared on: X(x) not X(x,y), derivatives along x not y
    let rst = IndexSet("rd_st", 3, upper, Metric)
        rμ, rν = Index(["rd_μ", "rd_ν"], rst)
        rx, ry = Coordinate("rd_x", rst), Coordinate("rd_y", rst)
        r∂ = Partial("∂", rx, rμ => lower)
        rZ = 2 * Tensor("rd_Z", [rμ => lower], rx)
        @action r∂(Tensor("rd_X", rx)) = rZ
        @test isZeroTens(simplify(apply_derivative(r∂(Tensor("rd_X", rx))) - rZ))
        @test !isZeroTens(simplify(apply_derivative(r∂(Tensor("rd_X", [rx, ry]))) - rZ))
        # separate expansions for the same name along x and along y
        r𝒟x, r𝒟y = Derivative("rd_𝒟", [rx], [rμ => lower]), Derivative("rd_𝒟", [ry], [rμ => lower])
        @covariant r𝒟x = 2 * Partial("∂", rx, rμ => lower)
        @covariant r𝒟y = 3 * Partial("∂", ry, rμ => lower)
        rT = Tensor("rd_T", [rx, ry])
        @test isZeroTens(simplify(expand_derivative(TensorExpression(r𝒟x(rT))) - 2 * Partial("∂", rx, rμ => lower)(rT)))
        @test isZeroTens(simplify(expand_derivative(TensorExpression(r𝒟y(rT))) - 3 * Partial("∂", ry, rμ => lower)(rT)))
        # registered with a lower index, used for the upper: 𝒟^μ = g^{μν}𝒟_ν
        rup = expand_derivative(TensorExpression(Derivative("rd_𝒟", [rx], [rμ => upper])(rT)))
        @test isZeroTens(simplify(rup - 2 * Partial("∂", rx, rμ => upper)(rT)))
        # derivatives along x commute, those along y have no relation
        rDx(i) = Derivative("rd_D", [rx], [i => lower]); rDy(i) = Derivative("rd_D", [ry], [i => lower])
        @commutator [rDx(rμ), rDx(rν)] = 0
        @test isZeroTens(simplify(commute(rDx(rμ)(rDx(rν)(rT))) - rDx(rν)(rDx(rμ)(rT))))
        @test !isZeroTens(simplify(commute(rDy(rμ)(rDy(rν)(rT))) - rDy(rν)(rDy(rμ)(rT))))
    end

    # two derivatives in one term, 𝒟_μ = C_μ^ν ∂_ν, expand with different dummies
    let est = IndexSet("ed_st", 3, upper, Metric)
        eμ, eν, eρ, eσ = Index(["ed_μ", "ed_ν", "ed_ρ", "ed_σ"], est)
        ex = Coordinate("ed_x", est)
        e𝒟(i) = Derivative("ed_𝒟", [ex], [i => lower])
        eC(i, j) = Tensor("ed_C", [i => lower, j => upper], ex)
        @covariant e𝒟(eμ) = eC(eμ, eν) * Partial("∂", ex, eν => lower)
        eX, eY = Tensor("ed_X", ex), Tensor("ed_Y", ex)
        eE = TensorExpression(e𝒟(eμ)(eX) * e𝒟(eρ)(eY))
        expected = eC(eμ, eν) * Partial("∂", ex, eν => lower)(eX) * eC(eρ, eσ) * Partial("∂", ex, eσ => lower)(eY)
        @test isZeroTens(simplify(expand_derivative(eE) - expected))
        @test isZeroTens(simplify(expand_derivative(copy(eE), e𝒟(eμ), TensorExpression(eC(eμ, eν) * Partial("∂", ex, eν => lower))) - expected))
        # nested, its indices contracted outside: the sum with a scalar holds
        eA = Tensor("ed_A", [eμ => upper, eρ => upper], ex)
        eN = eA * e𝒟(eμ)(e𝒟(eρ)(eX)) + eX * eY
        nested = eA * eC(eμ, eν) * Partial("∂", ex, eν => lower)(eC(eρ, eσ) * Partial("∂", ex, eσ => lower)(eX)) + eX * eY
        @test isZeroTens(simplify(expand_derivative(TensorExpression(eN)) - nested))
        # one inside a later factor avoids the earlier factors' dummies
        eκ, eτ = Index(["ed_κ", "ed_τ"], est)
        eL = TensorExpression(e𝒟(eμ)(eX) * e𝒟(eρ)(e𝒟(eσ)(eY)))
        later = eC(eμ, eν) * Partial("∂", ex, eν => lower)(eX) *
                eC(eρ, eκ) * Partial("∂", ex, eκ => lower)(eC(eσ, eτ) * Partial("∂", ex, eτ => lower)(eY))
        @test isZeroTens(simplify(expand_derivative(eL) - later))
        @test isZeroTens(simplify(expand_derivative(copy(eL), e𝒟(eμ), TensorExpression(eC(eμ, eν) * Partial("∂", ex, eν => lower))) - later))
        # two summed indices of another set, 𝒢_μ = A_{μpq}B^{pq}
        pst = IndexSet("ed_pst", 3, upper, Metric)
        pp, pq = Index(["ed_p", "ed_q"], pst)
        eA2(i, p, q) = Tensor("ed_A2", [i => lower, p => lower, q => lower], ex)
        eB(p, q) = Derivative("ed_B", [ex], [p => upper, q => upper])
        e𝒢(i) = Derivative("ed_𝒢", [ex], [i => lower])
        eG = TensorExpression(e𝒢(eμ)(eX))
        @test isZeroTens(simplify(expand_derivative(copy(eG), e𝒢(eμ), TensorExpression(eA2(eμ, pp, pq) * eB(pp, pq))) -
                                  eA2(eμ, pp, pq) * eB(pp, pq)(eX)))
    end

    # an operator's own symmetry: sorting moves its indices, with the sign
    let ost = IndexSet("os_st", 4, lower, fermionic, SymplecticForm)
        oα, oβ = Index(["os_α", "os_β"], ost)
        ox = Coordinate("os_x", ost)
        oW = Tensor("os_W", ox)
        o𝒟(p, q) = Derivative("os_𝒟", ox, p => upper, q => upper, YoungTableau(fill(1, 2), [1, 2]))
        @test isZeroTens(simplify(o𝒟(oα, oβ)(oW) + o𝒟(oβ, oα)(oW)))
        @test isZeroTens(simplify(sort(TensorExpression(o𝒟(oβ, oα)(oW))) + o𝒟(oα, oβ)(oW)))
        # at the default level too, and through the form: ϵ_{απ}ϵ_{βλ}𝒟^{λπ} = 𝒟_{βα}
        oλ, oπ = Index(["os_λ", "os_π"], ost)
        o𝒟l(p, q) = Derivative("os_𝒟", ox, p => lower, q => lower, YoungTableau(fill(1, 2), [1, 2]))
        @test isZeroTens(simplify(o𝒟l(oβ, oα)(oW) + o𝒟l(oα, oβ)(oW)))
        ω(p, q) = SymplecticForm([p => lower, q => lower])
        @test isZeroTens(simplify(ω(oα, oπ) * ω(oβ, oλ) * o𝒟(oλ, oπ)(oW) + ω(oα, oλ) * ω(oβ, oπ) * o𝒟(oλ, oπ)(oW)))
        # a Young projection moves indices with its slots: 𝒟^{αβ}A_{βα} = -𝒟^{αβ}A_{αβ}
        oA(p, q) = Tensor("os_A", [p => lower, q => lower], ox)
        d = TensorExpression(o𝒟(oβ, oα)(oW))
        @test isZeroTens(simplify(young_projection(d) - d)) && isZeroTens(simplify(multiterm_reduce(d) - d))
        @test isZeroTens(hard_simplify(o𝒟(oα, oβ)(oW) * oA(oα, oβ) + o𝒟(oα, oβ)(oW) * oA(oβ, oα)))
        v = o𝒟(oλ, oπ)(oW)
        δ1 = apply_derivative(VariationalDerivative(o𝒟(oα, oβ)(oW) * oA(oα, oβ), v))
        δ2 = apply_derivative(VariationalDerivative(-1 * o𝒟(oβ, oα)(oW) * oA(oα, oβ), v))
        @test isZeroTens(hard_simplify(δ1 - δ2))
    end

    # an action with a pair of its own, acting twice in one term
    let ast = IndexSet("aa_st", 4, lower, fermionic, SymplecticForm)
        aα, aβ, aγ, aδ, aλ, aπ = Index(["aa_α", "aa_β", "aa_γ", "aa_δ", "aa_λ", "aa_π"], ast)
        ax = Coordinate("aa_x", ast)
        aW = Tensor("aa_W", ax)
        aψ(p) = Tensor("aa_ψ", [p => lower], ax)
        a∇(p) = Derivative("aa_∇", ax, p => lower)
        a𝒟(p, q) = Derivative("aa_𝒟", ax, p => upper, q => upper)
        @action a∇(aα)(aψ(aβ)) = SymplecticForm([aα => lower, aλ => lower]) * SymplecticForm([aβ => lower, aπ => lower]) *
                                  a𝒟(aλ, aπ)(aW)
        two = apply_derivative(TensorExpression(a∇(aγ)(aψ(aα)) * a∇(aδ)(aψ(aβ))))
        @test length(dummies(two)) == 4
        @test apply_derivative(a∇(aδ)(a∇(aγ)(aψ(aα) * aψ(aβ)))) isa TensorExpression
    end

    # a field's trace ψ^β{}_β takes the field's rule, renamed apart and joined again
    let tst = IndexSet("trc_st", 4, lower, fermionic, SymplecticForm)
        tα, tβ, tγ, tδ = Index(["trc_α", "trc_β", "trc_γ", "trc_δ"], tst)
        tx = Coordinate("trc_x", tst)
        tψ(p, q) = Tensor("trc_ψ", [p => upper, q => lower], tx)
        tχ(p, q, r) = Tensor("trc_χ", [p => lower, q => lower, r => lower], tx)
        t∇(p) = Derivative("trc_∇", tx, p => lower)
        tY = Derivative("trc_Y", tx)
        add_derivative_action(t∇(tα), tψ(tβ, tγ), SymplecticForm([tβ => upper, tδ => upper]) * tχ(tα, tδ, tγ))
        add_derivative_action(tY, tψ(tβ, tγ), -1 * tψ(tβ, tγ))
        same(p, q) = isZeroTens(simplify(TensorExpression(p) - TensorExpression(q)))
        @test same(apply_derivative(TensorExpression(t∇(tα)(tψ(tβ, tβ)))), SymplecticForm([tβ => upper, tδ => upper]) * tχ(tα, tδ, tβ))
        @test same(apply_derivative(TensorExpression(tY(tψ(tβ, tβ)))), -1 * tψ(tβ, tβ))
    end

    # a second action written on other indices is stored on the first's, clashes renamed
    let sst = IndexSet("sa_st", 4, lower, fermionic, SymplecticForm), ssu = IndexSet("sa_su", 2, upper, EpsilonTensor)
        sα, sβ, sγ, sκ, sρ, sτ, sζ, sμ = Index(["sa_α", "sa_β", "sa_γ", "sa_κ", "sa_ρ", "sa_τ", "sa_ζ", "sa_μ"], sst)
        si, sj, sk = Index(["sa_i", "sa_j", "sa_k"], ssu)
        sx = Coordinate("sa_x", sst)
        ω(p, q) = SymplecticForm([p => lower, q => lower])
        ε(p, q) = EpsilonTensor([p => upper, q => upper])
        sW = Tensor("sa_W", sx)
        sλ(i, p) = Tensor("sa_λ", [i => upper, p => lower], sx)
        sF(p, q) = Tensor("sa_F", [p => lower, q => lower], sx, YoungTableau([2], [1, 2]))
        sG(p) = Tensor("sa_G", [p => lower], sx)
        s∇(i, p) = Derivative("sa_∇", sx, i => upper, p => lower)
        s𝒟(p, q) = Derivative("sa_𝒟", sx, p, q, YoungTableau([1, 1], [1, 2]))
        same(p, q) = isZeroTens(simplify(TensorExpression(p) - TensorExpression(q)))
        @action s∇(si, sα)(sW) = im * sλ(si, sα)
        # the result's own pair α, where κ is stored as α
        @test @action s∇(si, sκ)(sF(sβ, sγ)) = ω(sβ, sκ) * s𝒟(sα => upper, sγ => lower)(sλ(si, sα))
        # the operand's free α, where κ is stored as α
        @test @action s∇(si, sκ)(sG(sα)) = ω(sα, sκ) * sW
        # the operand's free i and α, where j and κ are stored as i and α
        @test @action s∇(sj, sκ)(sλ(si, sα)) = ε(si, sj) * ω(sα, sκ) * sW + ε(si, sj) * s𝒟(sρ => upper, sα => lower)(sF(sρ, sκ))
        @test same(apply_derivative(TensorExpression(s∇(sk, sρ)(sF(sτ, sζ)))), ω(sτ, sρ) * s𝒟(sμ => upper, sζ => lower)(sλ(sk, sμ)))
        @test same(apply_derivative(TensorExpression(s∇(sk, sρ)(sG(sτ)))), ω(sτ, sρ) * sW)
        @test same(apply_derivative(TensorExpression(s∇(sk, sρ)(sλ(sj, sτ)))),
                   ε(sj, sk) * ω(sτ, sρ) * sW + ε(sj, sk) * s𝒟(sμ => upper, sτ => lower)(sF(sμ, sρ)))
        @test same(apply_derivative(TensorExpression(s∇(sk, sρ)(sW))), im * sλ(sk, sρ))
    end

    # name clashes: a rule's pair with an applied index or an outer derivative's; an operator on a
    # coefficient in a relation, or in a rule's result
    let bst = IndexSet("bb_st", 4, lower, fermionic, SymplecticForm)
        bα, bβ, bγ, bδ = Index(["bb_α", "bb_β", "bb_γ", "bb_δ"], bst)
        bx = Coordinate("bb_x", bst)
        bW = Tensor("bb_W", bx)
        bF(p, q) = Tensor("bb_F", [p => lower, q => lower], bx)
        bψ(p) = Tensor("bb_ψ", [p => lower], bx)
        bχ(p) = Tensor("bb_χ", [p => lower], bx)
        b∇(p) = Derivative("bb_∇", bx, p => lower)
        b𝒟(p) = Derivative("bb_𝒟", bx, p => lower)
        @action b∇(bα)(bψ(bβ)) = KroneckerDelta([bγ => upper, bα => lower]) * bF(bγ, bβ)      # γ: the rule's own pair
        @test isZeroTens(simplify(apply_derivative(TensorExpression(b∇(bβ)(bψ(bγ)))) - bF(bβ, bγ)))
        @test isZeroTens(simplify(apply_derivative(TensorExpression(b∇(bγ)(b∇(bβ)(bψ(bα))))) - b∇(bγ)(bF(bβ, bα))))
        r = Alakazam.set_operand_deep!(TensorExpression(b𝒟(bα)(bW) * b∇(bβ)), TensorExpression(bχ(bδ)))
        @test isZeroTens(simplify(r - b𝒟(bα)(bW) * b∇(bβ)(bχ(bδ))))
        # filled in a copy, the caller's operator unchanged
        pl = b𝒟(bβ)
        r = Alakazam.set_operand_deep!(TensorExpression(bW * b∇(bγ)(pl)), TensorExpression(bχ(bδ)))
        @test isZeroTens(simplify(r - bW * b∇(bγ)(b𝒟(bβ)(bχ(bδ))))) && isZeroTens(operand(pl))
        @action b∇(bα)(bχ(bβ)) = b𝒟(bα)(bψ(bβ))
        r = apply_derivative(TensorExpression(b∇(bγ)(bχ(bδ))))
        @test isZeroTens(simplify(r - b𝒟(bγ)(bψ(bδ))))
    end

    # a rule's pair in a later summand of an operand is renamed apart too (threw OverusedIndices)
    let pst = IndexSet("pa_st", 4, lower, fermionic, SymplecticForm)
        pα, pβ, pγ, pδ = Index(["pa_α", "pa_β", "pa_γ", "pa_δ"], pst)
        px = Coordinate("pa_x", pst)
        pW = Tensor("pa_W", px)
        pA(p) = Tensor("pa_A", [p => lower], px)
        pF(p, q) = Tensor("pa_F", [p => lower, q => lower], px)
        pV(p) = Tensor("pa_V", [p => upper], px)
        pψ(p) = Tensor("pa_ψ", [p => lower], px)
        p∇(p) = Derivative("pa_∇", px, p => lower)
        p𝒟(p) = Derivative("pa_𝒟", px, p => lower)
        @action p∇(pα)(pψ(pβ)) = p𝒟(pα)(pA(pβ) * pW + pF(pγ, pβ) * pV(pγ))
        @test isempty(Alakazam.dummies(first(summands(operand(p𝒟(pα)(pA(pβ) * pW + pF(pγ, pβ) * pV(pγ)))))[2]))
        r = apply_derivative(TensorExpression(p∇(pβ)(pψ(pγ))))
        @test isZeroTens(simplify(r - p𝒟(pβ)(pA(pγ) * pW + pF(pδ, pγ) * pV(pδ))))
    end

    # an action applies at the other level through the metric; an operand's index does not pass a
    # derivative its metric depends on, the derivative's own does
    let ls = IndexSet("lv_s", 4, lower, fermionic, SymplecticForm), lu = IndexSet("lv_u", 2, upper, EpsilonTensor)
        α, β, q1, q2 = Index(["lv_α", "lv_β", "lv_q1", "lv_q2"], ls)
        i, j, r1, r2 = Index(["lv_i", "lv_j", "lv_r1", "lv_r2"], lu)
        θ = Coordinate("lv_θ", ls)
        W = Tensor("lv_W", θ)
        ψ(p, q) = Tensor("lv_ψ", [p, q], θ)
        F(p, q) = Tensor("lv_F", [p, q], θ, YoungTableau([2], [1, 2]))
        N(p, q) = Derivative("lv_N", θ, p, q)
        𝒟(p, q) = Derivative("lv_𝒟", θ, p, q, YoungTableau([1, 1], [1, 2]))
        @action N(i => upper, α => lower)(ψ(j => upper, β => lower)) =
            SymplecticForm([α => lower, β => lower]) * EpsilonTensor([i => upper, j => upper]) * W +
            F(α => lower, β => lower) * EpsilonTensor([i => upper, j => upper]) + EpsilonTensor([i => upper, j => upper]) * 𝒟(α => lower, β => lower)(W)
        function bridge(p, to, q)
            p[2] == to && return (1, p)
            g = Alakazam.generate_metric(p, q => op_pos(to))
            return ((g isa AntisymMetricSuperType ? antisym_contraction(g, 2) : 1) * g, q => to)
        end
        for lv in ((lower, upper, lower, upper), (upper, upper, upper, lower), (lower, lower, upper, upper))
            (b1, ni) = bridge(i => lv[1], upper, r1); (b2, nα) = bridge(α => lv[2], lower, q1)
            (b3, nj) = bridge(j => lv[3], upper, r2); (b4, nβ) = bridge(β => lv[4], lower, q2)
            want = b1 * b2 * b3 * b4 * apply_derivative(TensorExpression(N(ni, nα)(ψ(nj, nβ))))
            @test isZeroTens(simplify(apply_derivative(TensorExpression(N(i => lv[1], α => lv[2])(ψ(j => lv[3], β => lv[4])))) - want))
        end
        # a rule's own pair is not read turned over: over the form that costs a sign
        N1(p) = Derivative("lv_N1", θ, p)
        χ(p) = Tensor("lv_χ", [p], θ)
        @action N1(α => upper)(χ(α => lower)) = W
        @test isZeroTens(simplify(apply_derivative(TensorExpression(N1(β => upper)(χ(β => lower)))) - W))
        r = apply_derivative(TensorExpression(N1(β => lower)(χ(β => upper))))
        @test isZeroTens(simplify(r + W)) || isZeroTens(simplify(r - N1(β => lower)(χ(β => upper))))
        ll = IndexSet("lv_l", 4, upper, Metric)
        p, s = Index(["lv_p", "lv_s2"], ll)
        x = Coordinate("lv_x", ll)
        metric_function!(ll, x)
        ∂(r) = PartialDerivative("lv_∂", x, r)
        B(r) = Tensor("lv_B", [r], x)
        C(r, t) = Tensor("lv_C", [r, t], x)
        @action ∂(p => lower)(B(s => upper)) = C(p => lower, s => upper)
        @test isZeroTens(simplify(apply_derivative(TensorExpression(∂(p => lower)(B(s => lower)))) - ∂(p => lower)(B(s => lower))))
        @test isZeroTens(simplify(apply_derivative(TensorExpression(∂(p => upper)(B(s => upper)))) - C(p => upper, s => upper)))
    end

    # hard_simplify through a nested derivative's symmetry and a pair turned at the form's sign; not
    # without the symmetry, at the other sign, or past a derivative the form depends on
    let hs = IndexSet("hm_s", 4, lower, fermionic, SymplecticForm), hu = IndexSet("hm_u", 2, upper, EpsilonTensor)
        α, β, γ, δ, ε, ζ, κ, π, τ = Index(["hm_α", "hm_β", "hm_γ", "hm_δ", "hm_ε", "hm_ζ", "hm_κ", "hm_π", "hm_τ"], hs)
        i, j, k = Index(["hm_i", "hm_j", "hm_k"], hu)
        θ = Coordinate("hm_θ", hs)
        up, lo = upper, lower
        W = Tensor("hm_W", θ)
        λ(a, b) = Tensor("hm_λ", [a, b], θ)
        𝒟(a, b) = Derivative("hm_𝒟", θ, a, b, YoungTableau([1, 1], [1, 2]))
        N(a, b) = Derivative("hm_N", θ, a, b)
        Dλ(a, b, l, s) = 𝒟(a, b)(λ(l, s))
        vanishes(e) = isZeroTens(hard_simplify(TensorExpression(e)))
        # the inner 𝒟's slots swapped; one without the symmetry
        @test vanishes(λ(i => up, β => lo) * 𝒟(β => up, τ => lo)(𝒟(α => up, τ => up)(λ(j => up, α => lo))) +
                       λ(i => up, β => lo) * 𝒟(β => up, δ => lo)(𝒟(δ => up, τ => up)(λ(j => up, τ => lo))))
        @test vanishes(λ(i => up, β => lo) * λ(j => up, α => lo) * 𝒟(β => up, τ => lo)(𝒟(α => up, τ => up)(W)) +
                       λ(i => up, β => lo) * λ(j => up, π => lo) * 𝒟(β => up, γ => lo)(𝒟(γ => up, π => up)(W)))
        @test !vanishes(λ(i => up, β => lo) * 𝒟(β => up, τ => lo)(N(α => up, τ => up)(λ(j => up, α => lo))) +
                        λ(i => up, β => lo) * 𝒟(β => up, δ => lo)(N(δ => up, τ => up)(λ(j => up, τ => lo))))
        # two 𝒟's joined at opposite levels, both swapped and the pair turned
        X = Dλ(δ => up, π => up, i => up, ζ => lo) * Dλ(ζ => up, δ => lo, j => up, π => lo)
        Y = Dλ(α => up, δ => lo, i => up, ε => lo) * Dλ(δ => up, ε => up, j => up, α => lo)
        @test vanishes(X + Y) && !vanishes(X - Y)
        # one 𝒟 and a pair of the other set turned over between two λ's
        X1 = λ(i => up, τ => lo) * λ(k => lo, κ => lo) * λ(k => up, α => up) * Dλ(κ => up, τ => up, j => up, α => lo)
        Y1 = λ(i => up, κ => lo) * λ(k => lo, ζ => up) * λ(k => up, π => lo) * Dλ(κ => up, π => up, j => up, ζ => lo)
        @test vanishes(X1 + Y1) && !vanishes(X1 - Y1)
        # and the pair into the second's operand turned too
        Z = 𝒟(α => lo, δ => lo)(λ(i => up, ε => lo)) * 𝒟(δ => up, ε => up)(λ(j => up, α => up))
        @test vanishes(X - Z)
        # a form depending on θ does not pass 𝒟; the pair between two 𝒟's slots still turns
        metric_function!(hs, θ)
        @test !vanishes(X - Z) && vanishes(X + Y)
        metric_function!(hs)
    end

    # actions through indices: [∇_a, ∇_b]V^c = R^c_{dab}V^d plus a torsion, and
    # M_{αβ}ψ_γ = ½(ε_{γα}ψ_β + ε_{γβ}ψ_α); the dual on the other level, contractions left alone
    let st = IndexSet("ia_st", 4, upper, Metric), sp = IndexSet("ia_sp", 4, lower, fermionic, SymplecticForm)
        a, b, c, d, e, f = Index(["ia_a", "ia_b", "ia_c", "ia_d", "ia_e", "ia_f"], st)
        α, β, γ, δ, ϵ1 = Index(["ia_α", "ia_β", "ia_γ", "ia_δ", "ia_ϵ1"], sp)
        x, θ = Coordinate("ia_x", st), Coordinate("ia_θ", sp)
        up, lo = upper, lower
        ∇(i, T) = Derivative("ia_∇", x, i)(T)
        ∇0(i) = Derivative("ia_∇", x, i)
        V(i) = Tensor("ia_V", [i], x)
        W(i) = Tensor("ia_W", [i], x)
        φ = Tensor("ia_φ", x)
        R(i, j, k, l) = Tensor("ia_R", [i, j, k, l], x)
        Tor(i, j, k) = Tensor("ia_Tor", [i, j, k], x, YoungTableau([1, 1], [2, 3]))
        same(p, q) = isZeroTens(simplify(TensorExpression(p) - TensorExpression(q)))
        Rv(i) = R(i => up, d => lo, a => lo, b => lo) * V(d => up)
        @test_throws ArgumentError add_index_action!(∇0(a => lo), V(c => up), V(c => up) * V(d => up) * W(d => lo))
        add_commutator!(1, ∇0(a => lo), ∇0(b => lo), -Tor(e => up, a => lo, b => lo) * ∇0(e => lo), V(c => up) => Rv(c))
        ∇∇(p, q, T) = ∇(p, ∇(q, T))
        tor(T) = Tor(e => up, a => lo, b => lo) * ∇(e => lo, T)
        @test same(commute(∇∇(a => lo, b => lo, V(c => up))), ∇∇(b => lo, a => lo, V(c => up)) + Rv(c) - tor(V(c => up)))
        @test same(commute(∇∇(a => lo, b => lo, W(c => lo))),
                   ∇∇(b => lo, a => lo, W(c => lo)) - R(d => up, c => lo, a => lo, b => lo) * W(d => lo) - tor(W(c => lo)))
        @test same(commute(∇∇(a => lo, b => lo, φ)), ∇∇(b => lo, a => lo, φ) - tor(φ))
        @test same(commute(∇∇(a => lo, b => lo, ∇(c => lo, φ))),
                   ∇∇(b => lo, a => lo, ∇(c => lo, φ)) - R(d => up, c => lo, a => lo, b => lo) * ∇(d => lo, φ) - tor(∇(c => lo, φ)))
        @test same(commute(∇∇(a => lo, b => lo, V(a => up))), ∇∇(b => lo, a => lo, V(a => up)) + Rv(a) - tor(V(a => up)))
        @test same(commute(∇∇(a => lo, b => lo, V(c => up) * W(c => lo))), ∇∇(b => lo, a => lo, V(c => up) * W(c => lo)) -
                                                                         tor(V(c => up) * W(c => lo)))
        @test same(commute(∇∇(a => up, b => lo, V(c => up))), ∇∇(b => lo, a => up, V(c => up)) +
                   Metric([a => up, e => up]) * (R(c => up, d => lo, e => lo, b => lo) * V(d => up) -
                                                 Tor(f => up, e => lo, b => lo) * ∇(f => lo, V(c => up))))
        M(p, q) = Derivative("ia_M", θ, p, q, YoungTableau([2], [1, 2]))
        N(p) = Derivative("ia_N", θ, p)
        ψ(p) = Tensor("ia_ψ", [p], θ)
        χ(p) = Tensor("ia_χ", [p], θ)
        ε(p, q) = SymplecticForm([p, q])
        Mχ(p, q, s) = (1 // 2) * (ε(s => lo, p => lo) * χ(q => lo) + ε(s => lo, q => lo) * χ(p => lo))
        add_index_action!(M(α => lo, β => lo), ψ(γ => lo), (1 // 2) * (ε(γ => lo, α => lo) * ψ(β => lo) + ε(γ => lo, β => lo) * ψ(α => lo)))
        act(t) = apply_derivative(TensorExpression(t))
        @test same(act(M(α => lo, β => lo)(χ(γ => lo))), Mχ(α, β, γ))
        @test same(act(M(α => lo, β => lo)(χ(γ => up))),
                   -(1 // 2) * (ε(δ => lo, α => lo) * KroneckerDelta([β => lo, γ => up]) +
                                ε(δ => lo, β => lo) * KroneckerDelta([α => lo, γ => up])) * χ(δ => up))
        @test isZeroTens(simplify(act(M(α => lo, β => lo)(χ(γ => up) * ψ(γ => lo)))))
        # and a trace within one tensor, passed by
        @test isZeroTens(act(M(α => lo, β => lo)(Tensor("ia_T2", [γ => up, γ => lo], θ))))
        @test same(act(M(α => lo, β => lo)(N(γ => lo)(χ(δ => lo)))),
                   (1 // 2) * (ε(γ => lo, α => lo) * N(β => lo)(χ(δ => lo)) + ε(γ => lo, β => lo) * N(α => lo)(χ(δ => lo)) +
                               ε(δ => lo, α => lo) * N(γ => lo)(χ(β => lo)) + ε(δ => lo, β => lo) * N(γ => lo)(χ(α => lo))))
        g = Alakazam.generate_metric(α => up, ϵ1 => up)
        @test same(act(M(α => up, β => lo)(χ(γ => lo))), antisym_contraction(g, 2) * g * Mχ(ϵ1, β, γ))
        # commute_right moves only the operators named; a relation's pairs kept apart from the rest
        A0(i) = Derivative("ia_A", x, i)
        B0(i) = Derivative("ia_B", x, i)
        O0(i) = Derivative("ia_O", x, i)
        add_commutator!(1, A0(a => lo), B0(b => lo), Tor(e => up, a => lo, b => lo) * ∇0(e => lo))
        moved(T) = B0(b => lo)(A0(a => lo)(T)) + Tor(f => up, a => lo, b => lo) * ∇(f => lo, T)
        pr(t) = product_rule(TensorExpression(t))
        OAB = O0(e => lo)(A0(a => lo)(B0(b => lo)(φ)))
        torcd = Tor(e => up, c => lo, d => lo) * ∇(e => lo, φ)
        @test same(pr(commute_right(OAB, "ia_A")), pr(O0(e => lo)(moved(φ))))
        @test same(pr(commute_right(OAB, "ia_O")), pr(OAB))
        @test same(pr(commute_right(torcd * A0(a => lo)(B0(b => lo)(φ)), "ia_A")), pr(torcd * moved(φ)))
        # a two-summand relation inside an operator: its pairs kept apart from the other factors
        C0(i) = Derivative("ia_C", x, i)
        D0(i) = Derivative("ia_D", x, i)
        add_commutator!(1, C0(a => lo), D0(b => lo), Tor(e => up, a => lo, b => lo) * ∇0(e => lo) +
                                                     V(f => up) * W(f => lo) * Tor(d => up, a => lo, b => lo) * ∇0(d => lo))
        VW = V(e => up) * W(e => lo)
        E = commute_right(VW * O0(c => lo)(C0(a => lo)(D0(b => lo)(φ))), "ia_C")
        Oc = only(t for t in terms(only(summands(TensorExpression(E)))[2]) if t isa Alakazam.DerivativeSuperType)
        @test all(s -> count(p -> p[1] == e, indices(s[2])) == 0, summands(operand(Oc)))
        @test same(pr(E), pr(VW * O0(c => lo)(D0(b => lo)(C0(a => lo)(φ)) + Tor(d => up, a => lo, b => lo) * ∇(d => lo, φ) +
                                              V(f => up) * W(f => lo) * Tor(d => up, a => lo, b => lo) * ∇(d => lo, φ))))
        # remove_commutator! in either order; the other relation stays
        @test get_commutator(A0(a => lo), B0(b => lo))[1] == 1
        remove_commutator!(B0(b => lo), A0(a => lo))
        @test get_commutator(A0(a => lo), B0(b => lo))[1] == 0 && get_commutator(C0(a => lo), D0(b => lo))[1] == 1
        @test same(pr(commute_right(OAB, "ia_A")), pr(OAB))
        remove_commutator!(C0(a => lo), D0(b => lo))
        @test get_commutator(C0(a => lo), D0(b => lo))[1] == 0
        remove_commutator!(C0(a => lo), D0(b => lo))        #taking back what is not there changes nothing
    end
    # a derivative given alone is worked out from the inside, as in an expression (arXiv:2210.00007)
    let nst = IndexSet("nd_st", 4, lower), (na, nb) = Index(["nd_a", "nd_b"], nst)
        nx = Coordinate("nd_x", [nst])
        nA = Tensor("nd_A", nx)
        nB = Tensor("nd_B", nx)
        N = PD("nd_∂", PD("nd_∂", nA * nB, [nx], [nb => lower]), [nx], [na => lower])
        @test isZeroTens(simplify(apply_derivative(N) - apply_derivative(TensorExpression(N))))
        @test length(summands(simplify(apply_derivative(N)))) == 4     #∂∂A B + ∂_aA ∂_bB + ∂_bA ∂_aB + A ∂∂B
    end
    # an antisymmetric field under a metric-compatible ∂: slots ordered by where they end, not by
    # dummy names, so ∂B_ab and -∂B_ba meet in one pass (arXiv:2212.00614)
    let gv = IndexSet("nd_gv", 4, (1, 3), upper, Metric), gx = Coordinate("nd_gx", gv)
        (ga, gb, gc, gd, gn, go) = Index(["nd_ga", "nd_gb", "nd_gc", "nd_gd", "nd_gn", "nd_go"], gv)
        lo, up = lower, upper
        d(X) = TensorExpression(Partial("nd_∂", gx, gn => lo)(X))
        B(p, q) = AntisymmetricTensor("nd_B", [p, q], gx)
        A(p, q, r) = AntisymmetricTensor("nd_A", [p, q, r], gx)
        h(p, q) = SymmetricTensor("nd_h", [p, q], gx)
        V(p) = Tensor("nd_V", [p])
        W(p) = Tensor("nd_W", [p])
        η(p, q) = Metric([p, q])
        z(E) = isZeroTens(simplify(E)) && isZeroTens(hard_simplify(E))
        @test z(d(B(ga => lo, gb => lo)) + d(B(gb => lo, ga => lo)))
        @test z(d(A(go => lo, gb => lo, ga => lo)) + d(A(go => lo, ga => lo, gb => lo)))
        @test z(d(A(go => up, gb => lo, ga => lo)) + d(A(go => up, ga => lo, gb => lo)))
        @test z(d(A(gb => lo, go => up, ga => lo)) + d(A(ga => lo, go => up, gb => lo)))
        @test z(d(B(ga => up, gb => lo)) + d(B(gb => lo, ga => up)))
        # other dummy names, and a metric outside the derivative
        @test z(V(gc => up) * W(gb => up) * d(B(gc => lo, gb => lo)) + V(ga => up) * W(gc => up) * d(B(gc => lo, ga => lo)))
        @test z(η(ga => up, gc => up) * d(B(gc => lo, gb => lo)) + d(B(gb => lo, ga => up)))
        @test z(η(ga => up, gc => up) * η(gb => up, go => up) * d(B(gc => lo, go => lo)) + d(B(gb => up, ga => up)))
        @test z(V(gc => up) * W(gb => up) * d(h(gc => lo, gb => lo)) - V(ga => up) * W(gc => up) * d(h(gc => lo, ga => lo)))
        # a dummy's other end on a factor with a symmetry of its own
        Fa(p, q) = AntisymmetricTensor("nd_F", [p, q])
        @test z(Fa(ga => up, gb => up) * d(B(ga => lo, gb => lo)) + Fa(gc => up, gd => up) * d(B(gd => lo, gc => lo)))
        @test z(Fa(ga => up, gc => up) * V(gb => up) * d(A(ga => lo, gb => lo, gc => lo)) +
                Fa(ga => up, gc => up) * V(gb => up) * d(A(gc => lo, gb => lo, ga => lo)))
        # what does not cancel is kept once, in one order
        for (E, F) in ((Fa(ga => up, gc => up) * V(gb => up) * d(A(ga => lo, gb => lo, gc => lo)) -
                        Fa(gb => up, gd => up) * V(gc => up) * d(A(gd => lo, gc => lo, gb => lo)),
                        2 * Fa(ga => up, gc => up) * V(gb => up) * d(A(ga => lo, gb => lo, gc => lo))),
                       (d(B(ga => lo, gb => lo)) - d(B(gb => lo, ga => lo)), 2 * d(B(ga => lo, gb => lo))),
                       (d(h(ga => lo, gb => lo)) + d(h(gb => lo, ga => lo)), 2 * d(h(ga => lo, gb => lo))),
                       (V(gc => up) * W(gb => up) * d(B(gc => lo, gb => lo)) - V(ga => up) * W(gc => up) * d(B(gc => lo, ga => lo)),
                        2 * V(ga => up) * W(gb => up) * d(B(ga => lo, gb => lo))))
            S = simplify(E)
            @test length(summands(S)) == 1 && isZeroTens(simplify(S - F))
            @test simplify(S) == S
        end
        @test simplify(d(B(gb => lo, ga => lo))) == simplify(-d(B(ga => lo, gb => lo)))
    end
    # derive takes a product, a tensor and a function as it takes their sum
    let ds = IndexSet("dv_st", 4, upper), dm = Index("dv_m", ds), dx = Coordinate("dv_x", ds)
        φ, ψ = Tensor("dv_φ", dx), Tensor("dv_ψ", dx)
        d = PD("∂", dx, dm => lower)
        for E in (d(φ * ψ) * φ, φ * ψ, φ, sin(φ), Trace(Gamma(dm => upper)))
            @test derive(E) == derive(TensorExpression(E))
        end
        @test isZeroTens(simplify(derive(d(φ * ψ) * φ) - (φ * φ * d(ψ) + φ * ψ * d(φ))))
    end
end