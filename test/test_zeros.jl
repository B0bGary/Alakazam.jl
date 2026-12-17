@testset "Terms that vanish" begin
    let st = IndexSet("tz_st", (1, 3), upper, Metric), ep = IndexSet("tz_ep", 2, upper, EpsilonTensor),
        sp = IndexSet("tz_sp", 2, upper, EpsilonTensor, fermionic), fl = IndexSet("tz_fl", 3, upper, Metric, fermionic)
        a, b, c = Index(["tz_a", "tz_b", "tz_c"], st)
        e1, e2, e3 = Index(["tz_e1", "tz_e2", "tz_e3"], ep)
        α, β, γ = Index(["tz_α", "tz_β", "tz_γ"], sp)
        i = Index("tz_i", fl)
        x, y = Coordinate("tz_x", st), Coordinate("tz_y", st)
        V(n, k, p=upper) = Tensor(n, [k => p])
        S2(n, k, p, l, q) = SymmetricTensor(n, [k => p, l => q])
        A2(n, k, p, l, q) = AntisymmetricTensor(n, [k => p, l => q])
        η, θ = Fermion("tz_η"), Fermion("tz_θ")
        ψ(k, p) = Tensor("tz_ψ", [k => p])                 #odd through its fermionic index
        χ(k, p) = Tensor("tz_χ", [k => p])
        vanishes(e) = isZeroTens(drop_zeros(e))

        # a symmetry maps the term to minus itself
        @test vanishes(S2("tz_S", a, upper, b, upper) * A2("tz_F", a, lower, b, lower))
        @test vanishes(η * η) && vanishes(η * Tensor("tz_X") * η)
        @test vanishes(ψ(i, upper) * ψ(i, lower))          #odd, over a symmetric metric
        @test vanishes(V("tz_T", e1) * V("tz_T", e1, lower))  #even, over an antisymmetric metric
        @test vanishes(S2("tz_Ss", α, upper, β, upper) * ψ(α, lower) * ψ(β, lower))
        @test vanishes(A2("tz_Fe", e2, upper, e3, upper) * V("tz_We", e3, lower) * V("tz_We", e1) * A2("tz_Fe", e1, lower, e2, lower))
        @test vanishes(V("tz_We", e2) * S2("tz_Se", e3, upper, e1, lower) * V("tz_We", e1) * S2("tz_Se", e2, lower, e3, lower))
        @test vanishes(Tensor("tz_W") * A2("tz_F", c, upper, a, upper) * S2("tz_S", a, lower, b, lower) * KroneckerDelta(b => upper, c => lower))

        # but not what only looks like it
        @test !vanishes(Tensor("tz_X") * Tensor("tz_X")) && !vanishes(η * θ)
        @test !vanishes(Fermion("tz_ηc", x) * Fermion("tz_ηc", y))
        @test !vanishes(ψ(i, upper) * χ(i, lower))
        @test !vanishes(ψ(α, upper) * ψ(α, lower))          #a spinor's ψψ over ϵ
        @test !vanishes(A2("tz_As", α, upper, β, upper) * ψ(α, lower) * ψ(β, lower))
        @test !vanishes(A2("tz_F", a, upper, b, upper) * A2("tz_F", a, lower, b, lower))
        @test !vanishes(A2("tz_A", a, upper, b, upper) * A2("tz_F", a, lower, b, lower))
        @test !vanishes(S2("tz_S", a, upper, b, upper) * S2("tz_T", a, lower, b, lower))
        @test !vanishes(V("tz_T", a) * V("tz_T", a, lower))
        @test !vanishes(Gamma(a => upper) * Gamma(b => upper) * S2("tz_S", a, lower, b, lower))

        # chains of partials: even ones commute, odd ones anticommute
        φ, ηx = Tensor("tz_φ", x), Fermion("tz_ηx", x)
        ∂(k, p, T) = Partial("∂", x, k => p)(T)
        θc = Coordinate("tz_θc", sp)
        Φ = Tensor("tz_Φ", [x, θc])
        𝔡(k, p, T) = Partial("𝔡", θc, k => p)(T)
        @test vanishes(S2("tz_S", α, upper, β, upper) * 𝔡(α, lower, 𝔡(β, lower, Φ)))
        @test !vanishes(A2("tz_A", α, upper, β, upper) * 𝔡(α, lower, 𝔡(β, lower, Φ)))
        @test vanishes(A2("tz_F", a, upper, b, upper) * ∂(a, lower, ∂(b, lower, φ)))
        @test !vanishes(S2("tz_S", a, upper, b, upper) * ∂(a, lower, ∂(b, lower, φ)))
        @test vanishes(∂(a, lower, ηx) * ∂(a, upper, ηx)) && !vanishes(∂(a, lower, φ) * ∂(a, upper, φ))
        @test vanishes(A2("tz_F", b, upper, a, lower) * ∂(a, upper, ∂(b, lower, φ)))
        # a metric depending on x hides in ∂^a: such partials do not swap
        metric_function!(st, x)
        @test !vanishes(A2("tz_F", b, upper, a, lower) * ∂(a, upper, ∂(b, lower, φ)))
        metric_function!(st)

        # more copies of an odd tensor than components: a two-component spinor cubed
        T3 = Tensor("tz_T3", [α => upper, β => upper, γ => upper])
        @test vanishes(ψ(α, lower) * ψ(β, lower) * ψ(γ, lower) * T3)
        @test !vanishes(ψ(α, lower) * ψ(β, lower) * A2("tz_As", α, upper, β, upper))

        # only the vanishing terms are dropped, the others kept as they are
        SF = S2("tz_S", a, upper, b, upper) * A2("tz_F", a, lower, b, lower)
        X = Tensor("tz_X") * Tensor("tz_X")
        @test drop_zeros(2 * SF + 3 * X) == 3 * TensorExpression(X)
        @test isZeroTens(drop_zeros(TensorExpression(SF) - TensorExpression(SF) + 2 * SF))
        # a search that runs out of budget keeps the term
        @test !isZeroTens(drop_zeros(SF; budget=0))

        # only both pairs exchanged at once give the sign: hard_simplify drops it with findzeros
        Ψ(k) = Fermion("tz_Ψ", k => lower)
        WWΨΨ = V("tz_W", a) * V("tz_W", b) * Ψ(a) * Ψ(b)
        WVΨΨ = V("tz_W", a) * V("tz_V", b) * Ψ(a) * Ψ(b)
        @test !isZeroTens(hard_simplify(WWΨΨ)) && isZeroTens(hard_simplify(WWΨΨ; findzeros=true))
        @test hard_simplify(WVΨΨ; findzeros=true) == hard_simplify(WVΨΨ)
        @test hard_simplify(2 * WWΨΨ + 3 * WVΨΨ; findzeros=true) == hard_simplify(3 * WVΨΨ)
    end

    # a derivative's own symmetry against its operand's: an antisymmetric 𝒟 vanishes on a symmetric
    # tensor, not on an antisymmetric one or the form
    let sp = IndexSet("tz_sp", 4, lower, fermionic, SymplecticForm)
        α, β, γ = Index(["tz_dα", "tz_dβ", "tz_dγ"], sp)
        θ = Coordinate("tz_θ", sp)
        W = Tensor("tz_dW", θ)
        F(p, q) = Tensor("tz_dF", [p, q], θ, YoungTableau([2], [1, 2]))
        Aa(p, q) = Tensor("tz_dA", [p, q], θ, YoungTableau([1, 1], [1, 2]))
        𝒟(p, q) = Derivative("tz_𝒟", θ, p, q, YoungTableau([1, 1], [1, 2]))
        N(p) = Derivative("tz_N", θ, p)
        up, lo = upper, lower
        vanishes(t) = isZeroTens(drop_zeros(TensorExpression(t))) && isZeroTens(hard_simplify(TensorExpression(t); findzeros=true))
        @test vanishes(𝒟(α => up, β => up)(W) * F(α => lo, β => lo))
        @test vanishes(𝒟(α => lo, β => lo)(W) * F(α => up, β => up))
        @test vanishes(𝒟(α => up, β => up)(F(α => lo, β => lo)))
        @test vanishes(𝒟(α => up, β => up)(N(γ => lo)(F(α => lo, β => lo))))
        @test vanishes(N(γ => up)(F(α => lo, β => lo)) * Aa(α => up, β => up))
        @test vanishes(N(α => lo)(W) * N(β => lo)(W) * F(α => up, β => up))
        for t in (𝒟(α => up, β => up)(W) * Aa(α => lo, β => lo), 𝒟(α => up, β => up)(Aa(α => lo, β => lo)),
                  𝒟(α => up, β => up)(W) * SymplecticForm([α => lo, β => lo]), 𝒟(α => up, β => up)(W) * 𝒟(α => lo, β => lo)(W),
                  N(α => lo)(W) * N(β => lo)(W) * SymplecticForm([α => up, β => up]),
                  N(α => lo)(W) * N(β => lo)(W) * Aa(α => up, β => up))
            @test !isZeroTens(drop_zeros(TensorExpression(t)))
        end
        # at mixed levels an operator's own pair turns at the form's sign
        𝒮(p, q) = Derivative("tz_𝒮", θ, p, q, YoungTableau([2], [1, 2]))
        for t in (𝒟(α => up, β => lo)(W) * F(β => up, α => lo), 𝒮(α => up, β => lo)(W) * Aa(β => up, α => lo),
                  𝒮(α => lo, β => lo)(W) * Aa(α => up, β => up), 𝒟(α => up, β => up)(W) * F(α => lo, β => lo))
            @test vanishes(t) && isZeroTens(hard_simplify(TensorExpression(t)))
        end
        # a trace of an operator's own slots: zero for 𝒮 symmetric over the form, not for 𝒟
        @test isZeroTens(simplify(𝒮(α => up, α => lo)(W)))
        @test isZeroTens(simplify(𝒮(α => up, β => up)(W) * SymplecticForm([α => lo, β => lo])))
        @test !isZeroTens(simplify(𝒟(α => up, α => lo)(W))) && !isZeroTens(drop_zeros(TensorExpression(𝒟(α => up, α => lo)(W))))
        # an operator's own pair against slots of the opposite symmetry vanishes (its sign flipped
        # at every call); of the same symmetry it stays as written
        W3(p, q, r) = Tensor("tz_dW3", [p, q, r], θ, YoungTableau([3], [1, 2, 3]))
        δ = Index("tz_dδ", sp)
        @test isZeroTens(simplify(𝒟(α => up, β => up)(F(α => lo, β => lo))))
        @test isZeroTens(simplify(𝒮(α => up, β => up)(Aa(β => lo, α => lo))))
        @test isZeroTens(simplify(F(γ => up, δ => up) * 𝒟(α => up, β => up)(W3(β => lo, γ => lo, α => lo)) * W))
        # beside it, and inside another operator
        @test isZeroTens(simplify(𝒟(α => up, β => up)(W) * F(α => lo, β => lo)))
        @test isZeroTens(simplify(N(γ => lo)(𝒟(α => up, β => up)(F(α => lo, β => lo)))))
        @test isZeroTens(simplify(N(γ => lo)(𝒟(α => up, β => up)(W)) * W3(α => lo, β => lo, δ => lo)))
        same = [𝒟(α => up, β => up)(Aa(α => lo, β => lo)), 𝒮(α => up, β => up)(F(β => lo, α => lo)),
                F(γ => up, δ => up) * 𝒮(α => up, β => up)(W3(β => lo, γ => lo, α => lo))]
        for t in same
            s = simplify(TensorExpression(t))
            @test !isZeroTens(s) && simplify(s) == s
        end
    end

    # a symmetric pair against an antisymmetric one through a derivative: zero, unless the pair must
    # turn past it and the metric does not commute
    let st = IndexSet("tz_xm", 3, upper, Metric)
        x = Coordinate("tz_xx", [st])
        a, b, c = Index(["tz_xa", "tz_xb", "tz_xc"], st)
        F(p, q) = AntisymmetricTensor("tz_xF", [p, q], x)
        S(p, q) = SymmetricTensor("tz_xS", [p, q], x)
        ∂(p) = Partial("∂", x, p)
        𝒮(p, q) = Derivative("tz_x𝒮", x, p, q, YoungTableau([2], [1, 2]))
        𝒜(p, q) = Derivative("tz_x𝒜", x, p, q, YoungTableau([1, 1], [1, 2]))
        φ = Tensor("tz_xφ", x)
        up, lo = upper, lower
        zeroed(t) = all(f -> isZeroTens(TensorExpression(f(TensorExpression(t)))),
                        (hard_simplify, drop_zeros, e -> hard_simplify(e; findzeros=true)))
        kept(t) = all(f -> !isZeroTens(TensorExpression(f(TensorExpression(t)))),
                      (simplify, hard_simplify, drop_zeros, e -> hard_simplify(e; findzeros=true)))
        level = [∂(c => lo)(F(a => up, b => up)) * S(a => lo, b => lo), 𝒮(a => up, b => up)(F(a => lo, b => lo)),
                 𝒮(a => up, b => lo)(φ) * F(b => up, a => lo), 𝒮(a => lo, b => lo)(φ) * F(a => up, b => up)]
        turned = [∂(c => lo)(F(a => up, b => lo)) * S(b => up, a => lo), ∂(c => lo)(F(a => up, b => lo)) * S(a => lo, b => up),
                  𝒮(a => up, b => lo)(F(b => up, a => lo))]
        @test all(zeroed, level) && all(zeroed, turned)
        @test isZeroTens(simplify(𝒜(a => up, a => lo)(φ))) && kept(𝒮(a => up, a => lo)(φ))
        # in another operator's operand too, where popping the metric would hide it
        N(p) = Derivative("tz_xN", x, p)
        @test isZeroTens(simplify(N(c => lo)(𝒜(a => up, a => lo)(φ)))) && kept(N(c => lo)(𝒮(a => up, a => lo)(φ)))
        metric_function!(st, x)
        @test all(zeroed, level)
        @test all(kept, turned)
        metric_function!(st)
    end
    # two copies exchanged, their partner symmetric over only some of its slots
    let zs = IndexSet("zx_st", 3, upper), (za, zb, zc) = Index(["zx_a", "zx_b", "zx_c"], zs)
        zA(i) = Tensor("zx_A", [i => lower])
        zT(nm, tabs...) = Tensor(nm, [za => upper, zb => upper, zc => lower], tabs...)
        @test isZeroTens(hard_simplify(TensorExpression(zT("zx_F", YoungTableau([1, 1], [1, 2])) * zA(za) * zA(zb))))
        @test !isZeroTens(hard_simplify(TensorExpression(zT("zx_G", YoungTableau([2], [1, 2])) * zA(za) * zA(zb))))
        @test !isZeroTens(hard_simplify(TensorExpression(zT("zx_K") * zA(za) * zA(zb))))
        # the antisymmetric pair is not the pair the copies hold: kept
        @test !isZeroTens(hard_simplify(TensorExpression(zT("zx_H", YoungTableau([1, 1], [2, 3])) * zA(za) * zA(zb))))
    end
    # traceless!: a trace over the declared object's own slots is zero, inside operands too; a
    # declaration can be taken back
    let V = IndexSet("tl_v", 4, upper), S = IndexSet("tl_s", 4, lower, fermionic, SymplecticForm)
        a, b, c, d = Index(["tl_a", "tl_b", "tl_c", "tl_d"], V)
        α, β = Index(["tl_α", "tl_β"], S)
        x = Coordinate("tl_x", V)
        Z = [x, Coordinate("tl_θ", S)]
        W(p, q, r, s) = Tensor("tl_W", [p, q, r, s], Z)
        X(p) = Tensor("tl_X", [p], Z)
        U(p, q) = Tensor("tl_U", [p, q], Z)
        D(p, q) = Derivative("tl_D", Z, p, q, YoungTableau([1, 1], [1, 2]))
        Y = Tensor("tl_Y", IndexPair[], Z)
        @test traceless!(W(a => upper, b => upper, c => upper, d => upper), "tl_D") ⊇ ["tl_D", "tl_W"]
        own = W(a => upper, b => lower, a => lower, c => upper)
        @test isZeroTens(simplify(own)) && isZeroTens(simplify(TensorExpression(own)))
        @test isZeroTens(simplify(Metric([a => lower, c => lower]) * W(a => upper, b => lower, c => upper, d => lower)))
        @test isZeroTens(simplify(KroneckerDelta([a => lower, c => upper]) * W(a => upper, b => lower, c => lower, d => lower)))
        # an operator's own slots, through the spinors' form; hard_simplify too
        εD = SymplecticForm([α => lower, β => lower]) * D(α => upper, β => upper)(Y)
        @test isZeroTens(simplify(εD)) && isZeroTens(hard_simplify(TensorExpression(εD)))
        # in an operand: what remains of a sum; a function of zero is its value there
        Wtr = W(a => upper, b => lower, a => lower, c => lower)
        @test isZeroTens(simplify(PD("∂", Wtr, [x], [d => lower])))
        @test simplify(PD("∂", Wtr + U(b => lower, c => lower), [x], [d => lower])) ==
              simplify(PD("∂", U(b => lower, c => lower), [x], [d => lower]))
        @test simplify(exp(Wtr * X(b => upper) * X(c => upper))) == 1
        # not traces: slots contracted with other factors, an undeclared object
        @test !isZeroTens(simplify(W(a => upper, b => upper, c => lower, d => lower) * X(a => lower) * X(b => lower)))
        @test !isZeroTens(simplify(U(a => upper, a => lower)))
        # a declaration in a saved session comes back with it
        h = Alakazam.get_header()["value"]["traceless"]
        traceless!("tl_W", "tl_D"; remove=true)
        @test !("tl_W" in traceless!()) && !isZeroTens(simplify(own))
        Alakazam.reconstruct_header(h, Val(:traceless))
        @test isZeroTens(simplify(own))
        traceless!("tl_W", "tl_D"; remove=true)
        @test !isZeroTens(simplify(own))
    end
    # a trace made by reduce_clifford's leftover forms and deltas goes too, as ω_{pq}𝒟^{pq}
    let V = IndexSet("tl_v5", 5, (1, 4), upper, Metric), S = IndexSet("tl_s5", 4, lower, fermionic, SymplecticForm)
        e, = Index(["tl_e5"], V)
        p, q, r = Index(["tl_p5", "tl_q5", "tl_r5"], S)
        Z = [Coordinate("tl_x5", V), Coordinate("tl_θ5", S)]
        D(x, y) = Derivative("tl_D5", Z, x, y, YoungTableau([1, 1], [1, 2]))
        Y = Tensor("tl_Y5", IndexPair[], Z)
        chain = Gamma("Γ", e => upper, p => lower, r => upper) * Gamma("Γ", e => lower, r => lower, q => upper) *
                D(p => upper, q => lower)(Y)
        form = SymplecticForm([p => lower, q => lower]) * D(p => upper, q => upper)(Y)
        R(x) = reduce_clifford(x; sign=-1, orientation=-1)
        # a form outside the chain passes the outer 𝒟 only if constant; a sum is not read through
        θ5 = Z[2]
        Dn(x, y) = Derivative("tl_Dn5", Z, x, y, YoungTableau([1, 1], [1, 2]))
        s, t = Index(["tl_s5", "tl_t5"], S)
        inner() = Dn(s => upper, t => upper)(D(p => upper, q => upper)(Y))
        nested = SymplecticForm([p => lower, q => lower]) * inner()
        summed = SymplecticForm([p => lower, q => lower]) *
                 Dn(s => upper, t => upper)(D(p => upper, q => upper)(Y) + Y * Tensor("tl_U5", [p => upper, q => upper], Z))
        @test !isZeroTens(R(chain)) && !isZeroTens(R(form)) && !isZeroTens(R(nested))
        traceless!("tl_D5")
        @test isZeroTens(R(chain)) && isZeroTens(R(form)) && isZeroTens(R(nested))
        @test isZeroTens(simplify(nested)) && !isZeroTens(R(summed))
        # (generate_metric's form; a SymplecticForm written without coordinates is constant)
        metric_function!(S, θ5)
        ωθ = Alakazam.generate_metric(p => lower, q => lower)
        @test function_of(ωθ) == [θ5] && !isZeroTens(R(ωθ * inner()))
        metric_function!(S)
        traceless!("tl_D5"; remove=true)
        @test !isZeroTens(R(chain))
    end
end
