@testset "Tensor Replacement Patterns" begin

    #setup
    if 1 == 1
        spacetime_indices = IndexSet("spacetime", 4, upper)
        @indices μ:τ ∈ spacetime_indices

        flavour_indices = IndexSet("flavour_indices", 2, upper, Alakazam.fermionic)
        @indices a:z ∈ flavour_indices

        x = Coordinate("x", [flavour_indices])
        θ = Coordinate("θ", [flavour_indices])
        θbar = Coordinate("Θ", [flavour_indices])
    end
    ###############################################
    ### begin test cases
    ###############################################

    #TENSORS

    #Tensor addition basics
    T1 = Tensor("T", [a => lower, b => lower, c => lower], x)
    S1 = Tensor("S", [a => lower, b => lower, c => lower], x)
    #tensor exp
    T1 = Tensor("T", [a => lower, b => lower, c => lower], x)
    R1 = Tensor("R", [a => lower, b => lower, c => lower], x)
    T4 = Tensor("T", [s => lower, t => upper, u => lower], x)
    T5 = Tensor("T", [d => lower, e => upper, t => lower], x)

    #check pattern matching parsing and behaviour with grading and wildcards
    term=T4*T5*T1
    @test replace_pattern(term, "?S_{?a?e?f}", R1) == TensorExpression(R1*T4*T5)
    term=T4*T1
    @test replace_pattern(term, "?S_{?a?e?f}", R1) == -R1*T4

    f1 = AntisymmetricTensor("F", [μ => lower, ν=>lower], x)
    f2 = AntisymmetricTensor("F", [μ => upper, ν=>upper], x)
    L=-1//4*f1*f2

    a=DummyPatternIndex("a", spacetime_indices)
    b=DummyPatternIndex("b", spacetime_indices)
    da=PartialDerivative("∂", Tensor("A", [b=>lower], x), x, a=>lower)
    db=PartialDerivative("∂", Tensor("A", [a=>lower], x), x, b=>lower)
    dau=PartialDerivative("∂", Tensor("A", [b=>upper], x), x, a=>upper)
    dbu=PartialDerivative("∂", Tensor("A", [a=>upper], x), x, b=>upper)

    F2inA=-1//4*(2*PartialDerivative("∂", Tensor("A", [ν=>lower], x), x, μ=>lower)*PartialDerivative("∂", Tensor("A", [ν=>upper], x), x, μ=>upper)-2*PartialDerivative("∂", Tensor("A", [μ=>upper], x), x, ν=>upper)*PartialDerivative("∂", Tensor("A", [ν=>lower], x), x, μ=>lower))

    #nontrivial replacement pattern with products of operators in the replacement
    #wildcard
    @test Alakazam.simplify(replace_pattern(replace_pattern(L, "?T_{?a?b}", da-db), "?T^{?a?b}", dau-dbu)) == F2inA
    #exact
    @test Alakazam.simplify(replace_pattern(replace_pattern(L, "F_{?a?b}", da-db), "F^{?a?b}", dau-dbu)) == F2inA
    #mixed exact and wildcard indices
    da2=PartialDerivative("∂", Tensor("A", [b=>lower], x), x, μ=>lower)
    db2=PartialDerivative("∂", Tensor("A", [μ=>lower], x), x, b=>lower)
    @test Alakazam.simplify(replace_pattern(replace_pattern(L, "F_{μ?b}", da2-db2), "F^{?a?b}", dau-dbu)) == F2inA
    da3=PartialDerivative("∂", Tensor("A", [ν=>lower], x), x, μ=>lower)
    db3=PartialDerivative("∂", Tensor("A", [μ=>lower], x), x, ν=>lower)
    @test Alakazam.simplify(replace_pattern(replace_pattern(L, "F_{μν}", da3-db3), "F^{?a?b}", dau-dbu)) == F2inA
    @test Alakazam.simplify(replace_pattern(replace_pattern(L, "?G_{μν}", da3-db3), "F^{?a?b}", dau-dbu)) == F2inA

    #replace in a single go by popping off the metrics.
    upperF2=pop_metric(L)
    @test Alakazam.hard_simplify(contract_metrics(replace_pattern(upperF2, "?T^{?a?b}", dau-dbu))) == F2inA
    @test Alakazam.hard_simplify(contract_metrics(replace_pattern(upperF2, "F^{?a?b}", dau-dbu))) == F2inA


    ### test bianchi...
    R1 = RiemannTensor([μ => lower, ν => lower, σ => lower, τ => lower], x)
    D1 = Partial("∇", R1, x, ρ => lower)   # +abe
    D2 = Partial("∇", RiemannTensor([ν => lower, ρ => lower, σ => lower, τ => lower], x), x, μ => lower)   # +bea
    D3 = Partial("∇", RiemannTensor([ρ => lower, μ => lower, σ => lower, τ => lower], x), x, ν => lower)   # +eab
    c=DummyPatternIndex("c", spacetime_indices)
    d=DummyPatternIndex("d", spacetime_indices)
    ddg=1//2*(PD("∇", (PD("∇", SymmetricTensor("g", [a=>lower, d=>lower], x), x, c=>lower)), x, b=>lower)
              +
              PD("∇", (PD("∇", SymmetricTensor("g", [b=>lower, c=>lower], x), x, d=>lower)), x, a=>lower)
              -
              PD("∇", (PD("∇", SymmetricTensor("g", [a=>lower, c=>lower], x), x, d=>lower)), x, b=>lower)
              -
              PD("∇", (PD("∇", SymmetricTensor("g", [b=>lower, d=>lower], x), x, c=>lower)), x, a=>lower))
    bi = replace_pattern(D1+D2+D3, "R_{?a?b?c?d}", ddg)
    @test Alakazam.hard_simplify(apply_derivative(bi))==Alakazam. zero()

    ###############################################
    ### multi-tensor patterns
    ### A pattern string parses into a TensorTerm, so it may name several tensors at once.
    ###############################################
    Zs = Tensor("Z")
    Am(p) = Tensor("A", [μ => p]); Bm(p) = Tensor("B", [μ => p])
    Cn = Tensor("C", [ν => upper]); Km(p) = Tensor("K", [μ => p])

    # a contracted pair collapses to a scalar, by explicit index name or by wildcard
    @test replace_pattern(Am(lower) * Bm(upper), "A_{μ}B^{μ}", Zs) == TensorExpression(Zs)
    @test replace_pattern(Am(lower) * Bm(upper), "A_{?x}B^{?x}", Zs) == TensorExpression(Zs)
    # matching is order-independent: the pattern need not appear contiguously or in order
    @test replace_pattern(Bm(upper) * Am(lower), "A_{?x}B^{?x}", Zs) == TensorExpression(Zs)
    # factors outside the match are preserved
    @test replace_pattern(Am(lower) * Bm(upper) * Cn, "A_{?x}B^{?x}", Zs) == Zs * Cn
    # a self-contraction can be sent to zero, e.g. imposing an on-shell condition k_a k^a = 0
    @test replace_pattern(Km(lower) * Km(upper) + Am(lower) * Am(upper), "K_{?x}K^{?x}", zero()) ==
          Am(lower) * Am(upper)
    # three tensors in one pattern
    @test replace_pattern(Am(lower) * Bm(upper) * Cn, "A_{?x}B^{?x}C^{?y}", Zs) == TensorExpression(Zs)
    # wildcard tensor names inside a multi-tensor pattern
    @test replace_pattern(Am(lower) * Bm(upper), "?P_{?x}?Q^{?x}", Zs) == TensorExpression(Zs)
    # the replacement may itself be a sum
    @test replace_pattern(Am(lower) * Bm(upper), "A_{?x}B^{?x}", Zs + 2 * Tensor("W")) ==
          Zs + 2 * Tensor("W")
    # applied to every summand
    @test replace_pattern(Am(lower) * Bm(upper) * Cn + Km(lower) * Km(upper) * Cn, "A_{?x}B^{?x}", Zs) ==
          Zs * Cn + Km(lower) * Km(upper) * Cn
    # a pattern that matches nothing leaves the expression untouched
    @test replace_pattern(Am(lower) * Cn, "A_{?x}B^{?x}", Zs) == Am(lower) * Cn

    # grading: matched factors are dragged together and pick up the graded sign
    Ff(p) = Tensor("F", [e => p]); Gf(p) = Tensor("G", [e => p]); Hf = Tensor("H", [f => upper])
    @test grading(Ff(lower)) == 1 && grading(Hf) == 1
    @test replace_pattern(Ff(lower) * Gf(upper) * Hf, "F_{?x}G^{?x}", Zs) == Zs * Hf        # adjacent
    @test replace_pattern(Ff(lower) * Hf * Gf(upper), "F_{?x}G^{?x}", Zs) == -(Zs * Hf)     # G past H


    ###############################################
    ### labels and wildcards through the T"..." macro
    ###############################################
    # labels parse from the same string syntax as indices: a digit, or anything not naming a
    # variable in scope, is a label; 'quotes' force a label even when that name IS in scope.
    @test labels(T"k_1^μ") == [("1" => lower)] && length(indices(T"k_1^μ")) == 1
    @test labels(T"A_'μ'ν") == [("μ" => lower)] && length(indices(T"A_'μ'ν")) == 1
    @test labels(T"A_'bare'μ") == [("bare" => lower)]
    @test T"k_1^μ" != T"k_2^μ"

    # patterns and tensors come from the SAME macro: a wildcard is just a leading ?
    @test Alakazam.name(T"?A_?x?y") == "?A"
    @test all(p[1] isa DummyPatternIndex for p in indices(T"?A_?x?y"))
    @test T"A_?x" isa Tensor && Alakazam.name(T"A_?x") == "A"

    # ... and can be used directly as a pattern, singly or as a product
    Pk(p) = Tensor("P", [μ => p]); Qk(p) = Tensor("Q", [μ => p]); Rk = Tensor("R", [ν => upper])
    Zd = Tensor("Z")
    @test replace_pattern(TensorExpression(Pk(lower) * Qk(upper) * Rk),
                          TensorTerm(T"P_?x"), TensorExpression(Zd)) == Zd * Qk(upper) * Rk
    @test replace_pattern(TensorExpression(Pk(lower) * Qk(upper) * Rk),
                          T"P_?x" * T"Q^?x", TensorExpression(Zd)) == Zd * Rk

    # a pattern naming no label is a wildcard over labels; one that names a label must match it
    k1e = TensorExpression(T"k_1^μ" * Tensor("m", [μ => lower]))
    k2e = TensorExpression(T"k_2^μ" * Tensor("m", [μ => lower]))
    mlow = Tensor("m", [μ => lower])
    @test replace_pattern(k1e, TensorTerm(T"k^?x"), TensorExpression(Zd)) == Zd * mlow   # unlabelled
    @test replace_pattern(k2e, TensorTerm(T"k^?x"), TensorExpression(Zd)) == Zd * mlow   # matches both
    @test replace_pattern(k1e, TensorTerm(T"k_1^?x"), TensorExpression(Zd)) == Zd * mlow # labelled
    @test replace_pattern(k2e, TensorTerm(T"k_1^?x"), TensorExpression(Zd)) == k2e       # k_2 untouched


    ###############################################
    ### wildcard names in a replacement, and concrete ones left alone
    ###############################################
    # NB a wildcard is ? plus a SINGLE character; "?bw" parses as index ?b carrying the label w.
    # built without coordinate dependence, since T"..." patterns carry none
    gw = DummyPatternIndex("g", spacetime_indices)
    ep = Tensor("P", [μ => lower]) * Tensor("C", [ν => upper])
    epB = Tensor("B", [μ => lower]) * Tensor("C", [ν => upper])

    # a wildcard-named replacement is bound to whatever the pattern matched
    @test replace_pattern(TensorExpression(ep), TensorTerm(T"?A_?g"), TensorExpression(T"?A_?g")) == ep

    # a replacement whose name is concrete is NOT looked up in the bindings. This used to throw a
    # KeyError, because a pattern-typed replacement was taken to imply a wildcard name.
    @test replace_pattern(TensorExpression(ep), TensorTerm(T"?A_?g"), TensorExpression(T"B_?g")) == epB

    # and the same written as a plain Tensor, which is now the only representation
    @test replace_pattern(TensorExpression(ep), TensorTerm(T"?A_?g"),
                          TensorExpression(Tensor("B", [gw => lower]))) == epB

    ###############################################
    ### wildcard indices must bind consistently across the whole pattern
    ### (a repeated ?x demands a genuine contraction, not two unrelated indices)
    ###############################################
    Wq(x, p) = Tensor("W", [x => p])
    Vv(x, p) = Tensor("V", [x => p])
    Zw = Tensor("Z")
    @test replace_pattern(Wq(μ, lower) * Wq(μ, upper), "W_{?x}W^{?x}", Zw) == TensorExpression(Zw)
    @test replace_pattern(Vv(μ, lower) * Wq(μ, upper), "V_{?x}W^{?x}", Zw) == TensorExpression(Zw)
    # different indices: ?x cannot bind to both, so these must NOT match
    @test replace_pattern(Wq(μ, lower) * Wq(ν, upper), "W_{?x}W^{?x}", Zw) ==
          Wq(μ, lower) * Wq(ν, upper)
    @test replace_pattern(Vv(μ, lower) * Wq(ν, upper), "V_{?x}W^{?x}", Zw) ==
          Vv(μ, lower) * Wq(ν, upper)
    # distinct wildcards may of course bind to distinct indices
    @test replace_pattern(Vv(μ, lower) * Wq(ν, upper), "V_{?x}W^{?y}", Zw) == TensorExpression(Zw)


    ###############################################
    ### the replacement is spliced in where the match began
    ### (for non-commuting factors the position is part of the answer)
    ###############################################
    @matrix RepMx
    Ax = RepMx("A"); Bx = RepMx("B"); Cx = RepMx("C"); Dx = RepMx("D"); Xx = RepMx("X")

    @test replace_pattern(TensorExpression(Ax*Bx*Cx),    "B",  Xx) == Ax*Xx*Cx
    @test replace_pattern(TensorExpression(Ax*Bx*Cx*Dx), "C",  Xx) == Ax*Bx*Xx*Dx
    @test replace_pattern(TensorExpression(Ax*Bx*Cx),    "A",  Xx) == Xx*Bx*Cx
    @test replace_pattern(TensorExpression(Ax*Bx*Cx),    "C",  Xx) == Ax*Bx*Xx
    # a contiguous multi-tensor match collapses to the anchor, in place
    @test replace_pattern(TensorExpression(Ax*Bx*Cx*Dx), "BC", Xx) == Ax*Xx*Dx
    # a split match cannot be gathered across C, which does not commute with B or D, so the
    # pattern does not apply and the term stands
    @test replace_pattern(TensorExpression(Ax*Bx*Cx*Dx), "BD", Xx) == Ax*Bx*Cx*Dx

    # the shape a spin sum takes: u(p1) ubar(p1) -> projector, inside a Dirac chain.
    # the projector must land between the gamma matrices, not at the front of the term.
    Ub = RepMx("U", "2" => lower); Uu = RepMx("u", "2" => lower)
    u1 = RepMx("u", "1" => lower); U1 = RepMx("U", "1" => lower)
    ga = Gamma(μ => upper); gb = Gamma(ν => upper)
    chain = TensorExpression(Ub * ga * u1 * U1 * gb * Uu)
    @test replace_pattern(chain, T"u_1" * T"U_1", TensorExpression(Xx)) == Ub * ga * Xx * gb * Uu


    ###############################################
    ### non-commuting factors between the match are crossed with the registered
    ### commutation relation, not merely a sign
    ###############################################
    @matrix DragMx
    Ad = DragMx("A"); Bd = DragMx("B"); Cd = DragMx("C"); Xd = DragMx("X"); Ed = DragMx("E")
    Symbolics.@syms hh
    @commutator [Cd, Bd] = hh * Ed          # so B cannot be moved past C for free

    @test !Alakazam.can_swap(Bd, Cd)
    # adjacent: nothing moves, no remainder
    @test replace_pattern(TensorExpression(Ad * Bd * Cd), "AB", Xd) == Xd * Cd
    # separated by C:  A C B = A(BC + [C,B]) = ABC + h A E,  and only the first part matches
    @test replace_pattern(TensorExpression(Ad * Cd * Bd), "AB", Xd) == Xd * Cd + hh * Ad * Ed
    # a factor with no relation registered is not assumed to commute, so it cannot be crossed
    # at all and the match is never gathered
    Fd = DragMx("F")
    @test !Alakazam.can_swap(Bd, Fd)
    @test replace_pattern(TensorExpression(Ad * Fd * Bd), "AB", Xd) == Ad * Fd * Bd
    # declaring it to commute restores the free crossing
    Gd = DragMx("G")
    @commutator [Ad, Gd] = zero()
    @commutator [Bd, Gd] = zero()
    @test Alakazam.can_swap(Bd, Gd)
    @test replace_pattern(TensorExpression(Ad * Gd * Bd), "AB", Xd) == Xd * Gd
    # opposite order, swapped by the relation: C B = B C + h E
    @test replace_pattern(TensorExpression(Cd * Bd), "BC", Xd) == Xd + hh * Ed
    # commuting factors swap freely; with no relation they cannot
    @test replace_pattern(TensorExpression(Gd * Ad), "AG", Xd) == TensorExpression(Xd)
    @test replace_pattern(TensorExpression(Fd * Bd), "BF", Xd) == Fd * Bd
    # both: B crosses G freely, then C with a remainder
    @test replace_pattern(TensorExpression(Cd * Gd * Bd), "BC", Xd) == Xd * Gd + hh * Ed * Gd
    # a pattern matching either order takes the order written
    @test replace_pattern(TensorExpression(Cd * Bd), "?P?Q", Xd) == TensorExpression(Xd)
    # a match that does not cross F is taken over one that would
    @test replace_pattern(TensorExpression(Ad * Fd * Bd * Ad), "BA", Xd) == Ad * Fd * Xd
    # repeat=false replaces the match, not the remainder: A K B = A B K + h A A B
    Kd = DragMx("K")
    @commutator [Kd, Bd] = hh * Ad * Bd
    @test replace_pattern(TensorExpression(Ad * Kd * Bd), "AB", Xd, false) == Xd * Kd + hh * Ad * Ad * Bd
    @test replace_pattern(TensorExpression(Ad * Kd * Bd), "AB", Xd) == Xd * Kd + hh * Ad * Xd
    # one object at two places in a product: C C B = B C C + h E C + h C E
    CCB = Alakazam.TensorTerm(Alakazam.TensorSuperType[Cd, Cd, Bd])
    @test terms(CCB)[1] === terms(CCB)[2]
    @test replace_pattern(TensorExpression(CCB), "BC", Xd) == Xd * Cd + hh * Ed * Cd + hh * Cd * Ed
    @test replace_pattern(TensorExpression(CCB), "BC", Xd, false) == Xd * Cd + hh * Ed * Cd + hh * Cd * Ed
    # a derivative of a matrix is a matrix; a trace commutes freely
    SDr = IndexSet("rep_drag", 2, upper)
    xd = Coordinate("x_drag", SDr)
    md, nd = Index(["m", "n"], SDr)
    Gx = DragMx("G", [md => upper], xd)
    dG = PD("∂", Alakazam.TensorTerm(Alakazam.TensorSuperType[Gx]), xd, nd => lower)
    @test !Alakazam.can_swap(dG, Fd)
    @test TensorExpression(dG * Fd) != TensorExpression(Fd * dG)
    @test replace_pattern(TensorExpression(Ad * dG * Fd), "AF", Xd) == Ad * dG * Fd
    @test Alakazam.can_swap(Alakazam.Trace(Alakazam.TensorTerm(Alakazam.TensorSuperType[Ad, Fd])), Bd)
    Alakazam.remove_commutator!(Kd, Bd)
    # an upper relation applied lower, [P^a, P^b] = ϵ^{ab}Z: [P_a, P^b] = δ_a^b Z,
    # [P^b, P_a] = -δ^b_a Z, [P_a, P_b] = -ϵ_{ab}Z
    SEd = IndexSet("rep_drag_eps", 2, EpsilonTensor, upper)
    ea, eb = Index(["a", "b"], SEd)
    Pe(i, l) = DragMx("P", [i => l]); Zp = DragMx("Z")
    @commutator [Pe(ea, upper), Pe(eb, upper)] = TensorExpression(Metric([ea => upper, eb => upper]) * Zp)
    δab = KroneckerDelta([eb => upper, ea => lower])
    @test isZeroTens(simplify(Alakazam.get_commutator(Pe(ea, lower), Pe(eb, upper))[2] - δab * Zp))
    @test isZeroTens(simplify(Alakazam.get_commutator(Pe(eb, upper), Pe(ea, lower))[2] + δab * Zp))
    @test Alakazam.get_commutator(Pe(ea, lower), Pe(eb, lower))[2] == -Metric([ea => lower, eb => lower]) * Zp
    @test Alakazam.get_commutator(Pe(ea, lower), Pe(ea, upper))[2] == 2 * TensorExpression(Zp)
    # and in a replacement: P_a P^b = P^b P_a + δ_a^b Z
    @test replace_pattern(TensorExpression(Pe(ea, lower) * Pe(eb, upper)), "P^{?x}P_{?y}", "X^{?x}_{?y}") ==
          Tensor("X", [eb => upper, ea => lower]) + δab * Zp
    Alakazam.remove_commutator!(Pe(ea, upper), Pe(eb, upper))
    # a relation's dummies avoid the term's indices:
    # [Q^m, Q^n] = (T^{mk}U^n_k - T^{nk}U^m_k) Z on Q^k Q^n
    SDk = IndexSet("rep_drag_dum", 3, upper)
    km, kn, kk, kj = Index(["m", "n", "k", "j"], SDk)
    Qr(i) = DragMx("Q", [i => upper])
    TU(a, b, d) = Tensor("T", [a => upper, d => upper]) * Tensor("U", [b => upper, d => lower]) -
                  Tensor("T", [b => upper, d => upper]) * Tensor("U", [a => upper, d => lower])
    @commutator [Qr(km), Qr(kn)] = TU(km, kn, kk) * Zp
    ck = Alakazam.get_commutator(Qr(kk), Qr(kn))[2]
    @test isZeroTens(simplify(ck - TU(kk, kn, kj) * Zp))
    cc = Alakazam.get_commutator(Qr(km), Qr(kn); context=(Tensor("V", [kk => upper]),))[2]
    @test !any(i -> i == kk, Alakazam.dummies(cc))
    @test isZeroTens(simplify(cc - TU(km, kn, kj) * Zp))
    # and in a drag: V_k Q^n Q^m = V_k Q^m Q^n + V_k [Q^n, Q^m]
    @test isZeroTens(simplify(replace_pattern(TensorExpression(Tensor("V", [kk => lower]) * Qr(kn) * Qr(km)),
                                              Qr(km) * Qr(kn), Tensor("X", [km => upper, kn => upper])) -
          Tensor("V", [kk => lower]) * Tensor("X", [km => upper, kn => upper]) -
          Tensor("V", [kk => lower]) * TU(kn, km, kj) * Zp))
    Alakazam.remove_commutator!(Qr(km), Qr(kn))

    # repeat skips what it put in, but matches an equal factor elsewhere
    Ar = Tensor("A"); Br = Tensor("B"); Zr = Tensor("Z")
    @test replace_pattern(TensorExpression(Ar * Br * Ar), Ar, Zr * Ar) == Zr * Ar * Br * Zr * Ar
    @test replace_pattern(TensorExpression(Ar) + Ar * Br, Ar, Zr * Ar) == Zr * Ar + Zr * Ar * Br
    @test replace_pattern(TensorExpression(Ar * Br * Ar), "?P", "Z??P") == Zr * Ar * Zr * Br * Zr * Ar
    @test replace_pattern(TensorExpression(Ar * Br), Ar, Ar * Ar) == Ar * Ar * Br
    fx = Tensor("f", xd)
    dfx = PD("∂", Alakazam.TensorTerm(Alakazam.TensorSuperType[fx]), xd, nd => lower)
    dZf = PD("∂", Alakazam.TensorTerm(Alakazam.TensorSuperType[Zr, fx]), xd, nd => lower)
    @test replace_pattern(TensorExpression(dfx * fx), fx, Zr * fx, false) == dZf * Zr * fx


    ###############################################
    ###############################################
    ### EDGE CASES
    ### Silent non-matching is the dominant failure mode here, so most of these pin down that
    ### something specific does NOT happen.
    ###############################################
    ###############################################

    Ze = Tensor("Z"); We = Tensor("W")
    Ae(p) = Tensor("A", [μ => p]); Be(p) = Tensor("B", [μ => p]); Ce = Tensor("C", [ν => upper])
    Aq(i, p) = Tensor("A", [i => p])

    ### --- parser limits: these fail SILENTLY, which is why they are pinned ---------------------
    # a tensor name in a pattern string is a single character
    @test replace_pattern(Ae(lower) * Ce, "AB_{?x}", Ze) == Ae(lower) * Ce
    # a wildcard is ? plus a single character; "?abc" is not a three-letter wildcard
    @test replace_pattern(Ae(lower) * Ce, "?abc", Ze) == Ae(lower) * Ce
    # a pattern with no indices matches only a tensor with no indices
    @test replace_pattern(Ae(lower) * Ce, "C", Ze) == Ae(lower) * Ce
    @test replace_pattern(Ae(lower) * Tensor("C"), "C", Ze) == Ae(lower) * Ze
    # a pattern longer than the term cannot match
    @test replace_pattern(Ae(lower), "A_{?x}B^{?x}C^{?y}", Ze) == TensorExpression(Ae(lower))
    # whitespace is insignificant, and a lone index needs no braces
    @test replace_pattern(Ae(lower) * Ce, " A_{?x} ", Ze) == Ze * Ce
    @test replace_pattern(Ae(lower) * Ce, "A_μ", Ze) == Ze * Ce
    # decorated names: a combining mark or a bar/dot suffix, read mark first
    χbB = TensorExpression(T"χbar" * Tensor("B"))
    for str in ("χbarB", "χ̄B", "?PbarB")
        @test replace_pattern(χbB, str, Ze) == TensorExpression(Ze)
    end
    @test replace_pattern(χbB, "χB", Ze) == χbB
    @test [Alakazam.name(t) for t in terms(Alakazam.parse_pattern2tensor("āB"))] == [Alakazam.barred('a'), "B"]
    SDd = IndexSet("rep_dotted", 2, EpsilonTensor, upper)
    αd = Index([string(Alakazam.COMBINING_DOT) * "α"], SDd)[1]
    dAB = TensorExpression(Tensor("A", [αd => lower]) * Tensor("B", [αd => upper]))
    for str in ("A_{α̇}B^{α̇}", "A_{αdot}B^{αdot}", "A_α̇B^α̇", "A_{?xdot}B^{?xdot}")
        @test replace_pattern(dAB, str, Ze) == TensorExpression(Ze)
    end
    @test replace_pattern(dAB, "A_{α}B^{α}", Ze) == dAB
    # degenerate patterns are rejected rather than silently matching everything
    @test_throws Exception replace_pattern(Ae(lower) * Ce, "?", Ze)
    @test_throws Exception replace_pattern(Ae(lower) * Ce, "", Ze)

    ### --- mixed upper/lower slots ---------------------------------------------------------------
    # index groups follow on as in TeX: "A_{?x}^{?y}" has two indices
    Mx2 = Tensor("A", [μ => lower, ν => upper])
    @test length(indices(Alakazam.parse_pattern2tensor("A_{?x}^{?y}"))) == 2
    @test replace_pattern(TensorExpression(Mx2), "A_{?x}^{?y}", Ze) == TensorExpression(Ze)
    # the staggered form, with * for a slot already written, as tensors print
    @test replace_pattern(TensorExpression(Mx2), "A_{?x}^{*?y}", Ze) == TensorExpression(Ze)
    # slots from different index sets at different levels
    col_rp = IndexSet("colour_rp", 3, lower)
    ϰ = Index("ϰ", col_rp)
    Gm = Tensor("G", [ϰ => upper, μ => lower, ν => lower])
    wr = DummyPatternIndex(["r"], col_rp)[1]
    wp, wq = DummyPatternIndex(["p", "q"], spacetime_indices)
    Hm = Tensor("H", [wr => upper, wp => lower, wq => lower])
    @test replace_pattern(TensorExpression(Gm), "G^{?r}_{?p?q}", Hm) ==
          TensorExpression(Tensor("H", [ϰ => upper, μ => lower, ν => lower]))
    # T"..." goes through the T"..." parser, which tracks positions properly
    @test length(indices(T"A_?x^?y")) == 2
    @test replace_pattern(TensorExpression(Mx2), TensorTerm(T"A_?x^?y"), TensorExpression(Ze)) ==
          TensorExpression(Ze)

    ### --- a contracted wildcard pair matches at either level -----------------------------------
    @test replace_pattern(Ae(upper) * Be(lower), "A_{?x}B^{?x}", Ze) == TensorExpression(Ze)
    @test replace_pattern(Ae(upper) * Be(lower), "A^{?x}B_{?x}", Ze) == TensorExpression(Ze)
    # a free wildcard matches the other level last, by a metric; a wildcard name keeps its level
    @test isZeroTens(simplify(replace_pattern(Ae(upper) * Be(lower), "A_{?x}", "Z_{?x}") -
                              Tensor("Z", [μ => upper]) * Be(lower)))
    @test replace_pattern(Ae(upper) * Be(lower), "?A_{?x}", "Z_{?x}") ==
          TensorExpression(Ae(upper) * Tensor("Z", [μ => lower]))
    # twice at one level is not a contraction: no match
    @test replace_pattern(Ae(upper) * Be(lower), "A_{?x}B_{?x}", Ze) == Ae(upper) * Be(lower)
    # over an antisymmetric metric turning the pair costs a sign
    eps_rp = IndexSet("eps_rp", 2, EpsilonTensor, upper)
    ϱ = Index("ϱ", eps_rp)
    Aϵ(p) = Tensor("A", [ϱ => p]); Bϵ(p) = Tensor("B", [ϱ => p])
    @test replace_pattern(Aϵ(upper) * Bϵ(lower), "A_{?x}B^{?x}", Ze) == -1 * TensorExpression(Ze)
    @test replace_pattern(Aϵ(lower) * Bϵ(upper), "A_{?x}B^{?x}", Ze) == TensorExpression(Ze)
    @test isZeroTens(simplify(Aϵ(upper) * Bϵ(lower) + Aϵ(lower) * Bϵ(upper)))
    # a pair in the replacement turns with the match
    Cϵ(p) = Tensor("C", [ϱ => p]); Dϵ(p) = Tensor("D", [ϱ => p])
    wx = DummyPatternIndex(["x"], eps_rp)[1]
    @test isZeroTens(simplify(replace_pattern(Aϵ(upper) * Bϵ(lower), "A_{?x}B^{?x}",
                                              Tensor("C", [wx => lower]) * Tensor("D", [wx => upper])) -
                              Cϵ(upper) * Dϵ(lower)))

    ### --- index sets ----------------------------------------------------------------------------
    # a wildcard on a set binds only its indices: the colour δ, not the spacetime one
    ϰ2 = Index("ϰ2", col_rp)
    ws = DummyPatternIndex(["s"], col_rp)[1]
    δst, δcol = KroneckerDelta(μ => upper, ν => lower), KroneckerDelta(ϰ => upper, ϰ2 => lower)
    @test replace_pattern(δst * δcol, KroneckerDelta(wr => upper, ws => lower), Tensor("Ξ", [wr => upper, ws => lower])) ==
          δst * Tensor("Ξ", [ϰ => upper, ϰ2 => lower])
    # a wildcard in a string has no set and binds any
    @test replace_pattern(TensorExpression(δcol), "δ^{?r}_{?s}", Tensor("Ξ", [wr => upper, ws => lower])) ==
          TensorExpression(Tensor("Ξ", [ϰ => upper, ϰ2 => lower]))
    # a wildcard used twice binds one index, not two namesakes
    twin_rp = IndexSet("twin_rp", 4, upper)
    μtwin = Index("μ", twin_rp)
    @test replace_pattern(Ae(lower) * Tensor("Y", [μtwin => upper]), "A_{?x}Y^{?x}", Ze) ==
          Ae(lower) * Tensor("Y", [μtwin => upper])

    ### --- the search is complete and binds each factor once ------------------------------------
    # N_{?x}N_{?y}: the first assignment leaves ?P^{?y} unmatched, the other one matches
    Gq(i, p) = Tensor("N", [i => p])
    Bq(i, p) = Tensor("B", [i => p])
    @test replace_pattern(Gq(μ, lower) * Gq(ν, lower) * Gq(μ, upper), "N_{?x}N_{?y}?P^{?y}", Tensor("Zq", [DummyPatternIndex("x") => lower])) ==
          TensorExpression(Tensor("Zq", [ν => lower]))
    # repeat=false still replaces the whole pattern, a name twice in it
    @test replace_pattern(Tensor("Λ", [ϰ => upper]) * Bq(μ, upper) * Bq(ν, upper), "Λ^{?x}B^{?y}B^{?z}", Ze, false) ==
          TensorExpression(Ze)

    ### --- sign of reordering the matched factors to the pattern's order -------------------------
    fer_rp = IndexSet("fer_rp", 2, upper, Alakazam.fermionic)
    φ1, φ2 = Index(["φ1", "φ2"], fer_rp)
    Fa(i, p) = Tensor("Ψ", [i => p])                       # odd: its index is fermionic
    wf1, wf2 = DummyPatternIndex(["f", "g"], fer_rp)
    copyF = Fa(wf1, upper) * Fa(wf2, lower)
    # Ψ_1 Ψ^2 = -Ψ^2 Ψ_1, so a pattern in the other order picks up that sign
    @test isZeroTens(simplify(replace_pattern(Fa(φ1, lower) * Fa(φ2, upper), "Ψ^{?f}Ψ_{?g}", copyF) -
                              Fa(φ1, lower) * Fa(φ2, upper)))

    ### --- inside derivatives ---------------------------------------------------------------------
    xs_rp = Coordinate("xs_rp", spacetime_indices)
    Pd(i, p) = Tensor("Π", [i => p], xs_rp)
    wq1 = DummyPatternIndex(["q"], spacetime_indices)[1]
    Wd(i, p) = Tensor("Ω", [i => p])
    # the replacement's dummy pair is renamed away from the derivative's index
    inside = replace_pattern(PD("∂", Pd(ν, lower), xs_rp, μ => upper), "Π_{?q}",
                             Pd(wq1, lower) * Wd(ρ, lower) * Wd(ρ, upper))
    @test isZeroTens(simplify(inside - PD("∂", Pd(ν, lower) * Wd(σ, lower) * Wd(σ, upper), xs_rp, μ => upper)))
    # a wildcard name does not match a derivative, whatever indices it shows
    dP = PD("∂", Pd(ν, lower), xs_rp, μ => upper)
    @test replace_pattern(dP * Ce, "?A^{?x}_{?y}", Ze) == dP * Ce

    ### --- wildcard binding ---------------------------------------------------------------------
    # a repeated wildcard NAME demands the same tensor throughout
    @test replace_pattern(Ae(lower) * Be(upper), "?A_{?x}?A^{?x}", Ze) == Ae(lower) * Be(upper)
    @test replace_pattern(Aq(μ, lower) * Aq(μ, upper), "?A_{?x}?A^{?x}", Ze) == TensorExpression(Ze)
    # distinct wildcards are NOT required to bind distinct tensors
    @test replace_pattern(Aq(μ, lower) * Aq(μ, upper), "?P_{?x}?Q^{?x}", Ze) == TensorExpression(Ze)
    # but two pattern factors cannot bind the same factor
    @test replace_pattern(Aq(μ, lower) * Aq(ν, upper), "?P_{?x}?Q_{?y}", Ze) == Aq(μ, lower) * Aq(ν, upper)

    ### --- names and special tensors ------------------------------------------------------------
    # dotted and barred names survive the parser
    # stored mark first, however typed
    @test Alakazam.name(T"Ȧ_?x") == string(Alakazam.COMBINING_DOT, 'A') && Alakazam.name(T"Ā_?x") == Alakazam.barred('A')
    @test Alakazam.name(Tensor("Ȧ")) == Alakazam.name(Tensor("Ȧ")) == Alakazam.name(T"Adot") ==
          Alakazam.name(Tensor(string(Alakazam.COMBINING_DOT, 'A')))
    @test Tensor("Ȧ") == T"Adot"
    @test Index("Ȧ").name == Index("Ȧ").name == string(Alakazam.COMBINING_DOT, 'A')
    @test replace_pattern(Tensor("Ȧ", [μ => lower]) * Ce, "Ȧ_{?g}", Ze) == Ze * Ce
    # built-in tensors are matched by their printed name, and by wildcards
    @test Alakazam.name(Metric([μ => lower, ν => lower])) == "η"
    @test replace_pattern(Metric([μ => lower, ν => lower]) * Tensor("C", [ρ => upper]), "η_{?g?h}", Ze) ==
          Ze * Tensor("C", [ρ => upper])
    @test replace_pattern(Metric([μ => lower, ν => lower]) * Tensor("C", [ρ => upper]), "?P_{?g?h}", Ze) ==
          Ze * Tensor("C", [ρ => upper])
    # a Kronecker has mixed slots, so again it needs the macro
    @test replace_pattern(TensorExpression(KroneckerDelta(μ => lower, ν => upper) * Tensor("C", [ρ => upper])),
                          TensorTerm(T"δ_?g^?h"), TensorExpression(Ze)) == Ze * Tensor("C", [ρ => upper])
    # matching is by name, so a Fermion is matched by a plain pattern even though == now checks type
    @test replace_pattern(Fermion("A", [μ => lower]) * Ce, "A_{?g}", Ze) == Ze * Ce

    ### --- coefficients are carried through -----------------------------------------------------
    @test replace_pattern((3//4) * Ae(lower), "A_{?g}", Ze) == (3//4) * Ze
    @test replace_pattern(Ae(lower), "A_{?g}", 2 * Ze) == 2 * Ze
    @test replace_pattern(Ae(lower) * Ce, "A_{?g}", Ze + We) == Ze * Ce + We * Ce

    ### --- zero, and total annihilation ---------------------------------------------------------
    @test isZeroTens(replace_pattern(Ae(lower) * Ce, "A_{?x}", zero()))
    @test isZeroTens(replace_pattern(Ae(lower), "A_{?x}", zero()))

    ### --- graded signs accumulate one per crossing -----------------------------------------------
    Fe(p) = Tensor("F", [e => p]); Ge(p) = Tensor("G", [e => p])
    Hp = Tensor("H", [f => upper]); Jp = Tensor("J", [g => upper])
    @test grading(Fe(lower)) == 1 && grading(Hp) == 1 && grading(Jp) == 1
    @test replace_pattern(Fe(lower) * Ge(upper) * Hp * Jp, "F_{?x}G^{?x}", Ze) == Ze * Hp * Jp    # 0
    @test replace_pattern(Fe(lower) * Hp * Ge(upper) * Jp, "F_{?x}G^{?x}", Ze) == -(Ze * Hp * Jp) # 1
    @test replace_pattern(Fe(lower) * Hp * Jp * Ge(upper), "F_{?x}G^{?x}", Ze) == Ze * Hp * Jp    # 2

    ### --- commutator remainders, one per factor crossed ------------------------------------------
    # NB commutators are keyed by tensor NAME, so these must not reuse A/B/C from the block above.
    @matrix EdgeMx
    Pm = EdgeMx("P"); Qm = EdgeMx("Q"); Rm = EdgeMx("R"); Sm = EdgeMx("S"); Xm = EdgeMx("X")
    Symbolics.@syms hs
    @commutator [Rm, Qm] = hs * Sm
    @test !Alakazam.can_swap(Qm, Rm)
    @test replace_pattern(TensorExpression(Pm * Qm * Rm), "PQ", Xm) == Xm * Rm          # adjacent
    @test replace_pattern(TensorExpression(Pm * Rm * Qm), "PQ", Xm) == Xm * Rm + hs * Pm * Sm
    # two crossings give two remainders. They do not merge: S lands where each commutator was
    # formed, giving P S R from the outer crossing and P R S from the inner, and nothing licenses
    # reordering S past R
    @test replace_pattern(TensorExpression(Pm * Rm * Rm * Qm), "PQ", Xm) ==
          Xm * Rm * Rm + hs * Pm * Sm * Rm + hs * Pm * Rm * Sm
    # factors after the match are untouched
    @test replace_pattern(TensorExpression(Pm * Rm * Qm * EdgeMx("T")), "PQ", Xm) ==
          Xm * Rm * EdgeMx("T") + hs * Pm * Sm * EdgeMx("T")
    # a matrix with no registered relation cannot be crossed, so the match is not gathered
    @test replace_pattern(TensorExpression(Pm * EdgeMx("U") * Qm), "PQ", Xm) ==
          Pm * EdgeMx("U") * Qm

    ### --- operators --------------------------------------------------------------------------------
    gs = DummyPatternIndex("g", spacetime_indices)
    # a pattern reaches into an operator's operand
    @test replace_pattern(TensorExpression(PartialDerivative("∂", Tensor("A", [ν => lower], x), x, μ => lower)),
                          "A_{?g}", Tensor("B", [gs => lower], x)) ==
          TensorExpression(PartialDerivative("∂", Tensor("B", [ν => lower], x), x, μ => lower))
    # and a replacement may itself contain one
    @test replace_pattern(Tensor("Q", [ν => lower], x) * Tensor("C", [ρ => upper]), "Q_{?g}",
                          PartialDerivative("∂", Tensor("A", [gs => lower], x), x, μ => lower)) ==
          PartialDerivative("∂", Tensor("A", [ν => lower], x), x, μ => lower) * Tensor("C", [ρ => upper])

    ### --- repeat, and termination on self-referential replacements ---------------------------------
    @test replace_pattern(Aq(μ, lower) * Aq(ν, lower) * Aq(ρ, lower), "A_{?x}", Ze) == Ze * Ze * Ze
    @test replace_pattern(Aq(μ, lower) * Aq(ν, lower), "A_{?x}", Ze, false) == Ze * Aq(ν, lower)
    # replacing a tensor by itself, or by itself times something, must not loop forever
    @test replace_pattern(Ae(lower) * Ce, "A_{?x}", Ae(lower)) == Ae(lower) * Ce
    @test replace_pattern(Ae(lower) * Ce, "A_{?x}", Ae(lower) * We) == Ae(lower) * We * Ce

    ### --- hazard: a replacement may introduce an index already free in the term ---------------------
    # ν is free in C^{ν}, so this creates a contraction the user may not have intended. Pinned as
    # current behaviour: the replacement's indices are used as given, without renaming.
    @test replace_pattern(Ae(lower) * Ce, "A_{?g}", Tensor("B", [ν => lower])) ==
          Tensor("B", [ν => lower]) * Ce

    ### --- a decoy occurrence of the same name must not hide a match -------------------------------
    # a decoy of a DIFFERENT name is separated by the histogram
    @test replace_pattern(Tensor("D", [ν => lower]) * Aq(μ, lower) * Aq(μ, upper), "A_{?x}A^{?x}", Ze) ==
      Tensor("D", [ν => lower]) * Ze
    # a same-named decoy used to defeat the match: ?x bound to ν at position 1 and was never
    # reconsidered, though the pattern sits at positions 2,3. The scan now restarts from each
    # occurrence, so the later match is found.
    @test replace_pattern(Aq(ν, lower) * Aq(μ, lower) * Aq(μ, upper), "A_{?x}A^{?x}", Ze) ==
      Aq(ν, lower) * Ze
    @test replace_pattern(Aq(ν, lower) * Aq(ρ, lower) * Aq(μ, lower) * Aq(μ, upper), "A_{?x}A^{?x}", Ze) ==
      Aq(ν, lower) * Aq(ρ, lower) * Ze
    # a decoy in a slot the pattern cannot use never binds, so it was always harmless
    @test replace_pattern(Aq(ν, upper) * Aq(μ, lower) * Aq(μ, upper), "A_{?x}A^{?x}", Ze) ==
      Aq(ν, upper) * Ze
    # the matched factors need not be adjacent: here the pattern sits at positions 1 and 3
    @test replace_pattern(Aq(ν, lower) * Aq(μ, lower) * Aq(ν, upper), "A_{?x}A^{?x}", Ze) ==
      Ze * Aq(μ, lower)
    # two interleaved contractions, both replaced
    @test replace_pattern(Aq(μ, lower) * Aq(ν, lower) * Aq(ν, upper) * Aq(μ, upper), "A_{?x}A^{?x}", Ze) ==
      Ze * Ze
    # and a genuine non-match is still rejected
    @test replace_pattern(Aq(μ, lower) * Aq(ν, lower), "A_{?x}A^{?x}", Ze) ==
      Aq(μ, lower) * Aq(ν, lower)


    ###############################################
    ### ?A takes the matched NAME; ??A takes the matched OBJECT
    ###############################################
    firstt(v) = first(terms(first_summand(TensorExpression(v))))

    # a source carrying every kind of data a tensor can have
    Psrc = SymmetricTensor("P", [μ => lower, ν => lower], x, "lab" => lower)
    @test length(tableaux(Psrc)) == 1 && length(labels(Psrc)) == 1 && !isempty(Alakazam.function_of(Psrc))

    # ?A keeps only the name: coordinates, tableaux and labels come from the replacement as written
    viaName = firstt(replace_pattern(TensorExpression(Psrc), TensorTerm(T"?A_?g?h"), TensorExpression(T"?A_?g?h")))
    @test Alakazam.name(viaName) == "P"
    @test isempty(tableaux(viaName)) && isempty(labels(viaName)) && isempty(Alakazam.function_of(viaName))
    @test viaName != Psrc

    # ??A adopts the object, so replacing a tensor by itself is the identity
    viaObj = firstt(replace_pattern(TensorExpression(Psrc), TensorTerm(T"?A_?g?h"), TensorExpression(T"??A_?g?h")))
    @test viaObj == Psrc
    @test length(tableaux(viaObj)) == 1 && length(labels(viaObj)) == 1

    # the type comes with the object, so grading is preserved. Under ?A a Fermion would come back
    # as a Tensor and silently stop anticommuting.
    Fsrc = Fermion("P", [μ => lower, ν => lower], x)
    @test typeof(firstt(replace_pattern(TensorExpression(Fsrc), TensorTerm(T"?A_?g?h"),
                                        TensorExpression(T"?A_?g?h")))) == Tensor
    fObj = firstt(replace_pattern(TensorExpression(Fsrc), TensorTerm(T"?A_?g?h"), TensorExpression(T"??A_?g?h")))
    @test typeof(fObj) == Fermion && grading(fObj) == 1 && fObj == Fsrc

    # both forms name the same binding, and both parsers accept the doubled marker
    @test Alakazam.name(first(terms(Alakazam.parse_pattern2tensor("??A_{?g}")))) == "??A"
    @test Alakazam.name(first(terms(Alakazam.parse_pattern2tensor("?A_{?g}")))) == "?A"
    @test firstt(replace_pattern(TensorExpression(Psrc), "?A_{?g?h}", "??A_{?g?h}")) == Psrc


    ###############################################
    ### further edge cases
    ###############################################
    Pw(i, p) = Tensor("P", [i => p]); Qw(i, p) = Tensor("Q", [i => p])

    # a wildcard index will not bind across two different index sets
    @test replace_pattern(Pw(μ, lower) * Qw(e, upper), "P_{?g}Q^{?g}", Ze) == Pw(μ, lower) * Qw(e, upper)
    @test replace_pattern(Pw(μ, lower) * Qw(μ, upper), "P_{?g}Q^{?g}", Ze) == TensorExpression(Ze)
    # distinct wildcards may of course span different sets
    @test replace_pattern(Pw(μ, lower) * Qw(e, upper), "P_{?g}Q^{?h}", Ze) == TensorExpression(Ze)

    # one expression factor cannot fill two pattern slots
    @test replace_pattern(Aq(μ, lower), "A_{?x}A^{?y}", Ze) == TensorExpression(Aq(μ, lower))
    @test replace_pattern(Aq(μ, lower) * Aq(μ, upper), "A_{?x}A^{?x}A_{?y}", Ze) ==
          Aq(μ, lower) * Aq(μ, upper)
    # two disjoint copies are both replaced when repeating, one when not
    @test replace_pattern(Aq(μ, lower) * Aq(μ, upper) * Aq(ν, lower) * Aq(ν, upper), "A_{?x}A^{?x}", Ze) ==
          Ze * Ze
    @test replace_pattern(Aq(μ, lower) * Aq(μ, upper) * Aq(ν, lower) * Aq(ν, upper), "A_{?x}A^{?x}", Ze, false) ==
          Ze * Aq(ν, lower) * Aq(ν, upper)
    # the same wildcard twice on ONE tensor is a self-contraction
    @test replace_pattern(Tensor("A", [μ => lower, μ => lower]), "A_{?x?x}", Ze) == TensorExpression(Ze)

    # a pattern carrying no coordinates still matches a coordinate-dependent tensor
    @test replace_pattern(Tensor("P", [μ => lower], x) * Ce, "P_{?g}", Ze) == Ze * Ce

    # tableaux survive a replacement, and remain functionally live
    Asym = AntisymmetricTensor("A", [DummyPatternIndex("g", spacetime_indices) => lower,
                                     DummyPatternIndex("h", spacetime_indices) => lower])
    repl = firstt(replace_pattern(TensorExpression(Tensor("P", [μ => lower, ν => lower])), "P_{?g?h}", Asym))
    @test length(tableaux(repl)) == 1
    @test isZeroTens(Alakazam.hard_simplify(repl * SymmetricTensor("B", [μ => upper, ν => upper])))

    # a pattern reaches through two levels of operator nesting
    inner2 = PartialDerivative("∂", Tensor("A", [ν => lower], x), x, μ => lower)
    @test replace_pattern(TensorExpression(PartialDerivative("∂", inner2, x, ρ => lower)),
                          "A_{?g}", Tensor("B", [gs => lower], x)) ==
          TensorExpression(PartialDerivative("∂",
              PartialDerivative("∂", Tensor("B", [ν => lower], x), x, μ => lower), x, ρ => lower))

    # degenerate inputs are handled rather than crashing
    @test isZeroTens(replace_pattern(zero(), "A_{?g}", Ze))
    @test replace_pattern(Aq(μ, lower), "A_{?g}", Ze) == TensorExpression(Ze)
    # a replacement naming an index the pattern never bound is reported, not silently dropped
    @test_throws InvalidReplacementPattern replace_pattern(
        Aq(μ, lower), "A_{?g}", Tensor("B", [DummyPatternIndex("zz", spacetime_indices) => lower]))

    # replacement is idempotent once the pattern is gone
    once = replace_pattern(Aq(μ, lower) * Ce, "A_{?g}", Ze)
    @test replace_pattern(once, "A_{?g}", Ze) == once

    # a fermion sitting between two matched matrices is crossed, and the commutator still fires
    ferm = Tensor("F", [e => lower])
    @test replace_pattern(TensorExpression(Pm * ferm * Rm * Qm), "PQ", Xm) ==
          Xm * ferm * Rm + hs * Pm * Sm * ferm


    ###############################################
    ### wildcard names are resolved wherever they sit, and reported when unbound
    ###############################################
    Pco = Tensor("P", [μ => lower], x); Cup = Tensor("C", [ν => upper])

    # a wildcard nested in an operator operand used to leak the literal "?A"/"??A" into the result
    @test replace_pattern(TensorExpression(Pco * Cup), "?A_{?g}",
                          PartialDerivative("∂", Tensor("??A", [gs => lower]), x, ρ => lower)) ==
          PartialDerivative("∂", Pco, x, ρ => lower) * Cup
    # ?A takes only the name, so the result carries no coordinate dependence
    @test replace_pattern(TensorExpression(Pco * Cup), "?A_{?g}",
                          PartialDerivative("∂", Tensor("?A", [gs => lower]), x, ρ => lower)) ==
          PartialDerivative("∂", Tensor("P", [μ => lower]), x, ρ => lower) * Cup
    # ... at any depth
    @test replace_pattern(TensorExpression(Pco * Cup), "?A_{?g}",
              PartialDerivative("∂", PartialDerivative("∂", Tensor("??A", [gs => lower]), x, σ => lower),
                                x, ρ => lower)) ==
          PartialDerivative("∂", PartialDerivative("∂", Pco, x, σ => lower), x, ρ => lower) * Cup

    # an unbound wildcard name is reported rather than printed into the answer
    @test_throws InvalidReplacementPattern replace_pattern(
        TensorExpression(Pco), "?B_{?g}", Alakazam.parse_pattern2tensor("?A_{?g}"))
    @test_throws InvalidReplacementPattern replace_pattern(
        TensorExpression(Pco), "?B_{?g}", Alakazam.parse_pattern2tensor("??A_{?g}"))
    @test_throws InvalidReplacementPattern replace_pattern(
        TensorExpression(Pco), "P_{?g}", Alakazam.parse_pattern2tensor("?A_{?g}"))

    ###############################################
    ### ??A resolution details
    ###############################################
    # the adopted data wins over anything written on the ??A itself
    @test labels(firstt(replace_pattern(TensorExpression(Psrc), "?A_{?g?h}",
                                        TensorExpression(T"??A_?g?h_'own'")))) == ["lab" => lower]
    # whereas ?A keeps what was written, since it takes only the name
    @test labels(firstt(replace_pattern(TensorExpression(Psrc), "?A_{?g?h}",
                                        TensorExpression(T"?A_?g?h_'own'")))) == ["own" => lower]
    # built-in tensor types are adopted with their type intact
    @test typeof(firstt(replace_pattern(TensorExpression(Metric([μ => lower, ν => lower])), "?A_{?g?h}",
                        Alakazam.parse_pattern2tensor("??A_{?g?h}")))) == Metric
    # a replacement may use the same wildcard more than once
    @test replace_pattern(TensorExpression(Pco * Cup), "?A_{?g}",
                          Alakazam.parse_pattern2tensor("?A_{?g}?A^{?g}")) ==
          Tensor("P", [μ => lower]) * Tensor("P", [μ => upper]) * Cup
    # ??A -> ??A is the identity and must not loop under repeat
    @test firstt(replace_pattern(TensorExpression(Psrc), "?A_{?g?h}", TensorExpression(T"??A_?g?h"))) == Psrc


    ###############################################
    ### every combination of argument forms is accepted
    ### Expression, pattern and replacement may each be a bare tensor, a term, an expression, or
    ### (pattern/replacement) a pattern string. Object patterns used to work in one shape only.
    ###############################################
    gmatch = DummyPatternIndex("g", spacetime_indices)
    let exps = (Tensor("A", [μ => lower]),
                TensorTerm(Tensor("A", [μ => lower])),
                TensorExpression(Tensor("A", [μ => lower]))),
        pats = ("A_{?g}", TensorTerm(Tensor("A", [gmatch => lower])), Tensor("A", [gmatch => lower])),
        reps = (Tensor("Z"), TensorTerm(Tensor("Z")), TensorExpression(Tensor("Z")), "Z")

        @test all(replace_pattern(e, p, r) == TensorExpression(Tensor("Z"))
                  for e in exps, p in pats, r in reps)
    end

    ###############################################
    ### the call leaves its arguments alone
    ###############################################
    src_e = Tensor("A", [μ => lower]) * Tensor("C", [ν => upper])
    src_before = string(src_e)
    reusable = Tensor("B", [gmatch => lower])
    reusable_before = string(reusable)
    @test replace_pattern(src_e, "A_{?g}", reusable) == Tensor("B", [μ => lower]) * Tensor("C", [ν => upper])
    @test string(src_e) == src_before                      # the expression is not mutated
    @test string(reusable) == reusable_before              # nor is the replacement
    # so the same replacement object may be reused, as a rule table would
    @test replace_pattern(Tensor("A", [ν => lower]), "A_{?g}", reusable) ==
          TensorExpression(Tensor("B", [ν => lower]))

    ###############################################
    ### repeat terminates and reaches every occurrence
    ###############################################
    let idxs = [Index("rp$(k)", spacetime_indices) for k in 1:40]
        many = prod(Tensor("A", [i => lower]) for i in idxs)
        done = replace_pattern(many, "A_{?g}", Tensor("Z"))
        @test length(terms(first_summand(done))) == 40
        @test all(Alakazam.name(t) == "Z" for t in terms(first_summand(done)))
    end

    ###############################################
    ### solve_linear
    ###############################################
    let y = Coordinate("slv_y", spacetime_indices),
        p = Index("slva", spacetime_indices), q = Index("slvb", spacetime_indices),
        A = Tensor("A", [p => lower], y), B = Tensor("B", [p => lower], y),
        C = Tensor("C", [p => lower, q => lower], y), E = Tensor("E", [q => lower], y),
        ∂ = PD("∂", [y], [q => lower])

        @test solve_linear(2 * A + B, A) == (A, -1//2 * B)
        @test solve_linear(TensorExpression(A - B), A) == (A, TensorExpression(B))
        # coefficients of the target are gathered from wherever they occur
        @test solve_linear(A + A + B, A) == (A, -1//2 * B)
        # a complex coefficient stays exact rather than falling to floating point
        @test solve_linear(im//2 * A + B, A) == (A, Alakazam.simplify(2im * B))
        # an operator is as good a target as a tensor, and the two are distinct
        @test solve_linear(∂(A) - C, ∂(A)) == (∂(A), TensorExpression(C))

        # failure is reported, not raised, so a caller can sweep a list of candidates. The
        # equation comes back untouched alongside the `nothing`.
        @test solve_linear(∂(A) - C, A)[1] === nothing              # only ∂⟦A⟧ occurs, not A
        let (t, back) = solve_linear(TensorExpression(B), A)                        # absent
            @test t === nothing && back == TensorExpression(B)
        end
        @test solve_linear(TensorExpression(A * E), A)[1] === nothing # nonlinear
        @test solve_linear(TensorExpression(A * E), A)[2] == TensorExpression(A * E)

        # which is what makes a search over candidates work: the first that comes out wins
        eqn = 2 * A + B
        @test first(r for r in (solve_linear(eqn, t) for t in (E, A, B)) if r[1] !== nothing) ==
              (A, -1//2 * B)
    end

    ###############################################
    ### rewriting inside an operator's operand
    ###############################################
    # A rule has to reach into an operand wherever the operator sits.
    let w = Coordinate("opd_w", spacetime_indices),
        p = Index("opda", spacetime_indices), q = Index("opdb", spacetime_indices),
        ∂ = PD("∂", [w], [q => lower]),
        A = Tensor("A", [p => lower], w), Z = Tensor("Z", [p => lower], w),
        Q = Tensor("Q", w)

        @test replace_pattern(TensorExpression(∂(A)), TensorTerm(A), Z) == TensorExpression(∂(Z))
        # an operator sharing its term with another factor
        @test replace_pattern(TensorExpression(Q * ∂(A)), TensorTerm(A), Z) == Q * ∂(Z)
        #  nested chains
        @test replace_pattern(TensorExpression(Q * ∂(∂(A))), TensorTerm(A), Z) == Q * ∂(∂(Z))
        # a replacement introducing its own operators must not be descended into forever
        @test replace_pattern(TensorExpression(Q * A), TensorTerm(A), ∂(Z)) == Q * ∂(Z)
        # labels discriminate inside an operand
        let L1 = Tensor("A", [p => lower], w, ["1" => lower]),
            L2 = Tensor("A", [p => lower], w, ["2" => lower])

            @test replace_pattern(TensorExpression(Q * ∂(L1)), TensorTerm(L1), Z) == Q * ∂(Z)
            @test replace_pattern(TensorExpression(Q * ∂(L2)), TensorTerm(L1), Z) == Q * ∂(L2)
            # pattern naming no label is still a wildcard over them
            @test replace_pattern(TensorExpression(Q * ∂(L2)), TensorTerm(A), Z) == Q * ∂(Z)
        end
    end

    ###############################################
    ### labels are a discriminator everywhere, not only at the top level
    ###############################################
    # two components of one superfield share a name, a coordinate and an index structure, and are told apart by their label alone. 
    let y = Coordinate("lbl_y", spacetime_indices),
        ∂ = PD("∂", [y], [Index("lblm", spacetime_indices) => lower]),
        L10 = Tensor("Q", [Index("lbla", spacetime_indices) => lower], y, ["(1,0)" => lower]),
        L01 = Tensor("Q", [Index("lbla", spacetime_indices) => lower], y, ["(0,1)" => lower]),
        Z = Tensor("Z", [Index("lbla", spacetime_indices) => lower], y)
        @test labels(L10) != labels(L01)
        @test L10 != L01
        @test TensorTerm(L10) != TensorTerm(L01)
        # expression equality runs through `same_tensor_mod_syms`, which must also see the label
        @test TensorExpression(L10) != TensorExpression(L01)
        # `==` is only usable as a Dict key if the hash agrees with it
        @test hash(L10) != hash(L01)
        # sum of two components must not collapse to one
        @test length(summands(Alakazam.simplify(TensorExpression(L10) + TensorExpression(L01)))) == 2
        # an operator carries none of its operand's labels, so equality has to look through it
        @test ∂(L10) != ∂(L01)
        # same for pattern matching, or a rule for one component fires on the other
        @test replace_pattern(TensorExpression(∂(L01)), TensorTerm(∂(L10)), Z) ==
              TensorExpression(∂(L01))
        @test replace_pattern(TensorExpression(∂(L10)), TensorTerm(∂(L10)), Z) ==
              TensorExpression(Z)
        # a pattern naming no labels stays a wildcard over them, as it was before labels existed
        let U = Tensor("Q", [Index("lbla", spacetime_indices) => lower], y)
            @test replace_pattern(TensorExpression(∂(L01)), TensorTerm(∂(U)), Z) ==
                  TensorExpression(Z)
        end
        # a pattern with coordinates matches only those; a string without any matches all
        let Qy = Tensor("K", [Index("lbla", spacetime_indices) => lower], y),
            Qyy = Tensor("K", [Index("lbla", spacetime_indices) => lower], [y, Coordinate("lbl_y2", spacetime_indices)])
            @test replace_pattern(TensorExpression(Qyy), TensorTerm(Qy), Z) == TensorExpression(Qyy)
            @test replace_pattern(TensorExpression(Qy), TensorTerm(Qy), Z) == TensorExpression(Z)
            @test replace_pattern(TensorExpression(Qyy), "K_{?a}", Z) == TensorExpression(Z)
        end

        # operand's name needs the same treatment. The histogram classes factors by `name`,
        # which for ∂_μ⟦R⟧ is the operator's, so without a further check every derivative sits in
        # one class and a rule written for one field fires on any other of the same shape.
        let R = Tensor("R", [Index("lbla", spacetime_indices) => lower], y),
            r = Tensor("r", [Index("lbla", spacetime_indices) => lower], y)

            @test replace_pattern(TensorExpression(∂(r)), TensorTerm(∂(R)), Z) ==
                  TensorExpression(∂(r))
            @test replace_pattern(TensorExpression(∂(R)), TensorTerm(∂(R)), Z) == TensorExpression(Z)
            # nested chains too
            @test replace_pattern(TensorExpression(∂(∂(r))), TensorTerm(∂(∂(R))), Z) ==
                  TensorExpression(∂(∂(r)))
            # but a wildcard operand stays a wildcard: ∂⟦?A⟧ still takes any derivative.
            let wild = Tensor("?A", [Index("lbla", spacetime_indices) => lower], y)
                @test replace_pattern(TensorExpression(∂(r)), TensorTerm(∂(wild)), Z) ==
                      TensorExpression(Z)
                @test replace_pattern(TensorExpression(∂(R)), TensorTerm(∂(wild)), Z) ==
                      TensorExpression(Z)
            end
        end
    end

    # an operand replaced by zero takes its derivative, and the term, with it. Left as ∂⟦0⟧ it read
    # as a bare operator and kept the partner of a dummy as a stray free index
    let st0 = IndexSet("rep0_st", 4, upper), (μ0, ν0, ρ0) = Index(["μ0", "ν0", "ρ0"], st0)
        x0 = Coordinate("rep0_x", st0)
        A0(i) = Tensor("A", [i => lower], x0); B0(i) = Tensor("B", [i => upper], x0); C0(i) = Tensor("C", [i => lower], x0)
        d0(i, T) = PartialDerivative("∂", T, [x0], [i => lower])
        @test isZeroTens(replace_pattern(TensorExpression(d0(μ0, A0(ν0) * B0(ν0))), "A_{?a}", TensorExpression(0)))
        e = replace_pattern(TensorExpression(d0(μ0, A0(ν0)) * B0(ν0)), "A_{?a}", TensorExpression(0))
        @test isZeroTens(e) && e + C0(μ0) == TensorExpression(C0(μ0))
        @test isZeroTens(replace_pattern(TensorExpression(d0(μ0, d0(ρ0, A0(ν0))) * B0(ν0)), "A_{?a}", TensorExpression(0)))
        @test isZeroTens(replace_pattern(TensorExpression(d0(μ0, A0(ν0)) * B0(ν0)), "A_{?a}", A0(ν0) - A0(ν0)))
        # a bare operator, standing for one not yet applied, is still left as it is
        bare = PartialDerivative("∂", [x0], [μ0 => lower])
        @test replace_pattern(TensorExpression(B0(ν0) * bare), "A_{?a}", TensorExpression(0)) == TensorExpression(B0(ν0) * bare)
        # a function of zero is its value there: cos(0) = 1
        @test replace_pattern(TensorExpression(cos(A0(ν0) * B0(ν0))), "A_{?a}", TensorExpression(0)) == TensorExpression(1)
        @test isZeroTens(replace_pattern(1 - cos(Tensor("P", x0)), "P", TensorExpression(0)))
        # and a summand replaced by zero drops out, next to one with free indices
        @test replace_pattern(TensorExpression(A0(ν0) * B0(ν0) * C0(μ0)) + TensorExpression(Tensor("C", [μ0 => lower], x0) * Tensor("P", x0)),
                              "A_{?a}", TensorExpression(0)) == TensorExpression(Tensor("C", [μ0 => lower], x0) * Tensor("P", x0))
    end

    # a bracket's first argument is replaced too; `replace` leaves its input alone
    let (F0, X0, Y0) = (Alakazam.Matrix("F"), Alakazam.Matrix("X"), Alakazam.Matrix("Y"))
        r = replace_pattern(TensorExpression(Lie(F0, X0, 0)) + TensorExpression(Lie(X0, F0, 0)), TensorTerm(F0), TensorExpression(Y0))
        @test isZeroTens(simplify(expand_commutators(r)))
        @test !any(t -> t isa Alakazam.LieBracketSuperType && occursin("F", string(t)), (t for (_, tt) in summands(r) for t in terms(tt)))
    end
    let st0 = IndexSet("rep1_st", 3, upper), μ1 = Index("μ1", st0)
        E = TensorExpression(Tensor("A", [μ1 => lower]) * Tensor("B", [μ1 => upper]))
        E0 = string(E)
        r = Alakazam.replace(TensorExpression(Tensor("S") * Tensor("A") * Tensor("A")), Tensor("A"), Tensor("Z"), false)
        @test r == TensorExpression(Tensor("S") * Tensor("Z") * Tensor("A"))        # the first match, not the first factor
        Alakazam.replace(E, Tensor("A", [μ1 => lower]), Tensor("Z", [μ1 => lower]))
        @test string(E) == E0                                                  # the argument is unchanged
    end
    # a replacement's dummy in the operands of two operators: a name each
    let ost = IndexSet("rep_op_st", 6, upper), (om, on, ok, ol, oa) = Index(["rop_m", "rop_n", "rop_k", "rop_l", "rop_a"], ost)
        ox = Coordinate("rep_op_x", ost)
        oD(i) = Derivative("rop_∂", ox, i => lower)
        oE(i) = Tensor("rop_E", [i => upper], ox)
        oAB(i, j) = Tensor("rop_A", [i => upper, j => upper], ox) * Tensor("rop_B", [j => lower], ox)
        oY = Tensor("rop_Y", [om => upper, on => lower, ok => upper, ol => lower])
        r = replace_pattern(oD(om)(oE(on)) * oD(ok)(oE(ol)) * oY, oE(DummyPatternIndex("rop_w", ost)),
                            oAB(DummyPatternIndex("rop_w", ost), oa))
        ob = Index("rop_b", ost)
        @test isZeroTens(simplify(r - oD(om)(oAB(on, oa)) * oD(ok)(oAB(ol, ob)) * oY))
        @test product_rule(r) isa TensorExpression
        # and the top level replaced too, beside them
        oc, od = Index("rop_c", ost), Index("rop_d", ost)
        r2 = replace_pattern(oD(om)(oE(on)) * oD(ok)(oE(ol)) * oE(oc) * Tensor("rop_C", [oc => lower]) * oY,
                             oE(DummyPatternIndex("rop_w", ost)), oAB(DummyPatternIndex("rop_w", ost), oa))
        @test isZeroTens(simplify(r2 - oD(om)(oAB(on, oa)) * oD(ok)(oAB(ol, ob)) * oAB(oc, od) * Tensor("rop_C", [oc => lower]) * oY))
    end
    # a free wildcard binds the other level where a metric relates the two
    let lG = IndexSet("rep_lv_g", (0, 5), lower), (lα, lβ) = Index(["rlv_α", "rlv_β"], lG)
        lw = DummyPatternIndex("rlv_w", lG)
        lA(i) = Tensor("rlv_A", [i]); lB(i) = Tensor("rlv_B", [i]); lC(i) = Tensor("rlv_C", [i])
        lsame(x, y) = isZeroTens(simplify(TensorExpression(x) - TensorExpression(y)))
        @test lsame(replace_pattern(lA(lα => upper), lA(lw => lower), lB(lw => lower)), lB(lα => upper))
        @test lsame(replace_pattern(lA(lα => upper) * lA(lβ => lower), lA(lw => lower), lB(lw => lower)), lB(lα => upper) * lB(lβ => lower))
        @test lsame(replace_pattern(lA(lα => upper) * lC(lα => lower), lA(lw => lower), lB(lw => lower)), lB(lα => upper) * lC(lα => lower))
        # an antisymmetric metric: both sides raised alike, so no sign
        lS = IndexSet("rep_lv_sp", 2, lower, fermionic, EpsilonTensor)
        la, = Index(["rlv_a"], lS); lwa = DummyPatternIndex("rlv_wa", lS)
        @test lsame(replace_pattern(Tensor("rlv_ψ", [la => upper]), Tensor("rlv_ψ", [lwa => lower]), Tensor("rlv_χ", [lwa => lower])),
                    Tensor("rlv_χ", [la => upper]))
        # no metric, no other level
        lN = IndexSet("rep_lv_nm", 4, upper); lN.metric_type = nothing
        lm, = Index(["rlv_m"], lN); lwm = DummyPatternIndex("rlv_wm", lN)
        @test replace_pattern(Tensor("rlv_D", [lm => upper]), Tensor("rlv_D", [lwm => lower]), Tensor("rlv_E", [lwm => lower])) ==
              TensorExpression(Tensor("rlv_D", [lm => upper]))
        # in an operand only through a metric the derivative passes; its own index always
        lV = IndexSet("rep_lv_v", 4, upper)
        lμ, lν = Index(["rlv_μ", "rlv_ν"], lV)
        lx = Coordinate("rep_lv_x", lV)
        lwμ, lwν = DummyPatternIndex(["rlv_wμ", "rlv_wν"], lV)
        l∂(i, X) = PartialDerivative("rlv_∂", X, lx, i)
        lF(i) = Tensor("rlv_F", [i], lx); lH(i, j) = Tensor("rlv_H", [i, j], lx)
        lrule = (l∂(lwμ => lower, lF(lwν => lower)), lH(lwμ => lower, lwν => lower))
        @test lsame(replace_pattern(l∂(lμ => lower, lF(lν => upper)), lrule...), lH(lμ => lower, lν => upper))
        metric_function!(lV, lx)
        @test isZeroTens(replace_pattern(l∂(lμ => lower, lF(lν => upper)), lrule...) - l∂(lμ => lower, lF(lν => upper)))   #kept
        @test lsame(replace_pattern(l∂(lμ => upper, lF(lν => lower)), lrule...), lH(lμ => upper, lν => lower))
        metric_function!(lV)
    end
    # an operator over ??A matches any operand, which ??A is in the replacement
    let wst = IndexSet("rep_ow_st", 6, upper), (wM, wN, wK, wL) = Index(["row_M", "row_N", "row_K", "row_L"], wst)
        wst.metric_type = nothing
        wx = Coordinate("rep_ow_x", wst)
        w∂(i, p, X) = PartialDerivative("row_∂", X, wx, i => p)
        wφ = Tensor("row_φ", wx)
        wH(i, j) = Tensor("row_H", [i => lower, j => lower], wx)
        ww = DummyPatternIndex("row_w", wst)
        pat = w∂(ww, upper, Tensor("??A")) * w∂(ww, lower, Tensor("??B"))
        for e in (w∂(wN, upper, wφ) * w∂(wN, lower, wφ), w∂(wN, upper, wφ) * w∂(wN, lower, wH(wK, wL)),
                  w∂(wN, upper, wφ) * w∂(wN, lower, w∂(wK, lower, wφ)), w∂(wN, upper, wφ * wφ + wφ) * w∂(wN, lower, wφ))
            @test isZeroTens(replace_pattern(TensorExpression(e), pat, 0))
        end
        # a lone derivative is not the pattern; ?A is still a scalar tensor
        @test !isZeroTens(replace_pattern(TensorExpression(w∂(wN, upper, wφ) * wH(wN, wK)), pat, 0))
        @test !isZeroTens(replace_pattern(TensorExpression(w∂(wN, upper, wφ) * w∂(wN, lower, wH(wK, wL))),
                                          w∂(ww, upper, Tensor("?A")) * w∂(ww, lower, Tensor("?B")), 0))
        # the operand written back under the other index; twice, dummies apart
        wB(i) = Tensor("row_B", [i => lower], wx)
        wC(i) = Tensor("row_C", [i => upper], wx)
        wG(i, j) = Tensor("row_G", [i => upper, j => lower])
        r = replace_pattern(TensorExpression(w∂(wN, lower, wB(wK) * wC(wK)) * wC(wN)), w∂(ww, lower, Tensor("??A")),
                            wG(wM, ww) * w∂(wM, lower, Tensor("??A")))
        @test isZeroTens(simplify(r - wG(wM, wN) * w∂(wM, lower, wB(wK) * wC(wK)) * wC(wN)))
        r = replace_pattern(TensorExpression(w∂(wN, lower, wB(wK) * wC(wK))), w∂(ww, lower, Tensor("??A")),
                            Tensor("??A") * w∂(ww, lower, Tensor("??A")))
        @test isZeroTens(simplify(r - wB(wL) * wC(wL) * w∂(wN, lower, wB(wK) * wC(wK))))
    end
    # an operator over a product, sum or multiple matches that operand only: exp(2φ) is not exp(3φ)
    let fst = IndexSet("rep_fo_st", 4, lower), (fμ, fν, fρ, fσ) = Index(["rfo_μ", "rfo_ν", "rfo_ρ", "rfo_σ"], fst)
        fx = Coordinate("rfo_x", [fst])
        f∂(i, X) = PD("rfo_∂", X, [fx], [i])
        fxv(i) = Tensor("rfo_x", [i], fx)
        fk(i) = Tensor("rfo_k", [i])
        fq(i) = Tensor("rfo_q", [i])
        fA(i) = Tensor("rfo_A", [i], fx)
        fφ = Tensor("rfo_φ", IndexPair[], fx)
        fsame(a, b) = isZeroTens(simplify(TensorExpression(a) - TensorExpression(b)))
        fe(c, v, d) = Base.exp(c * im * v(d => lower) * fxv(d => upper))
        wild = cadabra_rule(fe(1, fk, fρ), 3)
        @test fsame(replace_pattern(fe(1, fk, fσ), wild...), 3)
        @test fsame(replace_pattern(fe(1, fk, fσ), fe(1, fk, fρ), 3), 3)          #fixed indices, the dummy renamed
        for T in (fe(2, fk, fσ), fe(1, fq, fσ))
            @test fsame(replace_pattern(T, wild...), T)
            @test fsame(replace_pattern(T, fe(1, fk, fρ), 3), T)
        end
        d = cadabra_rule(f∂(fμ => lower, fe(1, fk, fρ)), im * fk(fμ => lower))
        @test fsame(replace_pattern(f∂(fν => lower, fe(1, fk, fσ)), d...), im * fk(fν => lower))
        @test fsame(replace_pattern(f∂(fν => lower, fe(2, fk, fσ)), d...), f∂(fν => lower, fe(2, fk, fσ)))
        B = Tensor("rfo_B", [fρ => lower, fσ => lower])
        two = cadabra_rule(f∂(fρ => lower, 2 * fA(fσ => lower)), B)
        @test fsame(replace_pattern(f∂(fν => lower, 3 * fA(fμ => lower)), two...), f∂(fν => lower, 3 * fA(fμ => lower)))
        @test fsame(replace_pattern(f∂(fν => lower, 2 * fA(fμ => lower)), two...), Tensor("rfo_B", [fν => lower, fμ => lower]))
        @test fsame(replace_pattern(Base.exp(3 * fφ), Base.exp(2 * fφ), 1), Base.exp(3 * fφ))
        @test fsame(replace_pattern(Base.exp(2 * fφ), Base.exp(2 * fφ), 1), 1)
        ak = cadabra_rule(f∂(fρ => lower, fA(fσ => lower) * fk(fσ => upper)), 7)
        @test fsame(replace_pattern(f∂(fμ => lower, fA(fν => lower) * fA(fν => upper)), ak...),
                    f∂(fμ => lower, fA(fν => lower) * fA(fν => upper)))
        @test fsame(replace_pattern(f∂(fμ => lower, fA(fν => lower) * fk(fν => upper)), ak...), 7)
        # partials commute: the other order matches too, ∂_{νρ}h_μ^ρ (arXiv:2210.00007)
        fh(i, j) = Tensor("rfo_h", [i, j], fx, generate_symmetric_tableau(2))
        fX(i, j) = Tensor("rfo_X", [i, j], fx)
        ch = cadabra_rule(f∂(fν => lower, f∂(fρ => lower, fh(fμ => lower, fρ => upper))), fX(fμ => lower, fν => lower))
        for T in (f∂(fν => lower, f∂(fρ => upper, fh(fμ => lower, fρ => lower))),
                  f∂(fρ => upper, f∂(fν => lower, fh(fμ => lower, fρ => lower))))
            @test fsame(replace_pattern(T, ch...), fX(fμ => lower, fν => lower))
            @test fsame(substitute_cadabra(T, [ch]), fX(fμ => lower, fν => lower))
        end
    end

    @testset "pattern strings: spaces are ignored" begin
        let ss = IndexSet("spc_st", 4, upper), (sa, sb) = Index(["spc_a", "spc_b"], ss)
            A, B, C = Tensor("A", sa => lower), Tensor("B", sa => upper), Tensor("C")
            G, Z = Tensor("G", sa => lower, sb => lower), Tensor("Z")
            @test replace_pattern(A * B + C, "A_{?x} B^{?x}", Z) == Z + C
            @test replace_pattern(TensorExpression(G), " G_{?x ?y} ", Z) == TensorExpression(Z)
            @test keep(A * B + C, "A_{?x} B^{?x}") == TensorExpression(A * B)
            @test length(terms(Alakazam.parse_pattern2tensor("A_{?x} B^{?x}"))) == 2
            @test replace_pattern(TensorExpression(G), "G_{?x?y}", "A_{?x} B_{?y}") == A * Tensor("B", sb => lower)
        end
    end
    @testset "pattern strings: ??a is any index of a's set, and δ one up one down the Kronecker delta" begin
        C = IndexSet("rpw_curved", 3, upper, nothing)
        F = IndexSet("rpw_flat", 3, upper, nothing)
        ƛ, ƞ = Index(["ƛ", "ƞ"], C)
        ʎ, ʊ = Index(["ʎ", "ʊ"], F)
        E1 = TensorExpression(Tensor("E", ƞ => lower, ʊ => upper))
        E2 = TensorExpression(Tensor("E", ʊ => lower, ƞ => upper))
        @test replace_pattern(E1, "E_{??ƛ}^{??ʎ}", "F_{??ƛ}^{??ʎ}") == TensorExpression(Tensor("F", ƞ => lower, ʊ => upper))
        @test replace_pattern(E2, "E_{??ƛ}^{??ʎ}", "F_{??ƛ}^{??ʎ}") == E2              #the sets the other way round
        @test replace_pattern(E2, "E_{?ƛ}^{?ʎ}", "F_{?ƛ}^{?ʎ}") == TensorExpression(Tensor("F", ʊ => lower, ƞ => upper))
        @test isZeroTens(replace_pattern(E1, "E_{??ƛ}^{??ʎ}", 0))
        @test_throws InvalidReplacementPattern replace_pattern(E1, "E_{??ɸ}^{??ʎ}", 0)     #no index ɸ
        # a δ put in at mixed levels is the Kronecker delta, though a plain δ is registered
        Tensor("δ", ƛ => lower, ƞ => lower)
        r =replace_pattern(TensorExpression(Tensor("E", ƛ => lower, ʊ => upper)), "E_{??ƛ}^{??ʎ}", "G^{??ʎ}δ_{??ƛ}^{ƞ}")
        @test any(t -> t isa KroneckerDelta, terms(only(summands(r))[2]))
        @test r == TensorExpression(Tensor("G", ʊ => upper) * KroneckerDelta([ƛ => lower, ƞ => upper]))
    end

    @testset "a symmetric or antisymmetric factor matches in each order of its slots" begin
        let S = IndexSet("rsy_st", 4, upper, nothing),
            (sa, sb, sc, sd, sm, sn) = Index(["rsy_a", "rsy_b", "rsy_c", "rsy_d", "rsy_m", "rsy_n"], S),
            (wa, wb, wc, wm) = (DummyPatternIndex("rsy_wa", S), DummyPatternIndex("rsy_wb", S),
                                DummyPatternIndex("rsy_wc", S), DummyPatternIndex("rsy_wm", S))
            sx = Coordinate("rsy_x", [S])
            g(i, j) = Tensor("rsy_g", [i => upper, j => upper], sx, generate_symmetric_tableau(2))
            e(i, m) = Tensor("rsy_e", [i => lower, m => upper])
            A(m) = Tensor("rsy_A", [m => lower])
            h(i, m) = Tensor("rsy_h", [i => upper, m => upper])
            Ж(i, j, k) = Tensor("Ж", [i => lower, j => lower, k => upper], generate_antisymmetric_tableau(2))
            Б(i) = Tensor("Б", [i => lower])
            V(i) = Tensor("rsy_V", [i => upper])
            ∂(i, X) = PD("rsy_∂", X, [sx], [i => lower])
            same(a, b) = isZeroTens(simplify(TensorExpression(a) - TensorExpression(b)))
            # g symmetric: g^{??a ??b} e_{??a} matches g^{ba} e_a too
            ge = g(wa, wb) * e(wa, wm)
            @test isZeroTens(replace_pattern(g(sb, sa) * e(sa, sm) * A(sm), ge, 0))
            @test isZeroTens(replace_pattern(g(sa, sb) * e(sa, sm) * A(sm), ge, 0))
            # twice in one term, in either order, with repeat
            @test same(replace_pattern(g(sb, sa) * e(sa, sm) * g(sc, sd) * e(sc, sn) * A(sm) * A(sn), ge, h(wb, wm)),
                       h(sb, sm) * h(sd, sn) * A(sm) * A(sn))
            # Ж antisymmetric: Ж_{cb}^b is -Ж_{bc}^b, in a pattern or a string
            @test same(replace_pattern(Ж(sc, sb, sb) * V(sc), Ж(wb, wc, wb), Б(wc)), -Б(sc) * V(sc))
            @test same(replace_pattern(Ж(sb, sc, sb) * V(sc), Ж(wb, wc, wb), Б(wc)), Б(sc) * V(sc))
            @test same(replace_pattern(Ж(sc, sb, sb) * V(sc), "Ж_{?b?c}^{?b}", "Б_{?c}"), -Б(sc) * V(sc))
            # a factor under an operator acting on it alone
            @test same(replace_pattern(∂(sm, g(sb, sa)) * e(sa, sm), ∂(wm, g(wa, wb)) * e(wa, wm), V(wb)), V(sb))
            # a factor of that name with no symmetry is not reordered
            q = Tensor("rsy_q", [sb => upper, sa => upper])
            qs(i, j) = Tensor("rsy_q", [i => upper, j => upper], generate_symmetric_tableau(2))
            @test isempty(tableaux(q))
            @test same(replace_pattern(q * e(sa, sm), qs(wa, wb) * e(wa, wm), 0), q * e(sa, sm))
            @test isZeroTens(replace_pattern(qs(sb, sa) * e(sa, sm), qs(wa, wb) * e(wa, wm), 0))
        end
    end

    @testset "substitute puts values for symbols in coefficients" begin
        let S = IndexSet("rsu_st", 4, upper), sa = Index("rsu_a", S)
            A, B, φ = Tensor("rsu_A", [sa => lower]), Tensor("rsu_B", [sa => lower]), Tensor("rsu_φ")
            Symbolics.@syms rsu_gi rsu_v
            Symbolics.@variables rsu_gw rsu_w
            same(a, b) = isZeroTens(simplify(TensorExpression(a) - TensorExpression(b)))
            @test same(substitute(3rsu_gi^2 * A, rsu_gi => 2), 12A)
            @test same(substitute(3rsu_gi^2 * A, rsu_gi^2 => rsu_v), 3rsu_v * A)
            @test same(substitute(3rsu_gi^3 * A, rsu_gi^2 => rsu_v), 3rsu_v * rsu_gi * A)   #s^k is v^(k ÷ n) s^(k % n)
            @test same(substitute(3rsu_gw^2 * A, rsu_gw^2 => rsu_w), 3rsu_w * A)          #@variables as @syms
            @test same(substitute(rsu_gi * A + rsu_v * B, Dict(rsu_gi => rsu_v, rsu_v => rsu_gi)),
                       rsu_v * A + rsu_gi * B)                                          #together, as Symbolics does
            @test isZeroTens(substitute(rsu_gi * A, rsu_gi => 0))
            @test same(substitute(sin(rsu_gi * φ) * A, rsu_gi => 2), sin(2φ) * A)         #inside a function
            @test same(substitute(Fn(^, TensorExpression(φ), rsu_gi), rsu_gi => 3), φ * φ * φ)   #and its power
            # a complex coefficient, part by part: u + iv at u = 1/2, v = -i is 3/2
            @test same(substitute((rsu_gw + im * rsu_w) * A, rsu_gw => 1 // 2, rsu_w => -im), (3 // 2) * A)
            @test same(substitute((rsu_gw + im * rsu_w) * A, rsu_gw => 1, rsu_w => 2), (1 + 2im) * A)
            @test same(substitute((rsu_gw + im * rsu_w) * A, rsu_w => 0), rsu_gw * A)
            T = TensorExpression(3A)
            @test substitute(T, rsu_gi => 1) === T
            @test_throws ArgumentError substitute(rsu_gi * A, rsu_gi => A)
        end
    end

    @testset "an operand wildcard put in beside the replacement's own pairs" begin
        # the replacement's pairs b, c are its own; the operand's b is the term's
        let L = IndexSet("rqa_l", 4, upper, Metric)
            qa, qb, qc, qd = Index(["rqa_a", "rqa_b", "rqa_c", "rqa_d"], L)
            x = Coordinate("rqa_x", [L])
            pa = DummyPatternIndex("rqa_w", L)
            D(p) = Derivative("rqa_D", x, p => lower)
            K(p, q) = Derivative("rqa_K", x, p => lower, q => lower)
            V(p) = Tensor("rqa_V", [p => upper], x)
            U(p) = Tensor("rqa_U", [p => lower], x)
            φ(p, q, r) = Tensor("rqa_φ", [p => lower, q => upper, r => upper], x)
            A = Tensor("??A")
            P, R = D(pa)(A), K(qb, qc)(A) * φ(pa, qb, qc)
            same(a, b) = isZeroTens(simplify(TensorExpression(a) - TensorExpression(b)))
            @test same(replace_pattern(TensorExpression(D(qa)(V(qb))), P, R), K(qc, qd)(V(qb)) * φ(qa, qc, qd))
            @test same(replace_pattern(TensorExpression(D(qa)(V(qb)) * U(qb)), P, R), K(qc, qd)(V(qb)) * φ(qa, qc, qd) * U(qb))
            @test same(replace_pattern(TensorExpression(D(qa)(V(qd)) * U(qd)), P, R), K(qb, qc)(V(qd)) * φ(qa, qb, qc) * U(qd))
        end
    end

    @testset "a rule on an operator's own slots matches them at the other level over ϵ, as a field's" begin
        # a rule for 𝒟_{??α}^{??α̇} reads what pop_metric writes, ϵ_{αβ}ϵ^{α̇β̇}𝒟^β_β̇
        let S = IndexSet("rqo_s", 2, lower, fermionic, EpsilonTensor), Sd = IndexSet("rqo_sd", 2, upper, fermionic, EpsilonTensor),
            SU = IndexSet("rqo_su", 2, upper, EpsilonTensor)
            oa, ob, oc, od = Index(["rqo_α", "rqo_β", "rqo_γ", "rqo_δ"], S)
            oȧ, _ = Index(["rqo_α̇", "rqo_β̇"], Sd)
            oi, _ = Index(["rqo_i", "rqo_j"], SU)
            z = Coordinate("rqo_z", [S, Sd, SU])
            foreach(s -> EpsilonTensor([s.indices[1] => lower, s.indices[2] => lower]), (S, Sd, SU))
            pa, pȧ = DummyPatternIndex("rqo_w", S), DummyPatternIndex("rqo_ẇ", Sd)
            D(p, q) = Derivative("rqo_D", z, p, q)
            B(p, q) = Derivative("rqo_B", z, p, q)
            N(p, q) = Derivative("rqo_N", z, p, q)
            W = Tensor("rqo_W", [ob => lower, oc => lower], z)
            ψ(p, q, r, s) = Tensor("rqo_ψ", [p, q, r, s], z)
            A = Tensor("??A")
            P = D(pa => lower, pȧ => upper)(A)
            R = B(pa => lower, pȧ => upper)(A) - ψ(pa => lower, pȧ => upper, oi => upper, od => lower) * N(oi => lower, od => upper)(A)
            same(a, b) = isZeroTens(simplify(TensorExpression(a) - TensorExpression(b)))
            @test same(replace_pattern(TensorExpression(D(oa => upper, oȧ => lower)(W)), P, B(pa => lower, pȧ => upper)(A)),
                       B(oa => upper, oȧ => lower)(W))
            X = TensorExpression(D(oa => lower, oȧ => upper)(W))
            R1 = replace_pattern(X, P, R)                        #as written
            R2 = replace_pattern(pop_metric(X), P, R)            #at the popped levels
            @test same(R1, R2) && !same(R1, -R2)
        end
    end

    @testset "a term is passed by where no order of a factor's slots has the levels the pattern asks for" begin
        let L = IndexSet("rlc_l", 4, upper, Metric), N = IndexSet("rlc_n", 4, upper, nothing)
            lc, ld = Index(["rlc_c", "rlc_d"], L)
            nc, nd = Index(["rlc_nc", "rlc_nd"], N)
            wa, wb = DummyPatternIndex("rlc_wa", L), DummyPatternIndex("rlc_wb", L)
            va, vb = DummyPatternIndex("rlc_va", N), DummyPatternIndex("rlc_vb", N)
            G(i, li, j, lj) = Tensor("rlc_G", [i => li, j => lj], generate_symmetric_tableau(2))
            H(i, li, j, lj) = Tensor("rlc_H", [i => li, j => lj], generate_symmetric_tableau(2))
            V(i, l) = Tensor("rlc_V", [i => l])
            W(i) = Tensor("rlc_W", [i => upper])
            Z(i, j) = Tensor("rlc_Z", [i => upper, j => lower])
            same(a, b) = isZeroTens(simplify(TensorExpression(a) - TensorExpression(b)))
            # a contracted ?a binds either way up: G^d_c V^c matches with its slots exchanged
            P = G(wa, upper, wb, upper) * V(wa, lower)
            @test same(replace_pattern(TensorExpression(G(ld, upper, lc, lower) * V(lc, upper)), P, W(wb)), W(ld))
            @test same(replace_pattern(TensorExpression(G(ld, upper, lc, upper) * V(lc, lower)), P, W(wb)), W(ld))
            # no metric: H^{?a}_{?b} needs an upper and a lower slot, in either order
            Q, R = H(va, upper, vb, lower), Z(va, vb)
            @test same(replace_pattern(TensorExpression(H(nc, lower, nd, upper)), Q, R), Z(nd, nc))
            @test same(replace_pattern(TensorExpression(H(nc, upper, nd, lower)), Q, R), Z(nc, nd))
            @test same(replace_pattern(TensorExpression(H(nc, upper, nd, upper)), Q, R), H(nc, upper, nd, upper))
            @test same(replace_pattern(TensorExpression(H(nc, lower, nd, lower)), Q, R), H(nc, lower, nd, lower))
        end
    end

    @testset "a free index of the replacement named after a free wildcard of the pattern stands for it" begin
        # a result for some indices is a rule for any: Q_{??a ??b} -> F_{ab} as -> F_{??a ??b}
        let G = IndexSet("rqt_g", 4, nothing)
            ta, tb, tc, td, te = Index(["rqt_a", "rqt_b", "rqt_c", "rqt_d", "rqt_e"], G)
            y = Coordinate("rqt_y", [G])
            Q(p, q) = Tensor("rqt_Q", [p => lower, q => lower], y)
            F(p, q) = Tensor("rqt_F", [p => lower, q => lower], y)
            X = Tensor("rqt_X", [tc => upper, td => upper], y)
            V(p, l) = Tensor("rqt_V", [p => l], y)
            wa, wb = Alakazam._set_wildcard(ta), Alakazam._set_wildcard(tb)
            E = TensorExpression(Q(tc, td) * X)
            @test replace_pattern(E, Q(wa, wb), F(ta, tb)) == TensorExpression(F(tc, td) * X)
            @test replace_pattern(E, Q(wa, wb), F(wa, wb)) == TensorExpression(F(tc, td) * X)     #as before
            @test replace_pattern(E, Q(wa, wb), F(tb, ta)) == TensorExpression(F(td, tc) * X)
            # ?a, a wildcard of any set
            qa, qb = DummyPatternIndex("rqt_a"), DummyPatternIndex("rqt_b")
            @test replace_pattern(E, Q(qa, qb), F(ta, tb)) == TensorExpression(F(tc, td) * X)
            # a decorated name: the wildcard ??ã is named with the mark first, ̃ʷa
            tt = Index("rqt_t̃", G)
            @test replace_pattern(E, Q(Alakazam._set_wildcard(tt), wb), F(tt, tb)) == TensorExpression(F(tc, td) * X)
            @test replace_pattern(E, Q(DummyPatternIndex("rqt_t̃"), qb), F(tt, tb)) == TensorExpression(F(tc, td) * X)
            # a pair of the replacement named like a wildcard is its own
            r = replace_pattern(E, Q(wa, wb), F(wa, wb) * V(ta, upper) * V(ta, lower))
            @test r == TensorExpression(F(tc, td) * V(ta, upper) * V(ta, lower) * X)
            # a free index named after no wildcard is put in as it is
            @test replace_pattern(E, Q(wa, wb), F(ta, te)) == TensorExpression(F(tc, te) * X)
            # a literal free index of the pattern stays
            @test replace_pattern(TensorExpression(Q(tc, td) * X), Q(tc, wb), F(tc, tb)) == TensorExpression(F(tc, td) * X)
        end
    end

    @testset "contains and keep: the terms that hold a match" begin
        let G = IndexSet("ckt_g", 4), N = IndexSet("ckt_n", 3, nothing)
            a, b, c = Index(["ckt_a", "ckt_b", "ckt_c"], G)
            m = Index("ckt_m", N)
            y = Coordinate("ckt_y", [G])
            A(p, l) = Tensor("ckt_A", [p => l], y)
            B(p, l) = Tensor("ckt_B", [p => l], y)
            X(p, l) = Tensor("ckt_X", [p => l], y)
            S(p, q) = SymmetricTensor("ckt_S", [p => lower, q => lower])
            H(l) = Tensor("ckt_H", [m => l])
            C = Tensor("ckt_C", IndexPair[], y)
            wa, wb = Alakazam._set_wildcard(a), Alakazam._set_wildcard(b)
            E = A(a, upper) * B(a, lower) + 2 * A(b, upper) * X(b, lower) + C * C
            @test contains(E, A(wa, upper) * B(wa, lower)) && contains(E, C)
            @test keep(E, A(wa, upper) * B(wa, lower)) == TensorExpression(A(a, upper) * B(a, lower))
            @test keep(E, A(wa, upper)) == A(a, upper) * B(a, lower) + 2 * A(b, upper) * X(b, lower)   #coefficients kept
            @test keep(E, C) == TensorExpression(C * C)
            # a pair either way up over the metric, as replace_pattern matches it
            @test keep(E, B(wa, upper)) == TensorExpression(A(a, upper) * B(a, lower))
            # nothing holds it: false, zero
            @test !contains(E, Tensor("ckt_Q", IndexPair[], y)) && isZeroTens(keep(E, Tensor("ckt_Q", IndexPair[], y)))
            @test !contains(E, A(wa, upper) * X(wa, lower) * B(wb, lower))
            # inside what an operator acts on, a sum too: the whole term is kept
            P = PD("∂", A(a, upper) + B(a, upper), [y], [c => lower]) * X(a, lower) * X(c, upper)
            @test contains(P + C, B(wa, upper)) && keep(P + C, B(wa, upper)) == TensorExpression(P)
            # in another order of a symmetric factor's slots
            @test contains(S(b, a) * A(a, upper) * B(b, upper), S(wa, wb) * A(wa, upper))
            # a set without a metric: a free wildcard at its own level only
            @test contains(TensorExpression(H(upper) * C), H(upper)) && !contains(TensorExpression(H(upper) * C), H(lower))
        end
    end

    @testset "a sum, or a coefficient, as the pattern" begin
        let G = IndexSet("srt_g", 4)
            a, l, m, n, p, q, r = Index(["srt_a", "srt_l", "srt_m", "srt_n", "srt_p", "srt_q", "srt_r"], G)
            y = Coordinate("srt_y", [G])
            # R antisymmetric in its last two slots (2606.14541), Y without a symmetry
            R(i, j, k) = Tensor("srt_R", [i => upper, j => upper, k => upper], y, YoungTableau([1, 1], [2, 3]))
            Y(i, j, k) = Tensor("srt_Y", [i => lower, j => lower, k => lower], y)
            Z(i, j, k) = Tensor("srt_Z", [i => lower, j => lower, k => lower], y)
            A(i) = Tensor("srt_A", [i => lower], y)
            B(i) = Tensor("srt_B", [i => lower], y)
            D(i) = Tensor("srt_D", [i => lower], y)
            T(i) = Tensor("srt_T", [i => lower], y)
            X(i) = Tensor("srt_X", [i => upper], y)
            C = Tensor("srt_C", IndexPair[], y)
            wp, wq, wr, wa = (Alakazam._set_wildcard(i) for i in (p, q, r, a))
            vanishes(x) = isZeroTens(simplify(TensorExpression(x)))
            # ½R^{PRQ} - R^{QRP} -> 0: the second term by R^{lmn} = -R^{lnm}
            rule = (1 // 2) * R(wp, wr, wq) - R(wq, wr, wp)
            @test isZeroTens(replace_pattern((1 // 2) * R(m, n, l) * Y(m, n, l) + R(l, m, n) * Y(m, n, l), rule, 0))
            @test isZeroTens(replace_pattern((1 // 2) * R(m, n, l) * Y(m, n, l) - R(l, n, m) * Y(m, n, l), rule, 0))
            # a term λ cᵢ Lᵢ Q of each, beside others; not where the numbers or the rests differ
            E = 3 * R(m, n, l) * Y(m, n, l) - 6 * R(l, n, m) * Y(m, n, l) + C
            @test replace_pattern(E, rule, 0) == TensorExpression(C)
            for F in ((1 // 2) * R(m, n, l) * Y(m, n, l) + R(l, n, m) * Y(m, n, l),
                      (1 // 2) * R(m, n, l) * Y(m, n, l) + R(l, m, n) * Z(m, n, l))
                @test vanishes(replace_pattern(F, rule, 0) - F)
            end
            # a right side other than zero, with a free wildcard; three terms on the left
            E = 3 * A(a) * X(a) + 3 * B(a) * X(a) + C
            @test vanishes(replace_pattern(E, A(wa) + B(wa), T(a)) - (3 * T(a) * X(a) + C))
            @test vanishes(replace_pattern(E + 3 * D(a) * X(a), A(wa) + B(wa) + D(wa), 0) - C)
            @test length(summands(replace_pattern(A(a) * X(a) + 2 * B(a) * X(a), A(wa) + B(wa), 0))) == 2
            # a free index: each term's own
            @test vanishes(replace_pattern(A(a) + B(a) + D(a), A(wa) + B(wa), T(a)) - (T(a) + D(a)))
            # c X -> R is X -> R/c; a zero pattern is refused
            @test vanishes(replace_pattern(A(a) * X(a), TensorExpression(2 * A(wa)), T(a)) - (1 // 2) * T(a) * X(a))
            @test_throws ArgumentError replace_pattern(A(a) * X(a), A(wa) - A(wa), T(a))
            # pattern terms equal up to symmetry or dummies are one: ½S^{PQ} + S^{QP} is (3/2)S^{PQ}
            S(i, j) = Tensor("srt_S", [i => upper, j => upper], y, YoungTableau([2], [1, 2]))
            U(i, j) = Tensor("srt_U", [i => upper, j => upper], y)
            T2(i, j) = Tensor("srt_T2", [i => upper, j => upper], y, YoungTableau([2], [1, 2]))
            X2(i, j) = Tensor("srt_X2", [i => lower, j => lower], y)
            SX = S(m, n) * X2(m, n)
            @test vanishes(replace_pattern(SX, S(wp, wq) + S(wq, wp), T2(p, q)) - (1 // 2) * T2(m, n) * X2(m, n))
            @test vanishes(replace_pattern(SX, (1 // 2) * S(wp, wq) + S(wq, wp), T2(p, q)) - (2 // 3) * T2(m, n) * X2(m, n))
            @test vanishes(replace_pattern(A(a) * X(a), A(wa) + A(wa), T(a)) - (1 // 2) * T(a) * X(a))
            # two of three merged: U + S + S is U + 2S, a sum rule still
            rule3 = U(wp, wq) + S(wp, wq) + S(wq, wp)
            @test vanishes(replace_pattern(U(m, n) * X2(m, n) + 2 * SX + C, rule3, 0) - C)
            F = U(m, n) * X2(m, n) + SX
            @test vanishes(replace_pattern(F, rule3, 0) - F)
            # terms that cancel: by a symmetry, by a relabelling of dummies
            @test_throws ArgumentError replace_pattern(SX, S(wp, wq) - S(wq, wp), T2(p, q))
            @test_throws ArgumentError replace_pattern(SX, R(wp, wq, wr) + R(wp, wr, wq), 0)
            @test_throws ArgumentError replace_pattern(A(a) * X(a), A(wa) * X(wa) - A(wq) * X(wq), C)
            # nothing replaced twice: a term in one group, a group's terms distinct, the result not
            # looked at again
            Y2(i, j) = Tensor("srt_Y2", [i => lower, j => lower], y)
            twice = S(m, n) * Y2(m, n) + S(n, m) * Y2(m, n) + U(m, n) * Y2(m, n)
            @test length(summands(TensorExpression(twice))) == 3
            @test vanishes(replace_pattern(twice, S(wp, wq) + U(wp, wq), T2(p, q)) -
                           (T2(m, n) * Y2(m, n) + S(m, n) * Y2(m, n)))
            # one term holding both of the left side's terms is not a group by itself
            both = A(m) * B(n) * U(m, n)
            @test vanishes(replace_pattern(both, A(wa) + B(wa), T(a)) - both)
            # two groups, each of its own terms
            W(i) = Tensor("srt_W", [i => upper], y)
            @test vanishes(replace_pattern(A(a) * X(a) + B(a) * X(a) + A(a) * W(a) + B(a) * W(a), A(wa) + B(wa), T(a)) -
                           (T(a) * X(a) + T(a) * W(a)))
            # a right side holding the left side's terms: one pass, repeat or not
            for rep in (true, false)
                @test vanishes(replace_pattern(A(a) * X(a) + B(a) * X(a), A(wa) + B(wa), 2 * A(a) + 2 * B(a), rep) -
                               (2 * A(a) * X(a) + 2 * B(a) * X(a)))
            end
        end
    end

end
