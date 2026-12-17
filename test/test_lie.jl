@testset "Lie Brackets" begin

    #setup
    if 1==1
        spacetime_indices = IndexSet("spacetime", 4, lower)
        spinor_indices=IndexSet("spinor_indices", 2, lower,fermionic)
        spinor_conj_indices=IndexSet("spinor_conj_indices", 2, lower,fermionic)
        α = Index("α", spinor_indices)
        β = Index("β", spinor_indices)
        γ = Index("γ", spinor_indices)
        χ = Index("χ", spinor_indices)
        αd = Index("̇α", spinor_conj_indices)
        βd = Index("̇β", spinor_conj_indices)
        γd = Index("̇γ", spinor_conj_indices)
        χd = Index("̇χ", spinor_indices)
        μ = Index("μ", spacetime_indices)
        ν = Index("ν", spacetime_indices)
        ρ = Index("ρ", spacetime_indices)
        τ = Index("τ", spacetime_indices)
        σ = Index("σ", spacetime_indices)
        κ = Index("κ", spacetime_indices)
        λ = Index("λ", spacetime_indices)
        ζ = Index("ζ", spacetime_indices)
        ϕ = Index("ϕ", spacetime_indices)

        x = Coordinate("x", [spacetime_indices])
        θ = Coordinate("θ", [spinor_indices])
        θbar = Coordinate("Θ", [spinor_conj_indices])
        custom_sort_order!(["θ", "Θ", "ϵ"])
    end
    #basic proof of concept com rel
    X=Alakazam.Matrix("x", [μ=>upper])
    P=Alakazam.Matrix("p", [ν=>upper])
    Q=Alakazam.Matrix("q", [ρ=>upper])
    clear_commutators!()
    br = @Lie [X, P]
    br2= @Lie {X,P}
    
    @test swap(br) ≅ br
    @test swap(swap(br)) ≅ br
    @test swap(br2) ≅ br2
    @test swap(swap(br2)) ≅ br2

    # @show br
    br2 = @Lie [X, {P, Q}]
    # @show product_rule(br2)
    br3 = @Lie [X, P*Q]
    # @show product_rule(br3)
    # @show expand_commutators(br2) #graded comms

    remove_commutator!(X, P)
    remove_commutator!(br)
    jac=@Lie[X, [P, Q]] + @Lie[P, [Q, X]] + @Lie[Q, [X, P]]
    @test expand_commutators(jac)==Alakazam. zero()
    
    
    expr= @Lie[X, P]
    to_latex(expr)
    @syms ħ
    result=im*ħ*Metric([μ=>upper, ν=>upper])
    add_commutator!(1, X, P, result)
    @test expand_commutators(@Lie[P,X]) == -result
    @test Alakazam.simplify(expand_commutators(expr))== result
    # @show expand_commutators(@Lie[X, P*Q])

    add_commutator!(1,X,P,0)
    # @show expr
    # println(to_latex(expr))
    # println(to_latex(@Lie{X, P}))

    @testset "brackets distinguished by their grading and first argument" begin
    @matrix LbMx
    let
        es = IndexSet("lb_euc", (0, 3), upper, Metric)
        la, lb, lc = Index(["lb_a", "lb_b", "lb_c"], es)
        lJ(i) = LbMx("J", i); lN(i) = LbMx("N", i)
        @commutator [LbMx("J", la => upper), LbMx("J", lb => upper)] = im * EpsilonTensor([la => upper, lb => upper, lc => upper]) * LbMx("J", lc => lower)
        @test !isZeroTens(Lie(lJ(la => upper), lJ(lb => upper), 0) - Lie(lJ(la => upper), lJ(lb => upper), 1))     #[J,J] is not {J,J}
        # only the commutator registered: the anticommutator is J^aJ^b + J^bJ^a
        @test isZeroTens(simplify(expand_commutators(Lie(lJ(la => upper), lJ(lb => upper), 1)) -
                                  (lJ(la => upper) * lJ(lb => upper) + lJ(lb => upper) * lJ(la => upper))))
        @test isZeroTens(simplify(expand_commutators(Lie(lJ(la => upper), lJ(lb => upper), 0)) -
                                  im * EpsilonTensor([la => upper, lb => upper, lc => upper]) * lJ(lc => lower)))
        # swapped bracket, distinguished by its new first argument
        sw1 = swap(Lie(lN(la => upper), lJ(lb => upper), 0)); sw2 = swap(Lie(lN(la => upper), lN(lb => upper), 0))
        @test !isZeroTens(sw1 - sw2)
        @test isZeroTens(simplify(sw1 + Lie(lJ(lb => upper), lN(la => upper), 0)))
        # after simplify, a bracket's indices are still its first argument's
        lF(i, j) = Tensor("lb_F", [i, j])
        r = simplify(Lie(lN(la => upper), lJ(lb => upper), 0) * lF(la => lower, lb => lower) -
                     Lie(lN(lb => upper), lJ(la => upper), 0) * lF(la => lower, lb => lower))
        for (_, tt) in summands(r), t in terms(tt)
            t isa Alakazam.LieBracketSuperType && @test indices(first_summand(first(t))) == Alakazam.op_indices(t)
        end
    end
    end

    @testset "a bracket's Leibniz rule is that of the graded commutator" begin
    let
        lsp = IndexSet("lb_sp", 2, upper, EpsilonTensor, Alakazam.fermionic)
        lα, lβ, lγ = Index(["lb_α", "lb_β", "lb_γ"], lsp)
        lQ, lη, lχ = LbMx("Q", lα => upper), LbMx("η", lβ => upper), LbMx("χ", lγ => upper)
        lN, lK, lM = LbMx("N"), LbMx("K"), LbMx("M")
        lsame(E, W) = isZeroTens(simplify(expand_commutators(E) - W))
        # graded Leibniz rule, {Q,ηN} = {Q,η}N - η[Q,N], [Q,ηχ] = {Q,η}χ - η{Q,χ}
        @test lsame(Lie(lQ, lη * lN, 1), lQ * lη * lN + lη * lN * lQ)
        @test lsame(Lie(lQ, lη * lχ, 0), lQ * lη * lχ - lη * lχ * lQ)
        @test lsame(Lie(lN, lK * lM, 0), lN * lK * lM - lK * lM * lN)
        # product_rule: [N,KM] = [N,K]M + K[N,M]
        @test Alakazam.product_rule(TensorExpression(Lie(lN, lK * lM, 0))) == Lie(lN, lK, 0) * lM + lK * Lie(lN, lM, 0)
        # anticommutator of bosons is not split, {N,KM} = NKM + KMN
        @test lsame(Lie(lN, lK * lM, 1), lN * lK * lM + lK * lM * lN)
        @test lsame(Lie(lQ, lη * lχ, 1), lQ * lη * lχ + lη * lχ * lQ)
        # nor inside another operator's operand: ∂{N,φM} is one term
        lst = IndexSet("lb_st", 2, upper, Metric)
        lx = Coordinate("lb_x", lst)
        lφ = Tensor("lb_φ", lx)
        lD = Partial("∂", lx, Index("lb_μ", lst) => lower)
        @test length(summands(Alakazam.product_rule(TensorExpression(lD(Lie(lN, lφ * lM, 1)))))) == 1
        @test lsame(Alakazam.product_rule(TensorExpression(Lie(lN, lφ * lM, 1))), lN * lφ * lM + lφ * lM * lN)
    end
    end

    @testset "a bracket takes its indices and coordinates from its first argument" begin
    let
        les = IndexSet("lb_es", 3, upper, Metric)
        la, lb, lc = Index(["lb_fa", "lb_fb", "lb_fc"], les)
        lst = IndexSet("lb_st2", 2, upper, Metric)
        lx = Coordinate("lb_x2", lst)
        lφ = Tensor("lb_φ2", lx)
        lD = Partial("∂", lx, Index("lb_ν", lst) => lower)
        lN, lM, lK = LbMx("N", la => upper), LbMx("M", lb => upper), LbMx("K", lc => upper)
        # nested bracket carries a, b and c
        nest = Lie(Lie(lN, lM, 0), lK, 0)
        @test Set(Alakazam.free_indices_ordered(nest)) == Set([la => upper, lb => upper, lc => upper])
        @test isZeroTens(simplify(expand_commutators(nest) - expand_commutators(Lie(lN, lM, 0) * lK - lK * Lie(lN, lM, 0))))
        # a bracket that depends on x is not constant: its derivative is kept
        for E in (Lie(Lie(lN, lφ * lM, 0), lK, 0), swap(Lie(lN, lφ * lM, 0)), Lie(lφ * lM, lN, 0))
            @test lx in function_of(E)
            @test !isZeroTens(apply_derivative(TensorExpression(lD(E))))
        end
        @test Lie(lN, lM) == Lie(lN, lM, 0)                      #commutator by default
        # a dummy pair hidden in the first argument is renamed on expansion
        lp = Index("lb_fp", les)
        lφ2(p) = Tensor("lb_φ2", [lp => p]); lψ2(p) = Tensor("lb_ψ2", [lp => p])
        @test (expand_commutators(Lie(lφ2(upper) * lψ2(lower) * LbMx("N0"), LbMx("M0"), 0) * Tensor("lb_X", [lp => upper]) * Tensor("lb_Y", [lp => lower])); true)
        # a relation's indices avoid the factors beside: [S^d,S^e]T_c with [S^a,S^b] = 2iϵ^{abc}S_c
        ld, le = Index(["lb_fd", "lb_fe"], les)
        @commutator [LbMx("S", la => upper), LbMx("S", lb => upper)] = 2im * EpsilonTensor([la => upper, lb => upper, lc => upper]) * LbMx("S", lc => lower)
        @test (expand_commutators(Lie(LbMx("S", ld => upper), LbMx("S", le => upper), 0) * Tensor("lb_T", [lc => lower])); true)
        # and its symmetry: sorting [A^{ba},B] gives -[A^{ab},B]
        lA(p, q) = Tensor("lb_A", [p => upper, q => upper], [lx], YoungTableau([1, 1], [1, 2]))
        c, tt = only(summands(sort(TensorExpression(Lie(lA(lb, la), lφ)))))
        br = only(Alakazam.terms(tt))
        @test c == -1 && op_indices(br) == [la => upper, lb => upper] && br.A == TensorExpression(lA(la, lb))
    end
    end
end