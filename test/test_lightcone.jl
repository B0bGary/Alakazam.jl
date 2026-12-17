@testset "Lightcone" begin

    #setup
    if 1==1
        spacetime_indices = IndexSet("spacetime", 4, lower)
        spinor_indices=IndexSet("spinor_indices", 2, lower, Alakazam.fermionic, EpsilonTensor)
        spinor_conj_indices=IndexSet("spinor_conj_indices", 2, Alakazam.fermionic, lower, EpsilonTensor)
        α, β, γ, χ = Index(["α", "β", "γ", "χ"], spinor_indices)
        αd, βd, γd, χd = Index(["̇α", "̇β", "̇γ", "̇χ"], spinor_conj_indices)
        μ, ν, ρ, τ = Index(["μ", "ν", "ρ", "τ"], spacetime_indices)
        flavour_indices = IndexSet("flavour_indices", 2, upper, Alakazam.fermionic, EpsilonTensor)
        i, j, k, l, m, n, p, q, r = Index(["i", "j", "k", "l", "m", "n", "p", "q", "r"], flavour_indices)
        x = Coordinate("x", spacetime_indices)
        θ = Coordinate("θ", spinor_indices)
        θbar = Coordinate("Θ", spinor_conj_indices)
        custom_sort_order!(["θ", "Θ", "ϵ"])

    end
    lp=ℓ⁺
    lm=ℓ⁻
    @test (T=Tensor("T", [ℓ⁺=>upper, ℓ⁺=>upper]);true)
    @test (S=Tensor("S", [ℓ⁻=>upper, ℓ⁻=>upper]);true)
    @test (S=Tensor("S", [ℓ⁺⁻ => upper, ℓ⁺⁻ => upper])*Tensor("S", [ℓ⁺⁻ => upper, ℓ⁻⁺ => upper]);true)
    @test expand_lc(S)==Tensor("S", [lp =>upper, lp=>upper])*Tensor("S", [lp =>upper, lm=>upper])+Tensor("S", [lm =>upper, lm=>upper])*Tensor("S", [lm =>upper, lp=>upper])
    #check overridden appension behaviour
    @test T×T==T*T

    sf=generate_superfield_naive("X", [i=>upper], [Tensor("θ", [ℓ⁺=>lower, i=>upper], θ), Tensor("θ", [ℓ⁻ => lower, i=>upper], θ)], x)
    @test length(sf)==9

    S=generate_superfield_naive("s", [ℓ⁺=>lower, ℓ⁺=>lower], [Tensor("θ", [ℓ⁺=>upper], θ), Tensor("Θ", [ℓ⁺ => upper], θbar)], x)
    T=generate_superfield_naive("t", [ℓ⁻ => lower, ℓ⁻=>lower, ℓ⁻=>lower, ℓ⁻=>lower], [Tensor("θ", [ℓ⁺=>upper], θ), Tensor("Θ", [ℓ⁺ => upper], θbar)], x)
    W=generate_superfield_naive("w", [ℓ⁻=>lower], [Tensor("θ", [ℓ⁺=>upper], θ), Tensor("Θ", [ℓ⁺ => upper], θbar)], x)
    Wbar=generate_superfield_naive("̄w", [ℓ⁻=>lower], [Tensor("θ", [ℓ⁺=>upper], θ), Tensor("Θ", [ℓ⁺ => upper], θbar)], x)

    # convention: the Grassmanns are written before the component field, Φ = φ_00 + θ⁺φ_10 + ...
    for sfield in (S, T, W, Wbar), (_, tt) in summands(sfield)
        fs = terms(tt)
        length(fs) == 1 && continue                       # the θ^0θ^0 component stands alone
        @test Alakazam.name(fs[1]) in ("θ", "Θ")
    end


    ∇=PD("∇", [x], [ℓ⁺=>lower,ℓ⁺=>lower])
    ∂=PD("∂", [θ], [ℓ⁺=>lower])
    𝛛=PD("𝛛", [θbar], [ℓ⁺=>lower])
    @action ∂(Tensor("θ", [ℓ⁺=>upper], θ)) = 1
    @action ∂(Tensor("θ", [ℓ⁺=>lower], θ)) = 1
    @action 𝛛(Tensor("Θ", [ℓ⁺=>upper], θbar)) = 1
    @action 𝛛(Tensor("Θ", [ℓ⁺=>lower], θbar)) = 1
    covar_bar=Derivative("̄D", [x, θbar], [ℓ⁺=>lower])
    covar=Derivative("D", [x, θ], [ℓ⁺=>lower])
    @covariant covar=∂-im//2*Tensor("Θ", [ℓ⁺=>upper], θbar)*∇
    @covariant covar_bar=-𝛛+im//2*Tensor("θ", [ℓ⁺=>upper], θ)*∇


    con1=derive(covar(Wbar))
    projcon=project_to_component(con1,[covar,covar_bar],1,1)
    inner=isTensor(operand(isTensor(first_summand(projcon))))
    ref=Tensor("̄w",[lm=>lower,lp=>lower],"(1,0)"=>lower,x) #make sure function_of matches
    @test inner==ref
    @test name(inner)==name(ref)
    @test indices(inner)==indices(ref)
    @test tableaux(inner)==tableaux(ref)

    @commutator {covar,covar_bar}=im*∇
    @commutator [covar,∇]=0
    @commutator [covar_bar,∇]=0
    let e = TensorExpression(T * S)
        fwd = integrate(e, [covar, covar_bar], false)
        rev = integrate(e, [covar_bar, covar], false)
        @test !isZeroTens(drop_total_derivatives(fwd))
        @test isZeroTens(drop_total_derivatives(fwd + rev))
        # neither order may leave a stray Grassmann behind
        for (_, tt) in vcat(summands(fwd), summands(rev)), f in terms(tt)
            @test !(Alakazam.name(f) in ("θ", "Θ"))
        end
    end
    T=Tensor("T",x)
    nest=covar(covar_bar(T))
    @test commute(nest)==-covar_bar(covar(T))+im*∇(T)

    # lightcone indices are components: what holds for + does not for -
    let lcθp = Tensor("θ", [ℓ⁺ => upper], θ), lcθm = Tensor("θ", [ℓ⁻ => upper], θ)
        lc∂m = PD("∂", [θ], [ℓ⁻ => lower])
        @test isZeroTens(simplify(apply_derivative(∂(lcθp)) - 1))
        @test !isZeroTens(simplify(apply_derivative(∂(lcθm)) - 1))       # ∂_+θ^- is not 1
        @test !isZeroTens(simplify(apply_derivative(lc∂m(lcθp)) - 1))     # nor is ∂_-θ^+
        @test !isZeroTens(simplify(apply_derivative(lc∂m(lcθm)) - 1))     # nor ∂_-θ^-, with no action declared
        # the expansion of D_+ does not apply to D_-
        @test_throws KeyError expand_derivative(TensorExpression(Derivative("D", [x, θ], [ℓ⁻ => lower])(Tensor("T", x))))
        # nor does a relation of + components apply to - components
        lcQ(i) = Alakazam.Matrix("lc_Q", i => lower)
        @anticommutator {lcQ(ℓ⁺), lcQ(ℓ⁺)} = TensorExpression(Tensor("lc_P", [ℓ⁺ => lower, ℓ⁺ => lower]))
        @test has_commutation_rel(lcQ(ℓ⁺), lcQ(ℓ⁺))
        @test !has_commutation_rel(lcQ(ℓ⁻), lcQ(ℓ⁻)) && !has_commutation_rel(lcQ(ℓ⁺), lcQ(ℓ⁻))
        @test !has_commutation_rel(Alakazam.Matrix("lc_Q", ℓ⁺ => upper), Alakazam.Matrix("lc_Q", ℓ⁺ => upper))
        Alakazam.remove_commutator!(lcQ(ℓ⁺), lcQ(ℓ⁺))
        @test_throws KeyError expand_derivative(TensorExpression(Derivative("D", [x, θ], [ℓ⁺ => upper])(Tensor("T", x))))
        # δ of components is a number, and the next δ is still contracted
        @test eliminate_kronecker(TensorExpression(KroneckerDelta([ℓ⁺ => upper, ℓ⁺ => lower]) * KroneckerDelta([μ => upper, ν => lower]) *
                                                   Tensor("lc_Y", [ν => upper]))) == TensorExpression(Tensor("lc_Y", [μ => upper]))
    end
end
