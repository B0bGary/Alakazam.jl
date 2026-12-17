#Integration by parts: reduction modulo total derivatives.
@testset "Integration by parts" begin

    x = Coordinate("ibp_x", lightcone_indices)
    ∂pp = PD("∇", [x], [ℓ⁺ => lower, ℓ⁺ => lower])
    ∂mm = PD("∇", [x], [ℓ⁻ => lower, ℓ⁻ => lower])

    A = Tensor("A", [ℓ⁺ => lower, ℓ⁺ => lower], x)                              # even
    B = Tensor("B", [ℓ⁻ => lower, ℓ⁻ => lower, ℓ⁻ => lower, ℓ⁻ => lower], x)    # even
    ψ = Tensor("ψ", [ℓ⁻ => lower], x)                                           # odd
    χ = Tensor("χ", [ℓ⁻ => lower], x)                                           # odd
    @test grading(A) == 0 && grading(B) == 0
    @test grading(ψ) == 1 && grading(χ) == 1

    dtd(e) = drop_total_derivatives(e)

    ###############################################
    ### peeling and rebuilding
    ###############################################
    (b, ops) = strip_derivatives(∂pp(∂mm(A)))
    @test b == A
    @test length(ops) == 2
    @test rebuild_nested(ops, b) == ∂pp(∂mm(A))
    # outermost first
    @test op_indices(ops[1]) == op_indices(∂pp)
    # a bare tensor peels to itself
    @test strip_derivatives(A) == (A, Alakazam.PartialSuperType[])
    # a derivative over a product is not of the form ∂ᵏφ, so it is left whole
    @test isempty(strip_derivatives(∂pp(A * B))[2])

    ###############################################
    ### total derivatives vanish
    ###############################################
    # the defining case: ∂(AB) = (∂A)B + A(∂B)
    @test isZeroTens(dtd(A * ∂pp(B) + ∂pp(A) * B))
    @test isZeroTens(dtd(∂pp(A * B)))
    # with a coefficient carried along
    @test isZeroTens(dtd(im//2 * A * ∂pp(B) + im//2 * B * ∂pp(A)))
    # two odd fields: the graded reordering has to be picked up for this to cancel
    @test isZeroTens(dtd(im//2 * ψ * ∂pp(χ) - im//2 * χ * ∂pp(ψ)))
    @test isZeroTens(dtd(∂pp(ψ * χ)))
    # second derivatives, sign (-1)² = +1
    @test isZeroTens(dtd(A * ∂mm(∂mm(B)) - ∂mm(∂mm(A)) * B))
    # third, sign (-1)³ = -1
    @test isZeroTens(dtd(A * ∂mm(∂mm(∂mm(B))) + ∂mm(∂mm(∂mm(A))) * B))
    # derivatives of two different kinds
    @test isZeroTens(dtd(A * ∂pp(∂mm(B)) - ∂mm(∂pp(A)) * B))
    # a lone total derivative, of one factor or of a product
    @test isZeroTens(dtd(TensorExpression(∂pp(A))))
    @test isZeroTens(dtd(TensorExpression(∂pp(∂mm(A)))))

    ###############################################
    ### a field against itself
    ###############################################
    # A∂A = ½∂(A²) for even A, so it drops
    @test isZeroTens(dtd(TensorExpression(A * ∂pp(A))))
    @test isZeroTens(dtd(TensorExpression(B * ∂mm(∂mm(∂mm(B))))))
    # but ψ∂ψ with ψ odd is not a total derivative: ∂(ψψ) = (∂ψ)ψ + ψ∂ψ = 0 identically
    @test !isZeroTens(dtd(TensorExpression(ψ * ∂pp(ψ))))
    # even A against an even number of derivatives is likewise not one
    @test !isZeroTens(dtd(TensorExpression(A * ∂pp(∂pp(A)))))

    ###############################################
    ### what must survive
    ###############################################
    @test dtd(TensorExpression(A * ∂pp(B))) == TensorExpression(A * ∂pp(B))
    @test isZeroTens(dtd(TensorExpression(A * B)) - TensorExpression(A * B))   # no derivatives at all
    @test dtd(TensorExpression(3)) == TensorExpression(3)                      # a bare constant
    # a genuine remainder is kept with the right coefficient: the first two cancel
    @test dtd(im * A * ∂pp(B) + im * B * ∂pp(A) - 2im * A * ∂pp(B)) ==
          simplify(-2im * A * ∂pp(B))
    # idempotent, as a normal form must be
    r = dtd(im * A * ∂pp(B) + im * B * ∂pp(A) - 2im * A * ∂pp(B))
    @test dtd(r) == r

    ###############################################
    ### linearity
    ###############################################
    e1 = A * ∂pp(B) + ∂pp(A) * B
    e2 = 5 * A * ∂pp(B)
    @test dtd(e1 + e2) == dtd(e1) + dtd(e2)

    ###############################################
    ### graded derivatives
    ###############################################
    # A partial is not always even-graded so integrating by parts
    # picks up a graded sign as well as the minus: 
    # (∂X)Y ≡ -(-1)^{|∂||X|} X(∂Y). Which grading  enters depends on direction,
    # moving right the derivative passes what remains of the left factor, moving left it passes it all.
    let θc = Coordinate("ibp_θ", lightcone_indices),
        ∂θ = PD("∂", [θc], [ℓ⁺ => lower]),
        Aθ = Tensor("A", [ℓ⁺ => lower, ℓ⁺ => lower], [x, θc]),      # even, depends on θ
        Bθ = Tensor("B", [ℓ⁻ => lower, ℓ⁻ => lower], [x, θc]),      # even
        ψθ = Tensor("ψ", [ℓ⁻ => lower], [x, θc]),                   # odd
        χθ = Tensor("χ", [ℓ⁻ => lower], [x, θc])                    # odd

        @test Alakazam.op_grading(∂θ) == 1        # the derivative itself is odd
        @test Alakazam.op_grading(∂pp) == 0       # while ∂₊₊ carries two indices and is even

        # ∂(XY) = (∂X)Y + (-1)^{|∂||X|}X(∂Y), so this combination is a total derivative
        for (X, Y) in ((Aθ, Bθ), (ψθ, Bθ), (Bθ, ψθ), (ψθ, χθ))
            s = iseven(grading(X)) ? 1 : -1
            @test isZeroTens(dtd(∂θ(X) * Y + s * (X * ∂θ(Y))))
            # and the orthogonal combination is not one
            @test !isZeroTens(dtd(∂θ(X) * Y - s * (X * ∂θ(Y))))
        end
        # an even derivative is unaffected by any of this
        @test isZeroTens(dtd(∂pp(ψθ) * χθ + ψθ * ∂pp(χθ)))
    end

    ###############################################
    ### beyond quadratic: handled by the linear-algebra route
    ###############################################
    # The quadratic normal form does not reach three factors, so these fall through to
    # `drop_total_derivatives_general`, which builds the total-derivative subspace explicitly.
    # A(∂A)B ≡ -½A²∂B, since ∂(A²B) = 2A(∂A)B + A²(∂B).
    @test dtd(TensorExpression(A * B * ∂pp(A))) ==
          simplify(-1//2 * A * A * ∂pp(B))
    # a genuine cubic total derivative goes to zero
    @test isZeroTens(dtd(∂pp(A)*B*B + A*∂pp(B)*B + A*B*∂pp(B)))
    @test isZeroTens(drop_total_derivatives_general(∂pp(A)*B*B + A*∂pp(B)*B + A*B*∂pp(B)))
    # one that is not stays put
    @test !isZeroTens(dtd(TensorExpression(∂pp(A)*B*B)))
    # quadratic terms are unaffected by the presence of cubic ones: different sectors cannot mix
    @test isZeroTens(dtd(∂pp(A)*B + A*∂pp(B) + ∂pp(A)*B*B + A*∂pp(B)*B + A*B*∂pp(B)))
    # the representative does not depend on the order the input's terms come in
    @test dtd(TensorExpression(A * B * ∂pp(A)) + ∂pp(A) * B * B) == dtd(∂pp(A) * B * B + TensorExpression(A * B * ∂pp(A)))

    ###############################################
    ### contracted indices, and factors no derivative acts on
    ###############################################
    let su = IndexSet("ibp_su2", upper, SLAlgebra(2)), (ip, jp, ap, bp) = Index(["ip", "jp", "ap", "bp"], su)
        M(p1, p2) = Tensor("M", [p1, p2], x)
        P(p) = Tensor("P", [ip => p], x); R(p) = Tensor("R", [ip => p], x)
        # the two Leibniz terms of ∂(M_i^j M_j^i) may come out of simplify with the contracted indices
        # placed differently; the field that collects the derivatives must not depend on that
        @test isZeroTens(dtd(derive(∂pp(M(ip => lower, jp => upper) * M(jp => lower, ip => upper)))))
        # a constant is no field, so K∂V is a total derivative
        K = Tensor("K", Pair{IndexSuperType,IndexPosition}[])
        @test isZeroTens(dtd(TensorExpression(K * ∂pp(A))))
        @test isZeroTens(dtd(TensorExpression(K * A * ∂pp(A))))      # K A∂A = ½K∂(A²): still one
        @test !isZeroTens(dtd(TensorExpression(K * A * ∂pp(∂pp(B)))))  # K A∂²B = K ∂²A B: not one
        # and a δ beside two fields leaves the term quadratic, so equal terms reach the same normal form
        δab = KroneckerDelta([ap => upper, bp => lower])
        @test dtd(TensorExpression(δab * P(lower)) * ∂mm(∂mm(TensorExpression(R(upper))))) ==
              dtd(-1 * TensorExpression(δab) * ∂mm(TensorExpression(P(lower))) * ∂mm(TensorExpression(R(upper))))
    end
    # exact coefficients: A(∂A)B ≡ -½A²∂B with ½ a rational, not 0.5
    @test all(s -> s[1] isa Union{Integer,Rational}, summands(drop_total_derivatives_general(TensorExpression(A * B * ∂pp(A)))))
    # ∂_σ(A^σ A^ρA_ρ), A_σ = η^{αβ}∂_αh_{βσ}: found whatever its indices' names (arXiv:2408.11892)
    let gst = IndexSet("ibp_gap_greek", 4, upper)
        gst.metric_type = nothing
        gi = [Index(n, gst) for n in vcat(["μ", "ν", "ρ", "σ", "γ", "ϵ", "δ", "λ"], ["μ$k" for k in 1:16])]
        k = Ref(6)
        fresh() = (k[] += 1; gi[k[]])
        gx = Coordinate("ibp_gap_x", gst)
        η(i, j) = Tensor("η", IndexPair[i, j], generate_symmetric_tableau(2))
        h(i, j) = Tensor("h", IndexPair[i, j], gx, generate_symmetric_tableau(2))
        g∂(i, E) = PD("∂", E, [gx], [i])
        gA(i) = (α = fresh(); β = fresh(); η(α => upper, β => upper) * g∂(α => lower, h(β => lower, i => lower)))
        s, s2, r, r2 = fresh(), fresh(), fresh(), fresh()
        J = g∂(s => lower, η(s => upper, s2 => upper) * gA(s2) * η(r => upper, r2 => upper) * gA(r) * gA(r2))
        @test isZeroTens(drop_total_derivatives_general(simplify(apply_derivative(TensorExpression(J))); budget=6000))
    end

end
