@testset "Differentiable functions" begin
let                                                 #local names, also in the precompile workload
    fst = IndexSet("fn_spacetime", 4, upper)
    @indices λ:τ ∈ fst
    fx = Coordinate("fn_x", [fst])
    A(i, p) = Tensor("A", fx, i => p)
    X = A(μ, upper) * A(μ, lower)
    Xn = A(ν, upper) * A(ν, lower)                  #same scalar, different dummy
    D = Partial("∂", fx, ρ => lower)
    @action D(A(σ, upper)) = Tensor("B", fx, ρ => lower, σ => upper)
    dX = apply_derivative(D(X))                     #∂_ρ X by the product rule and the action
    iszero_(e) = isZeroTens(simplify(e))

    # construction, and the operands that are refused
    @test sin(X) isa Fn && cos(X) isa DifferentiableFunctionSuperType
    @test sqrt(X) isa Fn && X^(3//2) isa Fn && inv(X) isa Fn
    @test 1 / X == inv(X)                           #reciprocal
    @test_throws ArgumentError sin(A(μ, upper))     #free index
    @test_throws ArgumentError sin(Fermion("fn_η", fx))                  #Grassmann-odd
    @test_throws ArgumentError sin(Gamma(μ => upper) * A(μ, lower))      #matrix
    @test sin(zero()) == 0 && cos(zero()) == 1      #f(0), exact
    fl = IndexSet("fn_flavour", 2, upper, EpsilonTensor, fermionic)    #antisymmetric metric, so ψ^iψ_i is nonzero
    @indices i:k ∈ fl
    ψψ = Fermion("fn_ψ", fx, i => upper) * Fermion("fn_ψ", fx, i => lower)
    @test sin(ψψ) isa Fn && !isZeroTens(simplify(sin(ψψ)))                #even bilinear of odd fields

    # equality and simplification
    @test iszero_(sin(X) - sin(Xn))                 #equal up to dummy names
    @test simplify(2sin(X) - sin(Xn)) == simplify(TensorExpression(sin(X)))
    @test simplify(cos(X - Xn)) == 1                #operand simplifies to 0, giving f(0)
    @test iszero_(sin(X - Xn))
    @test !iszero_(2sqrt(X) - sqrt(2X))             #not linear in the operand
    @test !iszero_(sin(X) - sin(2X))
    @test 1 / (2X) == (1//2) * inv(X)               #(cY)^p = c^p Y^p for c > 0 and integer p

    # antisymmetric metrics, B^a C_a = -B_a C^a inside the operand
    for M in (SymplecticForm, EpsilonTensor)
        sp = IndexSet("fn_sp_$(nameof(M))", 2, upper, M)
        a = Index("a", sp)
        y = Coordinate("fn_y_$(nameof(M))", [sp])
        B(j, p) = Tensor("B", y, j => p)
        C(j, p) = Tensor("C", y, j => p)
        @test iszero_(sin(B(a, upper) * C(a, lower)) - sin(-1 * B(a, lower) * C(a, upper)))
        @test !iszero_(sin(B(a, upper) * C(a, lower)) - sin(B(a, lower) * C(a, upper)))
    end

    # chain rule against Symbolics' f′. Base.f in full: in the precompile workload's one module a
    # variable is named exp
    chain(f, fp) = iszero_(apply_derivative(D(f(X))) - fp(X) × dX)
    @test chain(Base.sin, Base.cos)
    @test chain(Base.cos, Y -> -Base.sin(Y))
    @test chain(Base.exp, Base.exp)
    @test chain(Base.log, Base.inv)
    @test chain(Base.sqrt, Y -> (1//2) * Base.inv(Base.sqrt(Y)))
    @test chain(Base.tan, Y -> 1 + Base.tan(Y)^2)
    @test chain(Base.atan, Y -> Base.inv(1 + Y^2))
    @test chain(Base.abs, Base.sign)
    @test chain(Y -> Y^(3//2), Y -> (3//2) * Y^(1//2))
    @test chain(Base.inv, Y -> -1 * Y^(-2))             #inv′ = -X^-2
    @variables fn_n
    @test chain(Y -> Y^fn_n, Y -> fn_n * Y^(fn_n - 1))
    @test iszero_(apply_derivative(D(sin(Tensor("fn_C")))))     #operand independent of the coordinate

    # products and second derivatives, dummies kept distinct
    @test iszero_(apply_derivative(D(sin(X) × cos(X))) - (cos(X) × cos(X) - sin(X) × sin(X)) × dX)
    D2 = Partial("∂", fx, τ => lower)
    d2X = apply_derivative(D2(dX))
    lhs = apply_derivative(D2(apply_derivative(D(sin(X)))))
    @test iszero_(lhs - (-sin(X) × apply_derivative(D2(X)) × dX + cos(X) × d2X))
    outer = Tensor("fn_E", σ => upper) * Tensor("fn_F", σ => lower)  #outside pair named like the action's index
    @test iszero_(apply_derivative(outer * D(sin(X))) - outer × cos(X) × dX)

    # δf(X)/δφ = f′(X) δX/δφ, with ∂φ inside a function
    φ = Tensor("fn_φ", fx)
    @test iszero_(functional_derivative(cos(φ), φ) + sin(φ))
    @test iszero_(functional_derivative(sqrt(φ * φ), φ) - φ × inv(sqrt(φ * φ)))
    ∂u = Partial("∂", fx, ν => upper)
    ∂d = Partial("∂", fx, ν => lower)
    K = ∂u(φ) * ∂d(φ)
    Dξ = Partial("∂", fx, ξ => lower)
    byhand(L) = -1 * apply_derivative(Dξ(Partial("∂", fx, ξ => upper)(φ) × inv(sqrt(L))))   #-∂_ξ(∂^ξφ/√L)
    @test iszero_(functional_derivative(sqrt(K), φ) - byhand(K))
    @test iszero_(functional_derivative(sqrt(1 + K), φ) - byhand(1 + K))

    # a constant summand in the operand, dummies up to renaming
    P(j, p) = Partial("∂", fx, j => p)
    Kd(j) = P(j, upper)(φ) * P(j, lower)(φ)
    for O in (j -> Operator("fn_O", 1 + Kd(j)), j -> sqrt(1 + Kd(j)))
        T1 = O(ξ) * (P(λ, lower)(φ) * P(μ, lower)(φ) * P(λ, upper)(P(μ, upper)(φ)))
        T3 = O(σ) * (P(ξ, upper)(φ) * P(λ, lower)(φ) * P(ξ, lower)(P(λ, upper)(φ)))
        @test iszero_(T1 - T3)
        @test isZeroTens(hard_simplify(T1 - T3))
        @test !iszero_(O(ξ) - O(σ) * Tensor("fn_G"))     #but distinguished from a different term
    end

    # printing, a constant summand keeps its 1, functions in console and LaTeX
    C0 = Tensor("fn_C")
    @test string(1 + C0) == "1+fn_C" && string(C0 - 1) == "-1+fn_C" && string(2 + C0) == "2+fn_C"
    @test startswith(strip(to_latex(1 + C0)), "1 ")
    Y = Tensor("Y", fx)
    YY = Y * Y
    @test string(Base.sin(YY)) == "sin(YY)" && string(Base.sqrt(YY)) == "√(YY)" && string(Base.abs(Y)) == "|Y|"
    @test string(YY^(3//2)) == "(YY)^(3/2)" && string(Base.inv(Y)) == "Y^-1" && string(Base.inv(Base.sqrt(Y))) == "√(Y)^-1"
    @test string(Y^fn_n) == "Y^fn_n" && string(Y^(fn_n - 1)) == "Y^(-1 + fn_n)"
    @test occursin("\\sin\\left(", to_latex(Base.sin(Y))) && occursin("\\arctan\\left(", to_latex(Base.atan(Y)))
    @test occursin("\\sqrt{", to_latex(Base.sqrt(YY))) && occursin("\\sqrt[3]{", to_latex(Base.cbrt(YY)))
    @test occursin("\\left(", to_latex(YY^(3//2))) && occursin("^{\\frac{3}{2}}", to_latex(YY^(3//2)))
    @test occursin("^{-\\frac{1}{2}}", to_latex(Y^(-1//2))) && occursin("^{-1}", to_latex(Base.inv(Y)))
    @test occursin("\\left|", to_latex(Base.abs(Y))) && occursin("\\operatorname{sinpi}\\left(", to_latex(Base.sinpi(Y)))

    # parse_latex(to_latex(e)) == e: one-letter names, no coordinates, an index of no other test
    @variables fn_q
    ϖ = Index("ϖ", IndexSet("fn_rt", 4, upper))
    BB = Tensor("Q", ϖ => upper) * Tensor("Q", ϖ => lower)
    Z = Tensor("W")
    ZZ = Z * Z
    roundtrip(e) = isZeroTens(simplify(parse_latex(to_latex(e)) - e))
    for e in Any[Base.sin(BB), Base.cos(Z), Base.sqrt(ZZ), Base.cbrt(ZZ), ZZ^(3//2), Z^(-1//2), Base.inv(Z),
                 Base.inv(Base.sqrt(Z)), Base.abs(Z), Base.exp(1 + ZZ), Base.log10(Z), Base.log2(Z), Base.log(Z),
                 Base.atan(Z), Base.sinpi(Z), Z^fn_q, Z^(fn_q - 1), Base.sin(Base.sqrt(Z)),
                 2Base.sin(ZZ) × Base.cos(Z), 1 + BB, 1 + Base.sin(BB)]
        @test roundtrip(e)
    end
    # LT macro, with an index and a symbolic exponent from the caller's scope
    @test isZeroTens(simplify(LT"\sin\left(Q^{\varpi}Q_{\varpi}\right) + \left(W W\right)^{fn_q}" -
                              (Base.sin(BB) + ZZ^fn_q)))
    # unknown functions, unbracketed arguments and \sqrt[4] are refused
    @test_throws ErrorException parse_latex("\\operatorname{nofunction}\\left(W\\right)")
    @test_throws ErrorException parse_latex("\\sin W")
    @test_throws ErrorException parse_latex("\\sqrt[4]{W}")
    # brackets with no power are just grouping
    @test parse_latex("\\left( W\\right)") == parse_latex("W")

    # save and load, the function found by its name, a symbolic exponent kept
    for e in Any[Base.sin(BB), ZZ^(3//2), Z^fn_q, Base.inv(Base.sqrt(Z)), 2Base.sin(ZZ) × Base.cos(Z)]
        path = tempname()
        save(e, path)
        @test isZeroTens(simplify(load(path) - e))
    end
    path = tempname()
    save(Base.sin(X), path)
    @test iszero_(apply_derivative(D(load(path))) - Base.cos(X) × dX)     #loaded function differentiates like the original

    # f(X)* = f(X*), the exponent too; twice is the identity
    w = Tensor("fn_w", ℂ)
    @test iszero_(Base.sin(w)' - Base.sin(w'))
    @test iszero_((w^(1//2))' - (w')^(1//2)) && iszero_((w^fn_q)' - (w')^fn_q)
    @test iszero_((Base.sin(w)')' - Base.sin(w))
    @test iszero_(Base.sin(BB)' - Base.sin(BB))                           #real operand unchanged

    # powers of one base merge, X^a X^b = X^(a+b), √X and X included
    φp = Tensor("fn_φp", fx)
    @test simplify(sqrt(X) × sqrt(Xn)) == simplify(X)
    @test iszero_(X^(-1//2) × Xn - sqrt(X))                             #base as plain factors
    @test simplify(φp^(1//2) × φp^(3//2)) == simplify(φp × φp)
    @test simplify(φp × inv(φp)) == 1
    @test simplify(cbrt(φp) × cbrt(φp) × cbrt(φp)) == simplify(TensorExpression(φp))
    @test iszero_(inv(sqrt(X)) - X^(-1//2)) && iszero_(φp^(1//2) - sqrt(φp))   #same power written two ways
    fn_n = Symbolics.variable(:fn_n)
    @test iszero_(φp^fn_n × φp - φp^(fn_n + 1))
    @test simplify(simplify(sqrt(X) × sqrt(Xn))) == simplify(sqrt(X) × sqrt(Xn))
    # not merged: (Y^2)^(1/2) is |Y|, and the real ∛ with √
    @test simplify((φp × φp)^(1//2)) != simplify(TensorExpression(φp))
    @test length(terms(first_summand(simplify(cbrt(φp) × sqrt(φp))))) == 2
    # chain rule result merged, ∂√X = (1/2)X^(-1/2)∂X, free index kept
    dsq = simplify(apply_derivative(D(sqrt(X))))
    @test iszero_(dsq - (1//2) * X^(-1//2) × dX) && free_indices(dsq) == free_indices(dX)
    # X twice in f′(X), tan′ = 1 + tan²: ∂'s free index is not renamed
    @test free_indices(simplify(apply_derivative(D(tan(X))))) == free_indices(dX)
    @test iszero_(apply_derivative(D(tan(X))) - (1 + tan(X) × tan(Xn)) × dX)

    # exponents normalised: constant symbolic ones, whole floats and rationals
    @test simplify(φp^fn_n × φp^(-fn_n)) == 1 && iszero_(φp^fn_n × φp^(1//2 - fn_n) - sqrt(φp))
    @test φp^(fn_n - fn_n) == 1 && iszero_(φp^1.0 - φp) && iszero_(φp^2.0 - φp × φp) && iszero_(φp^(-1.0) - inv(φp))
    @test iszero_(φp^(2//1 - fn_n) - φp^(2 - fn_n)) && !occursin("//", string(simplify(φp^(1//2 + fn_n) × sqrt(φp))))
    # an integer power of a product is split, (∛φ∛φ)^-1 = φ^-1∛φ
    dcbrt = simplify(apply_derivative(D(cbrt(φp))))
    @test iszero_(dcbrt - (1//3) * inv(φp) × cbrt(φp) × apply_derivative(D(φp))) && simplify(dcbrt) == dcbrt
    @test iszero_(inv(X × φp) × φp - inv(Xn)) && iszero_(inv(sin(φp) × cos(φp)) × sin(φp) - inv(cos(φp)))
    # real coefficients come out of integer powers, negative ones too
    @test iszero_(inv(φp + φp) - (1//2) * inv(φp)) && iszero_(inv(-2φp) + (1//2) * inv(φp))
    # real ∛ kept separate from other powers, in any factor order
    for P in (cbrt(φp) × cbrt(φp) × cbrt(φp) × sqrt(φp), sqrt(φp) × cbrt(φp) × cbrt(φp) × cbrt(φp))
        @test iszero_(P - φp^(3//2)) && simplify(simplify(P)) == simplify(P)
    end
    @test iszero_(φp^fn_n × cbrt(φp) × cbrt(φp) × cbrt(φp) - φp^(fn_n + 1))
    # merged output merged again, √√φ√√φ is √φ, which cancels φ^(-1/2)
    @test simplify(sqrt(sqrt(φp)) × sqrt(sqrt(φp)) × φp^(-1//2)) == 1
    # merged operands get canonical dummies, so a second simplify changes nothing
    Xc = A(σ, upper) * A(σ, lower)
    for P in (inv(X) × Xn^(1 - fn_n) × sin(Xc), sin(X) × inv(sqrt(Xn)) × φp, sqrt(X) × Xn^(3//2) × Xc^(-1//2) × inv(cbrt(X)))
        s = simplify(P)
        @test simplify(s) == s
    end
    # B^aC_a = -B_aC^a: a base and its negative merged where exact
    for M in (SymplecticForm, EpsilonTensor)
        sp = IndexSet("fn_pm_$(nameof(M))", 2, upper, M)
        p, q = Index(["p_$(nameof(M))", "q_$(nameof(M))"], sp)
        y = Coordinate("fn_pmy_$(nameof(M))", [sp])
        BC = Tensor("Bs", y, p => upper) * Tensor("Cs", y, p => lower)
        BCd = Tensor("Bs", y, q => lower) * Tensor("Cs", y, q => upper)       #-BC
        @test iszero_(BC^(-1//2) × BCd + sqrt(BC))                           #BC^(-1/2) (-BC) = -BC^(1/2)
        @test iszero_(inv(BC) × sqrt(BC) - BC^(-1//2)) && iszero_(inv(BCd) + inv(BC))
        @test iszero_(inv(BCd) × BC^(-1//2) + BC^(-3//2))
        @test !iszero_(sqrt(BC) × sqrt(BCd) - BC)                            #√x√(-x) is not x
    end
    # only differentiable functions, mod2pi has no derivative
    @test_throws MethodError mod2pi(X)
end

    let fzs = IndexSet("fn_rl_st", 3, upper, Metric), (fza, fzb) = Index(["fn_rl_a", "fn_rl_b"], fzs)
        fzx = Coordinate("fn_rl_x", fzs)
        # operand contracting to zero gives f(0)
        fzX = Metric([fza => upper, fzb => upper]) * Tensor("fn_rl_A", [fza => lower]) * Tensor("fn_rl_B", [fzb => lower]) -
              Tensor("fn_rl_A", [fzb => upper]) * Tensor("fn_rl_B", [fzb => lower])
        @test contract_metrics(TensorExpression(2 * cos(fzX))) == TensorExpression(2)
        # abs and abs2 refused for a complex operand, sin allowed; ∂|r| = sign(r)∂r
        fzw = Tensor("fn_rl_w", Alakazam.ℂ, fzx); fzr = Tensor("fn_rl_r", fzx)
        @test_throws ArgumentError abs2(fzw)
        @test_throws ArgumentError abs(fzw)
        @test sin(fzw) isa Alakazam.Fn
        @test isZeroTens(simplify(apply_derivative(TensorExpression(PD("∂", abs(fzr), fzx, fza => lower))) -
                                  sign(fzr) * PD("∂", fzr, fzx, fza => lower)))
        # squaring a scalar with its own dummies renames them in each copy
        @test isZeroTens(simplify(PD("∂", Tensor("fn_rl_A", [fza => upper], fzx), fzx, fza => lower)^2 -
                                  PD("∂", Tensor("fn_rl_A", [fza => upper], fzx), fzx, fza => lower) ×
                                  PD("∂", Tensor("fn_rl_A", [fza => upper], fzx), fzx, fza => lower)))
        # constant summand unchanged by conjugation, also next to a function
        @test (1 + fzr)' == 1 + fzr
        @test (1 + sin(fzr))' == 1 + sin(fzr)
        # a field set to a constant in its powers: simplify returns (looped on an empty product)
        @test TensorExpression(2)^(-2) == TensorExpression(1 // 4)
        set1(E) = replace_pattern(TensorExpression(E), fzr, TensorExpression(1))
        @test simplify(set1(fzr^(-1))) == TensorExpression(1)
        @test isZeroTens(simplify(set1(Tensor("fn_rl_A", [fza => upper], fzx) * Tensor("fn_rl_A", [fza => lower], fzx) * fzr^(-2)) -
                                  Tensor("fn_rl_A", [fza => upper], fzx) * Tensor("fn_rl_A", [fza => lower], fzx)))
        # any power, root or inverse of 1 is 1
        @test simplify(set1(fzr^(-1 // 2))) == TensorExpression(1)
        @test simplify(set1(sqrt(fzr) * Tensor("fn_rl_A", [fza => upper], fzx))) == TensorExpression(Tensor("fn_rl_A", [fza => upper], fzx))
        @test !isZeroTens(simplify(replace_pattern(TensorExpression(fzr^(-1 // 2)), fzr, TensorExpression(2)) - 1))
        # symbolic exponents in one form: β/2 and -(1/2)β cancel
        fzβ, fzD = Symbolics.variable(:fn_rl_β), Symbolics.variable(:fn_rl_D)
        @test simplify(fzr^(fzβ / 2) * fzr^(-fzβ / 2)) == TensorExpression(1)
        @test isZeroTens(simplify(fzr^(fzβ / 2 - 1) * fzr^(1 - (1 // 2) * fzβ) - 1))
        @test isZeroTens(simplify(fzr^(2fzβ - 2fzD * fzβ) - fzr^(-2fzβ + 2(2 - fzD) * fzβ)))
        @test !isZeroTens(simplify(fzr^(fzβ / 2) - fzr^(fzβ / 3)))
    end
end
