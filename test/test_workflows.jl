@testset "Everyday workflows" begin
# full computations as a user would write them, against known answers; also run in the precompile
# workload
let
    st = IndexSet("wf_spacetime", (1, 3), lower)
    μ, ν, ρ, σ, κ, λ = Index(["wf_μ", "wf_ν", "wf_ρ", "wf_σ", "wf_κ", "wf_λ"], st)
    x = Coordinate("wf_x", st)
    ∂(i, T) = Partial("∂", x, i)(T)
    Symbolics.@syms wf_m::Real wf_g::Real
    m, g = wf_m, wf_g
    φ = Tensor("wf_φ", x)
    A(i) = Tensor("wf_A", [i], x)
    iszero_(e) = isZeroTens(simplify(apply_derivative(TensorExpression(e))))

    # numbers times symbols through products, sums and simplify; g/4 and 1/g, which SymbolicUtils
    # leaves unmerged
    wf_n = Symbolics.variable(:wf_n)
    for a in (1, -1, 1//2, -1//4, im, -im, 2im, 1 + 2im, im//2, 0.5), b in (m, m^2, g * m, (1//4) * g, g / 4, 1 / g, m / g, wf_n / 4)
        c = TensorExpression((a * b) * φ) + TensorExpression(b * φ)
        @test a == -1 ? isZeroTens(simplify(c)) : length(summands(simplify(c))) == 1
        @test iszero_((a * b) * ∂(μ => lower, φ) - b * (a * ∂(μ => lower, φ)))
        @test Alakazam.coeff_equal(a * b, a * b) === true          #a Bool, also for a complex Num
    end
    # a multiple of a sum against the sum written out: the term goes (was kept with coefficient 0)
    let wu = Symbolics.variable(:wf_u), wv = Symbolics.variable(:wf_v), ww = Symbolics.variable(:wf_w), wx = Symbolics.variable(:wf_x)
        cs = (-1//2) * (-2wu * ww + 2wv * wx)
        for k in (1, im, 2 - im)
            @test isZeroTens(simplify(TensorExpression((k * cs) * φ) - TensorExpression((k * (wu * ww - wv * wx)) * φ)))
        end
    end
    # b / 2 four times beside -2b: the term goes (was kept with coefficient 0)
    let wb = Symbolics.variable(:wf_b)
        h = wb / 2
        E = h * φ + h * φ + h * φ + h * φ - 2wb * φ
        @test all(s -> isempty(terms(s[2])), summands(TensorExpression(E)))
        @test isZeroTens(hard_simplify(TensorExpression(h * φ + h * φ + h * φ + h * φ - 10wb * φ) + TensorExpression(8wb * φ)))
    end

    # scalar field equation, the three simplifiers agree
    L = 1//2 * ∂(μ => lower, φ) * ∂(μ => upper, φ) - 1//2 * m^2 * φ * φ
    E = FD(L, φ)
    R = apply_derivative(TensorExpression(E + ∂(ν => lower, ∂(ν => upper, φ)) + m^2 * φ))
    @test isZeroTens(simplify(R)) && isZeroTens(hard_simplify(R)) && isZeroTens(canonicalise(simplify(R)))

    # F -> dA - dA by pattern, Maxwell's equations and the Bianchi identity
    F(i, j) = AntisymmetricTensor("F", [i, j], x)       #one-letter name, as a pattern string reads names a letter at a time
    pa, pb = DummyPatternIndex(["ð", "þ"], st)          #a wildcard is ? and one character
    Fdn = ∂(pa => lower, A(pb => lower)) - ∂(pb => lower, A(pa => lower))
    Fup = ∂(pa => upper, A(pb => upper)) - ∂(pb => upper, A(pa => upper))
    defF(ex) = simplify(replace_pattern(replace_pattern(TensorExpression(ex), "F_{?ð?þ}", Fdn), "F^{?ð?þ}", Fup))
    LF = defF(-1//4 * F(μ => upper, ν => upper) * F(μ => lower, ν => lower))
    @test iszero_(FD(LF, A(ν => lower)) - defF(∂(μ => lower, F(μ => upper, ν => upper))))
    @test iszero_(defF(∂(μ => lower, F(ν => lower, ρ => lower)) + ∂(ν => lower, F(ρ => lower, μ => lower)) +
                       ∂(ρ => lower, F(μ => lower, ν => lower))))

    # complex scalar with i g couplings, gauge invariant to first order
    Φ = Tensor("wf_Φ", x); Φb = Tensor("wf_Φb", x); α = Tensor("wf_α", x)
    DΦ(i) = ∂(i, Φ) - im * g * A(i) * Φ
    DΦb(i) = ∂(i, Φb) + im * g * A(i) * Φb
    LΦ = simplify(TensorExpression(DΦb(μ => lower) * DΦ(μ => upper) - m^2 * Φb * Φ))
    δ = zero()
    for (f, δf) in ((Φ, im * α * Φ), (Φb, -im * α * Φb), (A(κ => lower), (1 / g) * ∂(κ => lower, α)))
        δ = δ + apply_derivative(VariationalDerivative(LΦ, f)) * δf
        δ = δ + apply_derivative(VariationalDerivative(LΦ, ∂(σ => lower, f))) * apply_derivative(∂(σ => lower, δf))
    end
    @test isZeroTens(simplify(apply_derivative(δ)))

    # variation with respect to the metric, Hilbert stress tensor of a scalar
    gm(i, j) = Metric([i, j])
    Lg = 1//2 * gm(μ => upper, ν => upper) * ∂(μ => lower, φ) * ∂(ν => lower, φ)
    Pg = simplify(apply_derivative(VariationalDerivative(Lg, gm(κ => upper, λ => upper))))
    T = simplify(2 * Pg - gm(κ => lower, λ => lower) * simplify(Lg))
    @test iszero_(T - (∂(κ => lower, φ) * ∂(λ => lower, φ) - 1//2 * gm(κ => lower, λ => lower) * ∂(ρ => lower, φ) * ∂(ρ => upper, φ)))
    @test !isZeroTens(simplify(contract_metrics(gm(ρ => upper, κ => upper) * gm(σ => upper, λ => upper) * T)))

    # ε with field strengths, εFF = 4ε∂A∂A
    ε = EpsilonTensor([μ => upper, ν => upper, ρ => upper, σ => upper])
    @test iszero_(defF(ε * F(μ => lower, ν => lower) * F(ρ => lower, σ => lower)) -
                  4 * ε * ∂(μ => lower, A(ν => lower)) * ∂(ρ => lower, A(σ => lower)))

    # colour: the antisymmetric f against a symmetric pair, and one that is not
    col = IndexSet("wf_colour", (0, 3), lower)
    ca, cb, cc = Index(["wf_ca", "wf_cb", "wf_cc"], col)
    fs(i, j, k) = AntisymmetricTensor("wf_f", [i, j, k])
    Ac(c, i) = Tensor("wf_Ac", [c, i], x)
    # zero by hard_simplify; simplify leaves it
    @test isZeroTens(hard_simplify(simplify(fs(ca => lower, cb => upper, cc => upper) * Ac(cb => lower, μ => lower) * Ac(cc => lower, μ => upper))))
    @test !iszero_(g * fs(ca => lower, cb => upper, cc => upper) * Ac(cb => lower, μ => lower) * Ac(cc => lower, ν => lower) *
                   ∂(μ => upper, Ac(ca => upper, ν => upper)))

    # spinor indices: the Dirac equation and its current
    spn = IndexSet("wf_spinor", (0, 4), lower)
    si, sj = Index(["wf_si", "wf_sj"], spn)
    γ(m_, i, j) = Tensor("wf_γ", [m_, i, j])
    ψ(i) = Tensor("wf_ψ", [i], x); ψb(i) = Tensor("wf_ψb", [i], x)
    Lψ = simplify(TensorExpression(ψb(si => lower) * (im * γ(μ => upper, si => upper, sj => lower) *
                  (∂(μ => lower, ψ(sj => upper)) - im * g * A(μ => lower) * ψ(sj => upper)) - m * ψ(si => upper))))
    @test iszero_(FD(Lψ, ψb(si => lower)) - (im * γ(μ => upper, si => upper, sj => lower) * ∂(μ => lower, ψ(sj => upper)) +
                  g * γ(μ => upper, si => upper, sj => lower) * A(μ => lower) * ψ(sj => upper) - m * ψ(si => upper)))
    @test iszero_(FD(Lψ, A(ν => lower)) - g * ψb(si => lower) * γ(ν => upper, si => upper, sj => lower) * ψ(sj => upper))
end
end
