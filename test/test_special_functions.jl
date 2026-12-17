using SpecialFunctions

@testset "SpecialFunctions extension" begin
let
    sst = IndexSet("sf_spacetime", 4, upper, Metric)
    ϰ, ς = Index(["ϰ", "ς"], sst)
    sx = Coordinate("ζ", [sst])
    φ = Tensor("K", sx)
    X = Tensor("A", sx, ϰ => upper) * Tensor("A", sx, ϰ => lower)
    D = Partial("∂", sx, ς => lower)
    dφ = apply_derivative(D(φ))
    iszero_(e) = isZeroTens(simplify(e))

    @test Base.get_extension(Alakazam, :AlakazamSpecialFunctions) !== nothing
    @test erf(X) isa Fn && gamma(φ) isa Fn && besselj(1, φ) isa Fn && polygamma(2, φ) isa Fn
    @test_throws ArgumentError erf(Tensor("A", sx, ϰ => upper))                 #scalar operand only
    @test_throws MethodError hankelh1(1, φ)                                     #Hankel functions not supported
    @test besselj(0, zero()) == 1 && besselj(1, zero()) == 0 && erf(zero()) == 0

    # derivatives from DiffRules' rules
    @test iszero_(apply_derivative(D(besselj0(φ))) + besselj1(φ) * dφ)
    @test iszero_(apply_derivative(D(gamma(φ))) - digamma(φ) * gamma(φ) * dφ)
    @test iszero_(apply_derivative(D(polygamma(2, φ))) - polygamma(3, φ) * dφ)
    @test iszero_(apply_derivative(D(besselj(1, φ))) - (1//2) * (besselj(0, φ) - besselj(2, φ)) * dφ)
    ν = Symbolics.variable(:sf_ν)                                                #symbolic order
    @test iszero_(apply_derivative(D(besselj(ν, φ))) - (1//2) * (besselj(ν - 1, φ) - besselj(ν + 1, φ)) * dφ)
    # no derivative in Symbolics itself: erfinv, the elliptic integrals, sinint
    @test length(summands(simplify(apply_derivative(D(erfinv(φ)))))) == 1
    @test length(summands(simplify(apply_derivative(D(ellipk(φ)))))) == 2
    @test length(summands(simplify(apply_derivative(D(sinint(φ)))))) == 1
    # erf′(X) contains X twice, in exp(-X²), the free index of ∂ is kept
    derf = simplify(apply_derivative(D(erf(X))))
    @test length(summands(derf)) == 1 && free_indices(derf) == free_indices(apply_derivative(D(X)))

    # display, latex read back, conjugation, save and load
    @test sprint(show, besselj(1, φ)) == "besselj(1, K)"
    @test occursin("\\operatorname{besselj}\\left(1,", to_latex(besselj(1, φ)))
    @test parse_latex(to_latex(erf(X))) == erf(X) && parse_latex(to_latex(gamma(φ))) == gamma(φ)
    Z = Tensor("Z", ℂ)
    @test iszero_(erf(Z)' - erf(Z')) && iszero_(besselj(ν, Z)' - besselj(ν, Z'))
    path = tempname()
    for e in (erf(X), besselj(2, φ), polygamma(1, φ))
        save(e, path)
        @test iszero_(load(path) - e)
    end

    # every function: display, save and load, latex, derivative (values: test_functions_properties)
    W = Tensor("W")
    ext = Base.get_extension(Alakazam, :AlakazamSpecialFunctions)
    for (f, haspar, _) in ext._RULES
        F = haspar ? f(2, φ) : f(φ)
        @test occursin(string(nameof(f)), sprint(show, F))
        save(F, path)
        @test iszero_(load(path) - F)
        haspar || @test iszero_(parse_latex(to_latex(f(W))) - f(W))
        @test apply_derivative(D(F)) isa Tensorial
    end
    # not supported: a rule branching on the sign of x, two variables
    @test_throws MethodError airybix(φ)
    @test_throws MethodError beta(φ, φ)
end
end

@testset "PackageCompiler extension, absent" begin
    # build_sysimage without PackageCompiler says what to do
    if Base.get_extension(Alakazam, :AlakazamPackageCompiler) === nothing
        @test_throws "needs PackageCompiler" Alakazam.build_sysimage()
    end
end
