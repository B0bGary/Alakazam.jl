@testset "Functions and merged powers, by their values" begin
# random products, sums and derivatives of functions, checked numerically
#  value       simplify keeps it
#  idempotent  simplifying twice is simplifying once
#  chain rule  ∂ agrees with a central difference
#  ledger      powers of one base add their exponents, with the sign of B_aC^a = -B^aC_a
# seeded, failing cases printed
#    FN_CASES=2000 FN_SEED=0x1234 julia --project=. test/runtests.jl
let
    seed = Ref(0xf00d_cafe_1234_5678 ⊻ parse(UInt64, get(ENV, "FN_SEED", "0")))
    ncases = parse(Int, get(ENV, "FN_CASES", "120"))
    next!() = (x = seed[]; x ⊻= x << 13; x ⊻= x >> 7; x ⊻= x << 17; seed[] = x)
    pick(v) = v[Int(next!() % UInt64(length(v))) + 1]
    upto(k) = Int(next!() % UInt64(k)) + 1
    times(a, b) = a isa Number || b isa Number ? a * b : a × b
    iszero_(e) = isZeroTens(simplify(e))

    fst = IndexSet("fp_spacetime", 4, upper, Metric)
    idx = Index(["fp_a", "fp_b", "fp_c", "fp_d", "fp_e", "fp_f", "fp_g", "fp_h"], fst)
    fx = Coordinate("fp_x", [fst])
    φ = Tensor("fp_φ", fx)
    ψ = Tensor("fp_ψ", fx)
    D = Partial("∂", fx, idx[8] => lower)
    n = Symbolics.variable(:fp_n)

    # an expression's value with numbers for φ, ψ, ∂φ, ∂ψ and n
    vals = Dict{String,Float64}()
    ev(v::Number) = v
    ev(v::Symbolics.Num) = Float64(Symbolics.value(Symbolics.substitute(v, Dict(n => vals["n"]))))
    ev(E::TensorExpression) = sum(ev(c) * prod(ev, Alakazam.terms(tt); init=1.0) for (c, tt) in summands(E); init=0.0)
    ev(t::Fn) = Alakazam._fn_apply(t.f, ev(Alakazam.operand(t)), t.p === nothing ? nothing : ev(t.p))
    ev(t::Alakazam.Tensor) = vals[Alakazam.name(t)]
    ev(t::DerivativeSuperType) = vals["∂" * Alakazam.name(only(Alakazam.terms(Alakazam.first_summand(Alakazam.operand(t)))))]
    ev(t::Tensorial) = ev(TensorExpression(t))
    near(u, v; rtol=1e-6) = abs(u - v) <= rtol * max(1, abs(u), abs(v))
    function at!(fv, pv=1.3, nv=0.4)
        vals["fp_φ"], vals["fp_ψ"], vals["n"], vals["∂fp_φ"], vals["∂fp_ψ"] = fv, pv, nv, 1.0, 0.0
    end
    # central difference of E in φ
    function fdiff(E, fv)
        h = 1e-6 * max(1, abs(fv))
        at!(fv + h); up = ev(E)
        at!(fv - h); dn = ev(E)
        at!(fv)
        return (up - dn) / 2h
    end

    pool = Any[() -> φ, () -> sqrt(φ), () -> cbrt(φ), () -> inv(φ), () -> φ^(3//2), () -> φ^(-1//2), () -> φ^n,
               () -> φ^(1 - n), () -> inv(sqrt(φ)), () -> inv(cbrt(φ)), () -> cbrt(φ)^2, () -> sqrt(φ)^3,
               () -> sqrt(sqrt(φ)), () -> φ^0.5, () -> φ^1.0, () -> inv(φ + φ), () -> inv(φ × ψ), () -> sqrt(φ × ψ),
               () -> sin(φ), () -> inv(sin(φ)), () -> inv(sqrt(φ) × sin(φ)), () -> sqrt(1 + φ), () -> inv(1 + φ),
               () -> exp(φ), () -> log(φ), () -> ψ, () -> sqrt(ψ), () -> inv(ψ)]
    randproduct(k) = foldl(times, Any[pick(pool)() for _ in 1:upto(k)])

    @testset "value and idempotence" begin
        for case in 1:ncases
            E = sum(pick((1, -1, 2, 1//2, 3//4)) * randproduct(5) for _ in 1:upto(3))
            E isa Number && continue
            s = simplify(E)
            ok = all(((fv, pv, nv),) -> (at!(fv, pv, nv); near(ev(E), ev(s))), ((0.7, 1.3, 0.4), (2.2, 0.45, -1.7)))
            ok && (ok = simplify(s) == s)
            ok || println("case $case: $E  ⇒  $s  ⇒  $(simplify(s))")
            @test ok
        end
    end

    @testset "chain and product rules" begin
        for case in 1:ncases
            P = randproduct(4)
            P isa Number && continue
            dP = simplify(apply_derivative(D(P)))
            ok = all(fv -> (fd = fdiff(P, fv); near(ev(dP), fd; rtol=1e-5)), (0.7, 1.9))
            ok || println("case $case: ∂($P)  ⇒  $dP")
            @test ok
        end
        # ∂f(φ) against a central difference, at the first point where f is smooth
        function smooth_chain(F, f, label)
            dF = simplify(apply_derivative(D(F)))
            for p in (0.37, 0.71, 1.3, 2.6, -0.45, 5.5)
                fd = try (f(p + 1e-6) - f(p - 1e-6)) / 2e-6 catch; continue end
                (isfinite(fd) && isfinite(f(p))) || continue
                at!(p)
                ok = near(ev(dF), fd; rtol=1e-4)
                ok || println("$label: ∂ gives $(ev(dF)), a difference $fd at $p")
                return ok
            end
            println("$label: no point to test at")
            return false
        end
        # every Base function defined on tensors
        for f in Alakazam._FN_BASE
            @test smooth_chain(f(φ), f, nameof(f))
        end
        # SpecialFunctions by DiffRules' rules: integer, half and symbolic order
        ext = Base.get_extension(Alakazam, :AlakazamSpecialFunctions)
        if ext !== nothing
            for (f, haspar, _) in ext._RULES, ν in (haspar ? (0, 1, 2, 0.5, n) : (nothing,))
                ν === nothing && (@test smooth_chain(f(φ), f, nameof(f)); continue)
                nameof(f) === :polygamma && !(ν isa Integer) && continue          #integer order only
                nameof(f) === :zeta && !(ν isa Symbolics.Num) && ν in (0, 1) && continue   #ζ(1, z) is a pole, and DiffRules'
                # -sζ(s+1, z) is 0·∞ at s = 0
                @test smooth_chain(f(ν, φ), y -> f(ν isa Symbolics.Num ? 0.4 : ν, y), "$(nameof(f))($ν)")
            end
        end
    end

    # entries are (power of X, coefficient, exponent outside ∛, exponent through ∛)
    powers = [(identity, 1, 1, 0), (sqrt, 1, 1//2, 0), (cbrt, 1, 0, 1//3), (inv, 1, -1, 0),
              (X -> X^(3//2), 1, 3//2, 0), (X -> X^(-1//2), 1, -1//2, 0), (X -> inv(sqrt(X)), 1, -1//2, 0),
              (X -> inv(cbrt(X)), 1, 0, -1//3), (X -> sqrt(X)^3, 1, 3//2, 0), (X -> X^n, 1, n, 0),
              (X -> inv(2X), 1//2, -1, 0), (X -> cbrt(X)^2, 1, 0, 2//3), (X -> X^(1 - n), 1, 1 - n, 0)]
    function ledger(label, Xof, pool, spectators, tail)
        @testset "$label" begin
            for case in 1:ncases
                # the spectator first, so × renames later dummies away from it
                P, expect = tail(), tail()
                c, outside, through = 1//1, 0, 0//1
                for _ in 1:upto(5)
                    if next!() % 10 < 3
                        sp = pick(spectators)
                        P, expect = P × sp(), expect × sp()
                    else
                        f, cc, o, t = pick(pool)
                        c *= cc; outside += o; through += t
                        P = times(P, f(Xof(upto(6))))
                    end
                end
                q, s = fldmod(Int(3through), 3)
                X = Xof(1)
                N = outside + q
                xpart = times(N isa Symbolics.Num || N != 0 ? X^N : 1, s == 0 ? 1 : cbrt(X)^s)
                expect = times(c * expect, xpart)
                r = simplify(P)
                ok = iszero_(P - expect) && simplify(r) == r
                ok || println("$label case $case: $P  ⇒  $r,  expected $(simplify(expect))")
                @test ok
            end
        end
    end
    A(k, p) = Tensor("fp_A", fx, idx[k] => p)
    AA(k) = A(k, upper) * A(k, lower)
    χ = Fermion("fp_χ", fx)
    θ = Fermion("fp_θ", fx)
    BB = () -> Tensor("fp_B", fx, idx[2] => upper) * Tensor("fp_B", fx, idx[2] => lower)
    ledger("A^aA_a", AA, powers, [BB, () -> χ, () -> θ, () -> sin(AA(3)), () -> φ], () -> A(7, lower))
    ledger("a factor with no index", _ -> TensorExpression(φ), powers, [() -> χ, () -> θ], () -> A(7, lower))
    ledger("a function", k -> TensorExpression(sin(AA(k))), powers, [() -> χ, () -> AA(4)], () -> A(7, lower))
    for M in (SymplecticForm, EpsilonTensor)
        sp = IndexSet("fp_sp_$(nameof(M))", 2, upper, M)
        si = Index(["fp_$(l)_$(nameof(M))" for l in ("p", "q", "r", "s", "t", "u", "v")], sp)
        y = Coordinate("fp_y_$(nameof(M))", [sp])
        BC(k) = Tensor("fp_Bs", y, si[k] => upper) * Tensor("fp_Cs", y, si[k] => lower)
        BCd(k) = Tensor("fp_Bs", y, si[k] => lower) * Tensor("fp_Cs", y, si[k] => upper)   #-BC
        spowers = [(identity, 1, 1, 0), (sqrt, 1, 1//2, 0), (inv, 1, -1, 0), (X -> X^(-1//2), 1, -1//2, 0),
                   (X -> X^n, 1, n, 0), (cbrt, 1, 0, 1//3),
                   (_ -> BCd(upto(6)), -1, 1, 0), (_ -> inv(BCd(upto(6))), -1, -1, 0)]
        ledger("$(nameof(M))", BC, spowers, [() -> χ], () -> Tensor("fp_Bs", y, si[7] => lower))
    end
end
end
