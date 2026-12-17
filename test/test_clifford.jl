module _CliffordTests
using Alakazam, Test
const AK = Alakazam
# the matrices the identities are checked against
include("clifford_oracle.jl")

# Gates' C: lowers through its first slot, raises through its second
mutable struct CliffordGatesForm <: AntisymMetricSuperType
    data::AK.TensorData
    indices::Vector{AK.IndexPair}
end
Alakazam.antisym_contraction(g::CliffordGatesForm, slot::Integer) =
    AK.indices(g)[1][2] == lower ? (slot == 1 ? 1 : -1) : (slot == 2 ? 1 : -1)

same(x, y) = isZeroTens(simplify(TensorExpression(x) - TensorExpression(y)))
# the pairings of xs, each with the sign of the permutation it spells
function signed_pairings(xs)
    isempty(xs) && return [(1, Tuple{Int,Int}[])]
    out = Tuple{Int,Vector{Tuple{Int,Int}}}[]
    for k in 2:length(xs)
        rest = [xs[m] for m in eachindex(xs) if m != 1 && m != k]
        for (s, ps) in signed_pairings(rest)
            push!(out, ((-1)^k * s, vcat([(xs[1], xs[k])], ps)))
        end
    end
    return out
end
G(v, p, q) = Gamma("Γ", v, p, q)
G2(v1, v2, p, q) = Gamma("Γ", v1, v2, p, q, YoungTableau([1, 1], [1, 2]))
up, lo = upper, lower
# a fixed stream of choices, for the cases drawn at random
mutable struct CliffordDraws
    s::UInt64
end
function draw!(g::CliffordDraws, xs)
    g.s = g.s * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    return xs[Int((g.s >> 33) % UInt64(length(xs))) + 1]
end
function shuffled!(g::CliffordDraws, xs)
    xs = collect(xs)
    for k in length(xs):-1:2
        j = draw!(g, 1:k)
        xs[k], xs[j] = xs[j], xs[k]
    end
    return xs
end

@testset "Gamma matrices with explicit spinor indices" begin
    # 5D symplectic: one charge conjugation, Γ^a_{αβ} antisymmetric and traceless
    let sp = IndexSet("cl_s5", 4, lower, fermionic, SymplecticForm), ve = IndexSet("cl_v5", 5, upper, Metric)
        α, β, γ, δ = Index(["cl_α", "cl_β", "cl_γ", "cl_δ"], sp)
        a, b, c, d, e = Index(["cl_a", "cl_b", "cl_c", "cl_d", "cl_e"], ve)
        ε(p, q) = SymplecticForm([p, q])
        η(p, q) = Metric([p, q])
        R(x; kw...) = simplify(reduce_clifford(x; kw...))
        @test isZeroTens(R(G(a => up, α => lo, β => lo) * ε(α => up, β => up)))
        @test same(R(G(a => up, α => lo, β => lo) * G(b => up, α => up, β => up)), 4 * η(a => up, b => up))
        # contracted whole, a number: 4η^a_a
        @test same(R(G(a => up, α => lo, β => lo) * G(a => lo, α => up, β => up)), 20)
        # the matrix product, row lowered and column raised
        @test same(R(G(a => up, α => lo, γ => up) * G(b => up, γ => lo, β => up)),
                   R(KroneckerDelta([α => lo, β => up]) * η(a => up, b => up) + G2(a => up, b => up, α => lo, β => up)))
        # a Fierz identity for Γ^a_{αβ}Γ_{aγδ}, in forms
        @test isZeroTens(R(G(a => up, α => lo, β => lo) * G(a => lo, γ => lo, δ => lo) -
                           (-ε(α => lo, β => lo) * ε(γ => lo, δ => lo) + 2 * ε(α => lo, γ => lo) * ε(β => lo, δ => lo) -
                            2 * ε(α => lo, δ => lo) * ε(β => lo, γ => lo)); fierz=true))
        # {Γ^a, Γ^b} = -2η^{ab}: two-gamma products change sign, the 5D duality is real
        @test same(R(G(a => up, α => lo, β => lo) * G(b => up, α => up, β => up); sign=-1), -4 * η(a => up, b => up))
        Σ(v1, v2, p, q) = (-1 // 2) * G2(v1, v2, p, q)
        L = EpsilonTensor([a => up, b => up, c => up, d => up, e => up]) * Σ(a => lo, b => lo, α => lo, β => lo) *
            Σ(c => lo, d => lo, γ => lo, δ => lo)
        Γe(p, q) = G(e => up, p, q)
        rhs = Γe(α => lo, γ => lo) * ε(β => lo, δ => lo) + Γe(α => lo, δ => lo) * ε(β => lo, γ => lo) +
              Γe(β => lo, γ => lo) * ε(α => lo, δ => lo) + Γe(β => lo, δ => lo) * ε(α => lo, γ => lo)
        @test same(R(L; sign=-1, orientation=-1), R(rhs; sign=-1, orientation=-1, fierz=true))
        @test !same(R(L; sign=-1, orientation=1), R(rhs; sign=-1, orientation=1, fierz=true))
        # fierz: two pairings of the spinor indices reduce to one form
        lhs = Σ(a => lo, b => lo, α => lo, β => lo) * G(b => up, γ => lo, δ => lo)
        Γa(p, q) = Metric([a => lo, e => lo]) * G(e => up, p, q)
        r12 = (1 // 2) * (Γa(α => lo, δ => lo) * ε(β => lo, γ => lo) - Γa(α => lo, γ => lo) * ε(β => lo, δ => lo) +
                          Γa(β => lo, δ => lo) * ε(α => lo, γ => lo) - Γa(β => lo, γ => lo) * ε(α => lo, δ => lo))
        @test isZeroTens(R(TensorExpression(lhs) - TensorExpression(r12); sign=-1, orientation=-1, fierz=true))
        # a lone gamma is kept, Γ^a_{αβ} antisymmetric
        @test length(summands(R(G(a => up, α => lo, β => lo)))) == 1
        @test isZeroTens(R(G(a => up, α => lo, β => lo) + G(a => up, β => lo, α => lo)))
        # an eight-gamma trace, reduced a product at a time, against 4 Σ over signed pairings
        vs = Index(["cl_v$k" for k in 1:8], ve)
        ss = Index(["cl_s$k" for k in 1:8], sp)
        T8 = Tensor("cl_T8", [v => lo for v in vs])
        loop8(order) = prod(G(vs[k] => up, ss[k] => lo, ss[mod1(k + 1, 8)] => up) for k in order) * T8
        tr8 = 4 * sum(s * prod(η(vs[i] => up, vs[j] => up) for (i, j) in ps) for (s, ps) in signed_pairings(1:8)) * T8
        @test same(R(loop8(1:8)), tr8)
        @test same(R(loop8([4, 5, 6, 7, 8, 1, 2, 3])), tr8)
        # four Γ^{ab} in a loop through the form, and with indices raised in place:
        # Γ_{αβ}ε^{βγ} = -Γ_α{}^γ, four times
        Gε = prod(G2(vs[2k-1] => up, vs[2k] => up, ss[2k-1] => lo, ss[2k] => lo) * ε(ss[2k] => up, ss[mod1(2k + 1, 8)] => up)
                  for k in 1:4) * T8
        Gm = prod(G2(vs[2k-1] => up, vs[2k] => up, ss[k] => lo, ss[mod1(k + 1, 4)] => up) for k in 1:4) * T8
        @test same(R(Gε), R(Gm))
    end
    # 4D, antisymmetric form: the four-gamma trace
    let sp = IndexSet("cl_s4", 4, lower, fermionic, SymplecticForm), ve = IndexSet("cl_v4", 4, upper, Metric)
        α, β, γ, δ = Index(["cl_α4", "cl_β4", "cl_γ4", "cl_δ4"], sp)
        a, b, c, d = Index(["cl_a4", "cl_b4", "cl_c4", "cl_d4"], ve)
        η(p, q) = Metric([p, q])
        tr4 = G(a => up, α => lo, β => up) * G(b => up, β => lo, γ => up) * G(c => up, γ => lo, δ => up) *
              G(d => up, δ => lo, α => up)
        @test same(simplify(reduce_clifford(tr4)), 4 * (η(a => up, b => up) * η(c => up, d => up) -
                                                        η(a => up, c => up) * η(b => up, d => up) +
                                                        η(a => up, d => up) * η(b => up, c => up)))
        # either symmetry of Γ^a_{αβ}, the same trace
        @test same(simplify(reduce_clifford(tr4; symmetric=-1)), simplify(reduce_clifford(tr4; symmetric=1)))
    end
    # 3D, two components: Γ^a_{αβ} symmetric, Γ^{ab} dual to Γ^c
    let sp = IndexSet("cl_s3", 2, lower, fermionic, SymplecticForm), ve = IndexSet("cl_v3", 3, upper, Metric)
        α, β, γ, δ = Index(["cl_α3", "cl_β3", "cl_γ3", "cl_δ3"], sp)
        a, b = Index(["cl_a3", "cl_b3"], ve)
        rep = clifford_representation(ve, sp)
        @test rep.s1 == 1
        P = simplify(reduce_clifford(G(a => up, α => lo, γ => up) * G(b => up, γ => lo, β => up)))
        # no Γ^{ab} is left: the product is η^{ab}δ plus ε^{abc}Γ_c
        @test all(t -> !(t isa GammaT && clifford_rank(t) == 2), (f for (_, tt) in summands(P) for f in terms(tt)))
        @test any(t -> t isa EpsilonTensor, (f for (_, tt) in summands(P) for f in terms(tt)))
    end
    # a user's form written out or contracted in: the same result
    let sp = IndexSet("cl_sg", 4, lower, fermionic, CliffordGatesForm), ve = IndexSet("cl_vg", 5, upper, Metric)
        α, β, γ, δ = Index(["cl_αg", "cl_βg", "cl_γg", "cl_δg"], sp)
        a, b = Index(["cl_ag", "cl_bg"], ve)
        C(p, q) = Metric([p, q])                    #the set's form, a CliffordGatesForm
        for E in (G(a => up, α => lo, β => lo) * G(b => up, γ => lo, δ => lo) * C(β => up, γ => up),
                  G(a => up, α => lo, β => lo) * G(b => up, γ => lo, δ => lo) * C(α => up, γ => up) * C(β => up, δ => up),
                  G(a => up, α => lo, β => lo) * C(α => up, β => up))
            @test same(simplify(reduce_clifford(E)), simplify(reduce_clifford(simplify(E))))
        end
    end
    # a form at mixed levels is ±δ by the user's convention: its trace ∓ the dimension (was a false
    # zero), its contractions with the sign of C^{γβ}C_{βα}
    let sp = IndexSet("cl_sm", 4, lower, fermionic, CliffordGatesForm), ve = IndexSet("cl_vm", 5, upper, Metric)
        α, β, γ = Index(["cl_αm", "cl_βm", "cl_γm"], sp)
        a = Index("cl_am", ve)
        C(p, q) = Metric([p, q])
        held(p, q) = AK.generate_metric(p, q)
        χ(p) = Tensor("cl_χm", [p])
        dl(p, q) = KroneckerDelta([p, q])
        # Gates: C^γ_α = C^{γβ}C_{βα} = -δ^γ_α and C_α^γ = C^{γβ}C_{αβ} = δ_α^γ
        @test same(C(γ => up, α => lo), -dl(γ => up, α => lo)) && same(C(α => lo, γ => up), dl(α => lo, γ => up))
        @test same(C(γ => up, β => up) * C(β => lo, α => lo), C(γ => up, α => lo))
        @test same(C(γ => up, β => up) * C(α => lo, β => lo), C(α => lo, γ => up))
        @test C(α => up, α => lo) == -4 && C(α => lo, α => up) == 4
        @test held(γ => up, α => lo) isa CliffordGatesForm
        for (p, q, s) in ((γ => up, α => lo, -1), (α => lo, γ => up, 1))
            H = held(p, q)
            @test same(H, s * dl(p, q))
            # contracted on its second slot, and traced
            x = χ(q[1] => (q[2] == up ? lo : up))
            @test same(H * x, s * χ(p))
            @test same(hard_simplify(TensorExpression(H * x)), s * χ(p))
            @test simplify(TensorExpression(held(p[1] => p[2], p[1] => q[2]))) == s * 4
            @test simplify(reduce_clifford(held(p[1] => p[2], p[1] => q[2]))) == s * 4
        end
        # in a chain: C^γ_α Γ^a_β^α = -Γ^a_β^γ, C_α^γ Γ^a_γ^β = Γ^a_α^β
        η = Index("cl_ηm", sp)
        R(E) = simplify(reduce_clifford(E))
        X = held(γ => up, α => lo) * G(a => up, β => lo, α => up)
        @test same(R(X), R(-G(a => up, β => lo, γ => up)))
        @test same(R(X), R(C(γ => up, η => up) * C(η => lo, α => lo) * G(a => up, β => lo, α => up)))
        @test same(simplify(X), -G(a => up, β => lo, γ => up))
        W = held(α => lo, γ => up) * G(a => up, γ => lo, β => up)
        @test same(R(W), R(G(a => up, α => lo, β => up))) && same(simplify(W), G(a => up, α => lo, β => up))
    end
    # charge conjugations, the symmetries of Γ^{a1…ak}_{αβ} and γ^1⋯γ^d, against the matrices
    let bad = String[]
        for d in 1:7, s0 in (1, -1), s1 in (1, -1)
            (_charge_conjugation(_euclidean_gammas(d), s0, s1) !== nothing) == ((s0, s1) in AK._charge_symmetries(d)) ||
                push!(bad, "charge conjugation d=$d s0=$s0 s1=$s1")
        end
        n = 0
        for d in 2:11, neg in (0, 1), form in (SymplecticForm, Metric), sg in (1, -1), orient in (1, -1)
            iseven(d) && orient == -1 && continue
            n += 1
            V = IndexSet("cl_av$n", d, (neg, d - neg), upper, Metric)
            S = IndexSet("cl_as$n", 2^(d ÷ 2), lower, fermionic, form)
            Index(["cl_av$(n)_$k" for k in 1:3], V)
            Index(["cl_as$(n)_$k" for k in 1:3], S)
            for sym in (1, -1)
                rep = clifford_representation(V, S; symmetric=sym, orientation=orient, sign=sg)
                tag = "d=$d neg=$neg $form sign=$sg orientation=$orient symmetric=$sym"
                exists = _product_conjugation(_oracle_gammas(d, neg, sg, orient), AK._pair_flip_sign(S), sym) !== nothing
                (rep !== nothing) == exists || push!(bad, "representation $tag")
                rep === nothing && continue
                O = oracle(rep)
                all(k -> _symmetry(_matmul(foldl(_matmul, O.γ[1:k]; init=_identity(S.range)), O.K)) == rep.spinsym[k + 1], 0:d) ||
                    push!(bad, "spinor symmetry $tag")
                isodd(d) && foldl(_matmul, O.γ) != _CQ(rep.ω) * _identity(S.range) && push!(bad, "volume element $tag")
            end
        end
        @test bad == String[]
    end
    # random products, chains, traces and duals against the matrices, in 2 to 11 dimensions
    let g = CliffordDraws(0x2545f4914f6cdd1d), bad = String[], n = 0
        lev() = draw!(g, (upper, lower))
        opp(l) = l == upper ? lower : upper
        H(vs, s1, s2) = Gamma("Γ", vs..., s1, s2)
        for d in 2:11, trial in 1:(d <= 7 ? 4 : 1)
            n += 1
            sg, orient = draw!(g, (1, -1)), isodd(d) ? draw!(g, (1, -1)) : 1
            # sets with a representation, either form and signature
            found = nothing
            for form in shuffled!(g, [SymplecticForm, Metric]), neg in shuffled!(g, [0, 1])
                V = IndexSet("cl_rv$n$form$neg", d, (neg, d - neg), upper, Metric)
                S = IndexSet("cl_rs$n$form$neg", 2^(d ÷ 2), lower, fermionic, form)
                vs = Index(["cl_rv$(n)$(form)$(neg)_$k" for k in 1:24], V)
                ss = Index(["cl_rs$(n)$(form)$(neg)_$k" for k in 1:12], S)
                rep = clifford_representation(V, S; orientation=orient, sign=sg)
                rep === nothing || (found = (rep, vs, ss); break)
            end
            found === nothing && continue
            rep, vs, ss = found
            O = oracle(rep)
            N, kmax = 2^(d ÷ 2), isodd(d) ? (d - 1) ÷ 2 : d
            red(P; kw...) = reduce_clifford(P; orientation=orient, sign=sg, kw...)
            check(what, P; kw...) = same_value(P, red(P; kw...), O) || push!(bad, "$what, d=$d, case $n")
            # a product of two, some indices shared, in random slots and levels
            budget = d >= 10 ? 1 : d >= 8 ? 2 : 4
            p = draw!(g, 1:min(kmax, budget))
            q = max(1, draw!(g, 0:min(kmax, budget - p)))
            A = [vs[j] => lev() for j in 1:p]
            B = [draw!(g, (true, false)) && j <= p ? (vs[j] => opp(A[j][2])) : (vs[10 + j] => lev()) for j in 1:q]
            u, lu = ss[1], lev()
            f1 = draw!(g, (true, false)) ? (ss[2] => lev(), u => lu) : (u => lu, ss[2] => lev())
            f2 = draw!(g, (true, false)) ? (u => opp(lu), ss[3] => lev()) : (ss[3] => lev(), u => opp(lu))
            check("product of two", H(A, f1...) * H(B, f2...))
            # a rank above (d-1)/2 in an odd dimension, its dual
            isodd(d) && N^2 * d^(kmax + 1) <= 2_000_000 &&
                check("dual", H([vs[j] => lev() for j in 1:draw!(g, (kmax + 1):(kmax + 2))], ss[1] => lev(), ss[2] => lev()))
            # a chain of three and, in an odd dimension, a trace of three
            if N^2 * d^3 <= 200_000
                l1, l2 = lev(), lev()
                check("chain of three", H([vs[1] => lev()], ss[1] => lev(), ss[2] => l1) *
                                        H([vs[2] => lev()], ss[2] => opp(l1), ss[3] => l2) * H([vs[3] => lev()], ss[3] => opp(l2), ss[4] => lev()))
                isodd(d) && check("trace of three", H([vs[1] => lev()], ss[1] => lo, ss[2] => up) * H([vs[2] => lev()], ss[2] => lo, ss[3] => up) *
                                                    H([vs[3] => lev()], ss[3] => lo, ss[1] => up))
            end
            # a closed loop of four through forms
            N^2 * d^2 <= 50_000 && check("loop of four through forms",
                prod(H([vs[j] => upper], ss[2j - 1] => lower, ss[2j] => lower) * AK.generate_metric(ss[2j] => upper, ss[mod1(2j + 1, 8)] => upper) for j in 1:4))
            # a trace of two contracted whole, and two chains contracted with each other
            r = draw!(g, 1:min(kmax, d >= 10 ? 2 : 3))
            check("trace of two", H([vs[j] => upper for j in 1:r], ss[1] => lower, ss[2] => upper) *
                                  H([vs[j] => lower for j in r:-1:1], ss[2] => lower, ss[1] => upper))
            N^4 <= 70_000 && kmax >= 2 && check("chains contracted with each other",
                H([vs[1] => upper, vs[2] => upper], ss[1] => lower, ss[2] => upper) * H([vs[3] => upper, vs[4] => upper], ss[2] => lower, ss[3] => upper) *
                H([vs[2] => lower, vs[1] => lower], ss[4] => lower, ss[5] => upper) * H([vs[4] => lower, vs[3] => lower], ss[5] => lower, ss[6] => upper))
            # fierz: two chains, vector indices contracted (fierz_matrix) or not (completeness)
            if d <= 7
                r = draw!(g, 0:min(kmax, 2))
                ps = shuffled!(g, [ss[1] => lev(), ss[2] => lev(), ss[3] => lev(), ss[4] => lev()])
                A = r == 0 ? AK.generate_metric(ps[1][1] => lower, ps[2][1] => lower) : H([vs[j] => upper for j in 1:r], ps[1], ps[2])
                B = r == 0 ? AK.generate_metric(ps[3][1] => lower, ps[4][1] => lower) : H([vs[j] => lower for j in shuffled!(g, 1:r)], ps[3], ps[4])
                check("fierz, contracted whole", A * B; fierz=true)
                r >= 1 && check("fierz, by completeness", A * H(vcat([vs[j] => lower for j in 2:r], [vs[20] => upper]), ps[3], ps[4]); fierz=true)
            end
        end
        @test bad == String[]
    end
    # slots contracted into one antisymmetric tensor count once, times the ways; F_{ac}F_{bd} puts a
    # gamma's slots in two classes, which must not merge
    let sp = IndexSet("cl_sc", 4, lower, fermionic, SymplecticForm), ve = IndexSet("cl_vc", 5, (1, 4), upper, Metric)
        α, β, γ = Index(["cl_sc1", "cl_sc2", "cl_sc3"], sp)
        a, b, c, d, e, f = Index(["cl_vc$k" for k in 1:6], ve)
        O = oracle(clifford_representation(ve, sp; sign=-1, orientation=-1))
        H(v, p, q) = Gamma("Γ", v..., p, q)
        F2(p, q) = Tensor("cl_F2", [p, q], generate_antisymmetric_tableau(2))
        F3(p, q, r) = Tensor("cl_F3", [p, q, r], generate_antisymmetric_tableau(3))
        cases = ("Γ^{ab}Γ^{cd}F_{ab}F_{cd}" => H([a => up, b => up], α => lo, β => up) * H([c => up, d => up], β => lo, γ => up) *
                                              F2(a => lo, b => lo) * F2(c => lo, d => lo),
                 "Γ^{ab}Γ^{cd}F_{ac}F_{bd}" => H([a => up, b => up], α => lo, β => up) * H([c => up, d => up], β => lo, γ => up) *
                                              F2(a => lo, c => lo) * F2(b => lo, d => lo),
                 "Γ^{abc}Γ^{def}F_{abc}F_{def}" => H([a => up, b => up, c => up], α => lo, β => up) * H([d => up, e => up, f => up], β => lo, γ => up) *
                                                  F3(a => lo, b => lo, c => lo) * F3(d => lo, e => lo, f => lo),
                 "tr Γ^{abc}Γ^{def} F_{abc}F_{def}" => H([a => up, b => up, c => up], α => lo, β => up) * H([d => up, e => up, f => up], β => lo, α => up) *
                                                      F3(a => lo, b => lo, c => lo) * F3(d => lo, e => lo, f => lo),
                 "Γ^{abc}Γ^{d}F_{abd}, c free" => H([a => up, b => up, c => up], α => lo, β => up) * H([d => up], β => lo, γ => up) *
                                                 F3(a => lo, b => lo, d => lo))
        @test [what for (what, P) in cases if !same_value(P, reduce_clifford(P; sign=-1, orientation=-1), O)] == String[]
        # two Levi-Civita tensors too: one and three pairings of classes, not 3! and 4!
        g, h, i, j = Index(["cl_vc7", "cl_vc8", "cl_vc9", "cl_vc10"], ve)
        lv(xs...) = EpsilonTensor(collect(xs))
        η(p, q) = Metric([p, q])
        levi = ("Γ_aε^{abcde}ε^{fghij}η_{di}η_{ej}F_{bc}F_{fgh}" =>
                    H([a => lo], α => lo, β => up) * lv(a => up, b => up, c => up, d => up, e => up) * lv(f => up, g => up, h => up, i => up, j => up) *
                    η(d => lo, i => lo) * η(e => lo, j => lo) * F2(b => lo, c => lo) * F3(f => lo, g => lo, h => lo),
                "Γ_{ab}ε^{abcde}ε^{fghij}η_{ej}F_{cd}F_{fg}F_{hi}" =>
                    H([a => lo, b => lo], α => lo, β => up) * lv(a => up, b => up, c => up, d => up, e => up) * lv(f => up, g => up, h => up, i => up, j => up) *
                    η(e => lo, j => lo) * F2(c => lo, d => lo) * F2(f => lo, g => lo) * F2(h => lo, i => lo))
        @test [what for (what, P) in levi if !same_value(P, reduce_clifford(P; sign=-1, orientation=-1), O)] == String[]
        @test length(AK._class_bijections([1, 1, 2, 2], [1, 1, 2, 2])) == 3 && sum(first, AK._class_bijections([1, 1, 2, 2], [1, 1, 2, 2])) == 24
    end
    # a piece's canonical basis: the simplest structures, only forms where no vector slot is free
    # (Schouten's identity is invariant_form's, see test_invariant_form.jl)
    let sp = IndexSet("cl_sb", 4, lower, fermionic, SymplecticForm), ve = IndexSet("cl_vb", 5, (1, 4), upper, Metric)
        α, β, γ, δ, κ, λ = Index(["cl_sb$k" for k in 1:6], sp)
        vs = Index(["cl_vb$k" for k in 1:6], ve)
        O = oracle(clifford_representation(ve, sp; sign=-1, orientation=-1))
        R(x) = simplify(reduce_clifford(x; sign=-1, orientation=-1))
        formsonly(E) = all(t -> !(t isa GammaT), (f for (_, tt) in summands(TensorExpression(E)) for f in terms(tt)))
        P2 = G(vs[1] => up, α => lo, β => lo) * G(vs[1] => lo, γ => lo, δ => lo)
        P3 = G(vs[1] => up, α => lo, β => lo) * G(vs[2] => up, γ => lo, δ => lo) * G2(vs[1] => lo, vs[2] => lo, κ => lo, λ => lo)
        @test formsonly(R(P2)) && same_value(P2, R(P2), O)
        @test formsonly(R(P3)) && same_value(P3, R(P3), O)
    end
    # fierz_matrix: the 4D and 11D tables of merge request !16, its own inverse in any dimension
    let F4 = [1//4 1//4 -1//4 -1//4 1//4; 1//1 -1//2 0//1 -1//2 -1//1; -3//2 0//1 -1//2 0//1 -3//2; -1//1 -1//2 0//1 -1//2 1//1;
              1//4 -1//4 -1//4 1//4 1//4],
        F11 = [1//32 1//32 -1//32 -1//32 1//32 1//32; 11//32 -9//32 -7//32 5//32 3//32 -1//32; -55//32 -35//32 19//32 7//32 1//32 5//32;
               -165//32 75//32 21//32 5//32 11//32 -5//32; 165//16 45//16 3//16 11//16 -3//16 5//16; 231//16 -21//16 21//16 -7//16 7//16 -5//16]
        @test AK.fierz_matrix(4) == F4
        @test AK.fierz_matrix(11) == F11
        @test all(begin F = AK.fierz_matrix(d; sign); F * F == [i == j ? 1 : 0 for i in axes(F, 1), j in axes(F, 2)] end
                  for d in 2:12 for sign in (1, -1))
    end
    # fierz_expand against the matrices: completeness and two chains at every level, in 2, 4 (Gates'
    # form), 5 and 7 dimensions; some ranks only; names; errors
    let bad = String[]
        opp(l) = l == upper ? lower : upper
        unit(p, q) = p[2] != q[2] ? KroneckerDelta([p, q]) : AK.generate_metric(p, q)
        H(vs, s1, s2) = Gamma("Γ", vs..., s1, s2)
        for (d, form, neg, sg, orient) in ((2, Metric, 1, 1, 1), (4, CliffordGatesForm, 0, -1, 1), (5, SymplecticForm, 1, 1, -1),
                                           (7, Metric, 0, -1, 1))
            V = IndexSet("cl_fe_v$d", d, (neg, d - neg), upper, Metric)
            S = IndexSet("cl_fe_s$d", 2^(d ÷ 2), lower, fermionic, form)
            vs = Index(["cl_fe_v$(d)_$k" for k in 1:3], V)
            ss = Index(["cl_fe_s$(d)_$k" for k in 1:4], S)
            rep = something(clifford_representation(V, S; symmetric=1, orientation=orient, sign=sg),
                            clifford_representation(V, S; symmetric=-1, orientation=orient, sign=sg))
            O = oracle(rep)
            top = isodd(d) ? (d - 1) ÷ 2 : d
            fe(X, p, q; kw...) = fierz_expand(X, p, q; symmetric=rep.s1, orientation=orient, sign=sg, kw...)
            check(what, X, p, q; kw...) = same_value(X, fe(X, p, q; kw...), O) || push!(bad, "$what, d=$d")
            for ls in ((lower, upper, lower, upper), (lower, lower, upper, upper), (upper, lower, lower, upper), (upper, upper, lower, lower))
                f = [ss[k] => ls[k] for k in 1:4]
                check("δδ at $ls", unit(f[1], f[2]) * unit(f[3], f[4]), ss[1], ss[4]; vectors=V)
                Y = H([vs[1] => upper], f[1], f[2]) * H([vs[1] => lower, vs[2] => upper][1:(d >= 4 ? 2 : 1)], f[3], f[4])
                check("chains at $ls on (1, 4)", Y, ss[1], ss[4])
                check("chains at $ls on (3, 2)", Y, ss[3], ss[2])
            end
            # Γ^a V_a on its own pair: itself on rank 1, nothing on the others
            Z = H([vs[1] => upper], ss[1] => lower, ss[2] => upper) * Tensor("cl_fe_V$d", [vs[1] => lower])
            check("rank 1 of Γ^a V_a", Z, ss[1], ss[2]; ranks=[1])
            isZeroTens(fe(Z, ss[1], ss[2]; ranks=setdiff(0:top, 1))) || push!(bad, "the other ranks of Γ^a V_a, d=$d")
            # the elements take the name given, else Γ where X holds no gamma
            F = fe(KroneckerDelta([ss[1] => lower, ss[2] => upper]) * KroneckerDelta([ss[3] => lower, ss[4] => upper]), ss[1], ss[4];
                   vectors=V, name="cl_fe_g")
            names = Set(AK.name(t) for (_, tt) in summands(TensorExpression(F)) for t in AK.terms(tt) if t isa GammaTensorSuperType)
            names == Set(["cl_fe_g"]) || push!(bad, "element names $names, d=$d")
        end
        @test bad == String[]
        V = IndexSet("cl_fe_v5", 5, (1, 4), upper, Metric)
        α, β, γ = Index(["cl_fe_s5_1", "cl_fe_s5_2", "cl_fe_s5_3"], IndexSet("cl_fe_s5", 4, lower, fermionic, SymplecticForm))
        δδ = KroneckerDelta([α => lower, β => upper])
        # p and q free, a numerical dimension with a representation, ranks of the basis
        @test_throws ArgumentError fierz_expand(δδ, α, γ; vectors=V)
        @test_throws ArgumentError fierz_expand(δδ, α, β)
        @test_throws ArgumentError fierz_expand(δδ, α, β; vectors=V, ranks=0:3)
        @test isZeroTens(fierz_expand(zero(), α, β; vectors=V))
    end
    # 11D, no matrix built: a product, a trace, vanishing Majorana bilinears, each rank rearranged
    let V = IndexSet("cl_v11", 11, (1, 10), upper, Metric), S = IndexSet("cl_s11", 32, lower, fermionic, SymplecticForm)
        vs, ss = Index(["cl_e$k" for k in 1:12], V), Index(["cl_σ$k" for k in 1:6], S)
        R(x; kw...) = simplify(reduce_clifford(x; kw...))
        Gk(k, p, q; level=up) = Gamma("Γ", (vs[j] => level for j in 1:k)..., p, q)
        @test same(R(G(vs[1] => up, ss[1] => lo, ss[2] => up) * G(vs[2] => up, ss[2] => lo, ss[3] => up)),
                   R(Metric([vs[1] => up, vs[2] => up]) * KroneckerDelta([ss[1] => lo, ss[3] => up]) +
                     G2(vs[1] => up, vs[2] => up, ss[1] => lo, ss[3] => up)))
        # Γ^{a1…a5}Γ_{a5…a1} traced: 32 · 11·10·9·8·7
        @test same(R(Gk(5, ss[1] => lo, ss[2] => up) * Gamma("Γ", (vs[j] => lo for j in 5:-1:1)..., ss[2] => lo, ss[1] => up)),
                   32 * 11 * 10 * 9 * 8 * 7)
        # a pair contracted whole, in its canonical basis, written so again
        P11 = Gk(3, ss[1] => lo, ss[2] => lo) * Gk(3, ss[3] => lo, ss[4] => lo; level=lo)
        @test same(R(P11), R(R(P11)))
        # one Majorana spinor: ψΓ^{(k)}ψ vanishes for k = 1, 2, 5 (Γ^{(k)}_{αβ} symmetric)
        ψ(p) = Tensor("cl_ψ11", [p])
        bilinear(k) = k == 0 ? ψ(ss[1] => up) * Metric([ss[1] => lo, ss[2] => lo]) * ψ(ss[2] => up) :
                               ψ(ss[1] => up) * Gk(k, ss[1] => lo, ss[2] => lo) * ψ(ss[2] => up)
        @test [isZeroTens(hard_simplify(reduce_clifford(bilinear(k)); findzeros=true)) for k in 0:5] == [false, true, true, false, false, true]
        # Σ_A (Γ^A)_α{}^β (Γ_A)_γ{}^δ over rank r, rearranged, is the table's row r
        F = AK.fierz_matrix(11)
        α, β, γ, δ = ss[1], ss[3], ss[2], ss[4]
        pair(k, p, q, r, s) = k == 0 ? KroneckerDelta([p, q]) * KroneckerDelta([r, s]) :
                              (1 // factorial(k)) * Gk(k, p, q) * Gk(k, r, s; level=lo)
        @test all(isZeroTens(R(TensorExpression(pair(r, α => lo, β => up, γ => lo, δ => up)) -
                               TensorExpression(sum(F[r + 1, s + 1] * pair(s, α => lo, δ => up, γ => lo, β => up) for s in 0:5)); fierz=true))
                  for r in 0:5)
    end
    # Gamma: the symmetries of its slots, registered as returned
    let tabs(g) = sort([(t.row_lengths, t.index_assignment) for t in tableaux(g)]),
        kinds(nm) = sort([string(o.kind) for o in registered(nm)])
        V4 = IndexSet("clg_v4", 4, (1, 3), upper, Metric)
        S4 = IndexSet("clg_s4", 4, lower, fermionic, CliffordGatesForm)
        a, b = Index(["ǩ", "ǰ"], V4)
        α, β = Index(["ж", "ш"], S4)
        # antisymmetric vector slots wherever they are; 4D fixes no spinor symmetry
        g = Gamma("Щ", a => up, b => up, α => lo, β => lo)
        @test g isa GammaT && tabs(g) == [([1, 1], [1, 2])]
        @test same(g, -Gamma("Щ", b => up, a => up, α => lo, β => lo))
        @test tabs(Gamma("clg_Λo", α => lo, a => up, b => up, β => lo)) == [([1, 1], [2, 3])]
        @test isempty(tableaux(Gamma("clg_Λ1", a => up, α => lo, β => lo)))
        @test tabs(Gamma("clg_Λu", a => up, α => lo, β => lo, YoungTableau([2], [2, 3]))) == [([2], [2, 3])]
        # the component form is registered, so LT reads it back
        @test kinds("Щ") == ["GammaT"]
        r = only(terms(TensorTerm(LT"Щ^{ǩǰ}_{жш}")))
        @test r isa GammaT && same(r, g)
        # the matrix form of several indices is antisymmetric too, of one none
        m = Gamma(a => up, b => up)
        @test m isa GammaM && same(m, -Gamma(b => up, a => up))
        @test isempty(tableaux(Gamma(a => up)))
        # 3D and 5D symplectic: the dimension fixes the spinor symmetry
        for (d, ns, sig) in ((3, 2, (1, 2)), (5, 4, (1, 4)))
            V = IndexSet("clg_v$d", d, sig, upper, Metric)
            S = IndexSet("clg_s$d", ns, lower, fermionic, SymplecticForm)
            x, y = Index(["clg_x$d", "clg_y$d"], V)
            μ, ν = Index(["clg_μ$d", "clg_ν$d"], S)
            rep = clifford_representation(V, S)
            for k in 1:2
                Γk = Gamma("Θ$d", (x => up, y => up)[1:k]..., μ => lo, ν => lo)
                @test (([2], [k + 1, k + 2]) in tabs(Γk)) == (rep.spinsym[k + 1] == 1)
                @test (([1, 1], [k + 1, k + 2]) in tabs(Γk)) == (rep.spinsym[k + 1] == -1)
            end
            @test same(Gamma("Θ$d", x => up, μ => lo, ν => lo), rep.spinsym[2] * Gamma("Θ$d", x => up, ν => lo, μ => lo))
            # a tableau given on the spinor slots wins over the dimension's
            own = YoungTableau(rep.spinsym[2] == 1 ? [1, 1] : [2], [2, 3])
            @test tabs(Gamma("clg_Θu$d", x => up, μ => lo, ν => lo, own)) == [(own.row_lengths, [2, 3])]
        end
        # Pauli registers its component form as well
        D = IndexSet("clg_dot", 2, lower, fermionic, SymplecticForm)
        U = IndexSet("clg_und", 2, lower, fermionic, SymplecticForm)
        @test Pauli("clg_σ", a => up, Index("clg_u", U) => lo, Index("clg_ȧ", D) => lo) isa PauliT
        @test kinds("clg_σ") == ["PauliT"]
    end
end
end # module
