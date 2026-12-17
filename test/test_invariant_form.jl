module _InvariantFormTests
using Alakazam, Test
const AK = Alakazam
# the components the forms are checked against
include("clifford_oracle.jl")

nterms(E) = (E = TensorExpression(E); isZeroTens(E) ? 0 : length(summands(E)))
zero_after(E) = isZeroTens(simplify(TensorExpression(E)))
# a fixed stream of choices, for the cases drawn at random
mutable struct FormDraws
    s::UInt64
end
function draw!(g::FormDraws, xs)
    g.s = g.s * 0x5851f42d4c957f2d + 0x14057b7ef767814f
    return xs[Int((g.s >> 33) % UInt64(length(xs))) + 1]
end
up, lo = upper, lower

@testset "invariant_form" begin
    # 5D: every class of spinor slots is spanned (Spin(5) is symplectic)
    let S = IndexSet("if_s5", 4, lower, fermionic, SymplecticForm), V = IndexSet("if_v5", 5, (1, 4), upper, Metric),
        U = IndexSet("if_u2", 2, upper, EpsilonTensor)
        α, β, γ, δ, ε_, ζ = Index(["if_α", "if_β", "if_γ", "if_δ", "if_ε", "if_ζ"], S)
        a, b, c, d = Index(["if_a", "if_b", "if_c", "if_d"], V)
        i, j, k, l = Index(["if_i", "if_j", "if_k", "if_l"], U)
        opts = (sign=-1, orientation=-1)
        rep = clifford_representation(V, S; opts...)
        O = oracle(rep)
        Γ(x, p, q) = Gamma("Γ", x, p, q)
        Γ2(x, y, p, q) = Gamma("Γ", x, y, p, q, YoungTableau([1, 1], [1, 2]))
        ε(p, q) = SymplecticForm([p, q])
        εu(p, q) = EpsilonTensor([p, q])
        ψ(n, p) = Tensor("if_ψ$n", [p])
        λ(p, q) = Tensor("if_λ", [p, q])
        F(p, q) = Tensor("if_F", [p, q], YoungTableau([2], [1, 2]))
        T(p, q) = Tensor("if_T", [p, q], YoungTableau([1, 1], [1, 2]))
        X(p, q) = Tensor("if_X", [p, q], YoungTableau([2], [1, 2]))
        Bs(n, p) = Tensor("if_B$n", [p])
        # equal to E by components, the fermions Grassmann
        agrees(R, E, free; kw...) = (tab = Dict{Any,Array{_CQ}}();
                                     grassmann_value(R, O, free; tables=tab, kw...) == grassmann_value(E, O, free; tables=tab, kw...))
        same_form(E1, E2; kw...) = zero_after(invariant_form(E1; opts..., kw...) - invariant_form(E2; opts..., kw...))

        # SU(2)'s Schouten identity on four bosons, and a lone term kept
        B4 = Bs(1, i => up) * Bs(2, j => up) * Bs(3, k => up) * Bs(4, l => up)
        sch = B4 * (εu(i => lo, j => lo) * εu(k => lo, l => lo) - εu(i => lo, k => lo) * εu(j => lo, l => lo) +
                    εu(i => lo, l => lo) * εu(j => lo, k => lo))
        @test isZeroTens(invariant_form(sch))
        @test nterms(invariant_form(B4 * εu(i => lo, j => lo) * εu(k => lo, l => lo))) == 1

        # four distinct fermions and a free vector: Fierz, whatever the pairing
        P4 = ψ(1, α => lo) * ψ(2, β => lo) * ψ(3, γ => lo) * ψ(4, δ => lo)
        Y = [P4 * Γ(a => up, α => up, β => up) * ε(γ => up, δ => up),
             P4 * Γ(a => up, α => up, γ => up) * ε(β => up, δ => up),
             P4 * Γ(a => up, γ => up, δ => up) * ε(α => up, β => up),
             P4 * Γ2(a => up, b => up, α => up, δ => up) * Γ(b => lo, β => up, γ => up),
             P4 * Γ(b => up, α => up, ε_ => lo) * Γ(a => up, ε_ => up, γ => up) * Γ(b => lo, β => up, δ => up),
             P4 * Γ2(b => up, c => up, α => up, β => up) * Γ2(b => lo, c => lo, γ => up, ε_ => lo) * Γ(a => up, ε_ => up, δ => up)]
        g = FormDraws(0x2468ace013579bdf)
        for _ in 1:6
            E = sum(draw!(g, -3:3) * draw!(g, Y) for _ in 1:4)
            R = invariant_form(E; opts...)
            @test agrees(R, E, [a => up])
            @test nterms(R) <= 5                            #the invariant tensors of four spinor slots and a vector
            @test zero_after(invariant_form(R; opts...) - R)
            # rearranged: the same form
            @test same_form(E, reduce_clifford(E; opts..., fierz=true))
        end

        # identical fermions λ^i_α: the sign of their exchange
        L4 = λ(i => up, α => lo) * λ(j => up, β => lo) * λ(k => up, γ => lo) * λ(l => up, δ => lo)
        Z = [L4 * ε(α => up, β => up) * ε(γ => up, δ => up) * εu(i => lo, k => lo) * εu(j => lo, l => lo),
             L4 * ε(α => up, γ => up) * ε(β => up, δ => up) * εu(i => lo, j => lo) * εu(k => lo, l => lo),
             L4 * Γ(c => up, α => up, β => up) * Γ(c => lo, γ => up, δ => up) * εu(i => lo, l => lo) * εu(j => lo, k => lo),
             L4 * Γ2(c => up, d => up, α => up, γ => up) * Γ2(c => lo, d => lo, β => up, δ => up) * εu(i => lo, j => lo) * εu(k => lo, l => lo)]
        # λ^i_αλ^j_βε^{αβ} is symmetric in ij, so ε_{ij} kills it
        @test isZeroTens(invariant_form(L4 * ε(α => up, β => up) * ε(γ => up, δ => up) * εu(i => lo, j => lo) * εu(k => lo, l => lo)))
        for z in Z
            R = invariant_form(z; opts...)
            @test nterms(R) <= 1
            @test agrees(R, z, IndexPair[])
        end
        # (iα) and (jβ) exchanged: a sign from the λ's and one from ε^{βα}
        relab = L4 * ε(α => up, β => up) * ε(γ => up, δ => up) * εu(i => lo, l => lo) * εu(j => lo, k => lo)
        @test agrees(relab, Z[1], IndexPair[])
        @test same_form(relab, Z[1])
        @test agrees(invariant_form(sum(Z); opts...), sum(Z), IndexPair[])

        # T_{αβ}ε^{αβ} vanishes only when T is declared traceless
        tr = T(α => lo, β => lo) * ε(α => up, β => up) * F(γ => lo, δ => lo) * ε(γ => up, δ => up)
        @test isZeroTens(invariant_form(F(γ => lo, δ => lo) * ε(γ => up, δ => up)))         #symmetric against antisymmetric
        @test isZeroTens(invariant_form(tr; opts..., traceless=("if_T",)))
        TF = T(α => lo, β => lo) * F(γ => lo, δ => lo)
        W = [TF * Γ(a => up, α => up, γ => up) * ε(β => up, δ => up),
             TF * Γ(a => up, α => up, β => up) * ε(γ => up, δ => up),
             TF * Γ2(a => up, b => up, α => up, γ => up) * Γ(b => lo, β => up, δ => up)]
        for _ in 1:4
            E = sum(draw!(g, -3:3) * draw!(g, W) for _ in 1:3)
            R = invariant_form(E; opts..., traceless=("if_T",))
            @test agrees(R, E, [a => up]; traceless=("if_T",))
        end

        # vectors on the gammas: rank-three duals, the Levi-Civita tensor, a free vector
        A(n, p) = Tensor("if_A$n", [p])
        e = Index(["if_e"], V)[1]
        PA = ψ(1, α => lo) * ψ(2, β => lo) * A(1, a => up) * A(2, b => up) * A(3, c => up)
        lv(xs...) = EpsilonTensor(collect(xs))
        η(p, q) = Metric([p, q])
        H = [PA * ε(α => up, β => up) * η(a => lo, b => lo) * η(c => lo, d => lo),
             PA * Γ2(a => lo, b => lo, α => up, β => up) * η(c => lo, d => lo),
             PA * Γ2(a => lo, c => lo, α => up, β => up) * η(b => lo, d => lo),
             PA * lv(a => lo, b => lo, c => lo, d => lo, e => lo) * Γ(e => up, α => up, β => up),
             PA * Γ(c => lo, α => up, γ => lo) * Γ2(a => lo, b => lo, γ => up, ζ => lo) * Γ(d => lo, ζ => up, β => up)]
        for _ in 1:5
            E = sum(draw!(g, -3:3) * draw!(g, H) for _ in 1:3)
            R = invariant_form(E; opts...)
            @test agrees(R, E, [d => lo])
            @test zero_after(invariant_form(R; opts...) - R)
        end
        # the Levi-Civita tensor reaching its slots through metrics
        g4 = Index(["if_g1", "if_g2", "if_g3", "if_g4"], V)
        Hη = PA * lv(g4[1] => up, g4[2] => up, g4[3] => up, g4[4] => up, e => up) * η(g4[1] => lo, a => lo) *
             η(g4[2] => lo, b => lo) * η(g4[3] => lo, c => lo) * η(g4[4] => lo, d => lo) * Γ(e => lo, α => up, β => up)
        Rη = invariant_form(Hη; opts...)
        @test agrees(Rη, Hη, [d => lo])
        @test zero_after(Rη - invariant_form(H[4]; opts...))
        # vector slots alone: five vectors on a Levi-Civita tensor, and in their pairings
        A5 = A(1, a => up) * A(2, b => up) * A(3, c => up) * A(4, d => up) * A(5, e => up)
        L5 = A5 * lv(a => lo, b => lo, c => lo, d => lo, e => lo) + 3 * A5 * η(a => lo, c => lo) * η(b => lo, e => lo) * A(6, d => lo) +
             ψ(1, α => lo) * ψ(2, β => lo) * Γ(a => up, α => up, β => up) * A(1, a => lo)
        @test agrees(invariant_form(L5; opts...), L5, IndexPair[])

        # Schouten between terms sharing no index, ε^{[bcdef}Γ^{a]} = 0
        vs = [a, b, c, d, e, Index(["if_f"], V)[1]]
        sch5 = sum((-1)^k * EpsilonTensor([x => up for x in vs if x !== vs[k]]) * Γ(vs[k] => up, α => lo, β => lo) for k in 1:6)
        @test isZeroTens(invariant_form(sch5; opts...))

        # an operand's index moves out where the metric does: ∂_a(λ^γ)C_γ = -∂_a(λ_γ)C^γ
        xc = Coordinate("if_x", V)
        λx(p) = Tensor("if_λx", [p], [xc])
        Cx(p) = Tensor("if_Cx", [p], [xc])
        ∂x(p) = Derivative("if_∂", [xc], p)
        E3 = ∂x(a => lo)(λx(γ => up)) * Cx(γ => lo) * A(1, a => up)
        E4 = ∂x(a => lo)(λx(γ => lo)) * Cx(γ => up) * A(1, a => up)
        @test nterms(invariant_form(E3; opts...)) == 1
        @test isZeroTens(invariant_form(E3 + E4; opts...))

        # two spinor and seven vector slots take a handful of the set's names, not one per candidate
        v7 = Index(["if_w$k" for k in 1:7], V)
        n0 = length(V.indices)
        C7, _ = AK._candidates([α => up, β => up], [x => lo for x in v7], rep, "Γ")
        @test length(C7) > 200 && length(V.indices) - n0 <= 5

        # through hard_simplify
        E = Y[4] - 2 * Y[5]
        @test zero_after(hard_simplify(E; invariants=opts) - invariant_form(hard_simplify(E); opts...))
    end

    # 7D: four spinor slots in one pairing, Levi-Civita terms by Schouten; two are spanned
    let S7 = IndexSet("if_s7", 8, lower, fermionic, Metric), V7 = IndexSet("if_v7", 7, upper, Metric)
        α, β, γ, δ = Index(["if7_α", "if7_β", "if7_γ", "if7_δ"], S7)
        a = Index(["if7_a"], V7)[1]
        χ(n, p) = Tensor("if7_χ$n", [p])
        rep7 = clifford_representation(V7, S7)
        @test rep7 !== nothing
        O7 = oracle(rep7)
        agrees7(R, E, free) = (tab = Dict{Any,Array{_CQ}}(); grassmann_value(R, O7, free; tables=tab) == grassmann_value(E, O7, free; tables=tab))
        same7(E1, E2) = zero_after(invariant_form(E1) - invariant_form(E2))
        Γa(xs...) = Gamma("Γ", xs..., YoungTableau(fill(1, length(xs) - 2), collect(1:(length(xs) - 2))))
        # four distinct fermions: Fierz, by components and whatever the pairing
        E = χ(1, α => lo) * χ(2, β => lo) * χ(3, γ => lo) * χ(4, δ => lo) *
            Gamma("Γ", a => up, α => up, β => up) * Gamma("Γ", a => lo, γ => up, δ => up)
        R = invariant_form(E)
        @test agrees7(R, E, IndexPair[])
        @test same7(E, reduce_clifford(E; fierz=true))
        @test zero_after(invariant_form(R) - R)
        # identical vector-spinors: (Ψ_aΓ^{ac}Ψ_c)(Ψ_bΓ^{bd}Ψ_d) = 0, rearranged too; a Levi-Civita
        # term that meets Schouten's identity
        e7 = Index(["if7_e$k" for k in 1:8], V7)
        Ψ7(x, p) = Tensor("if7_Ψ", [x, p])
        G4 = Ψ7(e7[1] => lo, α => lo) * Ψ7(e7[2] => lo, β => lo) * Ψ7(e7[3] => lo, γ => lo) * Ψ7(e7[4] => lo, δ => lo)
        T1 = G4 * Γa(e7[1] => up, e7[3] => up, α => up, γ => up) * Γa(e7[2] => up, e7[4] => up, β => up, δ => up)
        @test isZeroTens(invariant_form(T1))
        @test isZeroTens(invariant_form(reduce_clifford(T1; fierz=true)))
        L = G4 * EpsilonTensor([e7[1] => up, e7[2] => up, e7[3] => up, e7[5] => up, e7[6] => up, e7[7] => up, e7[8] => up]) *
            Γa(e7[5] => lo, e7[6] => lo, e7[4] => up, α => up, γ => up) * Γa(e7[7] => lo, e7[8] => lo, β => up, δ => up)
        R = invariant_form(L)
        @test agrees7(R, L, IndexPair[])
        @test same7(L, reduce_clifford(L; fierz=true))
        @test zero_after(invariant_form(R) - R)
        # two spinor slots: a bilinear to rank four and a chain, by components, idempotent
        b, c, d = Index(["if7_b", "if7_c", "if7_d"], V7)
        Bv(n, p) = Tensor("if7_B$n", [p])
        PB = χ(1, α => lo) * χ(2, β => lo) * Bv(1, a => up) * Bv(2, b => up) * Bv(3, c => up)
        H7 = [PB * Metric([α => up, β => up]) * Metric([a => lo, b => lo]) * Metric([c => lo, d => lo]),
              PB * Γa(a => lo, b => lo, α => up, β => up) * Metric([c => lo, d => lo]),
              PB * Γa(a => lo, c => lo, α => up, β => up) * Metric([b => lo, d => lo]),
              PB * Γa(a => lo, b => lo, c => lo, d => lo, α => up, β => up),
              PB * Gamma("Γ", a => lo, α => up, γ => lo) * Γa(b => lo, c => lo, d => lo, γ => up, β => up)]
        g7 = FormDraws(0x1357924680abcdef)
        for _ in 1:3
            E = sum(draw!(g7, -3:3) * draw!(g7, H7) for _ in 1:3)
            R = invariant_form(E)
            tab = Dict{Any,Array{_CQ}}()
            @test grassmann_value(R, O7, [d => lo]; tables=tab) == grassmann_value(E, O7, [d => lo]; tables=tab)
            @test zero_after(invariant_form(R) - R)
        end
    end

    # 11D Majorana: four spinor slots in one pairing
    let S11 = IndexSet("if_s11", 32, lower, fermionic, SymplecticForm), V11 = IndexSet("if_v11", 11, (1, 10), upper, Metric)
        σ = Index(["if11_$k" for k in 1:4], S11)
        e = Index(["if11_e$k" for k in 1:5], V11)
        Γk(vs, p, q) = isempty(vs) ? SymplecticForm([p, q]) : Gamma("Γ", vs..., p, q, YoungTableau(fill(1, length(vs)), collect(1:length(vs))))
        # the supermembrane's Γ_{ab(αβ}Γ^b_{γδ)} = 0; one term alone is not zero
        χ(n, p) = Tensor("if11_χ$n", [p])
        orders(xs) = length(xs) <= 1 ? [xs] : [vcat(xs[k], p) for k in eachindex(xs) for p in orders(deleteat!(copy(xs), k))]
        χ4(p) = χ(p[1], σ[1] => up) * χ(p[2], σ[2] => up) * χ(p[3], σ[3] => up) * χ(p[4], σ[4] => up)
        Γab = Γk([e[1] => lo, e[2] => lo], σ[1] => lo, σ[2] => lo) * Γk([e[2] => up], σ[3] => lo, σ[4] => lo)
        @test isZeroTens(invariant_form(sum(AK.permutation_sign(p) * χ4(p) * Γab for p in orders([1, 2, 3, 4]))))
        @test nterms(invariant_form(χ4([1, 2, 3, 4]) * Γab)) == 1
        # four gravitini, (Ψ_aΓ^{ac}Ψ_c)(Ψ_bΓ^{bd}Ψ_d): the sign of their exchange
        Ψ(x, p) = Tensor("if11_Ψ", [x, p])
        Γ2 = Γk([e[1] => up, e[3] => up], σ[1] => up, σ[3] => up) * Γk([e[2] => up, e[4] => up], σ[2] => up, σ[4] => up)
        T1 = Ψ(e[1] => lo, σ[1] => lo) * Ψ(e[2] => lo, σ[2] => lo) * Ψ(e[3] => lo, σ[3] => lo) * Ψ(e[4] => lo, σ[4] => lo) * Γ2
        T2 = Ψ(e[1] => lo, σ[1] => lo) * Ψ(e[3] => lo, σ[3] => lo) * Ψ(e[2] => lo, σ[2] => lo) * Ψ(e[4] => lo, σ[4] => lo) * Γ2
        @test zero_after(invariant_form(T1) + invariant_form(T2))
        # (λΓ^{(k)}λ)(λΓ_{(k)}λ) vanishes only for k = 1, 2, 5, where CΓ^{(k)} is symmetric
        λ(p) = Tensor("if11_λ", [p])
        λ4 = λ(σ[1] => lo) * λ(σ[2] => lo) * λ(σ[3] => lo) * λ(σ[4] => lo)
        ks = [isZeroTens(invariant_form(λ4 * Γk([e[j] => up for j in 1:k], σ[1] => up, σ[2] => up) *
                                         Γk([e[j] => lo for j in 1:k], σ[3] => up, σ[4] => up))) for k in 0:5]
        @test ks == [false, true, true, false, false, true]
    end

    # derivative chains with a relation: written as the symmetrisation and what the relation gives
    let st = IndexSet("ifd_st", 4, upper, Metric), sp = IndexSet("ifd_sp", 4, lower, fermionic, SymplecticForm)
        a, b, c, d, e = Index(["ifd_a", "ifd_b", "ifd_c", "ifd_d", "ifd_e"], st)
        α, β, γ = Index(["ifd_α", "ifd_β", "ifd_γ"], sp)
        x, θ = Coordinate("ifd_x", st), Coordinate("ifd_θ", sp)
        φ = Tensor("ifd_φ", x)
        V(i) = Tensor("ifd_V", [i], x)
        X(i, j) = Tensor("ifd_X", [i, j])
        Xc(i, j, k) = Tensor("ifd_Xc", [i, j, k])
        Y(i, j, k) = Tensor("ifd_Y", [i, j, k])
        Av(i, j) = Tensor("ifd_Av", [i, j], YoungTableau([1, 1], [1, 2]))
        Sv(i, j) = Tensor("ifd_Sv", [i, j], YoungTableau([2], [1, 2]))
        ∇0(i) = Derivative("ifd_∇", x, i)
        ∇(i, T) = ∇0(i)(T)
        # before any relation the order of covariant derivatives is kept
        @test nterms(invariant_form(∇(a => lo, ∇(b => lo, φ)) * X(a => up, b => up))) == 1
        # torsion-free, [∇_a, ∇_b]V^c = R^c_{dab}V^d: three ∇ on a scalar, commuted by hand
        R(i, j, k, l) = RiemannTensor("ifd_R", [i, j, k, l], x)
        add_commutator!(1, ∇0(a => lo), ∇0(b => lo), zero(), V(c => up) => R(c => up, d => lo, a => lo, b => lo) * V(d => up))
        @test isZeroTens(invariant_form((∇(a => lo, ∇(b => lo, V(c => up))) - ∇(b => lo, ∇(a => lo, V(c => up))) -
                                         R(c => up, d => lo, a => lo, b => lo) * V(d => up)) * Xc(a => up, b => up, c => lo)))
        E3 = ∇(a => lo, ∇(b => lo, ∇(c => lo, φ))) * Y(a => up, b => up, c => up)
        inner = product_rule(TensorExpression(∇0(a => lo)(commute(∇0(b => lo)(∇0(c => lo)(φ)))))) * Y(a => up, b => up, c => up)
        outer = TensorExpression(commute(∇0(a => lo)(∇0(b => lo)(∇0(c => lo)(φ))))) * Y(a => up, b => up, c => up)
        @test isZeroTens(invariant_form(E3 - inner)) && isZeroTens(invariant_form(E3 - outer))
        F3 = invariant_form(E3)
        @test zero_after(invariant_form(F3) - F3)
        @test nterms(invariant_form(∇(a => lo, ∇(b => lo, φ)) * Sv(a => up, b => up))) == 1
        # with a torsion, [D_a, D_b] = -T^e_{ab}D_e: antisymmetrised, only the torsion is left
        T(i, j, k) = Tensor("ifd_T", [i, j, k], x, YoungTableau([1, 1], [2, 3]))
        D0(i) = Derivative("ifd_D", x, i)
        add_commutator!(1, D0(a => lo), D0(b => lo), -T(e => up, a => lo, b => lo) * D0(e => lo))
        tor = T(e => up, a => lo, b => lo) * D0(e => lo)(φ)
        @test isZeroTens(invariant_form((D0(a => lo)(D0(b => lo)(φ)) - D0(b => lo)(D0(a => lo)(φ)) + tor) * X(a => up, b => up)))
        @test zero_after(invariant_form(D0(a => lo)(D0(b => lo)(φ)) * Av(a => up, b => up)) + (1 // 2) * invariant_form(tor * Av(a => up, b => up)))
        # flat superspace, {𝔇_α, 𝔇_β} = S_{αβ}P with [𝔇, P] = 0: the inner pair anticommuted by hand
        As(i, j) = Tensor("ifd_As", [i, j], YoungTableau([1, 1], [1, 2]))
        Ss(i, j) = Tensor("ifd_Ss", [i, j], YoungTableau([2], [1, 2]))
        𝔇0(i) = Derivative("ifd_𝔇", θ, i)
        P0 = Derivative("ifd_P", x)
        ψ = Tensor("ifd_ψ", [x, θ])
        Z(i, j, k) = Tensor("ifd_Z", [i, j, k])
        add_commutator!(-1, 𝔇0(α => lo), 𝔇0(β => lo), Ss(α => lo, β => lo) * P0)
        add_commutator!(1, 𝔇0(α => lo), P0, zero())
        G = 𝔇0(α => lo)(𝔇0(β => lo)(𝔇0(γ => lo)(ψ))) * Z(α => up, β => up, γ => up)
        Gi = product_rule(TensorExpression(𝔇0(α => lo)(commute(𝔇0(β => lo)(𝔇0(γ => lo)(ψ)))))) * Z(α => up, β => up, γ => up)
        @test isZeroTens(invariant_form(G - Gi))
        @test nterms(invariant_form(𝔇0(α => lo)(𝔇0(β => lo)(ψ)) * As(α => up, β => up))) == 1
        # Bianchi without a torsion: ∇_{[e}R_{ab]cd} = 0 and ∇^aR_{abcd} = ∇_cR_{bd} - ∇_dR_{bc}
        X5(i, j, k, l, m) = Tensor("ifd_X5", [i, j, k, l, m])
        W(i) = Tensor("ifd_W", [i])
        @test isZeroTens(invariant_form((∇(e => lo, R(a => lo, b => lo, c => lo, d => lo)) + ∇(a => lo, R(b => lo, e => lo, c => lo, d => lo)) +
                                         ∇(b => lo, R(e => lo, a => lo, c => lo, d => lo))) * X5(e => up, a => up, b => up, c => up, d => up)))
        @test nterms(invariant_form(∇(e => lo, R(a => lo, b => lo, c => lo, d => lo)) * X5(e => up, a => up, b => up, c => up, d => up))) == 1
        @test isZeroTens(invariant_form((∇(a => up, R(a => lo, b => lo, c => lo, d => lo)) - ∇(c => lo, R(a => up, b => lo, a => lo, d => lo)) +
                                         ∇(d => lo, R(a => up, b => lo, a => lo, c => lo))) * Y(b => up, c => up, d => up)))
        E3v = ∇(a => lo, ∇(b => lo, ∇(e => lo, V(c => up)))) * Y(a => up, b => up, e => up) * W(c => lo)
        E3vi = product_rule(TensorExpression(∇0(a => lo)(commute(∇0(b => lo)(∇0(e => lo)(V(c => up))))))) * Y(a => up, b => up, e => up) * W(c => lo)
        @test isZeroTens(invariant_form(E3v - E3vi))
        # with a torsion, the first identity from Jacobi: Σ_cyc R^d_{abc} = Σ_cyc(∇T + TT)
        Q(i, j, k, l) = Tensor("ifd_Q", [i, j, k, l], x, YoungTableau([1, 1], [3, 4]))
        U(i, j, k) = Tensor("ifd_U", [i, j, k], x, YoungTableau([1, 1], [2, 3]))
        B0(i) = Derivative("ifd_B", x, i)
        add_commutator!(1, B0(a => lo), B0(b => lo), -U(e => up, a => lo, b => lo) * B0(e => lo), V(c => up) => Q(c => up, d => lo, a => lo, b => lo) * V(d => up))
        J = zero()
        for (p, q, s) in ((a, b, c), (b, c, a), (c, a, b))
            J += product_rule(TensorExpression(B0(p => lo)(TensorExpression(commute(B0(q => lo)(B0(s => lo)(φ))) - B0(s => lo)(B0(q => lo)(φ)))))) -
                 (TensorExpression(commute(B0(q => lo)(B0(s => lo)(B0(p => lo)(φ))))) - B0(s => lo)(B0(q => lo)(B0(p => lo)(φ))))
        end
        @test isZeroTens(invariant_form(J * Y(a => up, b => up, c => up)))
        B3 = B0(a => lo)(B0(b => lo)(B0(c => lo)(φ))) * Y(a => up, b => up, c => up)
        B3i = product_rule(TensorExpression(B0(a => lo)(commute(B0(b => lo)(B0(c => lo)(φ)))))) * Y(a => up, b => up, c => up)
        @test isZeroTens(invariant_form(B3 - B3i))
        # a curvature antisymmetric in its 2-form slots alone. An action R V + F V joins two in one
        # identity: neither is read alone (the trace is -4Σ_cyc G_eF_{ab}, not 0)
        Rg(i, j, k, l) = Tensor("ifd_Rg", [i, j, k, l], x, YoungTableau([1, 1], [3, 4]))
        Rh(i, j, k, l) = Tensor("ifd_Rh", [i, j, k, l], x, YoungTableau([1, 1], [3, 4]))
        Fh(i, j) = Tensor("ifd_Fh", [i, j], x, YoungTableau([1, 1], [1, 2]))
        A3(i, j, k) = Tensor("ifd_A3", [i, j, k])
        H0(i) = Derivative("ifd_H", x, i)
        G0(i) = Derivative("ifd_G", x, i)
        add_commutator!(1, H0(a => lo), H0(b => lo), zero(), V(c => up) => Rg(c => up, d => lo, a => lo, b => lo) * V(d => up))
        add_commutator!(1, G0(a => lo), G0(b => lo), zero(), V(c => up) => Rh(c => up, d => lo, a => lo, b => lo) * V(d => up) + Fh(a => lo, b => lo) * V(c => up))
        traced(D0, K) = (D0(e => lo)(K(c => up, c => lo, a => lo, b => lo)) + D0(a => lo)(K(c => up, c => lo, b => lo, e => lo)) +
                         D0(b => lo)(K(c => up, c => lo, e => lo, a => lo))) * A3(e => up, a => up, b => up)
        @test isZeroTens(invariant_form(traced(H0, Rg)))
        @test !isZeroTens(invariant_form(traced(G0, Rh)))
        χ(i) = Tensor("ifd_χ", [i], x)
        Γ(v, p, q) = Gamma("Γ", v, p, q)
        K0(i) = Derivative("ifd_K", x, i)
        add_commutator!(1, K0(a => lo), K0(b => lo), zero(), V(c => up) => R(c => up, d => lo, a => lo, b => lo) * V(d => up),
                        χ(α => lo) => (1 // 4) * R(c => lo, d => lo, a => lo, b => lo) * Γ(c => up, α => lo, γ => up) * Γ(d => up, γ => lo, β => up) * χ(β => lo))
        @test isZeroTens(invariant_form((K0(e => lo)(R(a => lo, b => lo, c => lo, d => lo)) + K0(a => lo)(R(b => lo, e => lo, c => lo, d => lo)) +
                                         K0(b => lo)(R(e => lo, a => lo, c => lo, d => lo))) * X5(e => up, a => up, b => up, c => up, d => up)))
    end

    # 3D: two-component spinors, so four spinor slots are spanned
    let S3 = IndexSet("if_s3", 2, lower, fermionic, SymplecticForm), V3 = IndexSet("if_v3", 3, upper, Metric)
        α, β, γ, δ, ε_, ζ = Index(["if3_α", "if3_β", "if3_γ", "if3_δ", "if3_ε", "if3_ζ"], S3)
        a, b = Index(["if3_a", "if3_b"], V3)
        rep3 = clifford_representation(V3, S3)
        @test rep3 !== nothing
        O3 = oracle(rep3)
        ψ3(n, p) = Tensor("if3_ψ$n", [p])
        Γ3(x, p, q) = Gamma("Γ", x, p, q)
        P4 = ψ3(1, α => lo) * ψ3(2, β => lo) * ψ3(3, γ => lo) * ψ3(4, δ => lo)
        Y3 = [P4 * Γ3(a => up, α => up, β => up) * Γ3(a => lo, γ => up, δ => up),
              P4 * Γ3(a => up, α => up, γ => up) * Γ3(a => lo, β => up, δ => up),
              P4 * SymplecticForm([α => up, β => up]) * SymplecticForm([γ => up, δ => up]),
              P4 * Γ3(a => up, α => up, ε_ => lo) * Γ3(b => up, ε_ => up, β => up) * Γ3(a => lo, γ => up, ζ => lo) * Γ3(b => lo, ζ => up, δ => up)]
        g3 = FormDraws(0x0f1e2d3c4b5a6978)
        for _ in 1:3
            E = sum(draw!(g3, -3:3) * draw!(g3, Y3) for _ in 1:3)
            R = invariant_form(E)
            tab = Dict{Any,Array{_CQ}}()
            @test grassmann_value(R, O3, IndexPair[]; tables=tab) == grassmann_value(E, O3, IndexPair[]; tables=tab)
            @test nterms(R) <= 2                            #two spinor pairings independent in three dimensions
            @test zero_after(invariant_form(reduce_clifford(E; fierz=true)) - R)
        end
    end

    # pairings by a symmetric metric, without their contractions: the same candidates and forms, and
    # past the thousand candidates the contractions stop at
    let
        qrank(vs) = (rows = Dict{Int,Vector{Rational{BigInt}}}();
                     foreach(vs) do v
                         x = Rational{BigInt}.(v)
                         for (p, r) in sort!(collect(rows), by=first)
                             iszero(x[p]) || (x .-= x[p] .* r)
                         end
                         p = findfirst(!iszero, x)
                         p === nothing || (x ./= x[p]; rows[p] = x)
                     end;
                     length(rows))
        for (d, n) in ((1, 4), (2, 6), (3, 8), (2, 8)), half in (false, true)
            S = IndexSet("ifp_r$(d)_$n", d, upper, Metric)
            ix = Index(["ifp_r$(d)_$(n)_$k" for k in 1:n], S)
            g = IndexPair[ix[k] => (half && k > n ÷ 2 ? lo : up) for k in 1:n]
            gd = AK._group_data(g, nothing, "")
            N = length(gd.recs)
            rels = AK._pairing_relations(n, d, gd.index, identity, 10^7)
            @test all(r -> all(iszero, gd.M * [get(r, k, 0) for k in 1:N]), rels)
            @test qrank([[get(r, k, 0) for k in 1:N] for r in rels]) == N - qrank([gd.M[:, k] for k in 1:N])
        end
        # a class both ways: the candidates kept, and the forms
        function both_ways(E)
            S0 = summands(TensorExpression(E))
            free = sort!(unique(AK.free_indices_ordered(TensorExpression(E))), by=p -> (p[1].index_set.name, p[1].name))
            reads = [AK._by_fields(c, t, nothing, free) for (c, t) in S0]
            class, labels, _, fields = reads[1]
            @test all(r -> r[1] == class, reads)
            items = reduce(vcat, (r[3] for r in reads))
            slots, groups = AK._class_groups(labels, free, nothing)
            gds = Any[AK._group_data(g, nothing, "") for g in groups]
            pds = Any[AK._pairing_data(g, nothing, "") for g in groups]
            dims = [length(gd.recs) for gd in gds]
            P, group = AK._class_projector(fields, collect(class), 50_000)
            trace = AK._trace_candidates(fields, slots, groups, gds, String[])
            sd = AK._class_selection(P, group, slots, groups, gds, dims, trace, nothing, AK._CX)
            sp = AK._pairing_selection(P, group, slots, groups, pds, dims, trace, nothing, Rational{Int})
            rd = AK._class_terms(items, fields, slots, groups, gds, dims, P, group, trace, nothing, "", AK._CX, Val(false))
            rp = AK._class_terms(items, fields, slots, groups, pds, dims, P, group, trace, nothing, "", Rational{Int}, Val(true))
            ex(r) = isempty(r) ? zero() : TensorExpression(r)
            return sd.kept == sp.kept && sd.nt == sp.nt && zero_after(ex(rd) - ex(rp)), length(sp.kept)
        end
        # 2D, six vectors: three antisymmetrised slots vanish
        S2 = IndexSet("ifp_v2", 2, upper, Metric)
        a, b, c, d, e = Index(["ifp2_a", "ifp2_b", "ifp2_c", "ifp2_d", "ifp2_e"], S2)
        v(n, p) = Tensor("ifp2_$n", [p])
        six = [v(:p, a => up) * v(:q, a => lo) * v(:r, b => up) * v(:s, b => lo) * v(:t, c => up) * v(:u, c => lo),
               v(:p, a => up) * v(:r, a => lo) * v(:q, b => up) * v(:t, b => lo) * v(:s, c => up) * v(:u, c => lo),
               v(:p, a => up) * v(:u, a => lo) * v(:q, b => up) * v(:s, b => lo) * v(:r, c => up) * v(:t, c => lo)]
        ok, nk = both_ways(2 * six[1] - six[2] + 3 * six[3])
        @test ok && nk == 10                                #15 pairings, 5 relations among them in two dimensions
        dets = sum(AK.levicivita(σ) * v(:p, a => up) * v((:s, :t, :u)[σ[1]], a => lo) * v(:q, b => up) * v((:s, :t, :u)[σ[2]], b => lo) *
                   v(:r, c => up) * v((:s, :t, :u)[σ[3]], c => lo) for σ in AK.permutations(1:3))
        @test isZeroTens(invariant_form(dets))             #det of three vectors' contractions with three others
        @test nterms(invariant_form(six[1])) == 1
        # 3D, eight slots (an antisymmetric tensor, a symmetric one, four vectors): 14 relations
        S3 = IndexSet("ifp_v3", 3, upper, Metric)
        a3, b3, c3, d3 = Index(["ifp3_a", "ifp3_b", "ifp3_c", "ifp3_d"], S3)
        F3(p, q) = Tensor("ifp3_F", [p, q], YoungTableau([1, 1], [1, 2]))
        G3(p, q) = Tensor("ifp3_G", [p, q], YoungTableau([2], [1, 2]))
        w(p) = Tensor("ifp3_w", [p])
        E3 = F3(a3 => up, b3 => up) * G3(b3 => lo, c3 => lo) * w(c3 => up) * w(a3 => lo) * w(d3 => up) * w(d3 => lo) -
             2 * F3(a3 => up, b3 => up) * G3(c3 => lo, d3 => lo) * w(a3 => lo) * w(c3 => up) * w(b3 => lo) * w(d3 => up)
        ok, _ = both_ways(E3)
        @test ok
        R3 = invariant_form(E3)
        @test zero_after(invariant_form(R3) - R3)
        # 5D, twelve slots (10395 pairings): six antisymmetrised slots vanish, as X^{abcdef}
        S5 = IndexSet("ifp_v5", 5, upper, Metric)
        a5, b5, c5, d5, e5, f5 = Index(["ifp5_a", "ifp5_b", "ifp5_c", "ifp5_d", "ifp5_e", "ifp5_f"], S5)
        W5(p, q) = Tensor("ifp5_W", [p, q], YoungTableau([1, 1], [1, 2]))
        X6 = Tensor("ifp5_X", [a5 => up, b5 => up, c5 => up, d5 => up, e5 => up, f5 => up], YoungTableau(ones(Int, 6), collect(1:6)))
        @test isZeroTens(invariant_form(X6 * W5(a5 => lo, b5 => lo) * W5(c5 => lo, d5 => lo) * W5(e5 => lo, f5 => lo)))
        # 4D, ten slots: A_{eabcd}X^{eabcd}, in seconds where the contractions took minutes
        S4 = IndexSet("ifp_v4", 4, upper, Metric)
        p1, p2, p3, p4, p5 = Index(["ifp4_a", "ifp4_b", "ifp4_c", "ifp4_d", "ifp4_e"], S4)
        A5(i...) = Tensor("ifp4_A", collect(i), YoungTableau([1, 1], [4, 5]))
        X5(i...) = Tensor("ifp4_X", collect(i))
        E10 = A5(p5 => lo, p1 => lo, p2 => lo, p3 => lo, p4 => lo) * X5(p5 => up, p1 => up, p2 => up, p3 => up, p4 => up) -
              A5(p1 => lo, p5 => lo, p2 => lo, p3 => lo, p4 => lo) * X5(p5 => up, p1 => up, p2 => up, p3 => up, p4 => up)
        t10 = @elapsed (R10 = invariant_form(E10))
        @test t10 < 60
        @test zero_after(invariant_form(R10) - R10)
    end

    # a Levi-Civita tensor without a Clifford algebra: Schouten relates the ways of writing a term,
    # and a term holding one ε is never read as zero
    let
        S2 = IndexSet("ifl_v2", 2, upper, Metric)
        a, b, c = Index(["ifl2_a", "ifl2_b", "ifl2_c"], S2)
        v(n, p) = Tensor("ifl2_$n", [p])
        e2(p, q) = EpsilonTensor([p, q])
        one = e2(a => lo, b => lo) * v(:p, a => up) * v(:q, b => up)
        @test nterms(invariant_form(one)) == 1
        @test isZeroTens(invariant_form(one + e2(a => lo, b => lo) * v(:q, a => up) * v(:p, b => up)))
        @test isZeroTens(invariant_form(e2(a => lo, b => lo) * v(:p, a => up) * v(:p, b => up)))
        sch2 = (e2(a => lo, b => lo) * v(:x, c => lo) + e2(b => lo, c => lo) * v(:x, a => lo) + e2(c => lo, a => lo) * v(:x, b => lo)) *
               v(:p, a => up) * v(:q, b => up) * v(:r, c => up)
        @test isZeroTens(invariant_form(sch2))
        # four dimensions, Lorentzian
        S4 = IndexSet("ifl_v4", 4, (1, 3), upper, Metric)
        ix = Index(["ifl4_$k" for k in 1:6], S4)
        F4(p, q) = Tensor("ifl4_F", [p, q], YoungTableau([1, 1], [1, 2]))
        w(n, p) = Tensor("ifl4_$n", [p])
        e4(ps...) = EpsilonTensor(collect(ps))
        FF = e4(ix[1] => up, ix[2] => up, ix[3] => up, ix[4] => up) * F4(ix[1] => lo, ix[2] => lo) * F4(ix[3] => lo, ix[4] => lo)
        R = invariant_form(FF)
        @test nterms(R) == 1 && zero_after(invariant_form(R) - R)
        @test zero_after(invariant_form(e4(ix[2] => up, ix[1] => up, ix[3] => up, ix[4] => up) * F4(ix[1] => lo, ix[2] => lo) *
                                        F4(ix[3] => lo, ix[4] => lo)) + R)
        @test isZeroTens(invariant_form(e4(ix[1] => up, ix[2] => up, ix[3] => up, ix[4] => up) * w(:V, ix[1] => lo) * w(:V, ix[2] => lo) *
                                        w(:W, ix[3] => lo) * w(:X, ix[4] => lo)))
        # the ε reaching its slots through metrics and a delta: the same form
        η4(p, q) = Metric([p, q])
        FFη = e4(ix[5] => up, ix[6] => up, ix[3] => up, ix[4] => up) * η4(ix[5] => lo, ix[1] => lo) * η4(ix[6] => lo, ix[2] => lo) *
              F4(ix[1] => up, ix[2] => up) * F4(ix[3] => lo, ix[4] => lo)
        @test zero_after(invariant_form(FFη) - R)
        FFδ = e4(ix[5] => up, ix[6] => up, ix[3] => up, ix[4] => up) * KroneckerDelta([ix[5] => lo, ix[1] => up]) *
              η4(ix[6] => lo, ix[2] => lo) * F4(ix[1] => lo, ix[2] => up) * F4(ix[3] => lo, ix[4] => lo)
        @test zero_after(invariant_form(FFδ) - R)
        # Σ_k (-1)^k ε(the five vectors but the kth) (V·x_k) = 0 in 4D
        εv(xs) = e4((ix[k] => up for k in 1:4)...) * prod(w(xs[k], ix[k] => lo) for k in 1:4)
        dot(x, y) = w(x, ix[5] => up) * w(y, ix[5] => lo)
        names4 = (:A, :B, :C, :D, :E)
        sch4 = sum((-1)^k * εv([names4[j] for j in 1:5 if j != k]) * dot(:V, names4[k]) for k in 1:5)
        @test isZeroTens(invariant_form(sch4))
        @test nterms(invariant_form(εv([:A, :B, :C, :D]) * dot(:V, :E))) == 1
        # five dimensions, six vectors and one more
        S5 = IndexSet("ifl_v5", 5, (1, 4), upper, Metric)
        jx = Index(["ifl5_$k" for k in 1:6], S5)
        u(n, p) = Tensor("ifl5_$n", [p])
        ε5(xs) = EpsilonTensor([jx[k] => up for k in 1:5]) * prod(u(xs[k], jx[k] => lo) for k in 1:5)
        names5 = (:A, :B, :C, :D, :E, :F)
        sch5 = sum((-1)^k * ε5([names5[j] for j in 1:6 if j != k]) * u(:V, jx[6] => up) * u(names5[k], jx[6] => lo) for k in 1:6)
        @test isZeroTens(invariant_form(sch5))
        # and with the vectors raised, the ε reaching them through metrics
        ky = Index(["ifl5_y$k" for k in 1:5], S5)
        ε5η(xs) = EpsilonTensor([ky[k] => up for k in 1:5]) * prod(Metric([ky[k] => lo, jx[k] => lo]) * u(xs[k], jx[k] => up) for k in 1:5)
        sch5η = sum((-1)^k * ε5η([names5[j] for j in 1:6 if j != k]) * u(:V, jx[6] => up) * u(names5[k], jx[6] => lo) for k in 1:6)
        @test isZeroTens(invariant_form(sch5η))
        @test nterms(invariant_form(ε5η(names5[1:5]) * u(:V, jx[6] => up) * u(:F, jx[6] => lo))) == 1
    end

    # a set without a metric beside spinors: its slots joined directly, at the other level
    let Mu = IndexSet("ifm_mu", 4, upper), Sp = IndexSet("ifm_s", 2, lower, fermionic, EpsilonTensor),
        Su = IndexSet("ifm_u", 2, upper, EpsilonTensor), V3 = IndexSet("ifm_v3", 3, upper, Metric),
        S3 = IndexSet("ifm_s3", 2, lower, fermionic, SymplecticForm)
        Mu.metric_type = nothing
        I, J, K = Index(["ifm_I", "ifm_J", "ifm_K"], Mu)
        α, β = Index(["ifm_α", "ifm_β"], Sp)
        i, j = Index(["ifm_i", "ifm_j"], Su)
        Index(["ifm3_a"], V3), Index(["ifm3_α"], S3)
        Om = oracle(clifford_representation(V3, S3))
        λ(p, q, r) = Tensor("ifm_λ", [p, q, r])
        W(p, q) = Tensor("ifm_W", [p, q], YoungTableau([2], [1, 2]))
        G(p, q, r) = Tensor("ifm_G", [p, q, r], YoungTableau([3], [1, 2, 3]))
        X(p) = Tensor("ifm_X", [p])
        Y(p) = Tensor("ifm_Y", [p])
        λλ = EpsilonTensor([i => lo, j => lo]) * λ(i => up, α => lo, I => up) * λ(j => up, β => lo, J => up)
        for (E, free) in ((X(I => up) * Y(I => lo), IndexPair[]),
                          (λλ * KroneckerDelta([I => lo, K => up]) * X(J => lo), [α => lo, β => lo, K => up]),
                          (W(α => up, β => up) * λλ * G(I => lo, J => lo, K => lo) * X(K => up), IndexPair[]))
            tab = Dict{Any,Array{_CQ}}()
            vE = grassmann_value(E, Om, free; tables=tab)
            @test !isempty(vE) && grassmann_value(invariant_form(E), Om, free; tables=tab) == vE
        end
        # ε^{αβ}ε_{ij}G_{IJK} is symmetric in the λ's slots, which anticommute
        Z = EpsilonTensor([α => up, β => up]) * λλ * G(I => lo, J => lo, K => lo) * X(K => up)
        @test isZeroTens(invariant_form(Z)) && isempty(grassmann_value(Z, Om, IndexPair[]))
    end
end
end
