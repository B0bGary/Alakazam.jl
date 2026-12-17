@testset "Identities of the dimension" begin
    let sp = IndexSet("ts_sp", 2, upper, EpsilonTensor, fermionic), s2 = IndexSet("ts_s2", 2, upper, Metric),
        s3 = IndexSet("ts_s3", 3, upper, Metric), s4 = IndexSet("ts_s4", 4, upper, Metric), gl = IndexSet("ts_gl", 2, upper)
        α, β, γ = Index(["ts_α", "ts_β", "ts_γ"], sp)
        a, b, c, d = Index(["ts_a", "ts_b", "ts_c", "ts_d"], s3)
        i, j, k = Index(["ts_i", "ts_j", "ts_k"], s2)
        p, q, r = Index(["ts_p", "ts_q", "ts_r"], s4)
        u, v, w = Index(["ts_u", "ts_v", "ts_w"], gl)
        ψ(x, P) = Tensor("ts_ψ", [x => P])                 #odd through its fermionic index
        χ(x, P) = Tensor("ts_χ", [x => P])
        ϵ(x, P, y, Q) = Metric([x => P, y => Q])
        V(x, P=lower) = Tensor("ts_V", [x => P])
        A(x, P=lower) = Tensor("ts_A", [x => P]); B(x, P=lower) = Tensor("ts_B", [x => P]); C(x, P=lower) = Tensor("ts_C", [x => P])
        vanishes(e) = isZeroTens(hard_simplify(e; dimensional=true))
        alt3(f, x, y, z) = f(x, y, z) - f(y, x, z) - f(x, z, y) - f(z, y, x) + f(y, z, x) + f(z, x, y)

        # two components: three copies vanish, an antisymmetric pair is ∝ ϵ
        @test vanishes(ψ(α, lower) * ψ(β, lower) * ψ(γ, lower))
        @test vanishes(ψ(α, lower) * ψ(β, lower) - 1//2 * ψ(γ, upper) * ψ(γ, lower) * ϵ(α, lower, β, lower))
        @test vanishes(ψ(α, lower) * χ(β, lower) - ψ(β, lower) * χ(α, lower) + χ(γ, lower) * ψ(γ, upper) * ϵ(α, lower, β, lower))
        @test !vanishes(ψ(α, lower) * χ(β, lower) - ψ(β, lower) * χ(α, lower))
        # what no identity reduces is kept as written
        @test hard_simplify(ψ(α, lower) * ψ(β, lower); dimensional=true) == hard_simplify(ψ(α, lower) * ψ(β, lower))

        # three antisymmetrised indices vanish in 2D, metric or not, but not in 4D
        @test vanishes(alt3((x, y, z) -> A(x) * B(y) * C(z), i, j, k))
        @test vanishes(alt3((x, y, z) -> A(x, upper) * B(y, upper) * C(z, upper), u, v, w))
        @test !vanishes(alt3((x, y, z) -> A(x) * B(y) * C(z), p, q, r))

        # ϵ_{[abc}V_{d]} = 0 in three dimensions
        ε(x, y, z) = EpsilonTensor([x => lower, y => lower, z => lower])
        @test vanishes(ε(a, b, c) * V(d) - ε(d, b, c) * V(a) - ε(a, d, c) * V(b) - ε(a, b, d) * V(c))
        @test hard_simplify(ε(a, b, c) * V(d); dimensional=true) == hard_simplify(ε(a, b, c) * V(d))

        # a term holding a matrix is left as it is
        @test !vanishes(Gamma(a => upper) * V(a, lower))

        # 2D: an antisymmetric F is ∝ the form, leaving a symmetric S against the odd ΨΨ; a T of no
        # symmetry stays
        e2 = IndexSet("ts_e2", 2, upper, EpsilonTensor)
        m, n, o = Index(["ts_m", "ts_n", "ts_o"], e2)
        Ψ(x, P) = Fermion("ts_Ψ", x => P)
        F2 = AntisymmetricTensor("ts_F", [n => upper, m => lower])
        Z = Ψ(m, upper) * SymmetricTensor("ts_S", [o => upper, n => lower]) * Ψ(o, lower) * F2
        @test vanishes(Z) && !isZeroTens(hard_simplify(Z))
        @test !vanishes(Ψ(m, upper) * Tensor("ts_T", o => upper, n => lower) * Ψ(o, lower) * F2)

        # six pairs in 4D: 258 identities of 120 terms, built as taken so the budgets stop it
        s, t, w4 = Index(["ts_s", "ts_t", "ts_w4"], s4)
        R4 = Tensor("ts_R", [p => lower, q => lower, r => lower, s => lower]) *
             Tensor("ts_U", [p => upper, q => upper, t => lower, w4 => lower]) *
             Tensor("ts_W", [r => upper, s => upper, t => upper, w4 => upper])
        @test hard_simplify(R4; dimensional=true) == hard_simplify(R4)
    end
end
# a symbolic dimension from @syms, and invariant_form over such a set without a metric
let sD = Symbolics.variable(:dim_D)
    sX(i) = Tensor("dim_X", [i])
    sY(i) = Tensor("dim_Y", [i])
    @syms dim_N
    sN = IndexSet("dim_syms", dim_N, upper, Metric, (1, dim_N - 1))
    @test isequal(sN.range, Symbolics.Num(dim_N)) && sN.signature[1] == 1 &&
          isequal(Symbolics.simplify(sN.signature[2] - sN.range + 1), 0)
    sM = IndexSet("dim_nm", sD, upper)
    sM.metric_type = nothing
    sI, = Index(["dim_I"], sM)
    @test isZeroTens(simplify(invariant_form(TensorExpression(sX(sI => upper) * sY(sI => lower))) - sX(sI => upper) * sY(sI => lower)))
end
