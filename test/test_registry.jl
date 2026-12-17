# the registry: a name's variants, what replaces what, what is never entered, what reads names
# through it, and invariant_form's shared selections
@testset "Registry of named objects" begin
    clear_global!()
    let S = IndexSet("rg_s", 4, lower, Metric), ro(nm; kw...) = Alakazam._registered_object(nm; kw...),
        first_factor(E) = first(terms(first(summands(TensorExpression(E)))[2])),
        lo = lower, up = upper
        μ, ν, ρ, σ = Index(["μ", "ν", "ρ", "σ"], S)
        x = Coordinate("rg_x", S)
        # one variant for each use: Riemann, Ricci and the scalar side by side
        R4 = RiemannTensor("R", [μ => lo, ν => lo, ρ => lo, σ => lo])
        R2 = SymmetricTensor("R", [μ => lo, ν => lo])
        Tensor("R")
        @test length(registered("R")) == 3
        @test !isempty(tableaux(R4)) && tableaux(ro("R"; nslots=4)) == tableaux(R4)
        @test isempty(tableaux(ro("R"; nslots=0)))
        # a changed property replaces the variant; two kinds on the same slots are both kept, and
        # the name read as neither
        Tensor("P", [μ => lo]); Tensor("P", [μ => lo], x)
        @test length(registered("P")) == 1 && function_of(ro("P"; nslots=1)) == [x]
        Tensor("Q", [μ => lo]); Fermion("Q", [μ => lo])
        @test length(registered("Q")) == 2
        @test_throws ArgumentError ro("Q"; nslots=1)
        @test ro("Q"; nslots=1, strict=false) === nothing && ro("Q"; kind=Fermion) isa Fermion
        # an object with labels is not entered: k_1 is not the symmetric k
        SymmetricTensor("J", [μ => lo, ν => lo]); Tensor("J", "1" => lo, μ => lo, ν => lo)
        @test length(registered("J")) == 1 && !isempty(tableaux(ro("J"; nslots=2)))
        Jr = parse_latex("J { }_{\\mu}{ }_{\\nu}")
        @test isempty(labels(Jr)) && !isempty(tableaux(Jr))
        Tensor("A", "q" => lo)
        @test isempty(registered("A"))

        # a pattern is never entered: a pattern string's names, a wildcard name
        E = Tensor("Z", [μ => up]) * Tensor("Z", [μ => lo])
        n = length(registered())
        @test replace_pattern(E, "Z^{?x}Z_{?x}", 1) == TensorExpression(1)
        @test replace_pattern(E, "?A^{?x}?A_{?x}", 1) == TensorExpression(1)
        Tensor("?B", [μ => lo])
        @test length(registered()) == n && isempty(registered("?A")) && isempty(registered("?B"))
        # a pattern string's literal index is the registered one, as in T"..."
        @test isZeroTens(replace_pattern(Tensor("K", [μ => lo]), "K_{μ}", 0))
        @test !isZeroTens(replace_pattern(Tensor("K", [ν => lo]), "K_{μ}", 0))
        # a replacement string's name is the registered object; one that fits two is a plain tensor
        H(a, b) = Tensor("H", [a => lo, b => lo])
        r = replace_pattern(H(μ, ν), "H_{?a?b}", "R_{?a?b}")
        @test name(first_factor(r)) == "R" && tableaux(first_factor(r)) == tableaux(R2)
        @test isZeroTens(simplify(r - replace_pattern(H(ν, μ), "H_{?a?b}", "R_{?a?b}")))
        @test typeof(first_factor(replace_pattern(Tensor("H", [μ => lo]), "H_{?a}", "Q_{?a}"))) === Tensor

        # markup read back gets its symmetry from the registry
        @test tableaux(LT"R_{\mu\nu\rho\sigma}") == tableaux(R4)
        @test parse_latex(to_latex(R4)) == R4 && tableaux(parse_latex(to_latex(R2))) == tableaux(R2)
        # reading enters nothing: the Riemann tensor keeps its symmetry
        @test tableaux(ro("R"; nslots=4)) == tableaux(R4)
        # a symmetry written is a new tensor; with no coordinates written, those declared
        @test tableaux(LT"R_{[\mu\nu]}") != tableaux(R2)
        @test function_of(LT"P_{\mu}") == [x] && isempty(function_of(LT"{rgP}_{\mu}"))

        # markup need not state a declared symmetry, with the coordinates or without, and no reading undoes it
        Fr = AntisymmetricTensor("rgF", [μ => lo, ν => lo], x)
        kept() = (o = ro("rgF"; nslots=2); tableaux(o) == tableaux(Fr) && function_of(o) == [x])
        for _ in 1:2
            @test isZeroTens(simplify(LT"{rgF}_{\mu\nu} + {rgF}_{\nu\mu}")) && kept()
            @test isZeroTens(simplify(LT"{rgF}_{\mu\nu}(x) + {rgF}_{\nu\mu}(x)")) && kept()
            @test isZeroTens(simplify(parse_latex("{rgF}^{\\mu\\nu} + {rgF}^{\\nu\\mu}"))) && kept()
        end
        @test LT"{rgF}_{\mu\nu}" == Fr && LT"{rgF}_{\mu\nu}(x)" == Fr
        # so a derivative of the field is not 0, and coordinates written win
        y = Coordinate("rgy", S)
        @test !isZeroTens(derive(LT"\partial_{\rho}\left({rgF}_{\mu\nu}\right)"))
        @test LT"\partial_{\rho}\left({rgF}_{\mu\nu}\right)" == LT"\partial_{\rho}\left({rgF}_{\mu\nu}(x)\right)"
        @test function_of(LT"{rgF}_{\mu\nu}(y)") == [y] && kept()
        LT"{rgF}_{(\mu\nu)}"
        @test kept()
        # nor the coordinates of a plain field, the type of a spinor or ghost, or that a field is complex
        Tensor("rgU", μ => lo, x); Fermion("rgc", x); Tensor("rgz", x, ℂ)
        LT"{rgU}_{\mu}"
        @test function_of(ro("rgU"; nslots=1)) == [x]
        @test LT"{rgc}" isa Fermion && (LT"{rgz}")' != LT"{rgz}"
        # with nothing declared, a symmetry or coordinates read later are taken
        LT"{rgN}_{\mu\nu}"; LT"{rgN}_{[\mu\nu]}"
        @test isZeroTens(simplify(LT"{rgN}_{\mu\nu} + {rgN}_{\nu\mu}"))
        LT"{rgM}_{\mu}"; LT"{rgM}_{\mu}(x)"
        @test function_of(ro("rgM"; nslots=1)) == [x]
    end

    # a session saved with its header gives its named objects back, once; indices named apart from
    # other tests', as reading binds them
    clear_global!()
    let T = IndexSet("rg_t", 4, lower, Metric), lo = lower, ro(nm; kw...) = Alakazam._registered_object(nm; kw...)
        i, j, k, l = Index(["rgi", "rgj", "rgk", "rgl"], T)
        R4 = RiemannTensor("R", [i => lo, j => lo, k => lo, l => lo])
        SymmetricTensor("R", [i => lo, j => lo]); Tensor("R")
        f = tempname()
        save(TensorExpression(Tensor("H", [i => lo, j => lo])), f, true)
        clear_global!()
        @test isempty(registered("R"))
        @load f
        @test length(registered("R")) == 3 && tableaux(ro("R"; nslots=4)) == tableaux(R4)
        @load f
        @test length(registered("R")) == 3
        rm(f * ".json")
    end
    # without a metric other levels are another object: S^{MN} is read back beside S_{MN}
    clear_global!()
    let C = IndexSet("rg_lv", 3, upper, nothing)
        m, n = Index(["rglvm", "rglvn"], C)
        f = tempname()
        save(TensorExpression(Tensor("rglvS", [m => upper, n => upper])), f, true)
        clear_global!()
        C = IndexSet("rg_lv", 3, upper, nothing)
        m, n = Index(["rglvm", "rglvn"], C)
        Tensor("rglvS", [m => lower, n => lower])
        @load f
        @test length(registered("rglvS")) == 2
        rm(f * ".json")
    end

    # invariant_form's selection depends on numbers alone: the conjugate spinors take it from the
    # mirror cache
    clear_global!()
    let A = IndexSet("rgm_a", 2, lower, fermionic, EpsilonTensor), B = IndexSet("rgm_b", 2, lower, fermionic, EpsilonTensor),
        forms = Alakazam._INVARIANT_FORMS, mirrors = Alakazam._INVARIANT_MIRRORS
        function E(S, t)
            i, j, k = Index(["rgm$(t)1", "rgm$(t)2", "rgm$(t)3"], S)
            return Tensor("X", [i => lower, j => lower]) * Tensor("Y", [i => upper, k => lower]) *
                   Tensor("Y", [j => upper, k => upper])
        end
        invariant_form(E(A, "a"))
        nf, nm = length(forms), length(mirrors)
        IB = invariant_form(E(B, "b"))
        @test length(forms) > nf && length(mirrors) == nm
        empty!(forms); empty!(mirrors)
        @test invariant_form(E(B, "b")) == IB
    end
    # without a metric levels are part of the variant; at others a name keeps its symmetry unless it
    # ties upper to lower: H_M^N is plain (no false zero H_M^N - H^N_M)
    let C = IndexSet("rgl_c", 3, upper, nothing), G = IndexSet("rgl_g", 3, upper),
        sz(E) = (E = simplify(E); isZeroTens(E) ? 0 : length(summands(TensorExpression(E))))
        M, N, K, L = Index(["M", "N", "K", "L"], C)
        P, Q = Index(["P", "Q"], G)
        LT"{rglH}_{(MN)}"
        @test sz(LT"{rglH}_{M}^{N} - {rglH}^{N}_{M}") == 2
        @test sz(LT"{rglH}^{MN} - {rglH}^{NM}") == 0
        @test sz(LT"{rglH}_{MN} - {rglH}_{NM}") == 0
        @test sz(LT"{rglH}_{M}^{K} {rglH}_{K}^{N} - {rglH}^{N}_{K} {rglH}^{K}_{M}") == 2
        # E^{[MN]}_K lends its antisymmetry to E_{MN}^K, not to E^M_N^K
        LT"{rglE}^{[MN]}_{K}"
        @test sz(LT"{rglE}_{MN}^{K} + {rglE}_{NM}^{K}") == 0
        @test isempty(tableaux(LT"{rglE}^{M}_{N}^{K}"))
        # F_{AB}^C plain beside F^{[AB]}_C antisymmetric, each at its own levels; at others neither
        LT"{rglF}_{MN}^{K}"; LT"{rglF}^{[MN]}_{K}"
        @test sz(LT"{rglF}_{MN}^{K} + {rglF}_{NM}^{K}") == 2
        @test sz(LT"{rglF}^{MN}_{K} + {rglF}^{NM}_{K}") == 0
        @test isempty(tableaux(LT"{rglF}^{MNK}"))
        # a pattern factor takes the symmetry of its own levels' variant
        @test sz(replace_pattern(LT"{rglH}_{K}^{L}", LT"{rglH}^{??L}_{??K}", LT"{rglZ}")) == 1
        @test sz(replace_pattern(LT"{rglH}_{K}^{L}", LT"{rglH}^{??L}_{??K}", LT"{rglZ}") -
                 LT"{rglH}_{K}^{L}") == 0
        # but ϵ, δ and a metric are one symbol at either level
        EpsilonTensor([i => lower for i in (M, N, K)])
        @test LT"\epsilon^{MNK}" isa EpsilonTensor
        @test sz(LT"\epsilon_{MNK} \epsilon^{MNL} - 2 \delta^{L}_{K}") == 0
        @test sz(LT"\epsilon_{MNK} \epsilon^{MNK}" - 6) == 0
        # with a metric one object at every level, as before
        LT"{rglS}_{(PQ)}"
        @test sz(LT"{rglS}_{P}^{Q} - {rglS}^{Q}_{P}") == 0
    end
end
