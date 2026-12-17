@testset "LT strings: reading TeX back into tensors" begin

    clear_global!()
    st  = IndexSet("spacetime", 4, (0, 4), lower)
    sp  = IndexSet("spinor", 2, lower, EpsilonTensor, fermionic)
    spb = IndexSet("spinorbar", 2, lower, EpsilonTensor, fermionic)
    sp.conjugate = spb
    spb.conjugate = sp
    # c and d bound here too, not read from another test file's set
    a, b, c, d, m, n = Index(["a", "b", "c", "d", "μ", "ν"], st)
    al    = Index("α", sp)
    aldot = Index(string(Alakazam.COMBINING_DOT) * "α", spb)
    albar = Index(string(Alakazam.COMBINING_MACRON) * "α", spb)
    x = Coordinate("x", [st])

    @testset "the printed form round-trips" begin
        # parse_latex resolves against the registry rather than a caller's scope, which is what
        # makes this possible at all: nothing here has to be in scope under the same variable name.
        for t in [Tensor("A", m => lower),
                  Tensor("A", m => upper, n => lower),
                  Tensor("ψ", al => lower),
                  Tensor("ψ", aldot => upper),
                  Tensor("ψ", albar => lower),
                  Tensor("k", "1" => lower, m => upper),
                  Tensor("F", m => lower, n => lower),
                  Tensor("A", a => lower, b => upper),
                  Tensor("A", m => lower) * Tensor("B", m => upper)]
            @test parse_latex(to_latex(t)) == t
        end

        # the decoration on a NAME round-trips too, not only on an index
        psibar = Tensor(string(Alakazam.COMBINING_MACRON) * "ψ", aldot => lower)
        @test parse_latex(to_latex(psibar)) == psibar

        # and a whole expression, coefficient included
        E = TensorExpression(Tensor("A", m => lower)) + TensorExpression(Tensor("B", m => lower))
        @test parse_latex(to_latex(E)) == E
        H = 1 // 2 * TensorExpression(Tensor("A", m => lower))
        @test parse_latex(to_latex(H)) == H
    end

    @testset "what a person would actually type" begin
        # one script carrying several indices, which the printed form never produces
        @test LT"F_{\mu\nu}" == Tensor("F", m => lower, n => lower)
        @test LT"F_{ab}" == Tensor("F", a => lower, b => lower)
        # an unbraced script
        @test LT"A^\mu" == Tensor("A", m => upper)
        @test LT"A^{\mu}_{\nu}" == Tensor("A", m => upper, n => lower)
        # juxtaposition is a product, and the repeated index contracts
        @test LT"A^\mu B_\mu" == Tensor("A", m => upper) * Tensor("B", m => lower)
        @test length(Alakazam.free_indices_ordered(LT"A_\mu B^\mu")) == 0
    end

    @testset "accents, braced or not, name one index" begin
        @test LT"\psi_{\dot\alpha}" == Tensor("ψ", aldot => lower)
        @test LT"\psi_{\dot{\alpha}}" == Tensor("ψ", aldot => lower)
        @test LT"\psi_{\bar\alpha}" == Tensor("ψ", albar => lower)
        # \overline and \bar are the same mark; the accent may sit on the name as well
        psibar = Tensor(string(Alakazam.COMBINING_MACRON) * "ψ", aldot => lower)
        @test LT"\bar\psi_{\dot\alpha}" == psibar
        @test LT"\overline{\psi}_{\dot\alpha}" == psibar
    end

    @testset "labels, wildcards and coordinates" begin
        @test LT"k_1^\mu" == Tensor("k", "1" => lower, m => upper)
        @test LT"A_{?x}" == T"A_?x"
        @test LT"A_\mu(x)" == Tensor("A", m => lower, x)
        # to_latex writes the coordinates, so they are read back
        xθ = Coordinate("θ", [sp])
        Ψx = Tensor("Ψ", m => lower, x, xθ)
        @test endswith(strip(to_latex(Ψx)), "(x,\\theta)")
        @test LT"\Psi_\mu(x,\theta)" == Ψx && parse_latex(to_latex(Ψx)) == Ψx
        @test function_of(parse_latex(to_latex(Tensor("Φ", x) * Ψx))) == function_of(Tensor("Φ", x) * Ψx)
        @test !endswith(strip(to_latex(Tensor("A", m => lower))), ")")      # no coordinates, none written
        # a name that is neither in scope nor registered is a label, the rule T"..." follows
        @test labels(LT"A_q") == labels(T"A_q")
    end

    @testset "decoration that carries no meaning is dropped" begin
        @test LT"A^\mu \, B_\mu" == Tensor("A", m => upper) * Tensor("B", m => lower)
        @test LT"\left( A^\mu \right)" == Tensor("A", m => upper)
        @test LT"$A^\mu$" == Tensor("A", m => upper)
        @test LT"A^{\mu} \quad B_{\mu}" == Tensor("A", m => upper) * Tensor("B", m => lower)
    end

    @testset "sums and coefficients" begin
        A = TensorExpression(Tensor("A", m => lower))
        B = TensorExpression(Tensor("B", m => lower))
        @test LT"A_\mu + B_\mu" == A + B
        @test LT"A_\mu - B_\mu" == A - B
        @test LT"\frac{1}{2} A_\mu" == 1 // 2 * A
        @test LT"2 A_\mu" == 2 * A
    end

    @testset "the symbol table really is the inverse of the printer" begin
        # It is built by reading Latexify's own table backwards rather than being maintained here,
        # so the property to assert is that uni_to_TeX and the reader undo one another, over the
        # whole range rather than for a handful of letters.
        @test length(Alakazam._TEX_TO_UNI) > 500

        chars = ['α', 'β', 'γ', 'δ', 'ϵ', 'ζ', 'η', 'θ', 'ι', 'κ', 'λ', 'μ', 'ν', 'ξ',
                 'π', 'ρ', 'σ', 'τ', 'υ', 'ϕ', 'χ', 'ψ', 'ω',
                 'Γ', 'Δ', 'Θ', 'Λ', 'Ξ', 'Π', 'Σ', 'Υ', 'Φ', 'Ψ',
                 '∂', '∇', 'ℓ', '∞', 'a', 'Z']
        for ch in chars
            @test Alakazam._tex_name(Alakazam.uni_to_TeX(string(ch))) == string(ch)
        end

        # the same through whole tensors, decorated and not. These go in a set of their own: a name
        # is unique only within a set, and several of the letters above are already indices of the
        # spinor sets declared at the top of this file.
        wide = IndexSet("widecharset", 4, (0, 4), lower)
        for ch in chars
            for mark in ("", string(Alakazam.COMBINING_DOT), string(Alakazam.COMBINING_MACRON))
                nm = mark * string(ch)
                # skip anything already claimed elsewhere, which the markup cannot disambiguate
                Alakazam._find_registered_index(nm) === nothing || continue
                #a name of its own: a global `t` exists, and assigning to it from inside
                #this loop is a soft-scope ambiguity Julia warns about on every build
                tens = Tensor("A", Index(nm, wide) => lower)
                @test parse_latex(to_latex(tens)) == tens
            end
        end
        # else its names would be in two sets in a later testset
        delete!(Alakazam.SET_REGISTRY, "widecharset")
    end

    @testset "a name living in two sets cannot be resolved from the markup" begin
        # to_latex records the name and not the set it belongs to, so this is a real limit rather
        # than an oversight. a name in two sets throws an ArgumentError
        other = IndexSet("aaa_first_by_name", 4, (0, 4), lower)
        shared = Index("μ", other)
        @test_throws ArgumentError Alakazam._find_registered_index("μ")
        @test_throws ArgumentError parse_latex("A_{\\mu}")
        # bound in scope as μ, LT uses the binding: no ambiguity
        let μ = m
            @test LT"A_\mu" == Tensor("A", m => lower)
        end
        # drop just this set again; clearing the whole registry would strand the later testsets,
        # which resolve μ and ν through it rather than through a binding
        delete!(Alakazam.SET_REGISTRY, "aaa_first_by_name")
        @test Alakazam._find_registered_index("μ") === m
    end

    @testset "symmetric and antisymmetric notation" begin
        # the brackets of the literature build the same tableaux as the tensor-string syntax
        @test tableaux(LT"A_{[ab]}") == tableaux(T"A_[ab]")
        @test tableaux(LT"A_{(ab)}") == tableaux(T"A_(ab)")
        # braces are optional, so the tensor-string spelling is accepted as well
        @test tableaux(LT"A_[ab]") == tableaux(T"A_[ab]")
        @test tableaux(LT"A_(ab)") == tableaux(T"A_(ab)")
        @test tableaux(LT"F_{[\mu\nu]}") == tableaux(T"F_[ab]")

        # and they are real symmetries, not decoration
        @test isZeroTens(simplify(LT"A_{[ab]}" + LT"A_{[ba]}"))
        @test isZeroTens(simplify(LT"A_{(ab)}" - LT"A_{(ba)}"))
        @test !isZeroTens(simplify(LT"A_{ab}" + LT"A_{ba}"))

        # bars hold slots out of the group, as in R_{a[bc|d|e]}
        @test tableaux(LT"A_{[a|b|c]}") == tableaux(T"A_[a|b|c]")
        @test tableaux(LT"A_{(a|b|c)}") == tableaux(T"A_(a|b|c)")
        @test isZeroTens(simplify(LT"A_{[a|b|c]}" + LT"A_{[c|b|a]}"))

        # a group may cover part of the slots, or there may be several
        @test tableaux(LT"R_{a[bc]}") == tableaux(T"R_a[bc]")
        @test tableaux(LT"R_{[ab][cd]}") == tableaux(T"R_[ab][cd]")
        # slots are numbered across the whole tensor, not within one script
        @test tableaux(LT"A^{[ab]}") == tableaux(T"A^[ab]")
        @test tableaux(LT"A^{a}_{[bc]}") == tableaux(T"A^a_[bc]")

        # malformed grouping is reported rather than guessed at
        @test_throws ErrorException parse_latex("A_{[ab}")
        @test_throws ErrorException parse_latex("A_{ab]}")
        @test_throws ErrorException parse_latex("A_{[ab)}")
        # antisymmetrisation across two factors is not a symmetry of either, and says so
        @test_throws ErrorException parse_latex("\\partial_{[a}A_{b]}")

        # NOTE: to_latex does not write the brackets, so symmetry is the one thing the round trip
        # cannot recover. This pins that, so it is noticed if to_latex ever starts emitting them.
        F = AntisymmetricTensor("F", a => lower, b => lower)
        @test to_latex(F) == to_latex(Tensor("F", a => lower, b => lower))
        @test tableaux(parse_latex(to_latex(F))) != tableaux(F)
    end

    @testset "a symbolic coefficient is indistinguishable from an indexless tensor" begin
        # to_latex prints c * A and Tensor("c") * A the same way up to a space, so the printed form
        # simply does not carry the difference. LT resolves every named factor as a tensor, which
        # is a choice rather than a recovery, and this pins it.
        @syms c
        A = Tensor("A", m => lower)
        @test parse_latex(to_latex(c * TensorExpression(A))) == Tensor("c") * A
        # the two only ever differed by whitespace
        @test replace(to_latex(c * TensorExpression(A)), " " => "") ==
              replace(to_latex(Tensor("c") * A), " " => "")
        # comparing a symbolically weighted expression against a term answers false, not raises
        @test (c * TensorExpression(A) == TensorTerm(A)) == false
    end

    @testset "run-time strings" begin
        # the same reader, without a caller's scope to consult
        @test parse_latex("F_{\\mu\\nu}") == Tensor("F", m => lower, n => lower)
        @test_throws ErrorException parse_latex("A_\\mu(nosuchcoord)")
        # a + with no factor after it contributes no term, and is dropped rather than complained of
        @test parse_latex("A_\\mu +") == Tensor("A", m => lower)
        # but something that cannot begin a name is reported rather than skipped
        @test_throws ErrorException parse_latex("A_\\mu ]")
    end

    @testset "writing: coefficients, special objects, operators" begin
        T = Tensor("T")
        tex(x) = strip(to_latex(x))
        @syms q         # one letter: latexify sets a longer symbol name in \mathtt

        # A coefficient is written from its value. The display string attaches factors by
        # juxtaposition, `2//3i`, and read back as Julia that binds as 2//(3i).
        @test tex(2//3 * im * T) == "\\frac{2i}{3} T"
        @test tex(-2//3 * im * T) == "-\\frac{2i}{3} T"
        @test tex(2//3 * T) == "\\frac{2}{3} T"
        @test tex(im * T) == "i T"
        # the same flaw for a symbol, which would have come out as 1/(2m)
        @test tex(1//2 * q * T) == "\\frac{q}{2} T"
        @test tex((1//2 + 2//3 * im) * T) == "\\left(\\frac{1}{2} + \\frac{2i}{3}\\right) T"
        # and the display string itself is left as it was
        @test string(2//3 * im * T) == "2//3iT"

        # γ5 carries its 5 as a label, so only the letter is its name
        @test tex(Gamma5()) == "\\gamma { }^{5}"
        # a word, not the product T·r
        @test startswith(tex(Trace(Gamma(m => lower) * Gamma(n => lower))), "\\mathrm{Tr}")

        # An operator keeps the order of its raised and lowered slots, as a tensor does. They used
        # to be collected into one group each, and these two different operators printed the same.
        d1 = Derivative("D", Tensor("B", x), [x], [m => upper, n => lower])
        d2 = Derivative("D", Tensor("B", x), [x], [n => lower, m => upper])
        @test startswith(tex(d1), "D{ }^{\\mu}{ }_{\\nu}")
        @test startswith(tex(d2), "D{ }_{\\nu}{ }^{\\mu}")
        @test tex(d1) != tex(d2)

        # a unit inside a symbolic sum is a term, not a dropped coefficient: 1+q printed as ( + q)
        @test string((1 + q) * T) == "(1 + q)T"
        @test string((q - 1) * T) == "(-1 + q)T"
        @test tex((1 + q) * T) == "\\left(1 + q\\right) T"
        @test isequal(coefficients(3 * Tensor("A", m => lower) + (1 + q) * Tensor("B", m => lower)), [3, 1 + q])
        @test coefficients(Tensor("A", m => lower) * Tensor("B", m => upper)) == [1]
    end

    @testset "coefficients, console and TeX, case by case" begin
        @variables q r      # Num, which is itself a Number, unlike the bare symbols of @syms
        @syms s
        E = TensorExpression(Tensor("T"))
        #coefficient => (console, TeX) on one tensor; `nothing` where the console form is not pinned
        cases = Pair{Any,Tuple{Union{String,Nothing},String}}[
            # real numbers
            -1 => ("-", "- "), 4//2 => ("2", "2 "), -3//4 => ("-3//4", "-\\frac{3}{4} "),
            -2.5 => ("-2.5", "-2.5 "),
            # complex numbers: i throughout, a negative real part's sign outside its fraction
            1 + im => ("(1 + i)", "\\left(1 + i\\right) "), -2 - 3im => ("(-2 - 3i)", "\\left(-2 - 3i\\right) "),
            -im // 3 => ("-1//3i", "-\\frac{i}{3} "), 1.5 + 2.5im => ("(1.5 + 2.5i)", "\\left(1.5 + 2.5i\\right) "),
            -1//2 - im => ("(-1//2 - i)", "\\left(-\\frac{1}{2} - i\\right) "),
            1//2 - 2//3 * im => ("(1//2 - 2//3i)", "\\left(\\frac{1}{2} - \\frac{2i}{3}\\right) "),
            # a number times a symbol
            -(2//3) * q => ("-2//3q", "-\\frac{2q}{3} "), q^2 => (nothing, "q^{2} "),
            # symbolic complex parts, which Symbolics holds as complex(re, im)
            im * q => ("iq", "i q "), -im * q / 2 => ("-1//2iq", "-\\frac{i q}{2} "),
            (1 + im) * q => ("(q + iq)", "\\left(q + i q\\right) "), q - im => ("(q - i)", "\\left(q - i\\right) "),
            -1//2 + im * q => ("(-1//2 + iq)", "\\left(-\\frac{1}{2} + i q\\right) "),
            2q - 3im * r => ("(2q - 3ir)", "\\left(2q - 3i r\\right) "),
            im * (1 + q) => ("i(1 + q)", "i \\left(1 + q\\right) "),
            im * (q + r) / 2 => ("1//2i(q + r)", "\\frac{i \\left(q + r\\right)}{2} "),
            # a number times a sum is bracketed, but a sum alone over a denominator needs none
            2 * (q + r) => ("2(q + r)", "2\\left(q + r\\right) "), (1//2) * (q + r) => ("1//2(q + r)", "\\frac{q + r}{2} "),
            -(q + r) / 3 => ("-1//3(q + r)", "-\\frac{q + r}{3} "),
            # quotients: bracketed whole on the console, or `1 / qT` reads as 1/(qT); the sign in front
            1 / q => ("(1 / q)", "\\frac{1}{q} "), -q / r => ("-(q / r)", "-\\frac{q}{r} "),
            1 / (2q) => ("(1 / (2q))", "\\frac{1}{2q} "), (1 + q) / r => ("((1 + q) / r)", "\\frac{1 + q}{r} "),
            q / (1 + q) => ("(q / (1 + q))", "\\frac{q}{1 + q} "),
            # sums, a unit or a fraction among their terms
            -1 - q => ("(-1 - q)", "\\left(-1 - q\\right) "), q - 1//2 => ("(-1//2 + q)", "\\left(-\\frac{1}{2} + q\\right) "),
            # bare symbols of @syms take the same paths
            im * s => ("is", "i s "), (1 + im) * s => ("(1 + i)s", "\\left(1 + i\\right) s "), s - 1 => ("(-1 + s)", "\\left(-1 + s\\right) "),
        ]
        for (c, (con, tex)) in cases
            con === nothing || @test string(c * E) == con * "T"
            @test strip(to_latex(c * E)) == tex * "T"
        end

        # a later summand's sign becomes the operator before it
        A, B = TensorExpression(Tensor("A", m => lower)), TensorExpression(Tensor("B", m => lower))
        nospace(x) = replace(to_latex(x), " " => "")
        @test string(A - (q / r) * B) == "A_{μ}-(q / r)B_{μ}"
        @test nospace(A - (q / r) * B) == "A{}_{\\mu}-\\frac{q}{r}B{}_{\\mu}"
        @test string(A - im * q * B) == "A_{μ}-iqB_{μ}"
        @test nospace(A - im * q * B) == "A{}_{\\mu}-iqB{}_{\\mu}"
        @test string(A + (1 - im) * B) == "A_{μ}+(1 - i)B_{μ}"
        @test string(A - (1 + q) * B) == "A_{μ}+(-1 - q)B_{μ}"

        # an expression with no tensor in it writes even a unit coefficient
        one_ = TensorExpression(1)
        @test string(-1 * one_) == "-1" && strip(to_latex(-1 * one_)) == "-1"
        @test string((1//2) * one_) == "1//2" && strip(to_latex((1//2) * one_)) == "\\frac{1}{2}"
        @test string(im * q * one_) == "iq" && strip(to_latex(im * q * one_)) == "i q"
    end

    @testset "every decoration, next to another" begin
        # stored mark-first; printed with each mark behind its own letter, and as its TeX accent
        hs = IndexSet("latex_hatset", 4, (0, 4))
        ahat, btilde = Index(string(Alakazam.COMBINING_HAT) * "a", hs), Index(string(Alakazam.COMBINING_TILDE) * "b", hs)
        abar = Index(string(Alakazam.COMBINING_MACRON) * "a", spb)
        T2 = Tensor("T", abar => upper, ahat => upper, btilde => lower)
        @test string(T2) == "T^{āâ∘}_{∘∘b̃}"
        @test strip(to_latex(T2)) == "T { }^{\\overline{a}}{ }^{\\hat{a}}{ }_{\\tilde{b}}"
        @test parse_latex(to_latex(T2)) == T2
        # stacked marks nest, the first-written outermost
        @test strip(to_latex(Tensor(string(Alakazam.COMBINING_HAT, Alakazam.COMBINING_MACRON, "A")))) == "\\hat{\\overline{A}}"
    end

    @testset "an index name in more than one set is an error" begin
        let s1 = IndexSet("lt_amb_one", 4, lower), s2 = IndexSet("lt_amb_two", 4, lower)
            Index("α", s1)
            Index("α", s2)
            @test_throws ArgumentError parse_latex("A_{\\alpha}")
            α = Index("α", s2)                      # bound in scope, so LT uses this one
            @test indices(LT"A_{\alpha}")[1][1].index_set === s2
        end
    end


    @testset "the printed form round-trips: operators, names of several characters, coefficients" begin
        let S = IndexSet("rt_S", 4, upper), G = IndexSet("rt_G", (0, 5), lower), Y = Coordinate("rt_Y", [S])
            S.metric_type = nothing
            mi, ni = Index(["m", "n"], S)
            ϑ, β1 = Index(["ϑ", "β1"], G)
            back(E) = parse_latex(to_latex(E))
            same(E) = isZeroTens(simplify(TensorExpression(back(E)) - TensorExpression(E)))
            φ, χ = Tensor("φ", Y), Tensor("χ", Y)
            # a derivative is the operator registered under ∂, along Y, on what its bracket holds
            E1 = PD("∂", φ, [Y], [mi => lower])
            @test same(E1) && back(E1) isa Alakazam.OperatorSuperType
            @test same(PD("∂", PD("∂", φ * χ, [Y], [ni => lower]), [Y], [mi => lower]))
            @test same(2 * E1 - 1 // 3 * PD("∂", χ, [Y], [mi => lower]) * φ)
            # an operator's slots in their order; an operator of several characters
            @test same(Derivative("D", Tensor("B", Y), [Y], [mi => upper, ni => lower]))
            @test same(Derivative("nab", Tensor("B", Y), [Y], [ni => lower]))
            # the trace, set as the word \mathrm{Tr}
            @test same(Trace(Gamma(m => lower) * Gamma(n => lower)))
            # indices and a tensor of several characters, plain and decorated
            E2 = Tensor("f", [β1 => upper, ϑ => upper])
            @test back(E2) == E2
            bd1 = Index(string(Alakazam.COMBINING_DOT) * "β1", G)
            @test back(Tensor("vW", [bd1 => lower, ϑ => upper])) == Tensor("vW", [bd1 => lower, ϑ => upper])
            # a letter in a font, as latexify writes 𝒲, \mathscr{W}
            @test back(Tensor("𝒲", [β1 => lower])) == Tensor("𝒲", [β1 => lower])
            # coefficients: a decimal, and imaginary ones as to_latex writes them
            for c in (-2.5, im, -im // 3, 1 + im, -2 - 3im, 1.5 + 2.5im, -1 // 2 - im, 1 // 2 - 2 // 3 * im)
                @test same(c * TensorExpression(E2))
            end
        end
    end

    # brackets with no power group a factor, 2(A+B) is 2A + 2B
    let A = Tensor("A"), B = Tensor("B"), C = Tensor("C")      # constants: B was a field above
        @test parse_latex("2\\left(A+B\\right)") == 2 * A + 2 * B
        @test parse_latex("\\left(A+B\\right)C") == A * C + B * C
    end
    # wildcard names ?A and ??A keep their marks
    @test occursin("??A", to_latex(Base.exp(Tensor("??A")) * Tensor("?B")))
    @test occursin("?B", to_latex(Base.exp(Tensor("??A")) * Tensor("?B")))
end

@testset "LT: δ by its levels, a wildcard of one set, an operator on any set" begin
    # a set without a metric, and a Euclidean one whose metric is named δ
    C = IndexSet("ltw_curved", 3, upper, nothing)
    E = IndexSet("ltw_gauge", 3, (0, 3), lower)
    ϐ, ӂ = Index(["ϐ", "ӂ"], C)
    ɣ, ɤ = Index(["ɣ", "ɤ"], E)

    @testset "δ one up and one down of one set is the Kronecker delta, at one level the set's metric" begin
        @test LT"\delta^{ϐ}_{ӂ}" isa KroneckerDelta                   #with no δ made on the set before
        @test eliminate_kronecker(TensorExpression(LT"\delta^{ϐ}_{ӂ} A^{ӂ}")) == TensorExpression(Tensor("A", ϐ => upper))
        @test !(LT"\delta_{ϐӂ}" isa Metric)                            #a set without a metric: a plain tensor
        @test LT"\delta_{ɣɤ}" isa Metric                               #the set's metric, with no metric made before
        @test name(LT"\delta^{ɣɤ}") == "δ"
        @test LT"\delta^{ɣ}_{ɤ}" isa KroneckerDelta                   #not the metric at mixed levels
        @test LT"\delta_{ɣɤ}" isa Metric                               #both made: still one of each
        @test LT"\delta^{ɣ}_{ɤ}" isa KroneckerDelta
        @test parse_latex("\\delta^{ɣ}_{ɤ}") isa KroneckerDelta
        @test !(LT"\delta^{ϐ}_{ɤ}" isa KroneckerDelta)                #two sets: a plain tensor
        @test !(LT"\eta_{ɣɤ}" isa Metric)                              #a name the set's metric does not have
        # η over a Lorentzian set, which a Euclidean δ is not
        L = IndexSet("ltw_lorentz", 4, upper, Metric)
        ʉ, ɵ = Index(["ʉ", "ɵ"], L)
        @test LT"\eta_{ʉɵ}" isa Metric && !(LT"\delta_{ʉɵ}" isa Metric)
        @test contract_metrics(TensorExpression(LT"\eta_{ʉɵ} B^{ɵ}"), Metric) == TensorExpression(Tensor("B", ʉ => lower))
        # a plain δ read first does not stand for the Kronecker delta after it
        K = IndexSet("ltw_order", 3, upper, nothing)
        ɯ, ɰ = Index(["ɯ", "ɰ"], K)
        @test !(LT"\delta_{ɯɰ}" isa Metric)
        @test LT"\delta^{ɯ}_{ɰ}" isa KroneckerDelta && parse_latex("\\delta^{ɯ}_{ɰ}") isa KroneckerDelta
    end

    @testset "??a: any index of the set of a" begin
        P = LT"E_{??ϐ}^{??ɣ}"
        @test isZeroTens(replace_pattern(TensorExpression(LT"E_{ӂ}^{ɤ}"), P, 0))
        @test !isZeroTens(replace_pattern(TensorExpression(LT"E_{ɤ}^{ӂ}"), P, 0))       #sets the other way round
        @test isZeroTens(replace_pattern(TensorExpression(LT"E_{ɤ}^{ӂ}"), LT"E_{?ϐ}^{?ɣ}", 0))   #?a: any set
        @test replace_pattern(TensorExpression(LT"E_{ӂ}^{ɤ}"), P, LT"F_{??ϐ}^{??ɣ}") ==
              TensorExpression(Tensor("F", ӂ => lower, ɤ => upper))
        @test_throws ArgumentError parse_latex("E_{??ʒ}")                              #no index ʒ
        # printed as written, so that it reads back
        @test occursin("??ϐ", string(P)) && occursin("??", to_latex(P))
        @test parse_latex(to_latex(P)) == P
    end

    @testset "an operator made on each set is one operator, so a wildcard of any set takes it" begin
        Xc = Coordinate("ʃ", [C, E])
        PartialDerivative("Ɖ", Xc, ϐ => lower)
        PartialDerivative("Ɖ", Xc, ɣ => lower)
        W = LT"Ɖ_{?k}\left(??A\right)"
        @test W isa PartialDerivative
        @test isZeroTens(replace_pattern(TensorExpression(LT"Ɖ_{ӂ}\left(A^{ϐ}(ʃ)\right)"), W, 0))
        @test isZeroTens(replace_pattern(TensorExpression(LT"Ɖ_{ɤ}\left(A^{ϐ}(ʃ)\right)"), W, 0))
        # one along another coordinate: the name alone does not say which
        PartialDerivative("Ɖ", Coordinate("ʒ", [C]), ϐ => lower)
        @test !(LT"Ɖ_{?k}\left(??A\right)" isa PartialDerivative)
    end

    @testset "\\epsilon on as many indices of one set, at one level, as it has dimensions is that set's ϵ" begin
        E3 = IndexSet("ltw_e3", 3, upper, Metric, (0, 3))
        ʣ, ʤ, ʥ, ʦ = Index(["ʣ", "ʤ", "ʥ", "ʦ"], E3)
        @test LT"\epsilon_{ʣʤʥ}" isa EpsilonTensor                     #with no ϵ made on the set before
        @test LT"\epsilon^{ʣʤʥ}" isa EpsilonTensor
        @test parse_latex("\\epsilon_{ʣʤʥ}") isa EpsilonTensor
        @test isZeroTens(simplify(LT"\epsilon_{ʣʤʥ} \epsilon^{ʣʤʦ}" - 2 * LT"\delta_{ʥ}^{ʦ}"))
        @test !(LT"\epsilon_{ʣʤ}" isa EpsilonTensor)                   #fewer slots than dimensions: a tensor
        @test !(LT"\epsilon_{ʣʤ}^{ʥ}" isa EpsilonTensor)               #two levels: a tensor
        @test LT"\epsilon_{??ʣ ??ʤ ??ʥ}" isa EpsilonTensor
        @test isZeroTens(replace_pattern(TensorExpression(LT"\epsilon_{ʣʤʥ} V^{ʥ}"), LT"\epsilon_{??ʣ ??ʤ ??ʥ} V^{??ʥ}", 0))
        # a set whose metric is ϵ: the metric, as made
        S2 = IndexSet("ltw_s2", 2, lower, fermionic, EpsilonTensor)
        ʧ, ʨ = Index(["ʧ", "ʨ"], S2)
        @test LT"\epsilon_{ʧʨ}" isa EpsilonTensor && LT"\epsilon^{ʧʨ}" isa EpsilonTensor
        @test isZeroTens(simplify(LT"\epsilon_{ʧʨ}" - EpsilonTensor([ʧ => lower, ʨ => lower])))
        # a set without a metric, and one of symbolic dimension (no ϵ of a known rank)
        N2 = IndexSet("ltw_n2", 2, upper, nothing)
        ʩ, ʬ = Index(["ʩ", "ʬ"], N2)
        @test LT"\epsilon_{ʩʬ}" isa EpsilonTensor
        SD = IndexSet("ltw_sd", Alakazam.Symbolics.variable(:ltw_D), upper, Metric)
        ʭ, ʯ = Index(["ʭ", "ʯ"], SD)
        @test !(LT"\epsilon_{ʭʯ}" isa EpsilonTensor)
    end

    @testset "\\partial is a derivative: the nth over several indices, along the coordinate of what it acts on" begin
        M = IndexSet("ltw_m", 4, upper, Metric)
        ʪ, ʫ, ʮ = Index(["ʪ", "ʫ", "ʮ"], M)
        Xm = Coordinate("ӿ", M)
        Coordinate("ӽ", M)
        # with no ∂ made on the set, refused where no one coordinate holds it
        @test_throws ArgumentError parse_latex("\\partial_{ʪ}\\left(U(ӿ, ӽ)\\right)")
        @test_throws ArgumentError parse_latex("\\partial_{ʪ}\\left(K\\right)")
        @test LT"\partial_{ʪ}\left(A_{ʫ}(ӿ)\right)" isa PartialDerivative       #∂ along ӿ, the coordinate of A
        @test LT"\partial^{ʪ}_{ʫʮ}\left(B(ӿ)\right)" isa PartialDerivative
        @test isZeroTens(simplify(LT"\partial_{ʪʫ}\left(B(ӿ)\right)" - LT"\partial_{ʪ}\left(\partial_{ʫ}\left(B(ӿ)\right)\right)"))
        @test isZeroTens(simplify(LT"\partial_{ʪʫ}\left(B(ӿ)\right)" - LT"\partial_{ʫʪ}\left(B(ӿ)\right)"))
        @test isZeroTens(simplify(apply_derivative(LT"\partial_{ʪ}\left(A_{ʫ}(ӿ) B(ӿ)\right)") -
                                  LT"\partial_{ʪ}\left(A_{ʫ}(ӿ)\right) B(ӿ) + A_{ʫ}(ӿ) \partial_{ʪ}\left(B(ӿ)\right)"))
        @test isZeroTens(replace_pattern(TensorExpression(LT"\partial_{ʫʪ}\left(B(ӿ)\right)"),
                                         LT"\partial_{??ʪ ??ʫ}\left(B(ӿ)\right)", 0))
        # a component index, as z of t, x, y, z: along its one coordinate
        Cc = IndexSet("ltw_comp", 4, nothing, true)
        ʦc = Index("ӻ", Cc)
        @test isZeroTens(simplify(LT"\partial_{ӻ}\left(Z(ӿ)\right)" - PartialDerivative("∂", LT"Z(ӿ)", Xm, ʦc => lower)))
        # a covariant derivative's slots are not split so
        Derivative("∇", Xm, ʪ => lower)
        @test LT"\nabla_{ʪ}\left(A_{ʫ}(ӿ)\right)" isa Derivative
        @test !(LT"\nabla_{ʪʫ}\left(B(ӿ)\right)" isa OperatorSuperType)
        # without a bracket a derivative acts on the next factor, and on that alone
        n = length(registered("∂"))
        for (bare, full) in ((LT"\partial_{ʪ} A_{ʫ}(ӿ)", LT"\partial_{ʪ}\left(A_{ʫ}(ӿ)\right)"),
                             (LT"\nabla_{ʪ} A_{ʫ}(ӿ)", LT"\nabla_{ʪ}\left(A_{ʫ}(ӿ)\right)"),
                             (LT"\partial^{ʪ}\partial_{ʪ} B(ӿ)", LT"\partial^{ʪ}\left(\partial_{ʪ}\left(B(ӿ)\right)\right)"),
                             (LT"\partial_{ʪ} A_{ʫ}(ӿ) B(ӿ)", LT"\partial_{ʪ}\left(A_{ʫ}(ӿ)\right) B(ӿ)"),
                             (LT"B(ӿ) \partial_{ʪ} A_{ʫ}(ӿ)", LT"B(ӿ) \partial_{ʪ}\left(A_{ʫ}(ӿ)\right)"),
                             (LT"\partial_{ʪ} B(ӿ) \partial^{ʪ} B(ӿ)", LT"\partial_{ʪ}\left(B(ӿ)\right) \partial^{ʪ}\left(B(ӿ)\right)"),
                             (LT"2 \partial_{ʪ} A_{ʫ}(ӿ) - \partial_{ʫ} A_{ʪ}(ӿ)",
                              LT"2 \partial_{ʪ}\left(A_{ʫ}(ӿ)\right) - \partial_{ʫ}\left(A_{ʪ}(ӿ)\right)"),
                             (parse_latex("\\partial_{ʪ} A_{ʫ}(ӿ)"), LT"\partial_{ʪ}\left(A_{ʫ}(ӿ)\right)"))
            @test TensorExpression(bare) == TensorExpression(full)
        end
        @test LT"\partial_{ʪ} A_{ʫ}(ӿ)" isa PartialDerivative
        # a name that is no derivative multiplies, and the derivative's own name is entered as no tensor
        @test !any(t -> t isa OperatorSuperType, terms(LT"A_{ʪ} B"))
        @test length(registered("∂")) == n && !any(v -> v.kind === Tensor, registered("∂"))
    end
end
