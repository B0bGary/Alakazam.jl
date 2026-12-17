# the Cadabra reader: declarations, expressions, rules and notation
@testset "Cadabra reader" begin
    let ro(nm; kw...) = Alakazam._registered_object(nm; kw...),
        zero(E) = isZeroTens(TensorExpression(E)),
        factors(E) = [t for (_, tt) in summands(TensorExpression(E)) for t in terms(tt)]

        declare_cadabra(raw"""
            {cm,cn,cp,cq,cr,cs}::Indices(cdbvec, position=free).
            {cm,cn,cp,cq,cr,cs}::Integer(0..3).
            # a comment: Fcdb_{cm cn}::Symmetric.
            gcdb_{cm cn}::Metric.
            \delta{#}::KroneckerDelta.
            Fcdb_{cm cn}::AntiSymmetric.
            Scdb_{cm cn}::Symmetric.
            Rcdb_{cm cn cp cq}::RiemannTensor.
            \partial{#}::PartialDerivative.
            Acdb_{cm}::Depends(\partial).
            hcdb_{cm cn cp}::TableauSymmetry(shape={2,1}, indices={0,1,2}).
            \psi_{cm}::AntiCommuting.
            Wcdb_{cm}::Weight(label=w, value=1).
            Hcdb^{cm cn}::Symmetric.
            Hcdb^{cm cn}::Depends(\partial).
            Wscdb^{cm? cn?}::Symmetric.
            {ci, cj, cj#}::Indices(cdbint, position=independent).
            {ci, cj}::Integer(1..2).
        """)
        # a property it does not read is named, not dropped silently
        @test_logs (:warn, r"not read: ::SortOrder") declare_cadabra(raw"{Acdb_{cm}, Scdb_{cm cn}}::SortOrder.")
        @test SET_REGISTRY["cdbvec"].range == 4
        @test SET_REGISTRY["cdbint"].metric_type === nothing
        # symmetries come back with the names; a commented declaration is not read
        @test zero(simplify(parse_cadabra(raw"Fcdb_{cm cn} + Fcdb_{cn cm}")))
        @test zero(simplify(parse_cadabra(raw"Scdb_{cm cn} - Scdb_{cn cm}")))
        @test zero(simplify(parse_cadabra(raw"Rcdb_{cm cn cp cq} + Rcdb_{cn cm cp cq}")))
        @test zero(hard_simplify(parse_cadabra(raw"Fcdb_{cm cn} Scdb^{cm cn}")))
        @test !isempty(tableaux(ro("hcdb"; nslots=3)))
        @test ro("ψ"; sets=[SET_REGISTRY["cdbvec"]]) isa Fermion
        @test data(ro("Wcdb"; nslots=1)).weights["w"] == 1
        # a one-level δ on a set without a metric is δᴱ
        @test any(t -> t isa Metric, factors(parse_cadabra(raw"gcdb_{cm cn} Acdb^{cn}")))
        @test any(t -> t isa KroneckerDelta, factors(parse_cadabra(raw"\delta_{cm}^{cn} Acdb_{cn}")))
        @test any(t -> name(t) == "δᴱ", factors(parse_cadabra(raw"\delta_{ci cj}")))
        # a one-level pair without a metric is summed through δᴱ
        E = parse_cadabra(raw"Pcdb_{ci} Qcdb_{ci}")
        @test any(t -> name(t) == "δᴱ", factors(E)) && isempty(free_indices(E))
        # numbered names: a declared family (cj#), a declared name's sibling (ci1)
        @test parse_cadabra(raw"Pcdb_{cj4} Qcdb^{ci1}") isa TensorExpression
        # derivatives act only on what depends on their coordinate
        D = parse_cadabra(raw"\partial_{cm}{Acdb_{cn}} - \partial_{cn}{Acdb_{cm}}")
        @test any(t -> t isa PartialDerivative, factors(D))
        @test !zero(simplify(apply_derivative(D)))
        @test zero(simplify(apply_derivative(parse_cadabra(raw"\partial_{cm}{Fcdb_{cn cp}}"))))
        @test zero(simplify(parse_cadabra(raw"\partial_{cm}{Acdb_{cn}} - \partial_{cm}(Acdb_{cn})")))
        # numbers, fractions, powers, nested sums, symbols in exponents
        @test parse_cadabra("1/2") == 1 // 2
        @test parse_cadabra(raw"\frac{3}{4}") == 3 // 4
        @test parse_cadabra("2**3") == 8
        @test length(summands(simplify(parse_cadabra(raw"2 * Fcdb_{cm cn} Fcdb^{cm cn} - 1/2 (Scdb_{cm}^{cm} + 3 Scdb_{cn}^{cn})")))) == 2
        @test parse_cadabra(raw"\phicdb**(\beta / 2)") isa TensorExpression
        @test name(factors(parse_cadabra(raw"ecdb_{4}"))[1]) == "ecdb_4"
        @test zero(simplify(parse_cadabra(raw"@(ex) - Fcdb_{cm cn}"; exprs=Dict("ex" => parse_cadabra(raw"Fcdb_{cm cn}")))))
        @test simplify(cdb"Fcdb_{cm cn}") == simplify(parse_cadabra(raw"Fcdb_{cm cn}"))
        @test simplify(@cadabra "Fcdb_{cm cn}") == simplify(parse_cadabra(raw"Fcdb_{cm cn}"))
        @test (@cadabra raw"\partial_{cm}{Acdb_{cn}}") == parse_cadabra(raw"\partial_{cm}{Acdb_{cn}}")
        # "\nu" is a newline and u to Julia: refused, not read as A_u
        @test_throws ArgumentError macroexpand(@__MODULE__, :(@cadabra "Acdb_{\nu}"))
        @test_throws ArgumentError macroexpand(@__MODULE__, :(@cadabra "Acdb_{\nu} $x"))
        # left-side indices stand for any of their set; a zero left side is left out
        rules = cadabra_rules(raw"Fcdb_{cm cn} -> \partial_{cm}{Acdb_{cn}} - \partial_{cn}{Acdb_{cm}}")
        @test length(rules) == 1
        out = substitute_cadabra(parse_cadabra(raw"Fcdb_{cp cq} Fcdb^{cp cq}"), rules)
        @test any(t -> t isa PartialDerivative, factors(out)) && !any(t -> name(t) == "Fcdb", factors(out))
        # a contracted left side in its other orientations
        out2 = substitute_cadabra(parse_cadabra(raw"Scdb_{cp cq} Scdb^{cq cr} Acdb_{cr}"), raw"Scdb_{cm cn} Scdb^{cn cr} -> \delta_{cm}^{cr}")
        @test simplify(out2) == simplify(parse_cadabra(raw"Acdb_{cp}"))
        # an antisymmetric factor the other way round, with its sign
        out3 = substitute_cadabra(parse_cadabra(raw"Fcdb_{cq cp} Fcdb^{cq cr} Acdb_{cr}"), raw"Fcdb_{cm cn} Fcdb^{cn cr} -> Acdb_{cm} Acdb^{cr}")
        @test !any(t -> name(t) == "Fcdb", factors(out3))
        # repeat=true until nothing changes: P_{cp} to Q_{cp} to A_{cp} takes two passes
        rq = raw"Qcdb_{cm} -> Acdb_{cm}, Pcdb_{cm} -> Qcdb_{cm}"
        @test simplify(substitute_cadabra(parse_cadabra(raw"Pcdb_{cp}"), rq)) == simplify(parse_cadabra(raw"Qcdb_{cp}"))
        @test simplify(substitute_cadabra(parse_cadabra(raw"Pcdb_{cp}"), rq; repeat=true)) == simplify(parse_cadabra(raw"Acdb_{cp}"))
        @test zero(substitute_cadabra(parse_cadabra(raw"Pcdb_{cp}"), raw"Qcdb_{cm} -> 0, Pcdb_{cm} -> Qcdb_{cm}"; repeat=true))
        @test length(cadabra_rules(raw"{Fcdb_{cm cn} -> 0, Scdb_{cm cn} -> gcdb_{cm cn}, \partial_{cm}{Fcdb_{cn cp}} -> 0}")) == 3
        @test isempty(cadabra_rules(raw"0 -> Fcdb_{cm cn}"))
        # an unknown index is refused; braces after a name that is no operator group a factor
        @test_throws ArgumentError parse_cadabra(raw"Fcdb_{zz ww}")
        @test length(factors(parse_cadabra(raw"Qcdb_{cm}{Acdb_{cn}}"))) == 2
        # an empty group between index groups is nothing, never a factor 0; elsewhere refused
        @test simplify(parse_cadabra(raw"Rcdb^{cm}{}_{cn cp cq}")) == simplify(parse_cadabra(raw"Rcdb^{cm}_{cn cp cq}"))
        @test zero(simplify(parse_cadabra(raw"\delta_{cm}{}^{cn} Acdb_{cn} - Acdb_{cm}")))
        @test length(summands(simplify(parse_cadabra(raw"Acdb_{cm}{} + Wcdb_{cm}")))) == 2
        @test_throws ArgumentError parse_cadabra(raw"\phicdb {} + \phicdb")
        @test_throws ArgumentError parse_cadabra(raw"Fcdb_{cm cn} () + Scdb_{cm cn}")
        # an undeclared name is a plain tensor
        t = factors(parse_cadabra(raw"Bcdb_{cm cn}"))[1]
        @test t isa Tensor && isempty(tableaux(t))

        # a numerical index from the hook or the registry keeps its slot; else part of the name
        cfix = IndexSet("cdbfix", 1, upper, true)
        cfour, c97 = Index("cdbfour", cfix), Index("97", cfix)
        E4 = parse_cadabra(raw"Fxcdb^{cm 4}_{4} - Fxcdb^{4 cm}_{4}"; index=n -> n == "4" ? cfour : nothing)
        @test length(summands(E4)) == 2 && cfour in [p[1] for f in factors(E4) for p in indices(f)]
        @test !zero(parse_cadabra(raw"Excdb_{97}^{97} - Excdb^{97}_{97}"))
        @test name(factors(parse_cadabra(raw"ecdb_{4}"))[1]) == "ecdb_4"
        # a? and A?? as an index match an index of any set, as in Cadabra
        @test zero(substitute_cadabra(parse_cadabra(raw"Pcdb_{ci}"), raw"Pcdb_{cm?} -> 0"))
        @test zero(substitute_cadabra(parse_cadabra(raw"Pcdb_{cm} Qcdb_{ci}"), raw"Pcdb_{cn} Qcdb_{A??} -> 0"))
        # a comment line in a rule list is skipped
        @test length(cadabra_rules("Fcdb_{cm cn} -> 0,\n# Scdb_{cm cn} -> 1,\nScdb_{cm cn} -> 0")) == 2
        # @(%) and @(a_name)
        @test zero(simplify(parse_cadabra(raw"@(%) - Acdb_{cm}"; exprs=Dict("%" => parse_cadabra(raw"Acdb_{cm}")))))
        @test zero(simplify(parse_cadabra(raw"@(ex_1) - Acdb_{cm}"; exprs=Dict("ex_1" => parse_cadabra(raw"Acdb_{cm}")))))
        # @(name) joins with its pairs renamed apart
        AA = Dict("A" => parse_cadabra(raw"Acdb_{cm} Acdb^{cm}"))
        @test isempty(free_indices(parse_cadabra(raw"@(A) @(A)"; exprs=AA)))
        @test length(factors(parse_cadabra(raw"@(A) Acdb_{cm} Acdb^{cm}"; exprs=AA))) == 4
        @test zero(simplify(parse_cadabra(raw"Acdb_{cn} @(B) - Acdb_{cn} Acdb^{cn}"; exprs=Dict("B" => parse_cadabra(raw"Acdb^{cn}")))))
        # a } that closes nothing is passed over, as Cadabra passes over it
        @test_logs (:warn, r"close nothing") parse_cadabra(raw"Acdb_{cm}} Acdb^{cm}")
        # a derivative of a number is zero, so a rule on it is left out
        gs = Alakazam.Symbolics.variable(:gcdbs)
        @test parse_cadabra(raw"\partial_{cm}{2}") == 0
        @test isempty(cadabra_rules(raw"\partial_{cm}{gcdbs} -> 0"; symbols=Dict("gcdbs" => gs)))
        # symbol rules reach coefficients and exponents; s**n -> v takes s^k to v^(k÷n) s^(k%n)
        S = Dict("gcdbs" => gs)
        out4 = substitute_cadabra(parse_cadabra(raw"gcdbs**5 Acdb_{cm}"; symbols=S), raw"gcdbs**2 -> 1/2"; symbols=S)
        @test zero(simplify(out4 - (1 // 4) * gs * parse_cadabra(raw"Acdb_{cm}")))
        out5 = substitute_cadabra(parse_cadabra(raw"gcdbs Acdb_{cm}"; symbols=S), raw"gcdbs -> 3"; symbols=S)
        @test zero(simplify(out5 - 3 * parse_cadabra(raw"Acdb_{cm}")))
        out6 = substitute_cadabra(parse_cadabra(raw"bcdb efcdb**(bcdb)"), raw"bcdb -> 2")
        @test zero(simplify(out6 - 2 * parse_cadabra(raw"efcdb efcdb")))
        # a declared name stays in its set when another set takes the name
        declare_cadabra(raw"""
            {cdu}::Indices(cdbs, position=independent).
            {cdv}::Indices(cdbt, position=independent).
        """)
        Index("cdv", SET_REGISTRY["cdbs"])
        @test indices(factors(parse_cadabra(raw"Pcdb_{cdv}"))[1])[1][1].index_set === SET_REGISTRY["cdbt"]
        # position=free: one-level pairs are summed, a free index at the other level is moved by the
        # metric, a one-level δ is the metric
        @test isempty(free_indices(parse_cadabra(raw"Acdb_{cm} Acdb_{cm}")))
        @test zero(simplify(parse_cadabra(raw"Acdb_{cm} + Acdb^{cm}") - 2 * parse_cadabra(raw"Acdb_{cm}")))
        out7 = substitute_cadabra(parse_cadabra(raw"Xcdb^{cp} Ecdb_{cp}^{cq} Ycdb_{cq}"), raw"Ecdb_{cm}^{cn} -> Phicdb^{cm}_{cn}")
        @test zero(simplify(out7 - parse_cadabra(raw"Xcdb^{cp} Phicdb_{cp}^{cq} Ycdb_{cq}")))
        @test any(t -> t isa Metric, factors(parse_cadabra(raw"\delta^{cm cn}")))
        # a δ whose free index moves becomes the metric
        dfree = parse_cadabra(raw"Acdb_{cn} + Bcdb^{cm} \delta_{cm}^{cn}")
        @test !any(t -> t isa KroneckerDelta && indices(t)[1][2] == indices(t)[2][2], factors(dfree))
        @test zero(simplify(dfree - parse_cadabra(raw"Acdb_{cn} + Bcdb_{cn}")))
        @test zero(simplify(parse_cadabra(raw"Acdb_{cm} \delta^{cm cn} - Acdb^{cn}")))
        # also across an operator's argument or a bracket: X_m ∂_n(Y_m) is X_m ∂_n(Y^m)
        names_free(E) = Set(i.name for (i, _) in keys(free_indices(E)))
        @test names_free(parse_cadabra(raw"Acdb_{cm} \partial_{cn}{Acdb_{cm}}")) == Set(["cn"])
        @test zero(simplify(parse_cadabra(raw"Acdb_{cm} \partial_{cn}{Acdb_{cm}}") -
                            parse_cadabra(raw"Acdb_{cm} \partial_{cn}{Acdb^{cm}}")))
        @test zero(simplify(parse_cadabra(raw"\partial_{cn}{Acdb_{cm}} Acdb_{cm}") -
                            parse_cadabra(raw"\partial_{cn}{Acdb_{cm}} Acdb^{cm}")))
        @test zero(simplify(parse_cadabra(raw"(Xcdb_{cm} + Ycdb_{cm}) Acdb_{cm}") -
                            parse_cadabra(raw"(Xcdb_{cm} + Ycdb_{cm}) Acdb^{cm}")))
        @test isempty(names_free(parse_cadabra(raw"\partial_{cn}{Acdb_{cm}} \partial_{cn}{Acdb_{cm}}")))
        # a symmetry declared on wildcards holds on indices of any set
        @test zero(simplify(parse_cadabra(raw"Wscdb^{ci cj} - Wscdb^{cj ci}")))
        # a contracted symmetric factor under a derivative, turned round
        out8 = substitute_cadabra(parse_cadabra(raw"\partial_{cp}{Hcdb^{cr cq}} Acdb_{cr}"),
                                  raw"\partial_{cm}{Hcdb^{cn cs}} Acdb_{cs} -> Zcdb_{cm}^{cn}")
        @test zero(simplify(out8 - parse_cadabra(raw"Zcdb_{cp}^{cq}")))
        # a sum on the left, matched term by term; c X -> R is X -> R/c
        out9 = substitute_cadabra(parse_cadabra(raw"2 Ucdb_{cm} + 2 Vcdb_{cm} + Xcdb Ucdb_{cm} + Xcdb Vcdb_{cm} + Ycdb_{cm}"),
                                  raw"Ucdb_{cn} + Vcdb_{cn} -> Tcdb_{cn}")
        @test zero(simplify(out9 - parse_cadabra(raw"2 Tcdb_{cm} + Xcdb Tcdb_{cm} + Ycdb_{cm}")))
        out10 = substitute_cadabra(parse_cadabra(raw"Ucdb_{cm} + 2 Vcdb_{cm}"), raw"Ucdb_{cn} + Vcdb_{cn} -> 0")
        @test length(summands(out10)) == 2
        @test zero(simplify(substitute_cadabra(parse_cadabra(raw"Ucdb_{cm}"), raw"2 Ucdb_{cn} -> Vcdb_{cn}") -
                            (1 // 2) * parse_cadabra(raw"Vcdb_{cm}")))
        # a set declared by a family alone (::Integer, M#), without . at its end; ϵϵ = +d!
        declare_cadabra(raw"""
            {cfi#}::Indices(cdbfam, position=independent).
            {cfi#}::Integer(1..3).
            {cea, ceb, cec}::Indices(cdbeps, position=independent).
            {cea, ceb, cec}::Integer(1..3).
            epscdb{#}::EpsilonTensor.
            Tcdbx_{cm cn}::Symmetric
        """)
        @test SET_REGISTRY["cdbfam"].range == 3 && Alakazam.generate_indices(SET_REGISTRY["cdbfam"]) !== nothing
        @test parse_cadabra(raw"Kcdb_{cfi#} Kcdb^{cfi2}") isa TensorExpression
        @test simplify(parse_cadabra(raw"epscdb_{cea ceb cec} epscdb^{cea ceb cec}")) == 6
        @test zero(simplify(parse_cadabra(raw"Tcdbx_{cm cn} - Tcdbx_{cn cm}")))
        # family members follow the names written; \mu?? may be a wildcard
        declare_cadabra(raw"""
            {\cdbchi, \cdbpsi, \cdbchi#}::Indices(cdbbs, position=independent).
            \delta^{\cdbchi??}_{\cdbpsi??}::KroneckerDelta.
        """)
        χn, ψn = Alakazam._cdb_name(raw"\cdbchi"), Alakazam._cdb_name(raw"\cdbpsi")
        @test [i.name for i in SET_REGISTRY["cdbbs"].indices][1:3] == [χn, ψn, χn * "1"]
        out11 = substitute_cadabra(parse_cadabra(raw"Gcdbb Gcdbb"), raw"Gcdbb -> Acdbb_{\cdbchi \cdbpsi} Acdbb^{\cdbchi \cdbpsi}")
        @test Set(i.name for (i, _) in indices(first(summands(out11))[2])) == Set([χn, ψn, χn * "1", χn * "2"])
        @test zero(simplify(eliminate_kronecker(parse_cadabra(raw"\delta^{\cdbchi}_{\cdbpsi} Acdbb_{\cdbchi}")) -
                            parse_cadabra(raw"Acdbb_{\cdbpsi}")))
    end
end
