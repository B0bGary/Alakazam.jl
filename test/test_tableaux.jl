@testset "Young Tableaux" begin

    #setup
    if 1 == 1
        flavour_indices = IndexSet("flavour_indices", 2, upper)
        @indices a:z ∈ flavour_indices
        x = Coordinate("x", [flavour_indices])
        θ = Coordinate("θ", [flavour_indices])
        θbar = Coordinate("Θ", [flavour_indices])
    end
    ###############################################
    ### begin test cases
    ###############################################
    ##
    #stop double-ups of tableaux
    index_assignment = [1, 2]
    row_lengths = [1, 1]
    asym_tabelau = YoungTableau(row_lengths, index_assignment)
    T1 = AntisymmetricTensor("T", [a => lower, b => lower, c => lower], asym_tabelau)
    @test length(tableaux(T1)) == 1
    index_assignment = [1, 2, 3]
    row_lengths = [1, 1, 1]
    asym_tabelau = YoungTableau(row_lengths, index_assignment)
    T1 = AntisymmetricTensor("T", [a => lower, b => lower, c => lower], asym_tabelau)
    @test length(tableaux(T1)) == 1

    index_assignment = [1, 2]
    row_lengths = [2]
    asym_tabelau = YoungTableau(row_lengths, index_assignment)
    T1 = SymmetricTensor("T", [a => lower, b => lower, c => lower], asym_tabelau)
    @test length(tableaux(T1)) == 1
    index_assignment = [1, 2, 3]
    row_lengths = [3]
    asym_tabelau = YoungTableau(row_lengths, index_assignment)
    T1 = SymmetricTensor("T", [a => lower, b => lower, c => lower], asym_tabelau)
    @test length(tableaux(T1)) == 1

    ################
    ##### irreps
    ###
    #simplest nontrivial tensor symmetry, irrep of S_3
    index_assignment = [1, 2, 3]
    row_lengths = [2, 1]
    t_tabelau = YoungTableau(row_lengths, index_assignment)
    T1 = Tensor("T", [a => lower, b => lower, c => lower], [t_tabelau])
    T2 = Tensor("T", [c => lower, b => lower, a => lower], [t_tabelau])
    T3 = Tensor("T", [b => lower, a => lower, c => lower], [t_tabelau])
    # @show Alakazam.young_projection(T1)+Alakazam.young_projection(T2)
    T4 = Tensor("T", [c => lower, a => lower, b => lower], [t_tabelau])
    T5 = Tensor("T", [b => lower, c => lower, a => lower], [t_tabelau])
    T6 = Tensor("T", [a => lower, c => lower, b => lower], [t_tabelau])
    @test Alakazam.young_projection(T1) - Alakazam.young_projection(Alakazam.young_projection(T1)) == Alakazam.zero() #idempotency of projector  
    @test Alakazam.young_projection(T1 + T4 + T5) == Alakazam.zero() #bianchi like identity




    ###
    #Riemann tensor
    index_assignment = [1, 3, 2, 4]
    row_lengths = [2, 2]
    riemann_tabelau = YoungTableau(row_lengths, index_assignment)
    

    R1 = Tensor("R", [a => lower, b => lower, c => lower, d => lower], [riemann_tabelau])
    # @show Alakazam.young_projection(R1)
    @test Alakazam.young_projection(Alakazam.young_projection(R1)) - Alakazam.young_projection(R1) == Alakazam.zero() #idempotency of projector

    #test the bianchi id
    R2 = Tensor("R", [a => lower, c => lower, d => lower, b => lower], [riemann_tabelau])
    R3 = Tensor("R", [a => lower, d => lower, b => lower, c => lower], [riemann_tabelau])
    @test Alakazam.young_projection(R1) + Alakazam.young_projection(R2) + Alakazam.young_projection(R3) == Alakazam.zero() #Bianchi identity is manifest

    #swapping syms
    R4 = Tensor("R", [a => lower, b => lower, d => lower, c => lower], [riemann_tabelau]) #antisym in last
    R5 = Tensor("R", [d => lower, c => lower, a => lower, b => lower], [riemann_tabelau]) #pair swap and antisym in first two 
    # @show tableaux(R4)
    @test R1 + R4 ≅ Alakazam.zero()
    @test R1 + R5 ≅ Alakazam.zero()

    #check that built in Riemann tensor has correct symmetries
    Riem = RiemannTensor([d => lower, c => lower, b => lower, a => lower])
    @test Riem - R1 ≅ Alakazam.zero()

    ###
    # totally antisymmetric tensor
    A1 = AntisymmetricTensor("A", [a => lower, b => lower, c => lower, d => lower], [x])
    A2 = AntisymmetricTensor("A", [d => lower, a => lower, b => lower, c => lower], [x])
    @test A1+A2≅Alakazam.zero()
    ###
    # totally symmetric tensor
    S1 = SymmetricTensor("S", [a => lower, b => lower, c => lower, d => lower], [x])
    S2 = SymmetricTensor("S", [d => lower, a => lower, b => lower, c => lower], [x])
    @test S1-S2≅Alakazam.zero()
    
    
    A = AntisymmetricTensor("A", [a => upper, b => upper, c => upper], [x])
    #1st bianchi identity of Riemann
    @test Alakazam.hard_simplify(Alakazam.young_projection(A) * Alakazam.young_projection(R1)) == Alakazam.zero()


    @test -1== to_dumless_same_tensor_mod_syms(AntisymmetricTensor("A", [a => upper, b => upper, c => upper], [x]),AntisymmetricTensor("A", [a => upper, c => upper, b => upper], [x]))
    @test 1==to_dumless_same_tensor_mod_syms(RiemannTensor("R", [a => upper, b => upper, c => upper,d=>upper], [x]),RiemannTensor("R", [c => upper, d => upper, a => upper,b=>upper], [x]))

    #see if we can compute large tableau w/o hanging
    @test (YoungTableau([4,4,4,4],[1:16;]);true)

    ###
    # mono-term vs multi-term symmetry.
    # Mono-term symmetries are those expressible as a signed permutation of a single monomial's
    # slots; they are what Butler-Portugal (Cadabra's canonicalise, xAct's ToCanonical) solves,
    # and what hard_simplify's graph isomorphism solves independently.
    Ri(i,j,k,l) = Tensor("R", [i=>lower, j=>lower, k=>lower, l=>lower], [riemann_tabelau])
    Rup(i,j,k,l) = Tensor("R", [i=>upper, j=>upper, k=>upper, l=>upper], [riemann_tabelau])

    @test Alakazam.hard_simplify(Ri(a,b,c,d) + Ri(b,a,c,d)) == Alakazam.zero()   # antisym in 1,2
    @test Alakazam.hard_simplify(Ri(a,b,c,d) - Ri(c,d,a,b)) == Alakazam.zero()   # pair exchange
    # the antisym-against-sym zero, found by the 4-cycle search rather than by pairwise comparison
    @test Alakazam.hard_simplify(AntisymmetricTensor("A",[a=>upper,b=>upper])
                                *SymmetricTensor("B",[a=>lower,b=>lower])) == Alakazam.zero()

    # Multi-term symmetries are linear relations across several monomials, each of which is
    # separately non-zero and separately canonical. Butler-Portugal cannot see these, and neither
    # can graph isomorphism they need the Young projector, which hard_simplify runs only on
    # request. Note neither identity is a pairwise t == ±u relation: Bianchi ties three monomials
    # together at once, and the contracted form relates two by a factor of 1/2.
    bianchi = Ri(a,b,c,d) + Ri(a,c,d,b) + Ri(a,d,b,c)
    @test Alakazam.hard_simplify(bianchi) != Alakazam.zero()                      # not mono-term
    @test Alakazam.hard_simplify(bianchi; multiterm=true) == Alakazam.zero()

    # a contracted consequence of Bianchi: R_{abcd}R^{acbd} = 1/2 R_{abcd}R^{abcd}
    contracted = Ri(a,b,c,d)*Rup(a,c,b,d) - (1//2)*Ri(a,b,c,d)*Rup(a,b,c,d)
    @test Alakazam.hard_simplify(contracted) != Alakazam.zero()
    @test Alakazam.hard_simplify(contracted; multiterm=true) == Alakazam.zero()
    @test cong(Ri(a,b,c,d)*Rup(a,c,b,d), (1//2)*Ri(a,b,c,d)*Rup(a,b,c,d))         # ≅ opts in

    # the budget is evaluated from tableau shape alone, before any projection is performed
    @test young_projector_size(riemann_tabelau) == 16
    @test young_projector_size(Ri(a,b,c,d)*Rup(a,c,b,d)) == 256
    @test young_projector_size(Tensor("V", [a=>lower])) == 1                      # no tableau
    @test Alakazam.hard_simplify(contracted; multiterm=true, multiterm_budget=8) == contracted

    @test canonicalise(S1-S2)==0
    @test canonicalise(S2)==S1
    @test (sort(S2)==S1);
    @test (S2<S1;true)

    r1 = Tensor("r", [a => lower, b => lower, c => lower, d => lower], [riemann_tabelau])
    r2 = Tensor("h", [a => lower, b => lower, c => lower, d => lower], [riemann_tabelau])
    r3 = Tensor("m", [a => lower, b => lower, c => lower, d => lower], [riemann_tabelau])
    #make sure large sum doesnt crash
    young_projection(R1)+young_projection(r2)+young_projection(r1)+young_projection(r3)

    #a trace over two slots a symmetry exchanges is zero when that symmetry and the metric's differ:
    #antisymmetric slots over a symmetric metric, symmetric slots over an antisymmetric one
    eps_set = IndexSet("trace_eps", 2, EpsilonTensor, upper)
    ti, tj, tk = Index(["ti", "tj", "tk"], eps_set)
    @test simplify(AntisymmetricTensor("F", [a => upper, a => lower])) == 0
    @test simplify(AntisymmetricTensor("F", [a => lower, a => upper, b => lower]) + Tensor("V", [b => lower])) == Tensor("V", [b => lower])
    @test simplify(SymmetricTensor("S", [ti => upper, ti => lower])) == 0
    @test simplify(SymmetricTensor("S", [ti => lower, ti => upper, tj => upper])) == 0
    #symmetry and metric alike: the trace survives
    @test !isZeroTens(simplify(SymmetricTensor("S", [a => upper, a => lower])))
    @test !isZeroTens(simplify(AntisymmetricTensor("F", [ti => upper, ti => lower])))
    #a mixed tableau: R's first two slots are antisymmetric, its first and third related by no symmetry
    @test simplify(Tensor("R", [a => upper, a => lower, b => lower, c => lower], [riemann_tabelau])) == 0
    @test !isZeroTens(simplify(Tensor("R", [a => upper, b => lower, a => lower, c => lower], [riemann_tabelau])))
    @test !isZeroTens(simplify(Tensor("R", [ti => upper, ti => lower, tj => lower, tk => lower], [riemann_tabelau])))
    #a δ is not the trace of a symmetric tensor, over either metric
    @test !isZeroTens(simplify(KroneckerDelta(ti => upper, ti => lower)))
    #inside a derivative's operand too, where popping would otherwise carry the trace out as η_{ab}
    trF = AntisymmetricTensor("F", [a => upper, a => lower])
    @test simplify(PartialDerivative("∂", trF * Tensor("A", [c => upper], x), [x], [c => lower])) == 0
    @test simplify(PartialDerivative("∂", trF * Tensor("A", [c => upper], x) + Tensor("B", [c => upper], x), [x], [c => lower]) -
                   PartialDerivative("∂", Tensor("B", [c => upper], x), [x], [c => lower])) == 0
    @test simplify(PartialDerivative("∂", PartialDerivative("∂", trF, [x], [d => lower]) * Tensor("A", [c => upper, d => upper], x), [x], [c => lower])) == 0

    # a symmetry over slots of two index sets is refused at construction
    let st2 = IndexSet("tab_st", 4, upper), fl2 = IndexSet("tab_fl", 3, upper)
        m2, n2, i2 = Index("m", st2), Index("n", st2), Index("i", fl2)
        @test_throws ArgumentError SymmetricTensor("S", [m2 => upper, i2 => upper])
        @test_throws ArgumentError AntisymmetricTensor("A", [m2 => upper, i2 => upper])
        @test_throws ArgumentError Tensor("T", [m2 => upper, i2 => upper, n2 => upper], YoungTableau([2], [1, 2]))
        @test length(tableaux(Tensor("T", [m2 => upper, i2 => upper, n2 => upper], YoungTableau([2], [1, 3])))) == 1
        @test length(tableaux(SymmetricTensor("S", [m2 => upper, n2 => lower]))) == 1
    end

    # permutation and tableau utilities
    let A_ = Alakazam
        @test A_.compose([2, 1, 3], [1, 3, 2]) == [2, 3, 1]
        @test A_.cycles_to_string(A_.dict_to_cycles(Dict(1 => 2, 2 => 1, 3 => 3))) == "(1 2)"
        @test A_.cycles_to_string(A_.dict_to_cycles(Dict(1 => 1))) == "()"
        @test A_.apply_permutation_cycle([:a, :b, :c], "(1 2 3)") ==
              A_.apply_permutation_cycles([:a, :b, :c], A_.perm_cycles(Dict(1 => 2, 2 => 3, 3 => 1))) == [:c, :a, :b]
        @test A_.apply_permutation_cycle([:a, :b], "()") == [:a, :b]
        @test A_.young_symmetry_sets([[1, 2]]) == (["()", "(1 2)"], String[])
        @test A_.young_symmetry_sets([[1], [2]]) == (["()"], ["(1 2)"])
        ts = YoungTableau[]
        A_.append_offset!(ts, YoungTableau([2], [1, 2]))
        A_.append_offset!(ts, YoungTableau([2], [1, 2]); base=1)
        @test [t.index_assignment for t in ts] == [[1, 2], [4, 5]]
        @test A_.swap_to_perm(3, (1, 3)) == [3, 2, 1]
        # graded_swap: a sign for each pair of odd operators that swap order
        Sθ = IndexSet("tab_θ", 2, upper, EpsilonTensor, fermionic)
        ta, tb = Index(["tab_a", "tab_b"], Sθ)
        xs = IndexSet("tab_xs", 3, upper, Metric)
        tx, tθ = Coordinate("tab_x", xs), Coordinate("tab_θ", Sθ)
        Φ = Tensor("tab_Φ", [tx, tθ])
        d1, d2 = Partial("𝔡", tθ, ta => lower)(Φ), Partial("𝔡", tθ, tb => lower)(Φ)
        p1 = Partial("∂", tx, Index("tab_i", xs) => lower)(Φ)
        @test A_.graded_swap([d1, d2], (1, 2)) == ([d2, d1], -1)
        @test A_.graded_swap([d1, p1, d2], (1, 3))[2] == -1
        @test A_.graded_swap([p1, d1], (1, 2))[2] == 1
    end

    @testset "symmetrise and antisymmetrise" begin
        let L = IndexSet("tab_sym_l", 4, upper, Metric), N = IndexSet("tab_sym_n", 2, upper, Metric)
            a, b, c, d = Index(["tab_sa", "tab_sb", "tab_sc", "tab_sd"], L)
            α = Index("tab_sα", N)
            x = Coordinate("tab_sx", [L])
            same(p, q) = isZeroTens(simplify(TensorExpression(p) - TensorExpression(q)))
            T(i, j) = Tensor("tab_sT", [i => lower, j => lower])
            T3(i, j, k) = Tensor("tab_sT3", [i => lower, j => lower, k => lower])
            F(i, j) = Tensor("tab_sF", [i => lower, j => lower], generate_antisymmetric_tableau(2))
            S(i, j) = Tensor("tab_sS", [i => lower, j => lower], generate_symmetric_tableau(2))
            A(i) = Tensor("tab_sA", [i => lower], x)
            B(i) = Tensor("tab_sB", [i => lower])
            C(i) = Tensor("tab_sC", [i => lower])
            V(i) = Tensor("tab_sV", [i => upper], x)
            W(i) = Tensor("tab_sW", [i => upper])
            ∂(i, X) = PD("tab_s∂", X, [x], [i => lower])
            # weight 1/n!, every free index by default, or the indices given
            @test same(symmetrise(T(a, b)), 1 // 2 * T(a, b) + 1 // 2 * T(b, a))
            @test same(antisymmetrise(T(a, b)), 1 // 2 * T(a, b) - 1 // 2 * T(b, a))
            @test same(symmetrise(T(a, b); normalise=false), T(a, b) + T(b, a))
            @test same(antisymmetrise(T(a, b); normalise=false), T(a, b) - T(b, a))
            @test same(symmetrise(T(a, b), a, b), symmetrise(T(a, b), [b, a]))
            @test same(symmetrise(T(a, b), [a => lower, b => lower]), symmetrise(T(a, b)))
            @test same(symmetrise(W(a) * W(b)), 1 // 2 * W(a) * W(b) + 1 // 2 * W(b) * W(a))
            # each order's sign
            @test same(antisymmetrise(A(a) * B(b) * C(c)),
                       1 // 6 * (A(a) * B(b) * C(c) - A(a) * B(c) * C(b) - A(b) * B(a) * C(c) +
                                 A(b) * B(c) * C(a) + A(c) * B(a) * C(b) - A(c) * B(b) * C(a)))
            @test length(summands(symmetrise(A(a) * B(b) * C(c)))) == 6
            # in some of the free indices
            @test same(symmetrise(T3(a, b, c), a, c), 1 // 2 * T3(a, b, c) + 1 // 2 * T3(c, b, a))
            @test same(antisymmetrise(T3(a, b, c), [b, c]), 1 // 2 * T3(a, b, c) - 1 // 2 * T3(a, c, b))
            # projections: twice is once, and a declared symmetry answers
            @test same(symmetrise(symmetrise(T3(a, b, c))), symmetrise(T3(a, b, c)))
            @test same(antisymmetrise(antisymmetrise(T3(a, b, c))), antisymmetrise(T3(a, b, c)))
            @test isZeroTens(simplify(symmetrise(antisymmetrise(T3(a, b, c), a, b), a, b)))
            @test isZeroTens(simplify(symmetrise(F(a, b))))
            @test isZeroTens(simplify(antisymmetrise(S(a, b))))
            @test same(antisymmetrise(F(a, b)), F(a, b))
            @test same(symmetrise(S(a, b)), S(a, b))
            @test same(symmetrise(T(a, b)) + antisymmetrise(T(a, b)), T(a, b))
            # a sum, an operator, and dummies left alone
            @test same(symmetrise(T(a, b) + 3 * F(a, b)), symmetrise(T(a, b)))
            @test same(antisymmetrise(∂(a, A(b))), 1 // 2 * ∂(a, A(b)) - 1 // 2 * ∂(b, A(a)))
            @test same(symmetrise(T(a, b) * V(c) * A(c)), 1 // 2 * (T(a, b) + T(b, a)) * V(c) * A(c))
            # one index, or none, is E itself
            @test symmetrise(A(a)) == TensorExpression(A(a))
            @test same(symmetrise(T(a, b), a), T(a, b))
            @test isZeroTens(symmetrise(zero()))
            # indices that cannot be permuted
            @test_throws ArgumentError symmetrise(Tensor("tab_sM", [a => lower, α => lower]))
            @test_throws ArgumentError symmetrise(Tensor("tab_sU", [a => upper, b => lower]))
            @test_throws ArgumentError symmetrise(T(a, b) * V(c) * A(c), a, c)
            @test_throws ArgumentError antisymmetrise(T(a, b), a, a)
            @test_throws ArgumentError antisymmetrise(T(a, b), d)
        end
    end
end